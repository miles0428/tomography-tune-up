# %% {Imports}
import time
from dataclasses import asdict

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from qm.qua import *

from qualang_tools.loops import from_array
from qualang_tools.multi_user import qm_session
from qualang_tools.results import progress_counter
from qualang_tools.units import unit

from qualibrate import QualibrationNode
from quam_config import Quam
from calibration_utils.tomography_common.expectation import (
    ConfusionMatrixError,
    confusion_elements,
)
from calibration_utils.tomography_common.ops import (
    ensure_tomography_operations,
    ensure_tomography_operations_with_source,
    format_operation_provenance,
)
from calibration_utils.tomography_common.replay import (
    resolve_amplitude_before,
    resolve_confusion,
)
from calibration_utils.tomography_common.result_handles import (
    degenerate_blocks,
    format_degenerate_report,
    read_shot_resolved_dataset,
    require_shot_count,
)
from calibration_utils.tomography_analysis import (
    BRANCHES,
    Parameters,
    apply_acceptance,
    fit_raw_data,
    log_fitted_results,
    plot_tomography_contrast,
    process_raw_dataset,
    stream_tag,
)
from qualibration_libs.parameters import get_qubits
from qualibration_libs.runtime import simulate_and_plot

# %% {Description}
description = """
        TOMOGRAPHY ANALYSIS (node B)
Calibrates the amplitude of the analysis pulse ``analysis_y90`` -- a private copy
of ``-y90`` playing R_y(-pi/2) -- so that the X projection lands on the readout
axis.  Both states are prepared with the amplitude calibrated by 20_tomography_prep:

    M1(a) = <Z> of R_y(-(pi/2) a k) R_y(pi/2 + delta_y)|0>
    M2(a) = <Z> of R_y(-(pi/2) a k) R_y(pi/2 + delta_y) R_x(pi + delta_x)|0>
    D_X(a) = M1 - M2 = (1 + cos(delta_x)) cos((pi/2)(a k - 1) - delta_y)

D_X is extremal at a k = 1 (ideal value 2), so the whole fringe is fitted with a
free amplitude S, a free factor k and -- by default -- a free phase phi.  The
fitted k is a coefficient, not a position on the scan axis: it is written back as
``q.xy.operations["analysis_y90"].amplitude *= (1 / k)``, which makes the pulse
play exactly pi/2 at a = 1.  The measured fringe extremum is reported separately
as ``a_opt = (1 + 2 phi/pi) / k``; the difference between the two is the
preparation phase residual, which an amplitude knob cannot remove.  The two- and
three-parameter fits are always reported side by side, because the phase absorbs
the prep residual delta_y at the price of a larger sigma_k.

The write-back direction is checked from the fit parameters and blocks success:
the fringe is extremal there, so a reversed factor costs only 0.1% of the
contrast and no amplitude tolerance can see it.

Every sweep point keeps per-shot data in ``node.results["raw"]``.

Prerequisites:
    - Having run 20_tomography_prep so that |delta_y| is small (a residual delta_y
      biases the two-parameter k by -(2/pi) delta_y).
    - Having a confusion matrix from 07_iq_blobs.

State update:
    - qubit.xy.operations["analysis_y90"].amplitude *= (1 / k)  (only this field)
"""

# NOTE: no Quam.load() at import time.
node = QualibrationNode[Parameters, Quam](
    name="21_tomography_analysis",
    description=description,
    parameters=Parameters(),
    machine=None,
)


def _read_confusion(qubits, min_contrast: float, log_callable):
    """Read the readout confusion matrix of every qubit.

    The matrix is read from the machine state and never from a default, so the
    same helper serves both the acquisition path (``create_qua_program``) and the
    ``load_data_id`` replay path, where ``create_qua_program`` never ran.

    Args:
        qubits: Iterable of QUAM qubits.
        min_contrast (float): Minimum invertible contrast passed to
            :func:`confusion_elements`.
        log_callable: Callable accepting ``(message, level=...)``.

    Returns:
        tuple[dict, dict]: ``(confusion, notes)`` mapping qubit name to
        ``(g_g, g_e, e_g, e_e)`` or ``None``, and to a provenance string.
    """
    confusion, notes = {}, {}
    for q in qubits:
        try:
            confusion[q.name] = confusion_elements(q, min_contrast=min_contrast)
            notes[q.name] = "read from qubit.resonator.confusion_matrix (writer: unknown)"
        except ConfusionMatrixError as exc:
            confusion[q.name] = None
            notes[q.name] = f"unavailable: {exc}"
            log_callable(f"[{q.name}] confusion matrix unusable: {exc}", level="warning")
    return confusion, notes


# %% {Custom_param}
@node.run_action(skip_if=node.modes.external)
def custom_param(node: QualibrationNode[Parameters, Quam]):
    """Load the QUAM machine for local (IDE) execution and log operation origin.

    The provenance line is emitted on every run (simulate or hardware), so an
    operation that was rebuilt from its template gate instead of being read back
    from ``state.json`` is visible in the log rather than silently reset.
    """
    if node.machine is None:
        node.machine = Quam.load()
    for qubit in get_qubits(node):
        # The operation objects must be created inside a recording context: the
        # state recorder only keeps simple types, and an object created outside
        # it never gets a chance to reach state.json.
        with node.record_state_updates():
            records = ensure_tomography_operations_with_source(qubit)
        for role, record in records.items():
            node.log(format_operation_provenance(qubit.name, role, record))


# %% {Operation_provenance_external}
@node.run_action(skip_if=not node.modes.external)
def log_operation_provenance(node: QualibrationNode[Parameters, Quam]):
    """Log the operation origin on the path where ``custom_param`` is skipped.

    ``custom_param`` is skipped whenever Qualibrate loads the machine itself
    (GUI / orchestrator), which is exactly the path where a failed persistence is
    hardest to see. This action covers it so the provenance line is emitted on
    every run, not only from the IDE.
    """
    if node.machine is None:
        node.machine = Quam.load()
    for qubit in get_qubits(node):
        with node.record_state_updates():
            records = ensure_tomography_operations_with_source(qubit)
        for role, record in records.items():
            node.log(format_operation_provenance(qubit.name, role, record))


# %% {Create_QUA_program}
@node.run_action(skip_if=node.parameters.load_data_id is not None)
def create_qua_program(node: QualibrationNode[Parameters, Quam]):
    """Build the two-branch amplitude sweep and store the sweep axes and QUA program."""
    u = unit(coerce_to_integer=True)
    if node.machine is None:
        node.machine = Quam.load()
    node.namespace["qubits"] = qubits = get_qubits(node)
    num_qubits = len(qubits)

    n_shots = node.parameters.num_shots
    amplitude_factors = np.round(
        np.arange(
            node.parameters.min_amplitude_factor,
            node.parameters.max_amplitude_factor + node.parameters.amplitude_factor_step / 2,
            node.parameters.amplitude_factor_step,
        ),
        6,
    )
    assert (
        amplitude_factors.min() <= 1.0 <= amplitude_factors.max()
    ), "a = 1 must be inside the sweep"

    # The two operations this node owns; created on first use, never overwritten.
    # Nothing is cached in the namespace: update_state re-derives the operation
    # from the qubit so that a load_data_id replay works without this action.
    # The pre-run amplitude is recorded in node.results, because the write-back
    # is multiplicative: a replay that read the machine value would multiply the
    # already-corrected amplitude again.
    amplitude_before = {}
    for q in qubits:
        # Created inside the recording context so the object has a path into
        # state.json; the amplitude is recorded in node.results separately.
        with node.record_state_updates():
            names = ensure_tomography_operations(q)
        amplitude_before[q.name] = float(q.xy.operations[names["analysis"]].amplitude)
    node.results["amplitude_before"] = amplitude_before

    confusion, confusion_note = _read_confusion(
        qubits, node.parameters.min_confusion_contrast, node.log
    )
    node.namespace["confusion"] = confusion
    node.namespace["confusion_note"] = confusion_note

    node.namespace["sweep_axes"] = {
        "qubit": xr.DataArray(qubits.get_names()),
        "shot": xr.DataArray(np.arange(n_shots), attrs={"long_name": "shot index"}),
        "amplitude_factor": xr.DataArray(
            amplitude_factors, attrs={"long_name": "analysis_y90 amplitude factor"}
        ),
    }

    use_state_discrimination = node.parameters.use_state_discrimination
    prep = node.parameters.operation_prep
    x180 = node.parameters.operation_x180
    analysis = node.parameters.operation_analysis
    # One source for the branch order: the streams below and the handles read in
    # execute_qua_program must agree, so both use the module constant.
    branches = BRANCHES

    with program() as node.namespace["qua_program"]:
        n = declare(int)
        a = declare(fixed)
        if use_state_discrimination:
            state = {b: [declare(int) for _ in range(num_qubits)] for b in branches}
            state_st = {b: [declare_stream() for _ in range(num_qubits)] for b in branches}
        else:
            I_var = {b: [declare(fixed) for _ in range(num_qubits)] for b in branches}
            Q_var = {b: [declare(fixed) for _ in range(num_qubits)] for b in branches}
            I_st = {b: [declare_stream() for _ in range(num_qubits)] for b in branches}
            Q_st = {b: [declare_stream() for _ in range(num_qubits)] for b in branches}

        def read_out(active_qubits, branch):
            """Read out every qubit of the batch into the stream of ``branch``."""
            for i, qubit in active_qubits.items():
                if use_state_discrimination:
                    qubit.readout_state(state[branch][i])
                    save(state[branch][i], state_st[branch][i])
                else:
                    qubit.resonator.measure("readout", qua_vars=(I_var[branch][i], Q_var[branch][i]))
                    save(I_var[branch][i], I_st[branch][i])
                    save(Q_var[branch][i], Q_st[branch][i])
            align()

        for multiplexed_qubits in qubits.batch():
            for qubit in multiplexed_qubits.values():
                node.machine.initialize_qpu(target=qubit)
            align()

            with for_(n, 0, n < n_shots, n + 1):
                with for_(*from_array(a, amplitude_factors)):
                    # ---- plus branch: only the preparation pulse, then the analysis pulse
                    for i, qubit in multiplexed_qubits.items():
                        qubit.reset(node.parameters.reset_type, node.parameters.simulate)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(prep)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(analysis, amplitude_scale=a)
                    align()
                    read_out(multiplexed_qubits, "plus")

                    # ---- minus branch: x180 first, then prep, then the SAME analysis pulse
                    for i, qubit in multiplexed_qubits.items():
                        qubit.reset(node.parameters.reset_type, node.parameters.simulate)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(x180)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(prep)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(analysis, amplitude_scale=a)
                    align()
                    read_out(multiplexed_qubits, "minus")

        with stream_processing():
            for i in range(num_qubits):
                for branch in branches:
                    # Built by stream_tag() so the node cannot drift from the
                    # tag <-> variable contract execute_qua_program and the
                    # analysis side share.
                    if use_state_discrimination:
                        state_st[branch][i].buffer(len(amplitude_factors)).save_all(
                            stream_tag("state", branch, i + 1)
                        )
                    else:
                        I_st[branch][i].buffer(len(amplitude_factors)).save_all(
                            stream_tag("I", branch, i + 1)
                        )
                        Q_st[branch][i].buffer(len(amplitude_factors)).save_all(
                            stream_tag("Q", branch, i + 1)
                        )


# %% {Simulate}
@node.run_action(skip_if=node.parameters.load_data_id is not None or not node.parameters.simulate)
def simulate_qua_program(node: QualibrationNode[Parameters, Quam]):
    """Connect to the QOP and simulate the QUA program."""
    qmm = node.machine.connect()
    config = node.machine.generate_config()
    samples, fig, wf_report = simulate_and_plot(qmm, config, node.namespace["qua_program"], node.parameters)
    node.results["simulation"] = {"figure": fig, "wf_report": wf_report, "samples": samples}


# %% {Execute}
@node.run_action(skip_if=node.parameters.load_data_id is not None or node.parameters.simulate)
def execute_qua_program(node: QualibrationNode[Parameters, Quam]):
    """Execute the QUA program and store the per-shot dataset in ``node.results["raw"]``.

    Both branches are read straight from ``job.result_handles``: the handles hold
    ``save_all`` data, i.e. a shot-resolved array per branch, which is exactly what
    ``process_raw_dataset`` expects. ``XarrayDataFetcher`` cannot serve them -- its
    contract is an array *without* the shot dimension (``ref_shape == axes_shape``),
    so it raises ``Axes and arrays have incompatible shapes``.
    """
    qmm = node.machine.connect()
    config = node.machine.generate_config()
    axes = node.namespace["sweep_axes"]
    # Same helper, same branch order as create_qua_program: the tags must be the
    # ones the program actually saved.
    prefixes = ("state",) if node.parameters.use_state_discrimination else ("I", "Q")
    tags = [
        stream_tag(prefix, branch, index)
        for index in range(1, int(axes["qubit"].size) + 1)
        for branch in BRANCHES
        for prefix in prefixes
    ]
    started_at = time.time()
    with qm_session(qmm, config, timeout=node.parameters.timeout) as qm:
        node.namespace["job"] = job = qm.execute(node.namespace["qua_program"])
        dataset = read_shot_resolved_dataset(job, tags, axes, log=node.log)
        node.log(job.execution_report())
    # ``num_shots`` is the execution contract, not a hint.
    require_shot_count(dataset, node.parameters.num_shots)
    node.results["raw"] = dataset
    node.log(f"[{node.name}] raw dataset dims: {dict(dataset.sizes)}")
    # A constant per-shot block is a delivery failure, never a physical result.
    degenerate = degenerate_blocks(dataset)
    node.results["raw_degenerate"] = {name: list(qubits) for name, qubits in degenerate.items()}
    report = format_degenerate_report(degenerate)
    if report:
        node.log(f"[{node.name}] {report}", level="warning")
    last_shot_index = int(dataset.sizes.get("shot", 0)) - 1
    progress_counter(
        last_shot_index,
        node.parameters.num_shots,
        start_time=started_at,
    )


# %% {Load_historical_data}
@node.run_action(skip_if=node.parameters.load_data_id is None)
def load_data(node: QualibrationNode[Parameters, Quam]):
    """Load a previously acquired dataset and the qubit list."""
    load_data_id = node.parameters.load_data_id
    node.load_from_id(node.parameters.load_data_id)
    node.parameters.load_data_id = load_data_id
    node.namespace["qubits"] = get_qubits(node)


# %% {Analyse_data}
@node.run_action(skip_if=node.parameters.simulate)
def analyse_data(node: QualibrationNode[Parameters, Quam]):
    """Reduce the per-shot data to D_X(a), fit both models and store every result level."""
    qubits = node.namespace["qubits"]
    # Three-tier provenance: the matrix the run used wins over the machine state,
    # which may have been rewritten by 07_iq_blobs since the acquisition. The
    # machine is contacted once, and only for qubits the first two tiers cannot
    # answer; a qubit no tier can answer is reported as failed, not corrected
    # with a default matrix.
    confusion, confusion_note, confusion_tier = resolve_confusion(
        [qubit.name for qubit in qubits],
        node.results.get("confusion"),
        node.namespace.get("confusion"),
        node.namespace.get("confusion_note"),
        lambda: _read_confusion(
            qubits, node.parameters.min_confusion_contrast, node.log
        ),
        node.log,
    )
    node.namespace["confusion"] = confusion
    node.namespace["confusion_note"] = confusion_note
    node.log(
        "confusion matrix per qubit (tier): "
        + ", ".join(f"{name}={tier}" for name, tier in confusion_tier.items())
    )
    node.results["summary"] = process_raw_dataset(node.results["raw"], node.parameters, confusion)
    ds_fit, fit_results = fit_raw_data(node.results["summary"], node.parameters)
    apply_acceptance(fit_results, confusion, node.parameters)
    node.namespace["fit_objects"] = fit_results
    node.results["ds_fit"] = ds_fit
    node.results["fit"] = {name: asdict(result) for name, result in fit_results.items()}
    node.results["confusion"] = {
        name: {
            "g_g": (confusion[name][0] if confusion.get(name) else None),
            "g_e": (confusion[name][1] if confusion.get(name) else None),
            "e_g": (confusion[name][2] if confusion.get(name) else None),
            "e_e": (confusion[name][3] if confusion.get(name) else None),
            "source": (confusion_note or {}).get(name, "unknown"),
            "tier": confusion_tier.get(name, "missing"),
        }
        for name in node.results["fit"]
    }

    log_fitted_results(node.results["fit"], log_callable=node.log)
    node.outcomes = {
        name: ("successful" if result["success"] else "failed")
        for name, result in node.results["fit"].items()
    }


# %% {Plot_data}
@node.run_action(skip_if=node.parameters.simulate)
def plot_data(node: QualibrationNode[Parameters, Quam]):
    """Plot the D_X fringe with the three- and two-parameter fits."""
    fig = plot_tomography_contrast(
        node.results["summary"],
        node.namespace["qubits"],
        node.results["ds_fit"],
        node.namespace.get("fit_objects"),
    )
    plt.show()
    node.results["figures"] = {"contrast": fig}


# %% {Update_state}
@node.run_action(skip_if=node.parameters.simulate)
def update_state(node: QualibrationNode[Parameters, Quam]):
    """Multiply the analysis amplitude by 1/k when the fit succeeded.

    The factor is read from the recorded fit, never recomputed from the fit
    coefficient here: ``1/k`` is what removes the rotation error, while ``k`` is
    the coefficient of the scan variable inside the fringe argument and would
    double the error instead. A result that carries no ``write_back_factor`` (a
    run saved before PHY763-FIX-07) or whose direction guard failed is left
    untouched and logged, never written with a guessed factor.
    """
    with node.record_state_updates():
        recorded = node.results.get("amplitude_before")
        for qubit in node.namespace["qubits"]:
            result = node.results["fit"][qubit.name]
            # Only node.results and the machine state are read here: the
            # operation_names namespace key exists only after create_qua_program.
            # The amplitude recorded at acquisition time wins over the machine
            # value, so replaying the same dataset cannot apply the factor twice.
            names = ensure_tomography_operations(qubit)
            operation = qubit.xy.operations[names["analysis"]]
            amplitude_before, amplitude_source = resolve_amplitude_before(
                recorded, result.get("amplitude_before"), qubit.name, float(operation.amplitude)
            )
            if amplitude_source == "machine" and node.parameters.load_data_id is not None:
                node.log(
                    f"[{qubit.name}] no recorded pre-run amplitude in the results; "
                    "falling back to the machine value, so a replay may re-apply the "
                    "correction",
                    level="warning",
                )
            result["amplitude_before"] = amplitude_before
            if node.outcomes.get(qubit.name) == "failed":
                result["amplitude_after"] = amplitude_before
                continue
            factor = result.get("write_back_factor")
            if factor is None or not np.isfinite(float(factor)) or float(factor) <= 0.0:
                result["amplitude_after"] = amplitude_before
                node.log(
                    f"[{qubit.name}] no usable write_back_factor in the saved fit "
                    "(saved before PHY763-FIX-07?); the analysis amplitude is left "
                    "untouched",
                    level="warning",
                )
                continue
            factor = float(factor)
            number = lambda key: (  # noqa: E731 - local, formatting only
                float(result[key]) if result.get(key) is not None else float("nan")
            )
            operation.amplitude = amplitude_before * factor
            result["amplitude_after"] = float(operation.amplitude)
            node.log(
                f"[{qubit.name}] analysis_y90.amplitude {amplitude_before:.6g} -> "
                f"{result['amplitude_after']:.6g} (write-back factor 1/k = {factor:.6f}, "
                f"k = {number('analysis_gain'):.5f}, a_opt = "
                f"{number('amplitude_factor_opt'):.5f}, "
                f"|1/k - 1| {number('peak_factor_before'):.5f} -> "
                f"{number('peak_factor_after'):.5f}, base from "
                f"{amplitude_source}); "
                f"prep_y90 = {float(qubit.xy.operations['prep_y90'].amplitude):.6g} (untouched)"
            )


# %% {Save_results}
@node.run_action()
def save_results(node: QualibrationNode[Parameters, Quam]):
    """Persist the node results."""
    node.save()
