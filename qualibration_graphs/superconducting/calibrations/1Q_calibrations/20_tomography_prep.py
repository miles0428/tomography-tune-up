# %% {Imports}
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from dataclasses import asdict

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
from calibration_utils.tomography_prep import (
    BRANCHES,
    Parameters,
    apply_confusion_acceptance,
    fit_raw_data,
    log_fitted_results,
    plot_expectation_maps,
    process_raw_dataset,
    stream_tag,
)
from qualibration_libs.parameters import get_qubits
from qualibration_libs.runtime import simulate_and_plot
from qualibration_libs.data import XarrayDataFetcher

# %% {Description}
description = """
        TOMOGRAPHY PREP (node A)
Calibrates the amplitude of the state-preparation pulse ``prep_y90`` -- a private
copy of ``y90`` playing R_y(+pi/2) -- so that the two prepared states

    |psi_1> = R_y(pi/2 + delta_y)|0>
    |psi_2> = R_y(pi/2 + delta_y) R_x(pi + delta_x)|0>

have equal <Z>, i.e. D_Z = L1 - L2 = 0.  With the frozen closed forms

    L1 = -sin(delta_y),  L2 = +sin(delta_y) cos(delta_x),
    D_Z = -sin(delta_y)(1 + cos(delta_x)),  dD_Z/dc = -(pi/2)(1 + eps_y)(1 + cos(delta_x))

the zero of D_Z in the prep amplitude factor c gives the correction c*, written
back as ``q.xy.operations["prep_y90"].amplitude *= c*``.  The Y lines
L3 = <Y>_1 = 0 (control) and L4 = <Y>_2 = sin(delta_x) (acceptance) are measured
in the same sweep and reported, but they never drive the write-back.

Every sweep point keeps per-shot data (branch, I/Q when state discrimination is off,
and the discriminated 0/1 state) in ``node.results["raw"]``.

Prerequisites:
    - Having calibrated the qubit frequency (03a) and the pi amplitude (04b).
    - Having calibrated the readout and its confusion matrix (02a/02b, 07_iq_blobs).

State update:
    - qubit.xy.operations["prep_y90"].amplitude *= c*  (only this field)
"""

# NOTE: no Quam.load() at import time -- the machine is loaded inside run_action so
# that the file can be imported (and py_compile'd) on a machine without a chip state.
node = QualibrationNode[Parameters, Quam](
    name="20_tomography_prep",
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
    """Build the four-line sweep and store the sweep axes and the QUA program."""
    u = unit(coerce_to_integer=True)
    if node.machine is None:
        node.machine = Quam.load()
    node.namespace["qubits"] = qubits = get_qubits(node)
    num_qubits = len(qubits)

    n_shots = node.parameters.num_shots
    factors = np.round(
        np.arange(
            node.parameters.min_common_factor,
            node.parameters.max_common_factor + node.parameters.common_factor_step / 2,
            node.parameters.common_factor_step,
        ),
        6,
    )
    assert factors.min() <= 1.0 <= factors.max(), "c = 1 must be inside the sweep"
    # The two operations this node owns; created on first use, never overwritten.
    # Nothing is cached in the namespace: update_state re-derives the operation
    # from the qubit so that a load_data_id replay works without this action.
    # The pre-run amplitude is recorded in node.results, not only in the
    # namespace, because the write-back is multiplicative: a replay that read
    # the machine value would multiply the already-corrected amplitude again.
    amplitude_before = {}
    for q in qubits:
        # Created inside the recording context so the object has a path into
        # state.json; the amplitude is recorded in node.results separately.
        with node.record_state_updates():
            names = ensure_tomography_operations(q)
        amplitude_before[q.name] = float(q.xy.operations[names["prep"]].amplitude)
    node.results["amplitude_before"] = amplitude_before

    # Read the readout confusion matrix once, with an explicit failure per qubit.
    confusion, confusion_note = _read_confusion(
        qubits, node.parameters.min_confusion_contrast, node.log
    )
    node.namespace["confusion"] = confusion
    node.namespace["confusion_note"] = confusion_note

    node.namespace["sweep_axes"] = {
        "qubit": xr.DataArray(qubits.get_names()),
        "shot": xr.DataArray(np.arange(n_shots), attrs={"long_name": "shot index"}),
        "common_factor": xr.DataArray(
            factors, attrs={"long_name": "prep_y90 amplitude factor"}
        ),
    }

    use_state_discrimination = node.parameters.use_state_discrimination
    prep = node.parameters.operation_prep
    x180 = node.parameters.operation_x180
    projector = node.parameters.operation_projection

    with program() as node.namespace["qua_program"]:
        n = declare(int)
        c = declare(fixed)
        if use_state_discrimination:
            state = {b: [declare(int) for _ in range(num_qubits)] for b in BRANCHES}
            state_st = {b: [declare_stream() for _ in range(num_qubits)] for b in BRANCHES}
        else:
            I_var = {b: [declare(fixed) for _ in range(num_qubits)] for b in BRANCHES}
            Q_var = {b: [declare(fixed) for _ in range(num_qubits)] for b in BRANCHES}
            I_st = {b: [declare_stream() for _ in range(num_qubits)] for b in BRANCHES}
            Q_st = {b: [declare_stream() for _ in range(num_qubits)] for b in BRANCHES}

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
                with for_(*from_array(c, factors)):
                    # ---- L1: <Z> after the preparation pulse only
                    for i, qubit in multiplexed_qubits.items():
                        qubit.reset(node.parameters.reset_type, node.parameters.simulate)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(prep, amplitude_scale=c)
                    align()
                    read_out(multiplexed_qubits, "L1")

                    # ---- L2: <Z> after x180 then the preparation pulse
                    for i, qubit in multiplexed_qubits.items():
                        qubit.reset(node.parameters.reset_type, node.parameters.simulate)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(x180)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(prep, amplitude_scale=c)
                    align()
                    read_out(multiplexed_qubits, "L2")

                    # ---- L3: <Y> of state 1 (control line), via the Rx(+pi/2) projector
                    for i, qubit in multiplexed_qubits.items():
                        qubit.reset(node.parameters.reset_type, node.parameters.simulate)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(prep, amplitude_scale=c)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(projector)
                    align()
                    read_out(multiplexed_qubits, "L3")

                    # ---- L4: <Y> of state 2 (acceptance), same projector
                    for i, qubit in multiplexed_qubits.items():
                        qubit.reset(node.parameters.reset_type, node.parameters.simulate)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(x180)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(prep, amplitude_scale=c)
                    align()
                    for i, qubit in multiplexed_qubits.items():
                        qubit.xy.play(projector)
                    align()
                    read_out(multiplexed_qubits, "L4")

        with stream_processing():
            for i in range(num_qubits):
                for branch in BRANCHES:
                    # buffer(len(factors)) -> one array per shot; save_all keeps every shot.
                    # The tag is built by stream_tag(): its base must be letters/underscores
                    # only, otherwise XarrayDataFetcher does not stack it along `qubit`.
                    if use_state_discrimination:
                        state_st[branch][i].buffer(len(factors)).save_all(
                            stream_tag("state", branch, i + 1)
                        )
                    else:
                        I_st[branch][i].buffer(len(factors)).save_all(
                            stream_tag("I", branch, i + 1)
                        )
                        Q_st[branch][i].buffer(len(factors)).save_all(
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
    """Execute the QUA program and store the per-shot dataset in ``node.results["raw"]``."""
    qmm = node.machine.connect()
    config = node.machine.generate_config()
    with qm_session(qmm, config, timeout=node.parameters.timeout) as qm:
        node.namespace["job"] = job = qm.execute(node.namespace["qua_program"])
        data_fetcher = XarrayDataFetcher(job, node.namespace["sweep_axes"])
        for dataset in data_fetcher:
            # Progress from the dataset itself: ``data_fetcher.get("n", 0)`` is
            # always 0 because ndarray handles never enter ``fetcher.data``.
            shots_done = int(dataset.sizes.get("shot", 0))
            progress_counter(
                shots_done,
                node.parameters.num_shots,
                start_time=data_fetcher.t_start,
            )
        node.log(job.execution_report())
    node.results["raw"] = dataset
    node.log(f"[{node.name}] raw dataset dims: {dict(dataset.sizes)}")
    if int(dataset.sizes.get("shot", -1)) != node.parameters.num_shots:
        node.log(
            f"[{node.name}] shot dimension is {dataset.sizes.get('shot')} but "
            f"num_shots = {node.parameters.num_shots}; the fetcher may have "
            "transposed the axes (it only checks shapes, not axis order)",
            level="warning",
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
    """Reduce the per-shot data to expectations, fit D_Z and store every result level."""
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
    apply_confusion_acceptance(fit_results, confusion, node.parameters)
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
    """Plot D_Z (target), S_Z and the Y acceptance lines."""
    fig = plot_expectation_maps(
        node.results["summary"],
        node.namespace["qubits"],
        node.results["ds_fit"],
        node.namespace.get("fit_objects"),
    )
    plt.show()
    node.results["figures"] = {"expectation": fig}


# %% {Update_state}
@node.run_action(skip_if=node.parameters.simulate)
def update_state(node: QualibrationNode[Parameters, Quam]):
    """Multiply the prep amplitude by c* when the fit succeeded."""
    with node.record_state_updates():
        recorded = node.results.get("amplitude_before")
        for qubit in node.namespace["qubits"]:
            result = node.results["fit"][qubit.name]
            # Only node.results and the machine state are read here: the
            # operation_names namespace key exists only after create_qua_program.
            # The amplitude recorded at acquisition time wins over the machine
            # value, so replaying the same dataset cannot apply c* twice.
            names = ensure_tomography_operations(qubit)
            operation = qubit.xy.operations[names["prep"]]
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
            operation.amplitude = amplitude_before * float(result["opt_common_factor"])
            result["amplitude_after"] = float(operation.amplitude)
            node.log(
                f"[{qubit.name}] prep_y90.amplitude {amplitude_before:.6g} -> "
                f"{result['amplitude_after']:.6g} (c* = {result['opt_common_factor']:.5f}, "
                f"base from {amplitude_source}); "
                f"x90 = {float(qubit.xy.operations['x90'].amplitude):.6g}, "
                f"x180 = {float(qubit.xy.operations['x180'].amplitude):.6g} (untouched)"
            )


# %% {Save_results}
@node.run_action()
def save_results(node: QualibrationNode[Parameters, Quam]):
    """Persist the node results."""
    node.save()
