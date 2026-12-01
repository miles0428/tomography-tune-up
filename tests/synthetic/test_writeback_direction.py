"""PHY763-FIX-07 (a)(b): the node-B write-back must divide by k, and say so.

The defect this file locks down
-------------------------------
The fitted model is ``D_X(a) = S cos[(pi/2)(a k - 1) - phi]``: the scan variable
is INSIDE the argument, so the fringe is extremal at ``a = 1/k``. The node used to
write back ``amplitude *= k``, i.e. it treated the coefficient as a position on
the scan axis. On the archived Q2 run that pushed the rotation error from +2.39%
to +4.84% while D_X fell by only 0.0019 (first derivative zero at an extremum), so
the 0.20 amplitude tolerance reported success.

Three guards:

* ``test_write_back_uses_one_over_k`` -- a synthetic fringe whose true extremum is
  at a = 0.98 must be corrected by ``1/k ~= 0.98``, not by ``k ~= 1.02``, and the
  predicted extremum must land closer to 1;
* ``test_reversed_write_back_is_not_success`` -- feeding the acceptance the old
  factor (``k``) must fail the qubit, even though every amplitude-level check
  still passes;
* ``test_update_state_uses_the_recorded_factor`` -- the real ``update_state``
  call site multiplies by the recorded factor, and writes nothing when the
  direction guard failed or when an old (pre-fix) result carries no factor.

No hardware, no Quam state, no QOP.
"""

from __future__ import annotations

import ast
import copy
import sys
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "qualibration_graphs" / "superconducting"))

from calibration_utils.tomography_analysis import analysis as analysis_analysis  # noqa: E402
from calibration_utils.tomography_analysis.parameters import (  # noqa: E402
    NodeSpecificParameters as AnalysisParameters,
)
from calibration_utils.tomography_common.ops import ensure_tomography_operations  # noqa: E402
from calibration_utils.tomography_common.replay import resolve_amplitude_before  # noqa: E402
from make_dataset import Injection, make_analysis_dataset  # noqa: E402

NODE_B = (
    REPO
    / "qualibration_graphs"
    / "superconducting"
    / "calibrations"
    / "1Q_calibrations"
    / "21_tomography_analysis.py"
)

ANALYSIS_DEFAULTS = {
    "fit_with_phase": True,
    "min_contrast": 1.6,
    "min_contrast_sigmas": 2.0,
    "max_abs_x180_deviation": 0.10,
    "x180_asymmetry_sigmas": 3.0,
    "success_tolerance_in_amplitude_factor": 0.20,
    "max_abs_phase_offset": 0.10,
    "min_confusion_contrast": 0.10,
}


def _params(**overrides) -> SimpleNamespace:
    """Return the real node-B defaults plus explicit overrides."""
    base = dict(ANALYSIS_DEFAULTS)
    base.update(use_confusion_correction=True)
    base.update(overrides)
    return SimpleNamespace(**base)


def _fit(k_true: float, seed: int = 1, n_shots: int = 2000):
    """Fit node B on a synthetic fringe of gain ``k_true`` and return the result."""
    # delta_y = 0 pins the phase, so the true extremum is exactly a = 1/k_true.
    injection = Injection(delta_y=0.0, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=n_shots, seed=seed)
    dataset = make_analysis_dataset(injection, k=k_true)
    confusion = {"q1": injection.confusion()}
    params = _params()
    summary = analysis_analysis.process_raw_dataset(dataset, params, confusion)
    _, fit_results = analysis_analysis.fit_raw_data(summary, params)
    return fit_results["q1"], confusion, params


# --------------------------------------------------------------------------- #
# (a) the direction itself
# --------------------------------------------------------------------------- #
def test_write_back_uses_one_over_k():
    """A fringe peaking at a = 0.98 must be corrected by 1/k, not by k."""
    true_peak = 0.98
    k_true = 1.0 / true_peak
    result, confusion, params = _fit(k_true, seed=1)
    analysis_analysis.apply_acceptance({"q1": result}, confusion, params)

    gain = result.analysis_gain
    factor = result.write_back_factor
    print("\n[FIX-07 (a) direction]")
    print(f"  true gain k      = {k_true:.5f} (peak at a = {true_peak})")
    print(f"  fitted k         = {gain:.5f} +/- {result.analysis_gain_err:.5f}")
    print(f"  fitted a_opt     = {result.amplitude_factor_opt:.5f} "
          f"+/- {result.amplitude_factor_opt_err:.5f}")
    print(f"  write-back factor= {factor:.5f} (= 1/k),  k would be {gain:.5f}")
    print(f"  |1/k - 1| before = {result.peak_factor_before:.5f} -> after "
          f"{result.peak_factor_after:.5f}")

    # The arithmetic is exactly 1/k: this is the line that used to be "* k".
    assert abs(factor - 1.0 / gain) < 1e-12, (
        f"write-back factor {factor} is not 1/k = {1.0 / gain}; the coefficient "
        "and the correction have been swapped back"
    )
    # ... and it lands on the true extremum, not on the coefficient.
    assert abs(factor - true_peak) < 0.025, (
        f"write-back factor {factor:.5f} is not the true peak {true_peak:.5f}"
    )
    assert abs(factor - gain) > 0.02, (
        "the factor equals the fitted coefficient, i.e. the old * k behaviour"
    )
    # The extremum moves strictly closer to 1 and, for this fringe, onto it.
    assert result.write_back_direction_ok
    assert result.peak_factor_after < result.peak_factor_before
    assert result.peak_factor_after < 1e-12
    assert result.status == "success", result.failure_reason

    # The measured optimum is reported separately from the coefficient and agrees
    # with the true peak within its covariance-propagated error.
    assert abs(result.amplitude_factor_opt - true_peak) < 4.0 * result.amplitude_factor_opt_err
    assert result.amplitude_factor_opt_err < result.analysis_gain_err, (
        "the peak position must be better determined than the coefficient: the "
        "(k, phi) degeneracy inflates sigma_k, not sigma_a"
    )


def test_helper_direction_rejects_the_old_factor():
    """Pure helper: 1/k is accepted, k is rejected, both distances reported."""
    for gain in (1.0245, 0.977, 1.20):
        ok, before, after = analysis_analysis.write_back_direction(
            gain, analysis_analysis.write_back_multiplier(gain)
        )
        assert ok, f"1/k rejected for k = {gain}"
        assert after < before
        wrong_ok, wrong_before, wrong_after = analysis_analysis.write_back_direction(gain, gain)
        assert not wrong_ok, f"the old factor k was accepted for k = {gain}"
        assert wrong_after > wrong_before, (
            f"k = {gain}: multiplying by k must move the extremum away from 1 "
            f"({wrong_before} -> {wrong_after})"
        )
    # Degenerate inputs are rejected, never silently accepted.
    for gain, factor in ((float("nan"), 1.0), (1.0, float("nan")), (0.0, 1.0), (1.0, 0.0)):
        ok, _, _ = analysis_analysis.write_back_direction(gain, factor)
        assert not ok, f"gain = {gain}, factor = {factor} was accepted"


# --------------------------------------------------------------------------- #
# (b) a reversed write-back must not be a success
# --------------------------------------------------------------------------- #
def test_reversed_write_back_is_not_success():
    """The acceptance must fail a qubit whose factor moves the peak away from 1."""
    result, confusion, params = _fit(1.0 / 0.98, seed=1)

    # Baseline: the correct factor succeeds, so the failure below is caused by the
    # direction and not by some unrelated gate.
    reference = copy.deepcopy(result)
    analysis_analysis.apply_acceptance({"q1": reference}, confusion, params)
    assert reference.status == "success", reference.failure_reason

    # The historical defect, expressed exactly as the old node did it.
    reversed_result = copy.deepcopy(result)
    reversed_result.write_back_factor = reversed_result.analysis_gain
    analysis_analysis.apply_acceptance({"q1": reversed_result}, confusion, params)

    print("\n[FIX-07 (b) reversed direction]")
    print(f"  k = {reversed_result.analysis_gain:.5f}; factor 1/k = {1.0 / reversed_result.analysis_gain:.5f} "
          f"-> status {reference.status}")
    print(f"  k = {reversed_result.analysis_gain:.5f}; factor   k = {reversed_result.write_back_factor:.5f} "
          f"-> status {reversed_result.status}")
    print(f"  reason: {reversed_result.failure_reason}")

    assert not reversed_result.success
    assert reversed_result.status == "failed"
    assert "write-back direction rejected" in reversed_result.failure_reason
    assert not reversed_result.write_back_direction_ok
    assert reversed_result.peak_factor_after > reversed_result.peak_factor_before
    # No other gate fired: the bad factor is the only reason.
    assert "|k-1|" not in reversed_result.failure_reason
    assert "below the effective bound" not in reversed_result.failure_reason


# --------------------------------------------------------------------------- #
# The call site: the real ``update_state`` of the node.
# --------------------------------------------------------------------------- #
def _extract_node_function(path: Path, name: str, environment: dict):
    """Return the real ``name`` function object defined in the node file.

    The node file cannot be imported here (it imports ``qm.qua`` and runs the
    run_action chain on import), so its source is compiled as-is. This keeps the
    call site under test instead of a copy of its logic.

    Args:
        path: Node file to read.
        name: Top-level function to extract.
        environment: Globals the function body needs.

    Returns:
        The compiled function object.
    """
    source = path.read_text()
    tree = ast.parse(source)
    node = next(
        item for item in tree.body if isinstance(item, ast.FunctionDef) and item.name == name
    )
    segment = ast.get_source_segment(source, node)
    assert segment is not None and segment.startswith(f"def {name}")
    exec(compile(segment, f"<{path.name}:{name}>", "exec"), environment)
    return environment[name]


class _FakeNode:
    """Minimal QualibrationNode stand-in: results, namespace, parameters, log."""

    def __init__(self, results, namespace, parameters):
        self.results = results
        self.namespace = namespace
        self.parameters = parameters
        self.outcomes = {}
        self.messages = []

    def log(self, message, level=None):
        """Record a log line as ``node.log`` does."""
        self.messages.append((level, str(message)))

    @contextmanager
    def record_state_updates(self):
        """Stand in for the state-update recorder."""
        yield self


class _FakeQubit:
    """Qubit exposing only what the tomography nodes read."""

    def __init__(self, name: str = "q1", analysis_amplitude: float = 0.25):
        self.name = name
        self.anharmonicity = -0.2e9
        self.resonator = SimpleNamespace(confusion_matrix=None)
        self.xy = SimpleNamespace(
            operations={
                key: SimpleNamespace(amplitude=value, length=40e-9, alpha=0.0)
                for key, value in {
                    "y90": 0.25,
                    "-y90": 0.25,
                    "x90": 0.25,
                    "x180": 0.5,
                    "prep_y90": 0.25,
                    "analysis_y90": analysis_amplitude,
                }.items()
            }
        )


def _run_update_state(results: dict, outcome: str):
    """Run the real node-B ``update_state`` once and return the node."""
    function = _extract_node_function(
        NODE_B,
        "update_state",
        {
            "np": np,
            "ensure_tomography_operations": ensure_tomography_operations,
            "resolve_amplitude_before": resolve_amplitude_before,
        },
    )
    qubit = _FakeQubit()
    node = _FakeNode(copy.deepcopy(results), {"qubits": [qubit]}, _params(load_data_id=None))
    node.outcomes = {"q1": outcome}
    function(node)
    return node, qubit


def test_update_state_uses_the_recorded_factor():
    """The node multiplies by ``write_back_factor``; ``k`` never reaches the state."""
    gain = 1.0214
    factor = 1.0 / gain
    results = {
        "amplitude_before": {"q1": 0.25},
        "fit": {
            "q1": {
                "analysis_gain": gain,
                "amplitude_factor_opt": 0.9806,
                "write_back_factor": factor,
                "write_back_direction_ok": True,
                "peak_factor_before": abs(1.0 / gain - 1.0),
                "peak_factor_after": 0.0,
                "success": True,
                "status": "success",
            }
        },
    }
    node, qubit = _run_update_state(results, "successful")
    amplitude = float(qubit.xy.operations["analysis_y90"].amplitude)
    print("\n[FIX-07 call site]")
    print(f"  amplitude 0.25 -> {amplitude:.6f} (factor {factor:.6f}, k {gain:.6f})")
    assert abs(amplitude - 0.25 * factor) < 1e-15, (
        f"amplitude {amplitude} is not 0.25 * 1/k = {0.25 * factor}; the node "
        "multiplied by the coefficient again"
    )
    assert abs(amplitude - 0.25 * gain) > 1e-6
    assert abs(node.results["fit"]["q1"]["amplitude_after"] - 0.25 * factor) < 1e-15

    # A failed outcome writes nothing, and so does a result that carries no factor
    # (a run saved before the fix): no guessed multiplication, and a log line.
    for outcome, payload in (
        ("failed", copy.deepcopy(results)),
        ("successful", {**copy.deepcopy(results)}),
    ):
        if outcome == "successful":
            payload["fit"]["q1"].pop("write_back_factor")
        node, qubit = _run_update_state(payload, outcome)
        assert abs(float(qubit.xy.operations["analysis_y90"].amplitude) - 0.25) < 1e-15
    assert any(level == "warning" for level, _ in node.messages), (
        "a missing write_back_factor was skipped without a warning"
    )

    source = NODE_B.read_text()
    assert "amplitude_before * k" not in source
    assert "write_back_factor" in source
