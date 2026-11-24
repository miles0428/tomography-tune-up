"""Synthetic verification of ``20_tomography_prep`` (node A), no hardware.

Run with ``pytest`` or directly (``python test_prep_analysis.py``).

Assertions
----------
* standard scenario (delta_y = +0.05 rad, delta_x = +0.05 rad, g_e = 0.02,
  e_g = 0.03, n = 500): c* recovers 1/(1 + eps_y), the residual delta_y after the
  write-back is zero inside the fit error, arcsin(L4) recovers delta_x, S_Z_raw
  equals the readout offset and the control line L3 stays at zero;
* control group with zero injection: c* - 1 inside the statistical error;
* control group with readout error only: the D_Z zero is unchanged (the offset is
  additive and shows up in S_Z, not in D_Z);
* ``ensure_tomography_operations`` is idempotent and copies the frozen fields.
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "qualibration_graphs" / "superconducting"))

from calibration_utils.tomography_common.expectation import (  # noqa: E402
    ConfusionMatrixError,
    confusion_elements,
    expectation,
    readout_fidelity,
)
from calibration_utils.tomography_prep.analysis import (  # noqa: E402
    apply_confusion_acceptance,
    fit_raw_data,
    process_raw_dataset,
)
from make_dataset import Injection, make_prep_dataset  # noqa: E402

N_SHOTS = 500


def _params(**overrides):
    """Return a duck-typed stand-in for ``NodeSpecificParameters``."""
    base = dict(
        use_confusion_correction=True,
        min_confusion_contrast=0.10,
        success_tolerance_in_common_factor=0.20,
        max_abs_sum_at_opt=0.05,
        min_abs_slope=2.5,
        max_abs_slope=3.7,
        max_abs_x180_deviation=0.10,
        max_abs_control_line=0.10,
    )
    base.update(overrides)
    return SimpleNamespace(**base)


def _run(injection: Injection, params=None):
    """Build the dataset, reduce it and fit it; return (summary, result, confusion)."""
    params = params or _params()
    ds = make_prep_dataset(injection)
    confusion = {"q1": injection.confusion()}
    summary = process_raw_dataset(ds, params, confusion)
    _, fit_results = fit_raw_data(summary, params)
    apply_confusion_acceptance(fit_results, confusion, params)
    return summary, fit_results["q1"], confusion


def test_standard_scenario_recovers_everything():
    """delta_y = 0.05, delta_x = 0.05, g_e = 0.02, e_g = 0.03, n = 500."""
    injection = Injection(delta_y=0.05, delta_x=0.05, g_e=0.02, e_g=0.03, n_shots=N_SHOTS)
    summary, result, confusion = _run(injection)
    g_g, g_e, e_g, e_e = confusion["q1"]

    expected_c = 1.0 / (1.0 + injection.eps_y)
    sigma_delta = result.opt_common_factor_err * (np.pi / 2) * (1.0 + injection.eps_y)
    residual_delta_y = (np.pi / 2) * (result.opt_common_factor * (1.0 + injection.eps_y) - 1.0)

    print("\n[node A standard] injected delta_y = +0.050 rad, delta_x = +0.050 rad")
    print(f"  expected c*            = {expected_c:.5f}")
    print(f"  recovered c*           = {result.opt_common_factor:.5f} +/- {result.opt_common_factor_err:.5f}")
    print(f"  residual delta_y       = {residual_delta_y:+.5f} +/- {sigma_delta:.5f} rad")
    print(f"  dD_Z/dc                = {result.diff_slope:+.4f} (theory -pi = -3.1416)")
    print(f"  S_Z(c*) corrected      = {result.sum_at_opt:+.5f} +/- {result.sum_at_opt_err:.5f}")
    print(
        f"  S_Z_raw mean over sweep= {result.sum_raw_offset_mean:+.5f} "
        f"+/- {result.sum_raw_offset_mean_err:.5f}; 2(g_e - e_g) = {2 * (e_g - g_e):+.5f}"
    )
    print(
        f"  S_Z_raw with task label 2(e_g - g_g) = {2 * (e_g - g_g):+.5f} "
        "(differs from the measured value; see report D-1/D-2)"
    )
    print(f"  delta_x = arcsin(L4)   = {result.x180_deviation_rad:+.5f} +/- {result.x180_deviation_err:.5f} rad")
    print(f"  L3 at c*               = {result.control_line_at_opt:+.5f} +/- {result.control_line_err:.5f}")
    print(f"  readout f              = {result.readout_fidelity:.4f}, D_max = {result.d_max:.4f}")
    print(f"  status                 = {result.status}, success = {result.success}")

    assert result.success, result.failure_reason
    assert abs(result.opt_common_factor - expected_c) < 3.0 * result.opt_common_factor_err
    assert abs(residual_delta_y) < 3.0 * sigma_delta
    assert abs(result.x180_deviation_rad - 0.05) < 3.0 * result.x180_deviation_err
    assert abs(result.sum_raw_offset_mean - 2.0 * (e_g - g_e)) < 3.0 * result.sum_raw_offset_mean_err
    assert abs(result.control_line_at_opt) < 3.0 * result.control_line_err
    assert abs(result.diff_slope + np.pi) < 0.35 * np.pi


def test_zero_injection_control_group():
    """No injected error: c* - 1 must sit inside the statistical error."""
    injection = Injection(delta_y=0.0, delta_x=0.0, g_e=0.0, e_g=0.0, n_shots=N_SHOTS)
    _, result, _ = _run(injection)
    print("\n[node A control C0] zero injection")
    print(f"  c* - 1 = {result.opt_common_factor - 1.0:+.5f} +/- {result.opt_common_factor_err:.5f}")
    print(f"  delta_x = {result.x180_deviation_rad:+.5f} +/- {result.x180_deviation_err:.5f}")
    print(f"  S_Z_raw = {result.sum_raw_offset:+.5f} (expected 0 with an ideal readout)")
    assert result.success, result.failure_reason
    assert abs(result.opt_common_factor - 1.0) < 3.0 * result.opt_common_factor_err
    assert abs(result.x180_deviation_rad) < 3.0 * result.x180_deviation_err


def test_readout_error_only_is_additive():
    """Readout asymmetry must move S_Z but must not move the D_Z zero."""
    injection = Injection(delta_y=0.0, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=N_SHOTS)
    _, corrected, _ = _run(injection)
    _, raw, _ = _run(injection, _params(use_confusion_correction=False))

    # The additive offset is 0.02, i.e. only ~2 sigma of the sweep mean at 500
    # shots/point, so the offset itself is demonstrated at 5000 shots/point.
    high_stat = Injection(delta_y=0.0, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=5000, seed=7)
    _, corrected_hs, _ = _run(high_stat)

    print("\n[node A control C1] readout error only, correction on vs off (500 shots)")
    print(f"  c* (corrected) = {corrected.opt_common_factor:.5f} +/- {corrected.opt_common_factor_err:.5f}")
    print(f"  c* (raw)       = {raw.opt_common_factor:.5f} +/- {raw.opt_common_factor_err:.5f}")
    print(f"  S_Z corrected  = {corrected.sum_at_opt:+.5f} +/- {corrected.sum_at_opt_err:.5f}")
    print("  same scenario at 5000 shots/point (offset resolution):")
    print(
        f"    S_Z_raw mean = {corrected_hs.sum_raw_offset_mean:+.5f} "
        f"+/- {corrected_hs.sum_raw_offset_mean_err:.5f}; expected 2(g_e - e_g) = +0.02000"
    )
    print(
        f"    S_Z corrected at c* = {corrected_hs.sum_at_opt:+.5f} "
        f"+/- {corrected_hs.sum_at_opt_err:.5f}"
    )

    assert abs(corrected.opt_common_factor - raw.opt_common_factor) < 3.0 * corrected.opt_common_factor_err
    assert abs(corrected.sum_at_opt) < 3.0 * corrected.sum_at_opt_err
    assert abs(corrected_hs.sum_raw_offset_mean - 0.02) < 3.0 * corrected_hs.sum_raw_offset_mean_err
    assert abs(corrected_hs.sum_at_opt) < 3.0 * corrected_hs.sum_at_opt_err


def test_expectation_helper_and_frozen_interfaces():
    """The frozen helpers must agree with the full-matrix algebra."""
    injection = Injection(g_e=0.02, e_g=0.03, n_shots=400)
    ds = make_prep_dataset(Injection(g_e=0.02, e_g=0.03, n_shots=400), factors=np.array([1.0]))
    p = float(ds["stateL1"].mean("shot").values.ravel()[0])
    g_g, g_e, e_g, e_e = injection.confusion()
    direct = 1.0 - 2.0 * (p - g_e) / (e_e - g_e)
    literal = 1.0 - 2.0 * (p - e_g) / (e_e - e_g)
    helper = expectation(ds["stateL1"], g_e, e_g, corrected=True)
    print("\n[frozen interfaces]")
    print(f"  p1 = {p:.5f}; full-matrix E = {direct:+.5f}; expectation() = {helper:+.5f}")
    print(f"  task-literal (p - e_g)/(e_e - e_g) would give {literal:+.5f} (see report D-2)")
    print(f"  readout_fidelity({g_g:.2f}, {e_e:.2f}) = {readout_fidelity(g_g, e_e):.4f}")
    assert abs(helper - direct) < 1e-12
    assert abs(readout_fidelity(g_g, e_e) - 0.975) < 1e-12


def test_confusion_elements_rejects_unusable_matrix():
    """A missing matrix or a flat contrast must raise, never return a default."""

    class _Res:
        confusion_matrix = None

    class _Qubit:
        name = "q1"
        resonator = _Res()

    try:
        confusion_elements(_Qubit())
    except ConfusionMatrixError as exc:
        print("\n[frozen interfaces] missing matrix raises:", str(exc)[:60])
    else:  # pragma: no cover
        raise AssertionError("confusion_elements must raise on a missing matrix")

    _Qubit.resonator.confusion_matrix = [[0.50, 0.50], [0.48, 0.52]]
    try:
        confusion_elements(_Qubit(), min_contrast=0.10)
    except ConfusionMatrixError as exc:
        print("[frozen interfaces] low contrast raises:", str(exc)[:60])
    else:  # pragma: no cover
        raise AssertionError("confusion_elements must raise on a low contrast")


def test_ensure_operations_is_idempotent():
    """``ensure_tomography_operations`` copies the y pulses once and never overwrites."""
    from quam_builder.architecture.superconducting.components.pulses import DragCosinePulse

    from calibration_utils.tomography_common.ops import (
        ANALYSIS_OPERATION,
        PREP_OPERATION,
        ensure_tomography_operations,
    )

    class _XY:
        def __init__(self):
            self.operations = {
                "x180": DragCosinePulse(
                    length=40, amplitude=0.5, alpha=0.0, anharmonicity=-200e6, axis_angle=0.0
                ),
                "y90": DragCosinePulse(
                    length=40, amplitude=0.25, alpha=0.0, anharmonicity=-200e6, axis_angle=np.pi / 2
                ),
                "-y90": DragCosinePulse(
                    length=40, amplitude=0.25, alpha=0.0, anharmonicity=-200e6, axis_angle=-np.pi / 2
                ),
            }

    class _Qubit:
        name = "q1"
        anharmonicity = -200e6
        xy = _XY()

    qubit = _Qubit()
    names = ensure_tomography_operations(qubit)
    prep = qubit.xy.operations[names["prep"]]
    analysis = qubit.xy.operations[names["analysis"]]
    print("\n[ops] created:", names, "prep axis", round(prep.axis_angle, 6), "analysis axis", round(analysis.axis_angle, 6))
    assert names == {"prep": PREP_OPERATION, "analysis": ANALYSIS_OPERATION}
    assert abs(prep.axis_angle - np.pi / 2) < 1e-12
    assert abs(analysis.axis_angle + np.pi / 2) < 1e-12
    assert prep.amplitude == 0.25 and analysis.amplitude == 0.25
    assert prep.length == 40 and prep.anharmonicity == -200e6

    prep.amplitude = 0.31
    ensure_tomography_operations(qubit)
    print("[ops] amplitude after second call:", qubit.xy.operations[PREP_OPERATION].amplitude)
    assert qubit.xy.operations[PREP_OPERATION].amplitude == 0.31
    assert len([k for k in qubit.xy.operations if k in (PREP_OPERATION, ANALYSIS_OPERATION)]) == 2


def main():
    """Run every test function as a plain script."""
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            function()
    print("\nPREP: all assertions passed")


if __name__ == "__main__":
    main()
