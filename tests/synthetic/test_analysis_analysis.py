"""Synthetic verification of ``21_tomography_analysis`` (node B), no hardware.

Run with ``pytest`` or directly (``python test_analysis_analysis.py``).

Assertions
----------
* calibrated preparation (delta_y = 0) with k = 1: both fits return k = 1 inside
  their own statistical error;
* residual preparation error (delta_y = +0.05 rad): the two-parameter fit is
  biased by -(2/pi) delta_y = -3.18 percent (formula (20)) while the
  three-parameter fit stays at k = 1 inside its (larger) error;
* zero-injection control group: k - 1 inside the fit error;
* the fitted amplitude never exceeds the readout ceiling 4f - 2 and the
  preparation asymmetry stays small.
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

from calibration_utils.tomography_analysis.analysis import (  # noqa: E402
    apply_acceptance,
    fit_raw_data,
    process_raw_dataset,
)
from make_dataset import Injection, make_analysis_dataset  # noqa: E402

N_SHOTS = 500


def _params(**overrides):
    """Return a duck-typed stand-in for ``NodeSpecificParameters``."""
    base = dict(
        use_confusion_correction=True,
        min_confusion_contrast=0.10,
        fit_with_phase=True,
        min_contrast=1.6,
        max_abs_prep_asymmetry=0.05,
        success_tolerance_in_amplitude_factor=0.20,
        max_abs_phase_offset=0.10,
    )
    base.update(overrides)
    return SimpleNamespace(**base)


def _run(injection: Injection, k: float = 1.0, params=None):
    """Build the dataset, reduce it and fit it; return (summary, result)."""
    params = params or _params()
    ds = make_analysis_dataset(injection, k=k)
    confusion = {"q1": injection.confusion()}
    summary = process_raw_dataset(ds, params, confusion)
    _, fit_results = fit_raw_data(summary, params)
    apply_acceptance(fit_results, confusion, params)
    return summary, fit_results["q1"]


def test_calibrated_prep_recovers_k_equals_one():
    """delta_y = 0, delta_x = 0, g_e = 0.02, e_g = 0.03, k = 1."""
    injection = Injection(delta_y=0.0, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=N_SHOTS)
    _, result = _run(injection)

    print("\n[node B calibrated prep] delta_y = 0, delta_x = 0, injected k = 1.000")
    print(
        f"  k (3-param) = {result.opt_amplitude_factor:.5f} "
        f"+/- {result.opt_amplitude_factor_err:.5f}"
    )
    print(
        f"  k (2-param) = {result.amplitude_factor_two_param:.5f} "
        f"+/- {result.amplitude_factor_two_param_err:.5f}"
    )
    print(
        f"  S = {result.contrast_amplitude:.4f} +/- {result.contrast_amplitude_err:.4f}; "
        f"fringe max S cos(phi) = {result.contrast_at_opt:.4f}; "
        f"4f-2 = {result.d_max:.4f}; min_contrast = 1.6"
    )
    print(f"  phi = {result.phase_offset:+.4f} +/- {result.phase_offset_err:.4f} rad")
    print(f"  |E+ + E-| = {abs(result.prep_asymmetry):.4f}; chi2_red = {result.chi2_red:.3f}")
    print(f"  status = {result.status}, success = {result.success}")

    assert result.success, result.failure_reason
    assert abs(result.opt_amplitude_factor - 1.0) < 3.0 * result.opt_amplitude_factor_err
    assert abs(result.amplitude_factor_two_param - 1.0) < 3.0 * result.amplitude_factor_two_param_err
    assert abs(result.contrast_at_opt_raw - result.d_max) < 0.05 * result.d_max
    assert abs(result.prep_asymmetry) < 0.05


def test_prep_residual_biases_only_the_two_parameter_fit():
    """delta_y = +0.05 rad: 2-param k must be low by -(2/pi) delta_y, 3-param must not."""
    delta_y = 0.05
    injection = Injection(delta_y=delta_y, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=N_SHOTS)
    _, result = _run(injection)
    predicted_bias = -(2.0 / np.pi) * delta_y

    print(f"\n[node B prep residual] delta_y = +{delta_y:.3f} rad, injected k = 1.000")
    print(f"  predicted 2-param bias = -(2/pi) delta_y = {predicted_bias:+.5f}")
    print(
        f"  k (2-param) = {result.amplitude_factor_two_param:.5f} "
        f"+/- {result.amplitude_factor_two_param_err:.5f} "
        f"-> bias {result.amplitude_factor_two_param - 1.0:+.5f}"
    )
    print(
        f"  k (3-param) = {result.opt_amplitude_factor:.5f} "
        f"+/- {result.opt_amplitude_factor_err:.5f} "
        f"-> bias {result.opt_amplitude_factor - 1.0:+.5f}"
    )
    print(f"  phi (should track delta_y) = {result.phase_offset:+.5f} +/- {result.phase_offset_err:.5f}")
    print(f"  status = {result.status}")

    bias_2 = result.amplitude_factor_two_param - 1.0
    assert bias_2 < 0.0, "the two-parameter fit must be biased low"
    assert 0.5 < abs(bias_2 / predicted_bias) < 1.5
    assert abs(result.opt_amplitude_factor - 1.0) < 3.0 * result.opt_amplitude_factor_err
    assert abs(result.phase_offset - delta_y) < 3.0 * result.phase_offset_err


def test_high_statistics_confirms_the_predicted_bias():
    """5000 shots/point: the 2-param bias must converge to -(2/pi) delta_y."""
    delta_y = 0.05
    injection = Injection(
        delta_y=delta_y, delta_x=0.0, g_e=0.0, e_g=0.0, n_shots=5000, seed=3
    )
    _, result = _run(injection)
    predicted = -(2.0 / np.pi) * delta_y
    bias_2 = result.amplitude_factor_two_param - 1.0
    print("\n[node B high statistics] 5000 shots/point, delta_y = +0.050 rad")
    print(f"  k (2-param) bias = {bias_2:+.5f} +/- {result.amplitude_factor_two_param_err:.5f}")
    print(f"  predicted        = {predicted:+.5f} ({100 * predicted:.2f} percent)")
    print(
        f"  k (3-param)      = {result.opt_amplitude_factor:.5f} "
        f"+/- {result.opt_amplitude_factor_err:.5f}"
    )
    assert abs(bias_2 - predicted) < 3.0 * result.amplitude_factor_two_param_err


def test_zero_injection_control_group():
    """No injected error at all: k - 1 must sit inside the fit error."""
    injection = Injection(delta_y=0.0, delta_x=0.0, g_e=0.0, e_g=0.0, n_shots=N_SHOTS, seed=11)
    summary, result = _run(injection)
    d_values = summary.D_corr.sel(qubit="q1").values
    print("\n[node B control D0] zero injection")
    print(f"  k (3-param) - 1 = {result.opt_amplitude_factor - 1.0:+.5f} +/- {result.opt_amplitude_factor_err:.5f}")
    print(f"  k (2-param) - 1 = {result.amplitude_factor_two_param - 1.0:+.5f} +/- {result.amplitude_factor_two_param_err:.5f}")
    print(f"  D_X at a = 1    = {d_values[np.argmin(np.abs(summary.amplitude_factor.values - 1.0))]:+.4f} (ideal 2.0)")
    print(f"  fitted S        = {result.contrast_amplitude:.4f} (ceiling 2.0)")
    assert abs(result.opt_amplitude_factor - 1.0) < 3.0 * result.opt_amplitude_factor_err
    assert abs(result.amplitude_factor_two_param - 1.0) < 3.0 * result.amplitude_factor_two_param_err
    assert abs(result.contrast_amplitude - 2.0) < 3.0 * result.contrast_amplitude_err


def test_readout_ceiling_only_scales_the_fringe():
    """f = 0.90 must cap the raw fringe at 1.60 without moving k."""
    injection = Injection(delta_y=0.0, delta_x=0.0, g_e=0.10, e_g=0.10, n_shots=2000, seed=5)
    _, result = _run(injection)
    print("\n[node B readout ceiling] g_e = e_g = 0.10 (f = 0.90)")
    print(
        f"  fitted S = {result.contrast_amplitude:.4f} +/- {result.contrast_amplitude_err:.4f}; "
        f"4f-2 = {result.d_max:.4f}"
    )
    print(
        f"  fringe max (corrected scale) = {result.contrast_at_opt:.4f}; "
        f"rescaled to raw = {result.contrast_at_opt_raw:.4f}"
    )
    print(f"  k (3-param) = {result.opt_amplitude_factor:.5f} +/- {result.opt_amplitude_factor_err:.5f}")
    print(
        f"  status = {result.status}, success = {result.success} "
        "(at exactly f = 0.90 the raw fringe sits on the 1.6 threshold, so the "
        "outcome is decided by statistics; the check asserted here is the ceiling)"
    )
    assert abs(result.d_max - 1.6) < 1e-12
    assert abs(result.contrast_at_opt_raw - 1.6) < 0.05 * result.d_max
    assert abs(result.opt_amplitude_factor - 1.0) < 3.0 * result.opt_amplitude_factor_err


def main():
    """Run every test function as a plain script."""
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            function()
    print("\nANALYSIS: all assertions passed")


if __name__ == "__main__":
    main()
