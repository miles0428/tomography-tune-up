"""PHY763-FIX-07 (c): the node-A S_Z gates must carry the matrix sigma.

The defect this file locks down
-------------------------------
``analysis.py`` compared the sweep mean of ``S_Z_corr`` against a fixed 0.05 that
carried no sigma at all, and compared the raw offset against 3 sigma of the SCAN
error only. The confusion matrix comes from 07_iq_blobs with a finite number of
shots, and the correction puts ``g_e`` in the numerator and ``e_e - g_e`` in the
denominator, so its binomial error enters ``S_Z_corr`` amplified. On the archived
Q2 run that term alone is 0.0249, 2.6x the scan error, so the fixed 0.05 was a
2.0 sigma gate (~4.5% false failures on perfect data) and a 2.6 sigma residual was
reported as 6.4 sigma.

The gate is now ``min(hard_cap, max(nominal, sigmas * sigma_total))``:

* ``test_loose_matrix_sigma_now_passes`` -- a residual above the old fixed 0.05 but
  at ~2.6 combined sigma passes;
* ``test_five_sigma_residual_still_fails`` -- a genuine 5 sigma residual still
  fails, so the gate was widened by the error model, not disabled;
* ``test_hard_cap_keeps_the_gate_alive`` -- with a very noisy matrix the 3 sigma
  term would exceed every plausible offset; the hard cap still rejects it;
* ``test_confusion_sigma_matches_the_archived_run`` -- pins both sigma formulas to
  the numbers the independent review recomputed from the saved per-shot data.

No hardware, no Quam state, no QOP.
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

from calibration_utils.tomography_prep import analysis as prep_analysis  # noqa: E402
from calibration_utils.tomography_prep.parameters import (  # noqa: E402
    NodeSpecificParameters as PrepParameters,
)
from make_dataset import Injection, make_prep_dataset  # noqa: E402


def _params(**overrides) -> SimpleNamespace:
    """Return the real node-A defaults plus explicit overrides."""
    base = PrepParameters().model_dump()
    base.update(use_confusion_correction=True)
    base.update(overrides)
    return SimpleNamespace(**base)


def _run_with_stale_matrix(
    g_e_true: float,
    e_g: float,
    g_e_matrix: float,
    seed: int,
    **overrides,
):
    """Fit node A on data generated with ``g_e_true`` but corrected with ``g_e_matrix``.

    The mismatch is the physical scenario the gates exist for: 07_iq_blobs wrote a
    matrix that no longer describes the readout, so the correction leaves a
    residual. It is also the only way to place a known number of sigma of true
    deviation on the gates.

    Args:
        g_e_true: False positive rate the shots were drawn with.
        e_g: False negative rate (generation and matrix agree).
        g_e_matrix: False positive rate the analysis corrects with.
        seed: Bernoulli seed.
        **overrides: Parameter overrides (e.g. ``confusion_num_shots``).

    Returns:
        tuple: ``(result, params)``.
    """
    injection = Injection(
        delta_y=0.0, delta_x=0.0, g_e=g_e_true, e_g=e_g, n_shots=500, seed=seed
    )
    dataset = make_prep_dataset(injection)
    confusion = {"q1": (1.0 - g_e_matrix, g_e_matrix, e_g, 1.0 - e_g)}
    params = _params(**overrides)
    summary = prep_analysis.process_raw_dataset(dataset, params, confusion)
    _, fit_results = prep_analysis.fit_raw_data(summary, params)
    prep_analysis.apply_confusion_acceptance(fit_results, confusion, params)
    return fit_results["q1"], params


def _print(result, params) -> None:
    """Print the gate quantities of one result."""
    print(
        f"  S_Z_corr mean = {result.sum_corr_offset_mean:+.4f} "
        f"| sigma sweep {result.sum_corr_offset_mean_err:.4f} "
        f"+ confusion {result.sum_sigma_confusion:.4f} "
        f"= {result.sum_sigma_total:.4f} -> bound {result.sum_gate_bound:.4f} "
        f"(nominal {params.max_abs_sum_at_opt:.4f}, cap {params.max_abs_sum_hard_cap:.2f})"
    )
    print(
        f"  S_Z_raw residual = {result.sum_raw_offset_residual:+.4f} = "
        f"{result.sum_raw_offset_sigmas:+.2f} sigma of "
        f"{result.sum_offset_sigma_total:.4f} -> status {result.status}"
    )
    if result.failure_reason:
        print(f"  reason: {result.failure_reason}")


def test_loose_matrix_sigma_now_passes():
    """2.6 sigma with a wide matrix sigma: passes, though the old 0.05 failed it."""
    result, params = _run_with_stale_matrix(
        g_e_true=0.078, e_g=0.05, g_e_matrix=0.05, seed=2
    )
    print("\n[FIX-07 (c) 2.6 sigma, wide matrix]")
    _print(result, params)

    # The physics: a 0.05 matrix contrast error does not move the D_Z zero.
    assert abs(result.opt_common_factor - 1.0) < 0.02
    # The point of the test: the old fixed threshold would have failed this.
    assert abs(result.sum_corr_offset_mean) > params.max_abs_sum_at_opt
    # ... and the sigma term is what widened the gate, not a lowered floor.
    assert result.sum_gate_bound > params.max_abs_sum_at_opt
    assert result.sum_sigma_confusion > result.sum_corr_offset_mean_err, (
        "the matrix term must dominate the scan term for this case to be about "
        "the confusion error at all"
    )
    assert 2.2 < abs(result.sum_raw_offset_sigmas) < 3.0
    assert result.success, result.failure_reason
    assert result.status == "success"


def test_five_sigma_residual_still_fails():
    """A genuine 5 sigma residual must still fail: the gate is not switched off."""
    result, params = _run_with_stale_matrix(
        g_e_true=0.065, e_g=0.03, g_e_matrix=0.02, seed=2
    )
    print("\n[FIX-07 (c) 5 sigma]")
    _print(result, params)

    assert abs(result.sum_corr_offset_mean) > params.max_abs_sum_at_opt
    assert result.sum_gate_bound < params.max_abs_sum_hard_cap, (
        "this case must fail on the 3 sigma criterion, not on the hard cap"
    )
    assert abs(result.sum_corr_offset_mean) > result.sum_gate_bound
    assert abs(result.sum_raw_offset_sigmas) > 4.0
    assert not result.success
    assert result.status == "failed"
    assert "did not remove the additive readout offset" in result.failure_reason or (
        "residual" in result.failure_reason
    )


def test_hard_cap_keeps_the_gate_alive():
    """A matrix measured with 50 shots cannot excuse a 0.20 offset."""
    result, params = _run_with_stale_matrix(
        g_e_true=0.20, e_g=0.10, g_e_matrix=0.10, seed=0, confusion_num_shots=50
    )
    print("\n[FIX-07 (c) hard cap]")
    _print(result, params)

    # The uncapped bound would be ~0.45 and would accept the 0.25 offset.
    uncapped = params.sum_gate_sigmas * result.sum_sigma_total
    assert uncapped > params.max_abs_sum_hard_cap
    assert abs(result.sum_gate_bound - params.max_abs_sum_hard_cap) < 1e-12, (
        "the hard cap is not active: a noisy matrix has switched the gate off"
    )
    assert abs(result.sum_corr_offset_mean) > result.sum_gate_bound
    assert not result.success
    assert result.status == "failed"


def test_confusion_sigma_matches_the_archived_run():
    """Pin both sigma formulas to the archived Q2 numbers (review: 0.0249, 0.0217).

    The values come from an independent Monte-Carlo recomputation of the saved
    1000-shot matrix (g_g/g_e/e_g/e_e = 0.933/0.067/0.059/0.941), so this test
    also checks that the analytic propagation is the one the review validated.
    """
    g_e, e_g, e_e = 0.067, 0.059, 0.941
    # Sweep mean of P(read e) of the two lines, from the archived raw S_Z mean.
    p_sum = 0.5 * (2.0 - 0.046634146341463435)
    sigma_corr = prep_analysis.confusion_sigma_of_corrected_sum(p_sum, g_e, e_g, e_e, 1000)
    sigma_raw = prep_analysis.confusion_sigma_of_raw_offset(g_e, e_g, 1000)
    print("\n[FIX-07 (c) archived sigmas]")
    print(f"  sigma(S_Z_corr | matrix, 1000 shots) = {sigma_corr:.5f} (review 0.0249)")
    print(f"  sigma(2(e_g - g_e) | matrix)         = {sigma_raw:.5f} (review 0.0217)")

    assert abs(sigma_corr - 0.0249) < 5e-4
    assert abs(sigma_raw - 0.0217) < 5e-4

    # The combination the gate uses: 2.63 sigma, not 6.45, for the archived
    # residual of 0.0626. This is the number that flips the outcome.
    sigma_total = float(np.hypot(0.009747330695177124, sigma_raw))
    assert abs(0.06263414634146344 / sigma_total - 2.63) < 0.05
    assert prep_analysis.sum_gate_bound(0.05, 0.15, 3.0, float(np.hypot(0.009747330695177124, sigma_corr))) < 0.11
