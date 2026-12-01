"""Acceptance guards for the two tomography nodes (PHY763-FIX-05).

Three classes of guard that the fourth review round found missing:

* G1 -- the applicability window of ``c*`` and the slope window really reject an
  out-of-range fit (the thresholds used to be untested, so cancelling them left
  every test green);
* G2 -- the parameter defaults are read from the real ``parameters.py`` modules,
  never from a hand-written ``SimpleNamespace`` (a corrupted default was
  invisible);
* G3 -- the three-state outcome: ``prerequisite_warning`` is produced by the
  code and never collapses into ``success`` or into ``failed``.

Every numerical threshold lives in the production module under test; the tests
only choose scenarios that sit on either side of it.
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "qualibration_graphs" / "superconducting"))

from calibration_utils.tomography_analysis import analysis as analysis_analysis  # noqa: E402
from calibration_utils.tomography_analysis.parameters import (  # noqa: E402
    NodeSpecificParameters as AnalysisParameters,
)
from calibration_utils.tomography_prep import analysis as prep_analysis  # noqa: E402
from calibration_utils.tomography_prep.parameters import (  # noqa: E402
    NodeSpecificParameters as PrepParameters,
)
from make_dataset import Injection, make_analysis_dataset, make_prep_dataset  # noqa: E402

#: Parameter fields the analysis chain reads, with the production defaults.
PREP_DEFAULTS = {
    "success_tolerance_in_common_factor": 0.20,
    "max_abs_sum_at_opt": 0.05,
    "sum_gate_sigmas": 3.0,
    "max_abs_sum_hard_cap": 0.15,
    "confusion_num_shots": 1000,
    "sum_offset_tolerance_sigmas": 3.0,
    "min_abs_slope": 2.5,
    "max_abs_slope": 3.7,
    "max_abs_x180_deviation": 0.10,
    "max_abs_control_line": 0.10,
    "min_confusion_contrast": 0.10,
}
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


def _prep_params(**overrides):
    """Return the real node-A defaults plus explicit overrides."""
    base = dict(PREP_DEFAULTS)
    base.update(use_confusion_correction=True)
    base.update(overrides)
    return SimpleNamespace(**base)


def _analysis_params(**overrides):
    """Return the real node-B defaults plus explicit overrides."""
    base = dict(ANALYSIS_DEFAULTS)
    base.update(use_confusion_correction=True)
    base.update(overrides)
    return SimpleNamespace(**base)


def _run_a(injection: Injection, params=None):
    """Run the node-A chain on synthetic data and return the fit result."""
    params = params or _prep_params()
    dataset = make_prep_dataset(injection)
    confusion = {"q1": injection.confusion()}
    summary = prep_analysis.process_raw_dataset(dataset, params, confusion)
    _, fit_results = prep_analysis.fit_raw_data(summary, params)
    prep_analysis.apply_confusion_acceptance(fit_results, confusion, params)
    return fit_results["q1"]


def _run_b(injection: Injection, k: float = 1.0, params=None):
    """Run the node-B chain on synthetic data and return the fit result."""
    params = params or _analysis_params()
    dataset = make_analysis_dataset(injection, k=k)
    confusion = {"q1": injection.confusion()}
    summary = analysis_analysis.process_raw_dataset(dataset, params, confusion)
    _, fit_results = analysis_analysis.fit_raw_data(summary, params)
    analysis_analysis.apply_acceptance(fit_results, confusion, params)
    return fit_results["q1"]


# --------------------------------------------------------------------------- #
# G1: the c* window and the slope window must reject an outlier fit.
# --------------------------------------------------------------------------- #
def test_c_star_window_rejects_an_out_of_range_fit():
    """delta_y = 0.44 rad puts c* near 0.78, i.e. |c* - 1| ~ 0.22 > 0.20."""
    inside = _run_a(Injection(delta_y=0.10, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=500, seed=11))
    outside = _run_a(Injection(delta_y=0.44, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=500, seed=2))

    print("\n[G1 c* window]")
    print(f"  delta_y = 0.10: c* = {inside.opt_common_factor:.5f}, status = {inside.status}")
    print(f"  delta_y = 0.44: c* = {outside.opt_common_factor:.5f}, status = {outside.status}")
    print(f"  reason: {outside.failure_reason}")

    assert abs(inside.opt_common_factor - 1.0) < PREP_DEFAULTS["success_tolerance_in_common_factor"]
    assert inside.success, inside.failure_reason
    assert not outside.success
    assert outside.status == "failed"
    assert "exceeds" in outside.failure_reason
    assert abs(outside.opt_common_factor - 1.0) > PREP_DEFAULTS["success_tolerance_in_common_factor"]


def test_slope_window_rejects_a_flattened_fringe():
    """delta_x = 1.30 rad scales the D_Z slope to ~2.3, below min_abs_slope = 2.5.

    A flattened fringe means the zero crossing is resolved by noise rather than by
    the calibration; the window must fail it instead of returning a c*.
    """
    flat = _run_a(Injection(delta_y=0.05, delta_x=1.30, g_e=0.0, e_g=0.0, n_shots=500, seed=12))
    steep = _run_a(Injection(delta_y=0.05, delta_x=0.0, g_e=0.0, e_g=0.0, n_shots=500, seed=12))

    print("\n[G1 slope window]")
    print(f"  delta_x = 1.30: |dD_Z/dc| = {abs(flat.diff_slope):.3f}, status = {flat.status}")
    print(f"  delta_x = 0.00: |dD_Z/dc| = {abs(steep.diff_slope):.3f}, status = {steep.status}")
    print(f"  reason: {flat.failure_reason}")

    assert abs(steep.diff_slope) > PREP_DEFAULTS["min_abs_slope"]
    assert steep.success, steep.failure_reason
    assert abs(flat.diff_slope) < PREP_DEFAULTS["min_abs_slope"]
    assert not flat.success
    assert "outside" in flat.failure_reason


# --------------------------------------------------------------------------- #
# G2: defaults must come from the production parameter classes.
# --------------------------------------------------------------------------- #
def test_parameter_defaults_come_from_the_parameters_modules():
    """Read every acceptance default from ``parameters.py`` itself."""
    prep = PrepParameters()
    analysis = AnalysisParameters()

    print("\n[G2 parameter defaults]")
    for field, expected in PREP_DEFAULTS.items():
        actual = getattr(prep, field)
        print(f"  prep.{field} = {actual!r} (expected {expected!r})")
        assert actual == expected, f"20_tomography_prep.{field} default moved: {actual!r}"
    for field, expected in ANALYSIS_DEFAULTS.items():
        actual = getattr(analysis, field)
        print(f"  analysis.{field} = {actual!r} (expected {expected!r})")
        assert actual == expected, f"21_tomography_analysis.{field} default moved: {actual!r}"

    # The duck-typed stand-ins used by the other tests must agree with the real
    # classes, otherwise those tests would keep proving a different node.
    for field, expected in PREP_DEFAULTS.items():
        assert getattr(_prep_params(), field) == getattr(prep, field), field
    for field, expected in ANALYSIS_DEFAULTS.items():
        assert getattr(_analysis_params(), field) == getattr(analysis, field), field


def test_prep_asymmetry_is_gone_from_the_blocking_path():
    """``max_abs_prep_asymmetry`` must not exist: E+ + E- is not a prep check."""
    analysis = AnalysisParameters()
    print("\n[G2 deprecation]")
    print("  fields:", sorted(analysis.model_fields) if hasattr(analysis, "model_fields") else "n/a")
    assert not hasattr(analysis, "max_abs_prep_asymmetry"), (
        "the blocking |E+ + E-| threshold came back; that quantity measures the "
        "x180 residual, not the prep residual"
    )
    source = (
        REPO
        / "qualibration_graphs"
        / "superconducting"
        / "calibration_utils"
        / "tomography_analysis"
        / "analysis.py"
    ).read_text()
    assert "max_abs_prep_asymmetry" not in source


# --------------------------------------------------------------------------- #
# G3: the three-state outcome.
# --------------------------------------------------------------------------- #
def test_prerequisite_warning_is_produced_and_never_blocks():
    """Node A: |delta_x| = 0.20 > 0.10 must be a warning, not a failure."""
    result = _run_a(Injection(delta_y=0.02, delta_x=0.20, g_e=0.02, e_g=0.03, n_shots=500, seed=13))
    print("\n[G3 warning, node A]")
    print(f"  delta_x = {result.x180_deviation_rad:+.4f} rad, status = {result.status}, "
          f"success = {result.success}")
    assert result.success, result.failure_reason
    assert result.status == "prerequisite_warning"
    assert result.status != "success"
    assert abs(result.x180_deviation_rad) > PREP_DEFAULTS["max_abs_x180_deviation"]

    node_b = _run_b(Injection(delta_y=0.20, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=500, seed=14))
    print(f"  node B: phi = {node_b.phase_offset:+.4f} rad, status = {node_b.status}, "
          f"success = {node_b.success}")
    assert node_b.success, node_b.failure_reason
    assert node_b.status == "prerequisite_warning"
    assert abs(node_b.phase_offset) > ANALYSIS_DEFAULTS["max_abs_phase_offset"]


def test_failed_outcome_is_not_collapsed_into_warning():
    """A real criterion failure stays ``failed`` for both nodes."""
    node_a = _run_a(Injection(delta_y=0.44, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=500, seed=2))
    node_b = _run_b(
        Injection(delta_y=0.0, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=500, seed=15), k=1.30
    )
    print("\n[G3 failed]")
    print(f"  node A: status = {node_a.status}, reason = {node_a.failure_reason[:60]}")
    print(f"  node B: k = {node_b.opt_amplitude_factor:.4f}, status = {node_b.status}, "
          f"reason = {node_b.failure_reason[:60]}")
    assert node_a.status == "failed" and not node_a.success
    assert node_b.status == "failed" and not node_b.success
    assert "exceeds" in node_b.failure_reason


def test_prep_error_alone_never_fails_node_b():
    """A pure prep residual is a warning at most: E+ + E- barely sees delta_y.

    With delta_x = 0.05 the true |E+ + E-| stays near 1.2e-3 for delta_y from 0 to
    0.6 rad, three orders of magnitude below the old fixed 0.05 threshold, so the
    old blocking gate fired only on noise (2% false failures over 200 seeds).
    """
    statuses = []
    values = []
    for seed in range(12):
        result = _run_b(
            Injection(delta_y=0.30, delta_x=0.05, g_e=0.02, e_g=0.03, n_shots=500, seed=seed)
        )
        statuses.append(result.status)
        values.append(abs(result.x180_asymmetry))
        assert result.success, f"seed {seed}: {result.failure_reason}"
        assert result.status != "failed"
    print("\n[G3 prep-only]")
    print(f"  statuses over 12 seeds: {sorted(set(statuses))}")
    print(f"  max |E+ + E-| = {max(values):.4f} (the old fixed 0.05 gate would have failed it)")
    assert set(statuses) == {"prerequisite_warning"}
    # This is the 2% false-failure mode the old gate had: a noise excursion above
    # 0.05 on clean data. It must now only ever warn.
    assert max(values) > 0.05


def test_contrast_bound_follows_the_tolerance_edge():
    """f = 0.90 at the tolerance edge must pass, not fail on a fixed 1.6.

    delta_x = 0.10 and phi = 0.10 attenuate the fringe to
    1.6 * (1+cos 0.10)/2 * cos 0.10 = 1.590, which is below the nominal
    min_contrast even for a perfect qubit. The bound has to follow the measured
    attenuation and the fit sigma.
    """
    result = _run_b(
        Injection(delta_y=0.10, delta_x=0.10, g_e=0.10, e_g=0.10, n_shots=500, seed=5)
    )
    print("\n[NEW-4 contrast bound]")
    print(f"  S_raw = {result.contrast_at_opt_raw:.4f} +/- {result.contrast_at_opt_raw_err:.4f}")
    print(f"  effective bound = {result.contrast_threshold:.4f}; 4f - 2 = {result.d_max:.4f}")
    print(f"  status = {result.status}")
    assert result.d_max < ANALYSIS_DEFAULTS["min_contrast"] + 1e-12
    assert result.contrast_threshold < ANALYSIS_DEFAULTS["min_contrast"]
    assert 1.55 < result.contrast_at_opt_raw < 1.62
    assert result.success, result.failure_reason
    assert result.status != "failed"
