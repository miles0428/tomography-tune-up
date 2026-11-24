"""Regression tests for the three review findings of PHY763-FIX-01.

These tests exist because the eleven synthetic tests next to them could not see
the defects: they build the dataset by hand, so the variable names and dims they
feed the fit are the ones the fit expects.

* ``test_stream_tags_are_grouped_by_the_real_fetcher`` (R-1) pushes node A's
  stream tags through the real ``qualibration_libs`` fetcher with a fake job and
  then through ``process_raw_dataset``. The grouping regex is read out of the
  installed fetcher source, not copied here.
* ``test_confusion_correction_uses_the_false_positive_numerator`` (R-3) checks
  ``expectation()`` against an analytic value for an asymmetric matrix and
  proves that a swapped numerator would fail the tolerance by a wide margin.

No hardware, no Quam state, no QOP.
"""

from __future__ import annotations

import inspect
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import xarray as xr

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "qualibration_graphs" / "superconducting"))

from calibration_utils.tomography_common.expectation import (  # noqa: E402
    _correct_p,
    expectation,
)
from calibration_utils.tomography_prep import analysis as prep_analysis  # noqa: E402


# The fake job, the fetcher run and the grouping pattern live in
# ``fetcher_contract`` so that every test that needs the real fetcher uses one
# adapter and one (installed-source) copy of the tag rules.
from fetcher_contract import (  # noqa: E402
    fetch as _fetch,
    grouping_pattern as _fetcher_grouping_pattern,
    sweep_axes as _sweep_axes,
)


def _sweep_axes_node_a(qubit_names, n_shots: int, factors):
    """Return the sweep axes of node A (``common_factor``)."""
    return _sweep_axes(qubit_names, n_shots, "common_factor", factors)


# --------------------------------------------------------------------------- #
# T-1 (R-1): the tags must survive the real fetcher and reach the fit.
# --------------------------------------------------------------------------- #
def test_stream_tags_are_grouped_by_the_real_fetcher():
    """Every node A tag matches the fetcher regex, stacks along qubit, and fits."""
    pattern = _fetcher_grouping_pattern()
    compiled = re.compile(pattern)
    print("\n[fetcher contract] grouping pattern from fetcher.py:", pattern)

    for branch in prep_analysis.BRANCHES:
        for prefix in ("state", "I", "Q"):
            tag = prep_analysis.stream_tag(prefix, branch, 1)
            matched = compiled.match(tag)
            assert matched is not None, f"{tag} is not grouped by the fetcher regex {pattern}"
            base = matched.group(1)
            assert base.replace("_", "").isalpha(), f"{tag} base {base!r} is not letters only"
            legacy = {"state": f"state{branch}_1", "I": f"I_{branch}_1", "Q": f"Q_{branch}_1"}[
                prefix
            ]
            assert compiled.match(legacy) is None, (
                f"legacy tag {legacy} still matches; this test would not have caught R-1"
            )
            print(f"  {tag:<16} -> base {base!r}, index {matched.group(3)}; legacy {legacy} NO MATCH")

    n_shots = 40
    factors = np.array([0.80, 0.90, 1.00, 1.10])
    qubit_names = ["q1", "q2"]
    rng = np.random.default_rng(3)

    arrays = {}
    for qubit_index in range(1, len(qubit_names) + 1):
        for branch in prep_analysis.BRANCHES:
            arrays[prep_analysis.stream_tag("state", branch, qubit_index)] = rng.integers(
                0, 2, size=(n_shots, factors.size)
            ).astype(np.int8)

    dataset = _fetch(arrays, _sweep_axes_node_a(qubit_names, n_shots, factors))
    for branch in prep_analysis.BRANCHES:
        grouped = f"state_{prep_analysis.BRANCH_STREAM_TAGS[branch]}_"
        assert grouped in dataset.data_vars, f"{grouped} missing; got {sorted(dataset.data_vars)}"
        assert "qubit" in dataset[grouped].dims, f"{grouped} lost the qubit dimension"
        assert dataset[grouped].sizes["qubit"] == len(qubit_names)
        assert list(dataset[grouped].qubit.values) == qubit_names
        assert dataset[grouped].sizes["shot"] == n_shots
        assert dataset[grouped].sizes["common_factor"] == factors.size
    print("  stacked variables:", sorted(dataset.data_vars))

    summary = prep_analysis.process_raw_dataset(
        dataset, SimpleNamespace(use_confusion_correction=False), {}
    )
    assert summary.sizes["qubit"] == len(qubit_names)
    for branch in prep_analysis.BRANCHES:
        assert f"p1_{branch}" in summary.data_vars
    for name in ("D_Z_raw", "S_Z_raw"):
        assert name in summary.data_vars
    assert np.all(np.isfinite(summary["D_Z_raw"].values))
    print("  process_raw_dataset:", dict(summary.sizes), "vars", sorted(summary.data_vars))

    iq_arrays = {}
    for qubit_index in range(1, len(qubit_names) + 1):
        for branch in prep_analysis.BRANCHES:
            for prefix in ("I", "Q"):
                iq_arrays[prep_analysis.stream_tag(prefix, branch, qubit_index)] = rng.normal(
                    size=(n_shots, factors.size)
                )
    iq_dataset = _fetch(iq_arrays, _sweep_axes_node_a(qubit_names, n_shots, factors))
    for prefix in ("I", "Q"):
        grouped = f"{prefix}_{prep_analysis.BRANCH_STREAM_TAGS['L1']}_"
        assert "qubit" in iq_dataset[grouped].dims, f"{grouped} lost the qubit dimension"
    print("  I/Q path stacked:", sorted(iq_dataset.data_vars)[:3], "...")


# --------------------------------------------------------------------------- #
# T-2 (R-3): the correction must be (p - g_e) / (e_e - g_e), not the reverse.
# --------------------------------------------------------------------------- #
def test_confusion_correction_uses_the_false_positive_numerator():
    """A hand-computable asymmetric matrix pins the numerator to ``g_e``."""
    g_e, e_g, p_true = 0.02, 0.10, 0.30
    e_e = 1.0 - e_g
    n_shots = 100
    shots = np.zeros(n_shots, dtype=np.int8)
    shots[: int(round(p_true * n_shots))] = 1
    state = xr.DataArray(shots, dims=("shot",), coords={"shot": np.arange(n_shots)})

    p_measured = float(state.mean("shot"))
    e_value = expectation(state, g_e, e_g, corrected=True)
    p_corr = 0.5 * (1.0 - e_value)

    analytic = (p_true - g_e) / (e_e - g_e)
    wrong = (p_true - e_g) / (e_e - g_e)
    e_wrong = 1.0 - 2.0 * wrong

    print("\n[formula contract] g_e = 0.02, e_g = 0.10, e_e = 0.90, p_true = 0.30")
    print(f"  p measured          = {p_measured:.6f}")
    print(f"  expectation()       = {e_value:+.15f}")
    print(f"  p_corr from it      = {p_corr:.15f}")
    print(f"  analytic (p-g_e)/(e_e-g_e) = {analytic:.15f}")
    print(f"  wrong numerator (p-e_g)/(e_e-g_e) -> E = {e_wrong:+.15f}")
    print(f"  distance from the wrong version = {abs(e_value - e_wrong):.6f}")

    assert abs(p_measured - p_true) < 1e-15
    assert abs(p_corr - analytic) < 1e-12
    assert abs(e_value - (1.0 - 2.0 * analytic)) < 1e-12
    # A swapped numerator moves the answer by 0.18, so this test cannot pass
    # under that mutation unless the tolerance is widened by twelve orders.
    assert abs(e_value - e_wrong) > 1e-3
    # The production path uses the full matrix; keep it on the same formula.
    assert abs(_correct_p(p_true, 1.0 - g_e, g_e, e_g, e_e) - analytic) < 1e-12

    # R-3 was a docstring that contradicted the code; pin the docstring too.
    doc = inspect.getdoc(expectation)
    assert doc is not None, "expectation() lost its docstring"
    assert "(p - g_e) / (e_e - g_e)" in doc, "expectation() docstring lost the implemented formula"
    assert "(p - e_g)" not in doc, "expectation() docstring quotes the wrong numerator again"


def main():
    """Run every test function as a plain script."""
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            function()
    print("\nREGRESSIONS: all assertions passed")


if __name__ == "__main__":
    main()
