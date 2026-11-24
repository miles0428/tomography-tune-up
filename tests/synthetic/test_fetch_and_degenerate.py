"""Data-delivery guards: fetcher shape, progress source, degenerate qubits.

Three failures from the fourth platform review that no test could see:

* P-1 -- a scalar shot counter stream (``n_st.save("n")``) has shape ``(N,)``
  while every ``save_all`` handle is ``(N, F)``. The real ``XarrayDataFetcher``
  raises ``ValueError: All arrays must have the same shape`` on the FIRST
  ``update_dataset()``, so the node dies before ``results["raw"]`` exists.
* P-2 -- ``data_fetcher.get("n", 0)`` is always 0 (ndarray handles never enter
  ``fetcher.data``), so the progress bar is pinned at 1/N.
* P-3 -- a missing handle is filled with zeros, which looks like a perfect
  ``|g>`` (``E = +1``) and gets fitted anyway.

The shape tests use the installed fetcher with a fake job; nothing here
re-implements the fetcher's checks.
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import xarray as xr

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "qualibration_graphs" / "superconducting"))

from calibration_utils.tomography_analysis import analysis as analysis_analysis  # noqa: E402
from calibration_utils.tomography_prep import analysis as prep_analysis  # noqa: E402
from fetcher_contract import fake_job, sweep_axes  # noqa: E402
from make_dataset import Injection, make_prep_dataset  # noqa: E402

NODE_A = (
    REPO / "qualibration_graphs" / "superconducting" / "calibrations"
    / "1Q_calibrations" / "20_tomography_prep.py"
)
NODE_B = (
    REPO / "qualibration_graphs" / "superconducting" / "calibrations"
    / "1Q_calibrations" / "21_tomography_analysis.py"
)

N_SHOTS = 5
N_FACTORS = 3


def _prep_arrays(qubit_names):
    """Return the handles node A's ``save_all`` calls produce: ``(N, F)`` each."""
    arrays = {}
    for index, name in enumerate(qubit_names, start=1):
        for branch in prep_analysis.BRANCHES:
            arrays[prep_analysis.stream_tag("state", branch, index)] = np.zeros(
                (N_SHOTS, N_FACTORS), dtype=np.int8
            )
    del name
    return arrays


def _analysis_arrays(qubit_names):
    """Return the handles node B's ``save_all`` calls produce."""
    arrays = {}
    for index, qubit in enumerate(qubit_names, start=1):
        for branch in analysis_analysis.BRANCHES:
            arrays[analysis_analysis.stream_tag("state", branch, index)] = np.zeros(
                (N_SHOTS, N_FACTORS), dtype=np.int8
            )
    del qubit
    return arrays


def test_first_update_dataset_does_not_raise_with_the_real_fetcher():
    """The handle set the nodes produce must survive the first fetch."""
    from qualibration_libs.data.fetcher import XarrayDataFetcher

    axes = sweep_axes(["q1", "q2"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1])
    for arrays in (_prep_arrays(["q1", "q2"]), _analysis_arrays(["q1", "q2"])):
        fetcher = XarrayDataFetcher(fake_job(arrays), axes)
        dataset = next(iter(fetcher))
        print(f"\n[P-1] handles={sorted(arrays)}")
        print(f"  first dataset dims: {dict(dataset.sizes)}")
        assert dataset.sizes["shot"] == N_SHOTS
        assert dataset.sizes["qubit"] == 2
        # The fetcher strips the trailing qubit index and leaves one underscore.
        grouped = [name.rsplit("_", 1)[0] + "_" for name in arrays]
        assert all(dataset[v].dims[0] == "qubit" for v in grouped)
        assert all(dataset[v].sizes["shot"] == N_SHOTS for v in grouped)
        # The progress source must be a real, growing number, not a constant.
        assert int(dataset.sizes["shot"]) == N_SHOTS


def test_a_scalar_n_handle_would_break_the_fetcher():
    """Negative control: the shape rule that motivated P-1 is still live."""
    from qualibration_libs.data.fetcher import XarrayDataFetcher

    arrays = _prep_arrays(["q1"])
    arrays["n"] = np.arange(N_SHOTS)
    axes = sweep_axes(["q1"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1])
    with pytest.raises(ValueError, match="same shape"):
        next(iter(XarrayDataFetcher(fake_job(arrays), axes)))
    print("\n[P-1 control] a (N,) handle next to (N, F) handles raises as documented")


def test_nodes_declare_no_scalar_stream_and_no_get_n():
    """Both nodes must lack ``n_st`` and must not read progress from ``get('n')``."""
    for path in (NODE_A, NODE_B):
        source = path.read_text()
        tree = ast.parse(source)
        assert "n_st" not in source, f"{path.name} still declares the scalar shot stream"
        for item in ast.walk(tree):
            if isinstance(item, ast.Call) and isinstance(item.func, ast.Attribute):
                if item.func.attr == "save" and item.args:
                    assert not (
                        isinstance(item.args[0], ast.Constant) and item.args[0].value == "n"
                    ), f"{path.name}:{item.lineno} still saves a scalar shot counter"
                if item.func.attr == "get" and item.args:
                    assert not (
                        isinstance(item.args[0], ast.Constant) and item.args[0].value == "n"
                    ), f"{path.name}:{item.lineno} still reads progress from get('n')"
        print(f"  {path.name}: no n stream, no get('n')")


def test_progress_counter_is_fed_from_the_dataset_shot_dimension():
    """The first argument of ``progress_counter`` must come from ``sizes['shot']``."""
    for path in (NODE_A, NODE_B):
        source = path.read_text()
        tree = ast.parse(source)
        calls = [
            item
            for item in ast.walk(tree)
            if isinstance(item, ast.Call) and getattr(item.func, "id", None) == "progress_counter"
        ]
        assert len(calls) == 1, f"{path.name}: expected one progress_counter call"
        argument = calls[0].args[0]
        assert isinstance(argument, ast.Name), (
            f"{path.name}:{calls[0].lineno} progress value must be a named variable, "
            f"got {ast.dump(argument)[:60]}"
        )
        assignments = [
            item
            for item in ast.walk(tree)
            if isinstance(item, ast.Assign)
            and any(getattr(t, "id", None) == argument.id for t in item.targets)
        ]
        assert assignments, f"{path.name}: {argument.id} is never assigned"
        value_source = ast.get_source_segment(source, assignments[0].value)
        assert "sizes" in value_source and "shot" in value_source, (
            f"{path.name}: progress is fed from {value_source!r}, not dataset.sizes['shot']"
        )
        print(f"  {path.name}: progress <- {value_source}")


def test_get_n_is_zero_even_when_the_handle_exists():
    """Document why P-2 had to move off ``get('n', 0)``."""
    from qualibration_libs.data.fetcher import XarrayDataFetcher

    arrays = _prep_arrays(["q1"])
    arrays["n"] = np.arange(N_SHOTS)
    axes = sweep_axes(["q1"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1])
    fetcher = XarrayDataFetcher(fake_job(arrays), axes)
    assert fetcher.get("n", 0) == 0
    print("\n[P-2] fetcher.get('n', 0) ->", fetcher.get("n", 0))


# --------------------------------------------------------------------------- #
# P-3: a constant (all-zero) qubit is a delivery failure, not a fit.
# --------------------------------------------------------------------------- #
def test_all_zero_qubit_is_failed_not_fitted():
    """Node A: q2 has no handle data (all zeros) and must be reported failed."""
    injection = Injection(delta_y=0.05, delta_x=0.05, g_e=0.02, e_g=0.03, n_shots=200, seed=21)
    good = make_prep_dataset(injection)
    zero = xr.zeros_like(good.isel(qubit=0)).expand_dims(qubit=["q2"])
    dataset = xr.concat([good, zero], dim="qubit")

    params = SimpleNamespace(
        use_confusion_correction=True,
        success_tolerance_in_common_factor=0.20,
        max_abs_sum_at_opt=0.05,
        sum_offset_tolerance_sigmas=3.0,
        min_abs_slope=2.5,
        max_abs_slope=3.7,
        max_abs_x180_deviation=0.10,
        max_abs_control_line=0.10,
    )
    confusion = {"q1": injection.confusion(), "q2": injection.confusion()}
    summary = prep_analysis.process_raw_dataset(dataset, params, confusion)
    assert bool(summary["degenerate_L1"].sel(qubit="q2").values)
    assert not bool(summary["degenerate_L1"].sel(qubit="q1").values)
    _, fit_results = prep_analysis.fit_raw_data(summary, params)
    prep_analysis.apply_confusion_acceptance(fit_results, confusion, params)

    print("\n[P-3 node A]")
    for name, result in fit_results.items():
        print(f"  {name}: status={result.status} c*={result.opt_common_factor} "
              f"degenerate={result.degenerate_branches!r}")
    assert fit_results["q1"].success, fit_results["q1"].failure_reason
    assert fit_results["q2"].status == "failed"
    assert not fit_results["q2"].success
    assert "degenerate" in fit_results["q2"].failure_reason
    assert not np.isfinite(fit_results["q2"].opt_common_factor), (
        "the degenerate qubit was still fitted"
    )


def test_all_one_branch_is_failed_node_b():
    """Node B: a constant branch (all ones) is equally impossible."""
    injection = Injection(delta_y=0.0, delta_x=0.0, g_e=0.02, e_g=0.03, n_shots=200, seed=22)
    dataset = xr.Dataset(
        {
            "state_plus": xr.DataArray(
                np.ones((2, 200, 5), dtype=np.int8),
                dims=("qubit", "shot", "amplitude_factor"),
                coords={"qubit": ["q1", "q2"], "shot": np.arange(200),
                        "amplitude_factor": np.linspace(0.5, 1.5, 5)},
            ),
            "state_minus": xr.DataArray(
                np.zeros((2, 200, 5), dtype=np.int8),
                dims=("qubit", "shot", "amplitude_factor"),
                coords={"qubit": ["q1", "q2"], "shot": np.arange(200),
                        "amplitude_factor": np.linspace(0.5, 1.5, 5)},
            ),
        }
    )
    params = SimpleNamespace(
        use_confusion_correction=True,
        fit_with_phase=True,
        min_contrast=1.6,
        min_contrast_sigmas=2.0,
        max_abs_x180_deviation=0.10,
        x180_asymmetry_sigmas=3.0,
        success_tolerance_in_amplitude_factor=0.20,
        max_abs_phase_offset=0.10,
    )
    confusion = {"q1": injection.confusion(), "q2": injection.confusion()}
    summary = analysis_analysis.process_raw_dataset(dataset, params, confusion)
    _, fit_results = analysis_analysis.fit_raw_data(summary, params)
    analysis_analysis.apply_acceptance(fit_results, confusion, params)

    print("\n[P-3 node B]")
    for name, result in fit_results.items():
        print(f"  {name}: status={result.status} degenerate={result.degenerate_branches!r}")
        assert result.status == "failed"
        assert "degenerate" in result.failure_reason
        assert not np.isfinite(result.opt_amplitude_factor)
