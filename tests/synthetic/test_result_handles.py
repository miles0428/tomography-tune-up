"""Offline tests for the per-shot result-handle reader (PHY763-FIX-06).

The two tomography nodes store ``buffer(len(factors)).save_all(tag)``, i.e. a
shot-resolved handle per stream, while ``XarrayDataFetcher`` requires an array
*without* the shot dimension (``ref_shape == axes_shape``). On the first real
pilot this raised ``ValueError: Axes and arrays have incompatible shapes`` before
``results["raw"]`` existed.

The reader under test (``calibration_utils.tomography_common.result_handles``)
walks the tags the node itself wrote, waits for each handle, calls
``fetch_all()`` and assembles ``(qubit, shot, <sweep>)``. Every failure mode the
fetcher used to hide (fill with zeros, silently re-order axes) is an explicit
error there, so each of them gets a test:

* dims / variable names / branch identity survive the round trip into
  ``process_raw_dataset`` of both nodes;
* ``(point, shot)``, ``(shot, point)`` and the pilot's ``(shot, 1, point)`` all
  land in the same dataset;
* a missing handle, a ``None`` payload and a wrong shot count each raise;
* an all-zero (constant) block is reported, not fitted;
* the nodes call the reader and not ``XarrayDataFetcher`` -- reverting either node
  to the fetcher turns this file red.

No hardware, no QOP, no Quam state: the "job" only exposes ``result_handles`` the
way ``qm`` does (``get(name)`` -> handle with ``wait_for_all_values()`` /
``fetch_all()``).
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
from calibration_utils.tomography_common import result_handles  # noqa: E402
from calibration_utils.tomography_common.result_handles import (  # noqa: E402
    EmptyHandleError,
    MissingHandleError,
    ResultHandleError,
    ShapeMismatchError,
    degenerate_blocks,
    format_degenerate_report,
    read_shot_resolved_dataset,
    require_shot_count,
    split_stream_tag,
)
from calibration_utils.tomography_prep import analysis as prep_analysis  # noqa: E402

NODE_A = (
    REPO / "qualibration_graphs" / "superconducting" / "calibrations"
    / "1Q_calibrations" / "20_tomography_prep.py"
)
NODE_B = (
    REPO / "qualibration_graphs" / "superconducting" / "calibrations"
    / "1Q_calibrations" / "21_tomography_analysis.py"
)

N_SHOTS = 40
N_POINTS = 3


# --------------------------------------------------------------------------- #
# Fake job, modelled on the real ``qm`` result-handle API.
# --------------------------------------------------------------------------- #
class FakeHandle:
    """Stand-in for one stream handle: ``wait_for_all_values`` + ``fetch_all``."""

    def __init__(self, payload, *, completes: bool = True):
        self._payload = payload
        self._completes = completes
        self.waited = 0

    def wait_for_all_values(self, timeout=None):
        """Return whether the stream finished (``False`` mimics a closed stream)."""
        self.waited += 1
        return self._completes

    def fetch_all(self, **kwargs):
        """Return the stored payload (``None`` when the stream never saved)."""
        if isinstance(self._payload, np.ndarray):
            return self._payload.copy()
        return self._payload


class FakeResultHandles:
    """Stand-in for ``job.result_handles``: ``get`` returns ``None`` when unknown."""

    def __init__(self, payloads, *, completes: bool = True):
        self._handles = {name: FakeHandle(payload) for name, payload in payloads.items()}
        self._completes = completes
        self.container_waits = 0

    def keys(self):
        """Return the saved stream names."""
        return list(self._handles)

    def get(self, name, default=None):
        """Return the handle of one stream, or ``None`` as the real container does."""
        return self._handles.get(name, default)

    def wait_for_all_values(self, timeout=None):
        """Return whether every stream finished, as ``StreamsManager`` does."""
        self.container_waits += 1
        return self._completes

    def __contains__(self, name):
        return name in self._handles


class FakeJob:
    """Stand-in for a finished ``QmJob``."""

    def __init__(self, payloads, *, completes: bool = True):
        self.result_handles = FakeResultHandles(payloads, completes=completes)

    def execution_report(self):
        """Return the report string ``QmJob.execution_report`` would print."""
        return "<fake execution report>"


def axes(qubit_names, n_shots, sweep_name, sweep_values):
    """Return the sweep axes exactly as ``create_qua_program`` builds them."""
    return {
        "qubit": xr.DataArray(list(qubit_names)),
        "shot": xr.DataArray(np.arange(n_shots), attrs={"long_name": "shot index"}),
        sweep_name: xr.DataArray(list(sweep_values), attrs={"long_name": sweep_name}),
    }


def fraction_block(p1_per_point, n_shots):
    """Return a ``(n_points, n_shots)`` 0/1 block whose column means are ``p1``.

    Args:
        p1_per_point: ``P(read e)`` of every sweep point.
        n_shots: Shots per point.

    Returns:
        np.ndarray: point-major block, one column of shots per point.
    """
    block = np.zeros((len(p1_per_point), n_shots), dtype=np.int8)
    for point, p1 in enumerate(p1_per_point):
        ones = int(round(p1 * n_shots))
        assert 0 < ones < n_shots, "a test block must not be constant"
        block[point, :ones] = 1
    return block


def prep_payloads(qubit_names, p1_lookup, n_shots=N_SHOTS, n_points=N_POINTS):
    """Return node A's handles: ``{tag: (n_points, n_shots)}``."""
    payloads = {}
    for index, qubit in enumerate(qubit_names, start=1):
        for branch in prep_analysis.BRANCHES:
            p1_per_point = p1_lookup[(qubit, branch)]
            assert len(p1_per_point) == n_points
            payloads[prep_analysis.stream_tag("state", branch, index)] = fraction_block(
                p1_per_point, n_shots
            )
    return payloads


def analysis_payloads(qubit_names, p1_lookup, n_shots=N_SHOTS, n_points=N_POINTS):
    """Return node B's handles: ``{tag: (n_points, n_shots)}``."""
    payloads = {}
    for index, qubit in enumerate(qubit_names, start=1):
        for branch in analysis_analysis.BRANCHES:
            p1_per_point = p1_lookup[(qubit, branch)]
            assert len(p1_per_point) == n_points
            payloads[analysis_analysis.stream_tag("state", branch, index)] = fraction_block(
                p1_per_point, n_shots
            )
    return payloads


# --------------------------------------------------------------------------- #
# (a)+(b) dims, variable names, branch identity, round trip into the analysis.
# --------------------------------------------------------------------------- #
def test_node_a_dataset_dims_names_and_branch_identity():
    """Node A: dims ``(qubit, shot, common_factor)``, one ``state_<token>`` each."""
    qubit_names = ["q1", "q2"]
    factors = [0.99, 1.00, 1.01]
    # Distinct level per branch and per qubit, so a swapped token, a swapped
    # qubit index or a transposed axis cannot reproduce the pattern. The levels
    # sit on the 1/N_SHOTS grid so the block mean is exactly the injected p1.
    p1_lookup = {}
    for q_index, qubit in enumerate(qubit_names):
        for b_index, branch in enumerate(prep_analysis.BRANCHES):
            ones = 4 + 3 * b_index + q_index
            p1_lookup[(qubit, branch)] = [
                (ones + point) / N_SHOTS for point in range(N_POINTS)
            ]

    payloads = prep_payloads(qubit_names, p1_lookup)
    dataset = read_shot_resolved_dataset(
        FakeJob(payloads),
        list(payloads),
        axes(qubit_names, N_SHOTS, "common_factor", factors),
    )

    print("\n[A] dims:", dict(dataset.sizes), "vars:", sorted(dataset.data_vars))
    assert dataset.dims == {"qubit": 2, "shot": N_SHOTS, "common_factor": N_POINTS}
    assert tuple(dataset["state_Zplus"].dims) == ("qubit", "shot", "common_factor")
    assert sorted(dataset.data_vars) == sorted(
        f"state_{token}" for token in prep_analysis.BRANCH_STREAM_TAGS.values()
    ), "the variable names must be the stream-tag bases, i.e. BRANCH_STREAM_TAGS"
    assert list(dataset.qubit.values) == qubit_names
    assert np.allclose(dataset.common_factor.values, factors)

    # Orientation is pinned by a single cell: block[point, shot] -> [shot, point].
    first_tag = prep_analysis.stream_tag("state", "L1", 1)
    block = np.asarray(payloads[first_tag])
    assert dataset["state_Zplus"].sel(qubit="q1").values[0, 0] == block[0, 0]
    assert dataset["state_Zplus"].sel(qubit="q1").values[-1, 1] == block[1, -1]

    summary = prep_analysis.process_raw_dataset(
        dataset, SimpleNamespace(use_confusion_correction=False), {}
    )
    for qubit in qubit_names:
        for branch in prep_analysis.BRANCHES:
            got = np.asarray(summary[f"p1_{branch}"].sel(qubit=qubit).values, dtype=float)
            np.testing.assert_allclose(got, p1_lookup[(qubit, branch)], atol=1e-12)
            assert not bool(summary[f"degenerate_{branch}"].sel(qubit=qubit).values)
    print("  p1 round trip through process_raw_dataset: exact")


def test_node_b_dataset_dims_and_variables():
    """Node B: dims ``(qubit, shot, amplitude_factor)``, ``state_plus``/``state_minus``."""
    qubit_names = ["q1"]
    factors = [0.50, 0.75, 1.00, 1.25, 1.50]
    p1_lookup = {
        ("q1", "plus"): [0.2, 0.3, 0.4, 0.5, 0.6],
        ("q1", "minus"): [0.7, 0.6, 0.5, 0.4, 0.3],
    }
    payloads = analysis_payloads(qubit_names, p1_lookup, n_points=len(factors))
    dataset = read_shot_resolved_dataset(
        FakeJob(payloads),
        list(payloads),
        axes(qubit_names, N_SHOTS, "amplitude_factor", factors),
    )

    print("\n[B] dims:", dict(dataset.sizes), "vars:", sorted(dataset.data_vars))
    assert dataset.dims == {"qubit": 1, "shot": N_SHOTS, "amplitude_factor": len(factors)}
    assert sorted(dataset.data_vars) == ["state_minus", "state_plus"]

    summary = analysis_analysis.process_raw_dataset(
        dataset, SimpleNamespace(use_confusion_correction=False), {}
    )
    for branch in analysis_analysis.BRANCHES:
        got = np.asarray(summary[f"p1_{branch}"].sel(qubit="q1").values, dtype=float)
        np.testing.assert_allclose(got, p1_lookup[("q1", branch)], atol=1e-12)
    np.testing.assert_allclose(
        summary["D_raw"].sel(qubit="q1").values,
        summary["E_raw_plus"].sel(qubit="q1").values
        - summary["E_raw_minus"].sel(qubit="q1").values,
    )


# --------------------------------------------------------------------------- #
# Axis order: point-major, shot-major and the pilot's (shot, 1, point).
# --------------------------------------------------------------------------- #
def test_all_three_handle_layouts_agree():
    """``(point, shot)``, ``(shot, point)`` and ``(shot, 1, point)`` agree."""
    qubit_names = ["q1"]
    factors = [0.9, 1.0, 1.1]
    pattern = np.arange(N_SHOTS * N_POINTS, dtype=float).reshape(N_POINTS, N_SHOTS)
    sweep_axes = axes(qubit_names, N_SHOTS, "common_factor", factors)
    tag = prep_analysis.stream_tag("state", "L1", 1)

    shots_by_points = read_shot_resolved_dataset(
        FakeJob({tag: pattern}), [tag], sweep_axes
    )["state_Zplus"].values[0]
    points_by_shots = read_shot_resolved_dataset(
        FakeJob({tag: pattern.T}), [tag], sweep_axes
    )["state_Zplus"].values[0]
    pilot_shape = read_shot_resolved_dataset(
        FakeJob({tag: pattern.T[:, None, :]}), [tag], sweep_axes
    )["state_Zplus"].values[0]

    print("\n[layout] (point,shot) == (shot,point).T == (shot,1,point):",
          shots_by_points.shape)
    np.testing.assert_array_equal(shots_by_points, pattern.T)
    np.testing.assert_array_equal(points_by_shots, pattern.T)
    np.testing.assert_array_equal(pilot_shape, pattern.T)


def test_ambiguous_shape_but_wrong_shots_is_an_error():
    """A handle whose shot count differs from the axis fails, it is not padded."""
    qubit_names = ["q1"]
    factors = [0.9, 1.0, 1.1]
    tag = prep_analysis.stream_tag("state", "L1", 1)
    with pytest.raises(ShapeMismatchError, match="expected \\(shot, point\\)"):
        read_shot_resolved_dataset(
            FakeJob({tag: np.zeros((N_POINTS, N_SHOTS - 5), dtype=np.int8)}),
            [tag],
            axes(qubit_names, N_SHOTS, "common_factor", factors),
        )
    print("\n[shape] a 35-shot handle for a 40-shot axis raises")


def test_flat_wrong_length_is_an_error():
    """A 1-D payload that matches neither axis raises."""
    tag = prep_analysis.stream_tag("state", "L1", 1)
    with pytest.raises(ShapeMismatchError):
        read_shot_resolved_dataset(
            FakeJob({tag: np.zeros(7)}),
            [tag],
            axes(["q1"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1]),
        )


# --------------------------------------------------------------------------- #
# (c) missing handle / empty handle.
# --------------------------------------------------------------------------- #
def test_missing_handle_raises_and_names_the_tag():
    """A tag with no handle is an error, never a zero-filled block."""
    qubit_names = ["q1"]
    factors = [0.9, 1.0, 1.1]
    p1_lookup = {("q1", branch): [0.2, 0.3, 0.4] for branch in prep_analysis.BRANCHES}
    payloads = prep_payloads(qubit_names, p1_lookup)
    missing = prep_analysis.stream_tag("state", "L4", 1)
    del payloads[missing]

    with pytest.raises(MissingHandleError, match="state_Yminus_1"):
        read_shot_resolved_dataset(
            FakeJob(payloads),
            [prep_analysis.stream_tag("state", b, 1) for b in prep_analysis.BRANCHES],
            axes(qubit_names, N_SHOTS, "common_factor", factors),
        )
    print("\n[missing] MissingHandleError names the tag and lists the saved streams")


def test_partially_filled_variable_raises():
    """A variable with only qubit 1 present would stack a short qubit axis."""
    qubit_names = ["q1", "q2"]
    factors = [0.9, 1.0, 1.1]
    p1_lookup = {
        (qubit, branch): [0.2, 0.3, 0.4]
        for qubit in qubit_names
        for branch in prep_analysis.BRANCHES
    }
    payloads = prep_payloads(qubit_names, p1_lookup)
    tags = [prep_analysis.stream_tag("state", b, i) for i in (1, 2) for b in prep_analysis.BRANCHES]
    del payloads[prep_analysis.stream_tag("state", "L2", 2)]

    with pytest.raises(MissingHandleError):
        read_shot_resolved_dataset(
            FakeJob(payloads), tags, axes(qubit_names, N_SHOTS, "common_factor", factors)
        )


def test_none_payload_raises():
    """A handle that returns ``None`` (stream never saved) is an explicit error."""
    tag = prep_analysis.stream_tag("state", "L1", 1)
    with pytest.raises(EmptyHandleError, match="returned None"):
        read_shot_resolved_dataset(
            FakeJob({tag: None}),
            [tag],
            axes(["q1"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1]),
        )


def test_closed_stream_raises():
    """``wait_for_all_values() -> False`` (job cancelled) must not be read anyway."""
    tag = prep_analysis.stream_tag("state", "L1", 1)
    job = FakeJob({tag: np.zeros((N_POINTS, N_SHOTS), dtype=np.int8)})
    job.result_handles = SimpleNamespace(
        keys=lambda: [tag], get=lambda name: FakeHandle(np.zeros((N_POINTS, N_SHOTS)), completes=False)
    )
    with pytest.raises(ResultHandleError, match="closed before all values"):
        read_shot_resolved_dataset(
            job, [tag], axes(["q1"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1])
        )


def test_incomplete_container_result_set_raises():
    """``result_handles.wait_for_all_values() -> False`` is not read anyway."""
    tag = prep_analysis.stream_tag("state", "L1", 1)
    job = FakeJob({tag: np.zeros((N_POINTS, N_SHOTS), dtype=np.int8)}, completes=False)
    with pytest.raises(ResultHandleError, match="incomplete stream"):
        read_shot_resolved_dataset(
            job, [tag], axes(["q1"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1])
        )
    assert job.result_handles.container_waits == 1


def test_container_and_handle_waits_are_both_used():
    """The reader waits on the container once and on every handle once."""
    tag = prep_analysis.stream_tag("state", "L1", 1)
    job = FakeJob({tag: np.zeros((N_POINTS, N_SHOTS), dtype=np.int8)})
    read_shot_resolved_dataset(
        job, [tag], axes(["q1"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1])
    )
    assert job.result_handles.container_waits == 1
    handle = job.result_handles.get(tag)
    assert handle is not None
    assert handle.waited >= 1


# --------------------------------------------------------------------------- #
# (d) constant blocks: detection, not a fit.
# --------------------------------------------------------------------------- #
def test_all_zero_qubit_is_detected_and_fails_the_fit():
    """q2's handles are all zeros: reported as constant, then failed, not fitted."""
    qubit_names = ["q1", "q2"]
    factors = [0.95, 1.00, 1.05]
    p1_lookup = {}
    for b_index, branch in enumerate(prep_analysis.BRANCHES):
        ones = 14 + 4 * b_index
        for qubit in qubit_names:
            p1_lookup[(qubit, branch)] = [
                (ones + point) / N_SHOTS for point in range(N_POINTS)
            ]
    payloads = prep_payloads(qubit_names, p1_lookup)
    for branch in prep_analysis.BRANCHES:
        payloads[prep_analysis.stream_tag("state", branch, 2)] = np.zeros(
            (N_POINTS, N_SHOTS), dtype=np.int8
        )

    dataset = read_shot_resolved_dataset(
        FakeJob(payloads),
        list(payloads),
        axes(qubit_names, N_SHOTS, "common_factor", factors),
    )
    report = degenerate_blocks(dataset)
    print("\n[degenerate] report:", report)
    assert report["state_Zplus"] == ("q2",)
    assert report["state_Yminus"] == ("q2",)
    assert report["state_Zplus"] != ("q1",)
    assert "q2" in format_degenerate_report(report)

    params = SimpleNamespace(
        use_confusion_correction=False,
        success_tolerance_in_common_factor=0.20,
        max_abs_sum_at_opt=0.05,
        sum_offset_tolerance_sigmas=3.0,
        min_abs_slope=2.5,
        max_abs_slope=3.7,
        max_abs_x180_deviation=0.10,
        max_abs_control_line=0.10,
    )
    confusion = {"q1": (0.99, 0.01, 0.02, 0.98), "q2": (0.99, 0.01, 0.02, 0.98)}
    summary = prep_analysis.process_raw_dataset(dataset, params, confusion)
    assert bool(summary["degenerate_L1"].sel(qubit="q2").values)
    _, fit_results = prep_analysis.fit_raw_data(summary, params)
    prep_analysis.apply_confusion_acceptance(fit_results, confusion, params)
    print("  q2 status:", fit_results["q2"].status,
          "| reason:", fit_results["q2"].failure_reason[:60])
    assert fit_results["q2"].status == "failed"
    assert "degenerate" in fit_results["q2"].failure_reason
    assert not np.isfinite(fit_results["q2"].opt_common_factor)


def test_require_shot_count_rejects_a_short_axis():
    """The node-level contract check fails on any shot-count mismatch."""
    dataset = xr.Dataset(
        {
            "state_Zplus": xr.DataArray(
                np.zeros((1, N_SHOTS - 1, N_POINTS)),
                dims=("qubit", "shot", "common_factor"),
                coords={"qubit": ["q1"], "shot": np.arange(N_SHOTS - 1),
                        "common_factor": [0.9, 1.0, 1.1]},
            )
        }
    )
    with pytest.raises(ShapeMismatchError, match="num_shots"):
        require_shot_count(dataset, N_SHOTS)
    require_shot_count(dataset, N_SHOTS - 1)
    with pytest.raises(ShapeMismatchError, match="shot dimension is missing"):
        require_shot_count(dataset.isel(shot=0, drop=True), N_SHOTS)


# --------------------------------------------------------------------------- #
# Tag parsing.
# --------------------------------------------------------------------------- #
def test_split_stream_tag_contract():
    """``split_stream_tag`` undoes ``stream_tag`` for both nodes."""
    assert split_stream_tag("state_Zplus_1") == ("state_Zplus", 1)
    assert split_stream_tag("state_plus_12") == ("state_plus", 12)
    assert split_stream_tag("I_L4_3") == ("I_L4", 3)
    for tag in ("state_Zplus", "state_Zplus_0", "state_Zplus_x"):
        with pytest.raises(ResultHandleError):
            split_stream_tag(tag)


def test_duplicate_tags_raise():
    """A duplicated tag would silently overwrite one qubit's block."""
    tag = prep_analysis.stream_tag("state", "L1", 1)
    with pytest.raises(ResultHandleError, match="duplicate"):
        read_shot_resolved_dataset(
            FakeJob({tag: np.zeros((N_POINTS, N_SHOTS), dtype=np.int8)}),
            [tag, tag],
            axes(["q1"], N_SHOTS, "common_factor", [0.9, 1.0, 1.1]),
        )


# --------------------------------------------------------------------------- #
# Call sites: the nodes must use the reader, not the fetcher.  (Mutation target)
# --------------------------------------------------------------------------- #
def _function_source(path: Path, name: str) -> str:
    """Return the source of one top-level function of a node file."""
    source = path.read_text()
    tree = ast.parse(source)
    for item in tree.body:
        if isinstance(item, ast.FunctionDef) and item.name == name:
            segment = ast.get_source_segment(source, item)
            assert segment is not None
            return segment
    raise AssertionError(f"{path.name} has no function {name}")


def _called_names(source: str):
    """Return every ``Call`` node's dotted target name found in ``source``."""
    names = []
    for item in ast.walk(ast.parse(source)):
        if isinstance(item, ast.Call):
            names.append(ast.unparse(item.func))
    return names


def _identifiers(source: str):
    """Return every identifier the source actually references (not comments)."""
    names = set()
    for item in ast.walk(ast.parse(source)):
        if isinstance(item, ast.Name):
            names.add(item.id)
        elif isinstance(item, ast.Attribute):
            names.add(item.attr)
        elif isinstance(item, (ast.Import, ast.ImportFrom)):
            names.add(ast.unparse(item))
    return names


def test_nodes_read_result_handles_instead_of_the_fetcher():
    """Both nodes must read handles shot by shot; the fetcher must be gone.

    This is the mutation target of PHY763-FIX-06: pointing either node back at
    ``XarrayDataFetcher`` makes the first assertion fail (the identifier returns)
    and the second one too (the reader is no longer called). Comments may still
    name the fetcher to explain why it is unusable, so the check reads the AST.
    """
    for path in (NODE_A, NODE_B):
        source = path.read_text()
        assert "XarrayDataFetcher" not in _identifiers(source), (
            f"{path.name} still references XarrayDataFetcher; its contract excludes "
            "the shot dimension the analysis layer needs"
        )

        body = _function_source(path, "execute_qua_program")
        calls = _called_names(body)
        print(f"\n[call site] {path.name}: {sorted(set(calls))}")
        assert "read_shot_resolved_dataset" in calls, (
            f"{path.name}: execute_qua_program does not read the result handles"
        )
        assert "require_shot_count" in calls, (
            f"{path.name}: execute_qua_program does not enforce the num_shots contract"
        )
        assert "degenerate_blocks" in calls, (
            f"{path.name}: execute_qua_program does not look for constant blocks"
        )
        assert "next" not in calls, (
            f"{path.name}: execute_qua_program still steps a fetcher iterator"
        )
        # The dataset must reach results["raw"] unchanged: the analysis layer
        # reads it, and a downward copy would silently drop the shot axis.
        assert 'node.results["raw"] = dataset' in body, (
            f"{path.name}: the per-shot dataset is not stored in results['raw']"
        )
        # The tags must come from stream_tag(), i.e. the same helper the streams
        # were saved with.
        assert "stream_tag" in calls, f"{path.name}: the tags are not built with stream_tag()"


def test_reader_is_imported_from_the_common_module():
    """The shared helper lives in tomography_common, not copied into a node."""
    for path in (NODE_A, NODE_B):
        tree = ast.parse(path.read_text())
        imported = {
            alias.name
            for item in ast.walk(tree)
            if isinstance(item, ast.ImportFrom)
            and item.module == "calibration_utils.tomography_common.result_handles"
            for alias in item.names
        }
        assert {"read_shot_resolved_dataset", "require_shot_count", "degenerate_blocks"} <= imported, (
            f"{path.name} does not import the reader from tomography_common: {imported}"
        )


# --------------------------------------------------------------------------- #
# End-to-end offline run of the real ``execute_qua_program`` bodies.
# --------------------------------------------------------------------------- #
def _extract_node_function(path: Path, name: str, environment: dict):
    """Return the real ``name`` function defined in a node file.

    The node files cannot be imported (they import ``qm.qua`` and run the
    run_action chain on import), so the function source is compiled as-is. The
    call site stays under test instead of a copy of its logic.
    """
    source = path.read_text()
    tree = ast.parse(source)
    for item in tree.body:
        if isinstance(item, ast.FunctionDef) and item.name == name:
            segment = ast.get_source_segment(source, item)
            assert segment is not None
            exec(compile(segment, f"<{path.name}:{name}>", "exec"), environment)
            return environment[name]
    raise AssertionError(f"{path.name} has no function {name}")


class _FakeMachine:
    """Machine stand-in: ``connect`` and ``generate_config`` are all the node uses."""

    def connect(self):
        """Return an opaque QOP stand-in."""
        return object()

    def generate_config(self):
        """Return an opaque config stand-in."""
        return {"config": True}


def _session_factory(payloads):
    """Return a ``qm_session`` stand-in yielding a fake QM with ``execute``."""
    from contextlib import contextmanager

    @contextmanager
    def session(qmm, config, timeout=None):
        """Yield a fake QM whose ``execute`` returns the fake job."""
        yield SimpleNamespace(execute=lambda program: FakeJob(payloads))

    return session


class _FakeNode:
    """Minimal node: results, namespace, parameters, log, machine."""

    def __init__(self, namespace, parameters):
        self.results = {}
        self.namespace = namespace
        self.parameters = parameters
        self.messages = []
        self.machine = _FakeMachine()
        self.name = "fake_node"

    def log(self, message, level=None):
        """Record one log line."""
        self.messages.append((level, str(message)))


def _run_execute(path: Path, module, payloads, qubit_names, sweep_name, sweep_values, n_shots):
    """Run the real ``execute_qua_program`` of ``path`` against a fake job."""
    from qualang_tools.results import progress_counter as real_progress

    function = _extract_node_function(
        path,
        "execute_qua_program",
        {
            "time": __import__("time"),
            "progress_counter": real_progress,
            "read_shot_resolved_dataset": read_shot_resolved_dataset,
            "require_shot_count": require_shot_count,
            "degenerate_blocks": degenerate_blocks,
            "format_degenerate_report": format_degenerate_report,
            "stream_tag": module.stream_tag,
            "BRANCHES": module.BRANCHES,
            "qm_session": _session_factory(payloads),
        },
    )
    parameters = SimpleNamespace(
        num_shots=n_shots,
        use_state_discrimination=True,
        timeout=10,
    )
    node = _FakeNode(
        {"sweep_axes": axes(qubit_names, n_shots, sweep_name, sweep_values),
         "qua_program": object()},
        parameters,
    )
    function(node)
    return node


def test_node_a_execute_reads_the_handles_end_to_end():
    """The real node-A action turns fake handles into ``results["raw"]``."""
    qubit_names = ["q1"]
    factors = [0.99, 1.00, 1.01]
    p1_lookup = {
        ("q1", branch): [(6 + n) / N_SHOTS for n in range(N_POINTS)]
        for branch in prep_analysis.BRANCHES
    }
    payloads = prep_payloads(qubit_names, p1_lookup)
    node = _run_execute(
        NODE_A, prep_analysis, payloads, qubit_names, "common_factor", factors, N_SHOTS
    )

    raw = node.results["raw"]
    print("\n[node A execute] dims:", dict(raw.sizes), "degenerate:", node.results["raw_degenerate"])
    assert raw.dims == {"qubit": 1, "shot": N_SHOTS, "common_factor": N_POINTS}
    assert sorted(raw.data_vars) == sorted(
        f"state_{token}" for token in prep_analysis.BRANCH_STREAM_TAGS.values()
    )
    assert not any(node.results["raw_degenerate"].values())
    assert any("raw dataset dims" in message for _, message in node.messages)
    assert not [m for level, m in node.messages if level == "warning"]

    summary = prep_analysis.process_raw_dataset(
        raw, SimpleNamespace(use_confusion_correction=False), {}
    )
    for branch in prep_analysis.BRANCHES:
        np.testing.assert_allclose(
            summary[f"p1_{branch}"].sel(qubit="q1").values,
            p1_lookup[("q1", branch)],
            atol=1e-12,
        )


def test_node_b_execute_reads_the_handles_end_to_end():
    """The real node-B action turns fake handles into ``results["raw"]``."""
    qubit_names = ["q1"]
    factors = [0.50, 0.75, 1.00, 1.25, 1.50]
    p1_lookup = {
        ("q1", "plus"): [(8 + 2 * n) / N_SHOTS for n in range(len(factors))],
        ("q1", "minus"): [(30 - 2 * n) / N_SHOTS for n in range(len(factors))],
    }
    payloads = analysis_payloads(qubit_names, p1_lookup, n_points=len(factors))
    node = _run_execute(
        NODE_B, analysis_analysis, payloads, qubit_names, "amplitude_factor", factors, N_SHOTS
    )

    raw = node.results["raw"]
    print("\n[node B execute] dims:", dict(raw.sizes), "degenerate:", node.results["raw_degenerate"])
    assert raw.dims == {"qubit": 1, "shot": N_SHOTS, "amplitude_factor": len(factors)}
    assert sorted(raw.data_vars) == ["state_minus", "state_plus"]
    assert not any(node.results["raw_degenerate"].values())


def test_node_a_execute_flags_a_dead_stream():
    """An all-zero branch is logged at warning level by the real action."""
    qubit_names = ["q1"]
    factors = [0.99, 1.00, 1.01]
    p1_lookup = {
        ("q1", branch): [(6 + n) / N_SHOTS for n in range(N_POINTS)]
        for branch in prep_analysis.BRANCHES
    }
    payloads = prep_payloads(qubit_names, p1_lookup)
    payloads[prep_analysis.stream_tag("state", "L3", 1)] = np.zeros(
        (N_POINTS, N_SHOTS), dtype=np.int8
    )
    node = _run_execute(
        NODE_A, prep_analysis, payloads, qubit_names, "common_factor", factors, N_SHOTS
    )

    warnings = [message for level, message in node.messages if level == "warning"]
    print("\n[dead stream] warnings:", warnings)
    assert any("constant per-shot blocks" in message for message in warnings)
    assert node.results["raw_degenerate"]["state_Yplus"] == ["q1"]
    # The raw data of the healthy branches is still stored, not discarded.
    assert node.results["raw"].sizes["shot"] == N_SHOTS


def test_node_a_execute_raises_on_a_missing_handle():
    """A missing stream aborts the action instead of storing a zero-filled qubit."""
    qubit_names = ["q1"]
    factors = [0.99, 1.00, 1.01]
    p1_lookup = {
        ("q1", branch): [(6 + n) / N_SHOTS for n in range(N_POINTS)]
        for branch in prep_analysis.BRANCHES
    }
    payloads = prep_payloads(qubit_names, p1_lookup)
    del payloads[prep_analysis.stream_tag("state", "L2", 1)]
    with pytest.raises(MissingHandleError):
        _run_execute(
            NODE_A, prep_analysis, payloads, qubit_names, "common_factor", factors, N_SHOTS
        )


def main():
    """Run every test function as a plain script."""
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            function()
    print("\nRESULT-HANDLES: all assertions passed")


if __name__ == "__main__":
    main()
