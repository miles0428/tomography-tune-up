"""Regression tests for PHY763-FIX-02 (second review: NEW-1, NEW-2, two gaps).

The second review found two defects that the PHY763-FIX-01 tests could not see,
and it also showed why: the suite exercised the helpers but never the node call
sites, and it fed every branch independent random numbers, so the branch <->
stream-token identity was unguarded.

Four tests, each pinned to one failure mode:

* ``test_branch_identity_survives_the_fetcher`` (gap 1) injects a distinct
  constant into every branch, pushes the tags through the real fetcher and
  asserts each ``L1..L4`` still carries its own number. Swapping two entries of
  ``BRANCH_STREAM_TAGS`` turns it red.
* ``test_node_save_all_calls_go_through_stream_tag`` (gap 2) parses both node
  files and fails if any ``save_all`` argument is an f-string instead of
  ``stream_tag(...)``, or if a branch token can carry a digit.
* ``test_update_state_replay_is_idempotent`` (NEW-2) runs the real
  ``update_state`` source extracted from each node on two replays of the same
  saved results and asserts the amplitude is multiplied by c*/k exactly once.
* ``test_analyse_data_replay_uses_the_recorded_confusion`` (NEW-1) runs the
  real ``analyse_data`` source twice, with the recorded matrix in the results
  and a different matrix in the machine, and asserts E_corr and the outcome are
  reproduced while the provenance label is not overwritten.
* ``test_resolve_confusion_labels_unanswered_qubits_missing`` (FIX-03 F1) pins
  the ``missing`` tier and keeps the aggregated missing-list warning live.
* ``test_analyse_data_without_any_confusion_source_fails_without_correction``
  (FIX-03 F3a) asserts that three empty tiers fail the qubit and that no matrix
  is substituted (E_corr is bit-identical to E_raw).
* ``test_node_b_analyse_data_replay_uses_the_recorded_confusion`` (FIX-03 F2)
  is the node-B twin of the NEW-1 test; it counts machine reads and requires
  zero of them on the replay.
* ``test_confusion_and_amplitude_fallbacks_are_not_silent`` (FIX-03 F3b)
  requires the namespace/machine confusion fallbacks to name their tier and the
  amplitude machine fallback to log at warning level.

Tag rules and the grouping regex are imported, never rewritten here. No
hardware, no Quam state, no QOP.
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

from dataclasses import asdict

from calibration_utils.tomography_analysis import analysis as analysis_analysis  # noqa: E402
from calibration_utils.tomography_common.expectation import (  # noqa: E402
    ConfusionMatrixError,
    confusion_elements,
)
from calibration_utils.tomography_common.ops import (  # noqa: E402
    ensure_tomography_operations,
)
from calibration_utils.tomography_common.replay import (  # noqa: E402
    CONFUSION_FIELDS,
    TIER_MACHINE,
    TIER_MISSING,
    TIER_NAMESPACE,
    TIER_RESULTS,
    resolve_amplitude_before,
    resolve_confusion,
)
from calibration_utils.tomography_prep import analysis as prep_analysis  # noqa: E402
from fetcher_contract import fetch, grouping_pattern, sweep_axes  # noqa: E402
from make_dataset import (  # noqa: E402
    Injection,
    make_analysis_dataset,
    make_prep_dataset,
)

NODE_A = (
    REPO
    / "qualibration_graphs"
    / "superconducting"
    / "calibrations"
    / "1Q_calibrations"
    / "20_tomography_prep.py"
)
NODE_B = (
    REPO
    / "qualibration_graphs"
    / "superconducting"
    / "calibrations"
    / "1Q_calibrations"
    / "21_tomography_analysis.py"
)


# --------------------------------------------------------------------------- #
# Harness: run a real node function without importing the node file.
# --------------------------------------------------------------------------- #
def _extract_node_function(path: Path, name: str, environment: dict):
    """Return the real ``name`` function object defined in the node file.

    The node files cannot be imported here (they import ``qm.qua`` and run the
    run_action chain on import), so the function source is taken from the file
    and compiled as-is. This keeps the call site under test instead of a copy of
    its logic.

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
        item
        for item in tree.body
        if isinstance(item, ast.FunctionDef) and item.name == name
    )
    segment = ast.get_source_segment(source, node)
    assert segment is not None, f"could not extract {name} from {path.name}"
    assert segment.startswith(f"def {name}"), (
        f"the extracted segment of {name} starts with a decorator: {segment[:40]!r}"
    )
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

    def __init__(self, name: str, confusion_matrix=None, amplitudes=None):
        self.name = name
        self.anharmonicity = -0.2e9
        self.resonator = SimpleNamespace(confusion_matrix=confusion_matrix)
        amplitudes = amplitudes or {}
        self.xy = SimpleNamespace(
            operations={
                key: SimpleNamespace(amplitude=value, length=40e-9, alpha=0.0)
                for key, value in {
                    "y90": 0.25,
                    "-y90": 0.25,
                    "x90": 0.25,
                    "x180": 0.5,
                    "prep_y90": 0.25,
                    "analysis_y90": 0.125,
                    **amplitudes,
                }.items()
            }
        )


def _parameters(**overrides):
    """Return the parameter fields the two node functions read."""
    base = dict(
        load_data_id=None,
        min_confusion_contrast=0.10,
        use_confusion_correction=True,
        fit_with_phase=False,
        success_tolerance_in_common_factor=0.20,
        max_abs_sum_at_opt=0.05,
        min_abs_slope=2.5,
        max_abs_slope=3.7,
        max_abs_x180_deviation=0.10,
        max_abs_control_line=0.10,
    )
    base.update(overrides)
    return SimpleNamespace(**base)


def _confusion_matrix(g_e: float, e_g: float):
    """Return ``[[g_g, g_e], [e_g, e_e]]`` with the given error rates."""
    return [[1.0 - g_e, g_e], [e_g, 1.0 - e_g]]


# --------------------------------------------------------------------------- #
# Gap 1: branch <-> stream-token identity.
# --------------------------------------------------------------------------- #
#: Frozen branch <-> stream-token table (BLUEPRINT section 5). The acquisition
#: writes ``state_Zplus_*`` for line 1 (``<Z>`` after the prep pulse only), so a
#: swap of two tokens renames physical lines without touching any data. The data
#: path alone cannot see that: the test builds the tags with ``stream_tag`` and
#: the reduction renames them with the same table, so this table is the
#: specification the test pins.
FROZEN_BRANCH_TOKENS = {"L1": "Zplus", "L2": "Zminus", "L3": "Yplus", "L4": "Yminus"}


def test_branch_identity_survives_the_fetcher():
    """Each branch keeps its own injected level through fetcher and reduction."""
    assert prep_analysis.BRANCH_STREAM_TAGS == FROZEN_BRANCH_TOKENS, (
        "the branch <-> stream-token table moved; L1/L2 (or L3/L4) would be filed "
        f"under each other's name: {prep_analysis.BRANCH_STREAM_TAGS}"
    )
    # The token family must agree with the operator in the frozen role string.
    for branch, token in FROZEN_BRANCH_TOKENS.items():
        role = prep_analysis.BRANCH_ROLES[branch]
        assert token.startswith(role[1]), (
            f"{branch} is a {role[:3]} line but its token starts with {token[0]!r}"
        )

    n_shots = 100
    factors = np.array([0.90, 1.00, 1.10])
    # Distinct sign and magnitude per branch, and a per-qubit shift, so neither a
    # swapped token nor a swapped qubit index can reproduce the pattern.
    injected = {("q1", "L1"): 0.15, ("q1", "L2"): 0.90, ("q1", "L3"): 0.62, ("q1", "L4"): 0.28}
    qubit_shift = {"q1": 0.0, "q2": 0.05}
    qubit_names = ["q1", "q2"]

    arrays = {}
    for qubit_index, qubit_name in enumerate(qubit_names, start=1):
        for branch in prep_analysis.BRANCHES:
            p1 = injected[("q1", branch)] + qubit_shift[qubit_name]
            assert 0.0 < p1 < 1.0
            block = np.zeros((n_shots, factors.size), dtype=np.int8)
            block[: int(round(p1 * n_shots)), :] = 1
            arrays[prep_analysis.stream_tag("state", branch, qubit_index)] = block

    dataset = fetch(arrays, sweep_axes(qubit_names, n_shots, "common_factor", factors))
    summary = prep_analysis.process_raw_dataset(
        dataset, SimpleNamespace(use_confusion_correction=False), {}
    )

    print("\n[branch identity] injected p1 -> summary p1")
    for qubit_name in qubit_names:
        for branch in prep_analysis.BRANCHES:
            expected = injected[("q1", branch)] + qubit_shift[qubit_name]
            got = float(summary[f"p1_{branch}"].sel(qubit=qubit_name).values[0])
            print(f"  {qubit_name} {branch}: {expected:.2f} -> {got:.2f}")
            assert abs(got - expected) < 1e-12, (
                f"{qubit_name} {branch}: expected p1 = {expected}, got {got}; "
                "the branch token no longer identifies its own data"
            )

    # The reduction must also use the identity it just proved: D_Z = L1 - L2.
    e_l1 = float(summary["E_raw_L1"].sel(qubit="q1").values[0])
    e_l2 = float(summary["E_raw_L2"].sel(qubit="q1").values[0])
    assert e_l1 > 0.0 > e_l2, "the injected L1/L2 levels must differ in sign"
    assert abs(e_l1 - (1.0 - 2.0 * 0.15)) < 1e-12
    assert abs(e_l2 - (1.0 - 2.0 * 0.90)) < 1e-12
    assert abs(float(summary["D_Z_raw"].sel(qubit="q1").values[0]) - (e_l1 - e_l2)) < 1e-12


# --------------------------------------------------------------------------- #
# Gap 2: the nodes must build every tag with stream_tag().
# --------------------------------------------------------------------------- #
def _save_all_calls(path: Path):
    """Return every ``.save_all(...)`` call node in the file."""
    tree = ast.parse(path.read_text())
    return [
        item
        for item in ast.walk(tree)
        if isinstance(item, ast.Call)
        and isinstance(item.func, ast.Attribute)
        and item.func.attr == "save_all"
    ]


def test_node_save_all_calls_go_through_stream_tag():
    """No node may hand-build a stream tag, and no branch token may hold a digit."""
    pattern = grouping_pattern()
    import re

    compiled = re.compile(pattern)

    for path in (NODE_A, NODE_B):
        source = path.read_text()
        tree = ast.parse(source)
        imported = {
            alias.name
            for item in ast.walk(tree)
            if isinstance(item, ast.ImportFrom)
            for alias in item.names
        }
        assert "stream_tag" in imported, f"{path.name} does not import stream_tag"

        calls = _save_all_calls(path)
        assert calls, f"{path.name} has no save_all call; the scan would pass vacuously"
        for call in calls:
            assert len(call.args) == 1, f"{path.name}:{call.lineno} save_all takes one tag"
            argument = call.args[0]
            assert isinstance(argument, ast.Call), (
                f"{path.name}:{call.lineno} save_all argument is not a call: "
                f"{ast.dump(argument)[:80]}"
            )
            assert getattr(argument.func, "id", None) == "stream_tag", (
                f"{path.name}:{call.lineno} save_all argument must be stream_tag(...), "
                f"got {ast.dump(argument.func)[:80]}"
            )
            assert not any(isinstance(item, ast.JoinedStr) for item in ast.walk(argument)), (
                f"{path.name}:{call.lineno} save_all tag is built with an f-string"
            )
        print(f"  {path.name}: {len(calls)} save_all calls, all via stream_tag")

    for branch, token in prep_analysis.BRANCH_STREAM_TAGS.items():
        assert token.isalpha(), f"terminal-A token for {branch} is not letters only: {token!r}"
        tag = prep_analysis.stream_tag("state", branch, 1)
        matched = compiled.match(tag)
        assert matched is not None, f"{tag} is not grouped by the fetcher regex"
        assert matched.group(1).replace("_", "").isalpha()
        assert compiled.match(f"state{branch}_1") is None, (
            f"legacy tag state{branch}_1 matches; the digit guard has no teeth"
        )

    for branch in analysis_analysis.BRANCHES:
        assert branch.isalpha(), f"terminal-B branch name carries a digit: {branch!r}"
        tag = analysis_analysis.stream_tag("state", branch, 1)
        matched = compiled.match(tag)
        assert matched is not None, f"{tag} is not grouped by the fetcher regex"
        assert matched.group(1).replace("_", "").isalpha()


# --------------------------------------------------------------------------- #
# NEW-2: replaying the same results must not multiply the amplitude again.
# --------------------------------------------------------------------------- #
def _run_update_state(path: Path, operation_name: str, factor_key: str, outcome: str):
    """Run the real ``update_state`` twice on the same saved results.

    Args:
        path: Node file.
        operation_name: ``prep_y90`` or ``analysis_y90``.
        factor_key: Fit key holding the multiplicative correction.
        outcome: ``successful`` or ``failed``.

    Returns:
        Tuple[dict, dict, _FakeNode]: original results, replay results, node.
    """
    function = _extract_node_function(
        path,
        "update_state",
        {
            "np": np,
            "ensure_tomography_operations": ensure_tomography_operations,
            "resolve_amplitude_before": resolve_amplitude_before,
        },
    )
    qubit = _FakeQubit("q1")
    # The results a finished first run leaves behind: create_qua_program recorded
    # the pre-run amplitude, analyse_data recorded the fit.
    saved = {
        "amplitude_before": {"q1": 0.25},
        "fit": {
            "q1": {
                factor_key: 0.95,
                "success": outcome == "successful",
                "status": "success" if outcome == "successful" else "failed",
            }
        },
    }
    parameters = _parameters(load_data_id=12345)
    amplitudes = []
    results = []
    # One acquisition plus two replays. Each replay starts from a fresh copy of
    # the results load_from_id restores, while the machine keeps the amplitude
    # the previous run wrote -- the shape that multiplied the correction twice.
    for run_index in range(3):
        run = _FakeNode(copy.deepcopy(saved), {"qubits": [qubit]}, parameters)
        run.outcomes = {"q1": outcome}
        function(run)
        amplitudes.append(float(qubit.xy.operations[operation_name].amplitude))
        results.append(copy.deepcopy(run.results["fit"]["q1"]))
        print(
            f"  {path.name} {operation_name} run {run_index}: amplitude "
            f"{amplitudes[-1]:.6f}, before recorded "
            f"{results[-1]['amplitude_before']:.6f}"
        )
    return results, amplitudes, run


def test_update_state_replay_is_idempotent():
    """Two replays of one dataset leave the amplitude at before * factor (once).

    Node B's factor is the recorded ``write_back_factor`` (``1/k``), not the fit
    coefficient: since PHY763-FIX-07 the node multiplies by the factor the
    analysis decided on, and the analysis rejects a factor that points the wrong
    way. The idempotence statement is unchanged: three runs, one multiplication.
    """
    for path, operation_name, factor_key in (
        (NODE_A, "prep_y90", "opt_common_factor"),
        (NODE_B, "analysis_y90", "write_back_factor"),
    ):
        results, amplitudes, _ = _run_update_state(path, operation_name, factor_key, "successful")
        expected = 0.25 * 0.95
        for index, amplitude in enumerate(amplitudes):
            assert abs(amplitude - expected) < 1e-15, (
                f"{path.name} run {index}: amplitude {amplitude}, expected {expected}; "
                "a replay multiplied the amplitude again"
            )
        for index, result in enumerate(results):
            assert abs(result["amplitude_before"] - 0.25) < 1e-15, (
                f"{path.name} run {index}: the recorded pre-run amplitude was overwritten"
            )
            assert abs(result["amplitude_after"] - expected) < 1e-15

    # The failed branch writes nothing back, and still records the provenance.
    failed_results, failed_amplitudes, _ = _run_update_state(
        NODE_A, "prep_y90", "opt_common_factor", "failed"
    )
    assert all(abs(amplitude - 0.25) < 1e-15 for amplitude in failed_amplitudes)
    assert all(abs(result["amplitude_before"] - 0.25) < 1e-15 for result in failed_results)


# --------------------------------------------------------------------------- #
# NEW-1: replay must use the confusion matrix the run used.
# --------------------------------------------------------------------------- #
def test_analyse_data_replay_uses_the_recorded_confusion():
    """A replay reproduces E_corr and the outcome even if the machine matrix moved."""
    environment = {
        "np": np,
        "asdict": __import__("dataclasses").asdict,
        "_read_confusion": _extract_node_function(
            NODE_A,
            "_read_confusion",
            {"ConfusionMatrixError": ConfusionMatrixError, "confusion_elements": confusion_elements},
        ),
        "process_raw_dataset": prep_analysis.process_raw_dataset,
        "fit_raw_data": prep_analysis.fit_raw_data,
        "apply_confusion_acceptance": prep_analysis.apply_confusion_acceptance,
        "log_fitted_results": prep_analysis.log_fitted_results,
        "resolve_confusion": __import__(
            "calibration_utils.tomography_common.replay",
            fromlist=["resolve_confusion"],
        ).resolve_confusion,
    }
    analyse_data = _extract_node_function(NODE_A, "analyse_data", environment)

    injection = Injection(delta_y=0.05, delta_x=0.03, g_e=0.02, e_g=0.10, n_shots=400, seed=7)
    dataset = make_prep_dataset(injection, qubit_name="q1")
    recorded_matrix = injection.confusion()  # (g_g, g_e, e_g, e_e)
    moved_matrix = (0.92, 0.08, 0.18, 0.82)  # 07_iq_blobs reran after the acquisition

    qubit = _FakeQubit("q1", confusion_matrix=_confusion_matrix(recorded_matrix[1], recorded_matrix[2]))
    first = _FakeNode({"raw": dataset.copy(deep=True)}, {"qubits": [qubit]}, _parameters())
    analyse_data(first)
    recorded = copy.deepcopy(first.results["confusion"])
    e_corr_first = {b: first.results["summary"][f"E_corr_{b}"].values.copy() for b in prep_analysis.BRANCHES}
    outcome_first = dict(first.outcomes)

    print("\n[replay confusion] first run:", recorded["q1"])
    assert recorded["q1"]["tier"] == "machine"
    assert abs(recorded["q1"]["g_e"] - 0.02) < 1e-12

    # The machine now reports a different matrix.
    moved = _FakeQubit("q1", confusion_matrix=_confusion_matrix(moved_matrix[1], moved_matrix[2]))
    replay = _FakeNode(
        {"raw": dataset.copy(deep=True), "confusion": copy.deepcopy(recorded)},
        {"qubits": [moved]},
        _parameters(load_data_id=999),
    )
    analyse_data(replay)

    print("  replay confusion:", replay.results["confusion"]["q1"], "outcome:", replay.outcomes)
    assert replay.results["confusion"]["q1"]["tier"] == "results", (
        "the replay did not report that the matrix came from the results"
    )
    assert replay.results["confusion"]["q1"]["source"] == recorded["q1"]["source"], (
        "the replay overwrote the acquisition-time provenance label"
    )
    for branch in prep_analysis.BRANCHES:
        np.testing.assert_array_equal(
            replay.results["summary"][f"E_corr_{branch}"].values,
            e_corr_first[branch],
        )
    assert replay.outcomes == outcome_first, (
        f"the replay changed the outcome: {outcome_first} -> {replay.outcomes}"
    )

    # Teeth: had the replay read the moved matrix, E_corr would differ.
    moved_summary = prep_analysis.process_raw_dataset(
        dataset, _parameters(), {"q1": moved_matrix}
    )
    difference = np.max(
        np.abs(moved_summary["E_corr_L1"].values - e_corr_first["L1"])
    )
    print(f"  |E_corr_L1 difference if the machine matrix were used| = {difference:.6f}")
    assert difference > 1e-3, "the moved matrix is too close to the recorded one to matter"


def _analysis_parameters(**overrides):
    """Return the parameter fields ``analyse_data``/``update_state`` of node B read."""
    base = dict(
        load_data_id=None,
        min_confusion_contrast=0.10,
        use_confusion_correction=True,
        fit_with_phase=True,
        min_contrast=1.6,
        max_abs_prep_asymmetry=0.05,
        success_tolerance_in_amplitude_factor=0.20,
        max_abs_phase_offset=0.10,
    )
    base.update(overrides)
    return SimpleNamespace(**base)


class _CountingResonator:
    """Resonator stand-in that counts how often ``confusion_matrix`` is read."""

    def __init__(self, confusion_matrix):
        self._confusion_matrix = confusion_matrix
        self.reads = 0

    @property
    def confusion_matrix(self):
        """Return the matrix and count the access."""
        self.reads += 1
        return self._confusion_matrix


class _CountingQubit(_FakeQubit):
    """Fake qubit whose confusion-matrix reads are counted, not inferred."""

    def __init__(self, name: str, confusion_matrix):
        super().__init__(name, confusion_matrix=None)
        self.resonator = _CountingResonator(confusion_matrix)


def _node_analyse_data(path: Path, module, accept_name: str):
    """Return the real ``analyse_data`` of ``path`` bound to ``module``'s chain."""
    environment = {
        "np": np,
        "asdict": asdict,
        "_read_confusion": _extract_node_function(
            path,
            "_read_confusion",
            {"ConfusionMatrixError": ConfusionMatrixError, "confusion_elements": confusion_elements},
        ),
        "process_raw_dataset": module.process_raw_dataset,
        "fit_raw_data": module.fit_raw_data,
        accept_name: getattr(module, accept_name),
        "log_fitted_results": module.log_fitted_results,
        "resolve_confusion": resolve_confusion,
    }
    return _extract_node_function(path, "analyse_data", environment)


# --------------------------------------------------------------------------- #
# F1: a qubit no tier can answer must be labelled "missing", not "machine".
# --------------------------------------------------------------------------- #
def test_resolve_confusion_labels_unanswered_qubits_missing():
    """All three tiers empty: tier is ``missing`` and the missing list is live."""
    messages = []

    def log(message, level=None):
        """Collect a log line as ``node.log`` would."""
        messages.append((level, str(message)))

    confusion, notes, tiers = resolve_confusion(
        ["q1", "q2"], None, None, None, lambda: ({}, {}), log
    )

    print("\n[F1] missing tiers:", tiers, "notes:", notes)
    assert confusion == {"q1": None, "q2": None}
    assert tiers == {"q1": TIER_MISSING, "q2": TIER_MISSING}, (
        "a qubit with no confusion source was labelled with a tier that has no value"
    )
    assert notes["q1"].startswith("unavailable"), (
        f"the provenance note still claims a source: {notes['q1']!r}"
    )

    warnings = [message for level, message in messages if level == "warning"]
    assert any("no confusion matrix in results, namespace or machine state" in m for m in warnings)
    aggregated = [m for m in warnings if "confusion matrix missing for" in m]
    assert aggregated and "q1" in aggregated[0] and "q2" in aggregated[0], (
        "the aggregated missing list is not reached; it is dead code again"
    )


# --------------------------------------------------------------------------- #
# F3(a): three empty tiers => failed, never a silent default matrix.
# --------------------------------------------------------------------------- #
def test_analyse_data_without_any_confusion_source_fails_without_correction():
    """Real ``analyse_data`` on a qubit with no matrix: failed, uncorrected."""
    analyse_data = _node_analyse_data(NODE_A, prep_analysis, "apply_confusion_acceptance")
    injection = Injection(delta_y=0.05, delta_x=0.03, g_e=0.02, e_g=0.10, n_shots=400, seed=7)
    dataset = make_prep_dataset(injection, qubit_name="q1")
    qubit = _FakeQubit("q1", confusion_matrix=None)
    node = _FakeNode({"raw": dataset.copy(deep=True)}, {"qubits": [qubit]}, _parameters())

    analyse_data(node)

    entry = node.results["confusion"]["q1"]
    print("\n[F3a] recorded confusion:", entry, "outcome:", node.outcomes)
    assert entry["tier"] == TIER_MISSING
    for field in CONFUSION_FIELDS:
        assert entry[field] is None, f"a value was invented for {field}: {entry[field]}"
    assert node.outcomes == {"q1": "failed"}, (
        f"a qubit with no confusion source was not failed: {node.outcomes}"
    )
    assert node.results["fit"]["q1"]["failure_reason"] == "confusion matrix unavailable"

    # No substitution: the corrected expectation must be the raw one, bit for bit.
    for branch in prep_analysis.BRANCHES:
        np.testing.assert_array_equal(
            node.results["summary"][f"E_corr_{branch}"].values,
            node.results["summary"][f"E_raw_{branch}"].values,
        )
    warnings = [message for level, message in node.messages if level == "warning"]
    assert any("confusion matrix missing for" in m for m in warnings), (
        "the failure was not announced at warning level"
    )


# --------------------------------------------------------------------------- #
# F2: node B's replay must use the recorded matrix (the machine read is 0).
# --------------------------------------------------------------------------- #
def test_node_b_analyse_data_replay_uses_the_recorded_confusion():
    """Node B reproduces E_corr and the outcome with zero machine reads."""
    analyse_data = _node_analyse_data(NODE_B, analysis_analysis, "apply_acceptance")
    injection = Injection(delta_y=0.05, delta_x=0.03, g_e=0.02, e_g=0.10, n_shots=400, seed=7)
    dataset = make_analysis_dataset(injection, k=0.98)
    recorded_matrix = injection.confusion()
    moved_matrix = (0.92, 0.08, 0.18, 0.82)  # 07_iq_blobs reran after the acquisition

    first_qubit = _CountingQubit("q1", _confusion_matrix(recorded_matrix[1], recorded_matrix[2]))
    first = _FakeNode({"raw": dataset.copy(deep=True)}, {"qubits": [first_qubit]}, _analysis_parameters())
    analyse_data(first)

    print("\n[F2] first run: tier", first.results["confusion"]["q1"]["tier"],
          "machine reads", first_qubit.resonator.reads, "outcome", first.outcomes)
    assert first_qubit.resonator.reads == 1, "the first run must read the machine matrix once"
    assert first.results["confusion"]["q1"]["tier"] == TIER_MACHINE
    assert first.outcomes == {"q1": "successful"}, (
        f"the scenario must reproduce a successful calibration, got {first.outcomes}"
    )
    recorded = copy.deepcopy(first.results["confusion"])
    e_corr_first = {
        branch: first.results["summary"][f"E_corr_{branch}"].values.copy()
        for branch in analysis_analysis.BRANCHES
    }
    outcome_first = dict(first.outcomes)

    replay_qubit = _CountingQubit("q1", _confusion_matrix(moved_matrix[1], moved_matrix[2]))
    replay = _FakeNode(
        {"raw": dataset.copy(deep=True), "confusion": copy.deepcopy(recorded)},
        {"qubits": [replay_qubit]},
        _analysis_parameters(load_data_id=999),
    )
    analyse_data(replay)

    print("  replay: tier", replay.results["confusion"]["q1"]["tier"],
          "machine reads", replay_qubit.resonator.reads, "outcome", replay.outcomes)
    assert replay_qubit.resonator.reads == 0, (
        "node B read the machine confusion matrix during a replay; the matrix may have moved"
    )
    assert replay.results["confusion"]["q1"]["tier"] == TIER_RESULTS
    assert replay.results["confusion"]["q1"]["source"] == recorded["q1"]["source"]
    for branch in analysis_analysis.BRANCHES:
        np.testing.assert_array_equal(
            replay.results["summary"][f"E_corr_{branch}"].values,
            e_corr_first[branch],
        )
    assert replay.outcomes == outcome_first

    # Teeth: had the replay used the moved matrix, E_corr (and the outcome) move.
    moved_summary = analysis_analysis.process_raw_dataset(
        dataset, _analysis_parameters(), {"q1": moved_matrix}
    )
    difference = float(
        np.max(np.abs(moved_summary["E_corr_plus"].values - e_corr_first["plus"]))
    )
    print(f"  |E_corr_plus difference if the machine matrix were used| = {difference:.6f}")
    assert difference > 1e-3, "the moved matrix is too close to the recorded one to matter"


# --------------------------------------------------------------------------- #
# F3(b): every fallback is said out loud (tier label + warning).
# --------------------------------------------------------------------------- #
def test_confusion_and_amplitude_fallbacks_are_not_silent():
    """Namespace/machine confusion fallbacks name their tier; amplitude warns."""
    analyse_data = _node_analyse_data(NODE_A, prep_analysis, "apply_confusion_acceptance")
    injection = Injection(delta_y=0.05, delta_x=0.03, g_e=0.02, e_g=0.10, n_shots=400, seed=7)
    dataset = make_prep_dataset(injection, qubit_name="q1")
    matrix = injection.confusion()

    # Namespace fallback (create_qua_program read it in this process).
    from_namespace = _FakeNode(
        {"raw": dataset.copy(deep=True)},
        {"qubits": [_FakeQubit("q1", confusion_matrix=None)], "confusion": {"q1": matrix}},
        _parameters(),
    )
    analyse_data(from_namespace)
    print("\n[F3b] namespace tier:", from_namespace.results["confusion"]["q1"]["tier"])
    assert from_namespace.results["confusion"]["q1"]["tier"] == TIER_NAMESPACE
    assert any("q1=namespace" in m for _, m in from_namespace.messages), (
        "the namespace fallback was silent"
    )

    # Machine fallback (no recorded matrix, no namespace matrix).
    machine_qubit = _CountingQubit("q1", _confusion_matrix(matrix[1], matrix[2]))
    from_machine = _FakeNode({"raw": dataset.copy(deep=True)}, {"qubits": [machine_qubit]}, _parameters())
    analyse_data(from_machine)
    print("  machine tier:", from_machine.results["confusion"]["q1"]["tier"],
          "machine reads:", machine_qubit.resonator.reads)
    assert from_machine.results["confusion"]["q1"]["tier"] == TIER_MACHINE
    assert machine_qubit.resonator.reads == 1
    assert any("q1=machine" in m for _, m in from_machine.messages), (
        "the machine fallback was silent"
    )

    # Amplitude fallback: a replay without a recorded pre-run amplitude warns.
    update_state = _extract_node_function(
        NODE_A,
        "update_state",
        {
            "np": np,
            "ensure_tomography_operations": ensure_tomography_operations,
            "resolve_amplitude_before": resolve_amplitude_before,
        },
    )
    qubit = _FakeQubit("q1")
    node = _FakeNode(
        {"fit": {"q1": {"opt_common_factor": 0.95, "success": True, "status": "success"}}},
        {"qubits": [qubit]},
        _parameters(load_data_id=12345),
    )
    node.outcomes = {"q1": "successful"}
    update_state(node)

    warnings = [message for level, message in node.messages if level == "warning"]
    print("  update_state warnings:", warnings)
    assert any("falling back to the machine value" in m for m in warnings), (
        "the amplitude machine fallback was silent"
    )
    assert abs(qubit.xy.operations["prep_y90"].amplitude - 0.25 * 0.95) < 1e-15


def main():
    """Run every test function as a plain script."""
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            function()
    print("\nFIX-02 REGRESSIONS: all assertions passed")


if __name__ == "__main__":
    main()
