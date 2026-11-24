"""Synthetic checks of the operation-provenance gate (PHY763-FIX-04).

The gate answers one question at load time: did the tomography operation come
back from ``state.json`` (``loaded`` / ``calibrated``) or was it rebuilt from its
template gate (``created``)? A calibration that never landed in the state is
therefore visible on the next run instead of silently starting from the template.

Run with ``pytest`` or directly (``python test_state_provenance.py``).

Assertions
----------
* state carrying a calibrated value  -> ``calibrated``, ratio != 1;
* state carrying the template value  -> ``loaded``, ratio == 1.000;
* state without the operation        -> ``created``, ratio == 1.000;
* a calibration that is not written back -> next run is ``created`` with ratio
  1.000, while the same calibration persisted -> next run is ``calibrated``;
* both node files log the provenance inside ``custom_param``, ungated.
"""

from __future__ import annotations

import ast
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "qualibration_graphs" / "superconducting"))

from calibration_utils.tomography_common.ops import (  # noqa: E402
    ANALYSIS_OPERATION,
    PREP_OPERATION,
    SOURCE_CALIBRATED,
    SOURCE_CREATED,
    SOURCE_LOADED,
    amplitude_ratio,
    ensure_tomography_operations,
    ensure_tomography_operations_with_source,
    format_operation_provenance,
)

TEMPLATE_AMPLITUDE = 0.25
NODE_FILES = (
    REPO
    / "qualibration_graphs"
    / "superconducting"
    / "calibrations"
    / "1Q_calibrations"
    / "20_tomography_prep.py",
    REPO
    / "qualibration_graphs"
    / "superconducting"
    / "calibrations"
    / "1Q_calibrations"
    / "21_tomography_analysis.py",
)


def _gate(amplitude: float, axis_angle: float):
    """Return a ``DragCosinePulse`` with the frozen tomography pulse fields."""
    from quam_builder.architecture.superconducting.components.pulses import (
        DragCosinePulse,
    )

    return DragCosinePulse(
        length=40,
        amplitude=amplitude,
        alpha=0.0,
        anharmonicity=-200e6,
        axis_angle=axis_angle,
    )


def _state(prep_amplitude=None, analysis_amplitude=None) -> dict:
    """Return a fresh stand-in for the operations stored in ``state.json``.

    Args:
        prep_amplitude (float | None): Amplitude stored for ``prep_y90``; ``None``
            means the operation is absent from the state (never persisted).
        analysis_amplitude (float | None): Same for ``analysis_y90``.

    Returns:
        dict: Mapping ``name -> DragCosinePulse``.
    """
    ops = {
        "x180": _gate(0.5, 0.0),
        "y90": _gate(TEMPLATE_AMPLITUDE, np.pi / 2),
        "-y90": _gate(TEMPLATE_AMPLITUDE, -np.pi / 2),
    }
    if prep_amplitude is not None:
        ops[PREP_OPERATION] = _gate(prep_amplitude, np.pi / 2)
    if analysis_amplitude is not None:
        ops[ANALYSIS_OPERATION] = _gate(analysis_amplitude, -np.pi / 2)
    return ops


def _qubit(state_ops: dict):
    """Load a qubit whose ``xy.operations`` is a deep copy of ``state_ops``.

    The copy is what ``Quam.load()`` gives the node: whatever is not in the file
    cannot come back. Every test therefore rebuilds the qubit from the same
    snapshot to model "start the node again".
    """
    fresh = {name: _gate(op.amplitude, op.axis_angle) for name, op in state_ops.items()}
    return SimpleNamespace(
        name="q1", anharmonicity=-200e6, xy=SimpleNamespace(operations=fresh)
    )


def _sources(qubit) -> dict:
    """Return ``{role: source_label}`` for the two tomography operations."""
    return {
        role: record["source"]
        for role, record in ensure_tomography_operations_with_source(qubit).items()
    }


def test_state_with_calibrated_values_is_labelled_calibrated():
    """Values in the state that differ from the template gates are ``calibrated``."""
    qubit = _qubit(_state(prep_amplitude=0.31, analysis_amplitude=0.2375))
    records = ensure_tomography_operations_with_source(qubit)

    print("\n[provenance] state carries calibrated values")
    for role, record in records.items():
        print("  " + format_operation_provenance(qubit.name, role, record))

    assert records["prep"]["source"] == SOURCE_CALIBRATED
    assert records["analysis"]["source"] == SOURCE_CALIBRATED
    assert abs(records["prep"]["amplitude"] - 0.31) < 1e-15
    assert abs(records["prep"]["template_amplitude"] - TEMPLATE_AMPLITUDE) < 1e-15

    ratio, percent = amplitude_ratio(0.31, TEMPLATE_AMPLITUDE)
    assert abs(ratio - 1.24) < 1e-12
    assert abs(percent - 24.0) < 1e-10
    ratio_a, percent_a = amplitude_ratio(0.2375, TEMPLATE_AMPLITUDE)
    assert abs(ratio_a - 0.95) < 1e-12
    assert abs(percent_a + 5.0) < 1e-10


def test_state_matching_template_is_labelled_loaded():
    """A value identical to the template is ``loaded`` with ratio exactly 1."""
    qubit = _qubit(_state(prep_amplitude=TEMPLATE_AMPLITUDE, analysis_amplitude=TEMPLATE_AMPLITUDE))
    records = ensure_tomography_operations_with_source(qubit)

    print("\n[provenance] state carries template values")
    for role, record in records.items():
        print("  " + format_operation_provenance(qubit.name, role, record))

    assert records["prep"]["source"] == SOURCE_LOADED
    assert records["analysis"]["source"] == SOURCE_LOADED
    for role, record in records.items():
        ratio, percent = amplitude_ratio(record["amplitude"], record["template_amplitude"])
        assert ratio == 1.0, (role, ratio)
        assert percent == 0.0, (role, percent)


def test_missing_operation_is_created_with_ratio_one():
    """A state without the operations rebuilds them as ``created`` at the template."""
    qubit = _qubit(_state())
    records = ensure_tomography_operations_with_source(qubit)

    print("\n[provenance] state has neither tomography operation")
    for role, record in records.items():
        print("  " + format_operation_provenance(qubit.name, role, record))

    assert records["prep"]["source"] == SOURCE_CREATED
    assert records["analysis"]["source"] == SOURCE_CREATED
    for record in records.values():
        ratio, percent = amplitude_ratio(record["amplitude"], record["template_amplitude"])
        assert ratio == 1.0
        assert percent == 0.0

    prep = qubit.xy.operations[PREP_OPERATION]
    analysis = qubit.xy.operations[ANALYSIS_OPERATION]
    assert abs(prep.axis_angle - np.pi / 2) < 1e-12
    assert abs(analysis.axis_angle + np.pi / 2) < 1e-12
    assert prep.amplitude == TEMPLATE_AMPLITUDE and analysis.amplitude == TEMPLATE_AMPLITUDE


def test_calibration_that_does_not_land_reappears_as_created():
    """No write-back means the next run is ``created`` with ratio 1.000.

    The same snapshot is used for both runs: the only difference between the two
    second runs is whether the calibrated amplitude was persisted into the state.
    """
    snapshot = _state()
    first = _qubit(snapshot)
    assert _sources(first)["prep"] == SOURCE_CREATED

    # Calibrate in memory, exactly like update_state does on the live machine.
    first.xy.operations[PREP_OPERATION].amplitude = 0.31
    calibrated = float(first.xy.operations[PREP_OPERATION].amplitude)

    # Case 1: the write-back never reached state.json -> rebuilt from the snapshot.
    lost = _qubit(snapshot)
    lost_records = ensure_tomography_operations_with_source(lost)
    print("\n[provenance] calibration not persisted")
    print("  " + format_operation_provenance(lost.name, "prep", lost_records["prep"]))
    lost_ratio, lost_percent = amplitude_ratio(
        lost_records["prep"]["amplitude"], lost_records["prep"]["template_amplitude"]
    )
    assert lost_records["prep"]["source"] == SOURCE_CREATED
    assert lost_ratio == 1.0 and lost_percent == 0.0
    assert abs(lost_records["prep"]["amplitude"] - calibrated) > 1e-6

    # Case 2: the same calibration did land in the state.
    persisted = _qubit(_state(prep_amplitude=calibrated, analysis_amplitude=TEMPLATE_AMPLITUDE))
    persisted_records = ensure_tomography_operations_with_source(persisted)
    print("[provenance] calibration persisted")
    print("  " + format_operation_provenance(persisted.name, "prep", persisted_records["prep"]))
    persisted_ratio, _ = amplitude_ratio(
        persisted_records["prep"]["amplitude"],
        persisted_records["prep"]["template_amplitude"],
    )
    assert persisted_records["prep"]["source"] == SOURCE_CALIBRATED
    assert abs(persisted_ratio - 1.24) < 1e-12
    assert lost_records["prep"]["source"] != persisted_records["prep"]["source"]


def test_frozen_entry_point_still_returns_names_only():
    """``ensure_tomography_operations`` keeps its frozen ``{role: name}`` return."""
    qubit = _qubit(_state())
    names = ensure_tomography_operations(qubit)
    assert names == {"prep": PREP_OPERATION, "analysis": ANALYSIS_OPERATION}
    assert all(isinstance(value, str) for value in names.values())


def test_log_line_carries_source_and_ratio():
    """The one-line log entry states the source label, ratio and percent."""
    qubit = _qubit(_state(prep_amplitude=0.31))
    record = ensure_tomography_operations_with_source(qubit)["prep"]
    line = format_operation_provenance(qubit.name, "prep", record)
    print("\n[provenance] log line:", line)
    assert "載入溯源" in line
    assert "來源=calibrated" in line
    assert "比值=1.240000" in line
    assert "差=+24.000%" in line
    assert "q1" in line and PREP_OPERATION in line and "模板(y90)=0.25" in line


def test_both_nodes_log_provenance_in_custom_param():
    """Both node files call the shared provenance helpers inside ``custom_param``."""
    for path in NODE_FILES:
        source = path.read_text()
        tree = ast.parse(source)
        function = next(
            item
            for item in tree.body
            if isinstance(item, ast.FunctionDef) and item.name == "custom_param"
        )
        segment = ast.get_source_segment(source, function)
        assert segment is not None
        print(f"\n[provenance] {path.name}: custom_param logs the origin")
        assert "ensure_tomography_operations_with_source" in segment
        assert "format_operation_provenance" in segment
        assert "node.log(" in segment
        # The line must not be gated on the simulation switch or on hardware mode.
        assert "parameters.simulate" not in segment
        assert re.search(r"skip_if=node\.modes\.external", source) is not None


def main():
    """Run every test function as a plain script."""
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            function()
    print("\nPROVENANCE: all assertions passed")


if __name__ == "__main__":
    main()
