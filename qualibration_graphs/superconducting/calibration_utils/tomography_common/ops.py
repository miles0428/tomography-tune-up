"""Creation of the two independent tomography operations on a qubit.

Both operations are parameter copies of the factory y pulses so that this node
family owns its own knobs and never touches ``x90`` / ``x180``:

* ``prep_y90``     -- ``axis_angle = +pi/2``, prepared from ``y90``  (Ry(+pi/2))
* ``analysis_y90`` -- ``axis_angle = -pi/2``, prepared from ``-y90`` (Ry(-pi/2))

Copying rather than writing back to ``y90`` / ``-y90`` is what decouples the
prep node from the analysis node (BLUEPRINT.md section 3, ruling 1).
"""

from __future__ import annotations

from typing import Any, Dict, TypedDict

import numpy as np

#: Name of the state-preparation operation.
PREP_OPERATION = "prep_y90"
#: Name of the analysis (projection) operation.
ANALYSIS_OPERATION = "analysis_y90"
#: Rotation described by ``prep_y90`` (0 is X, pi/2 is Y).
PREP_AXIS_ANGLE = +np.pi / 2
#: Rotation described by ``analysis_y90``.
ANALYSIS_AXIS_ANGLE = -np.pi / 2

#: Source label: the operation was read back from the saved state.
SOURCE_LOADED = "loaded"
#: Source label: the operation was missing and was copied from its template gate.
SOURCE_CREATED = "created"
#: Source label: the operation came from the state and differs from its template.
SOURCE_CALIBRATED = "calibrated"

#: Relative tolerance below which an amplitude counts as equal to its template.
AMPLITUDE_MATCH_REL_TOL = 1e-9

#: Template gate each operation is copied from.
TEMPLATE_OPERATIONS = {"prep": "y90", "analysis": "-y90"}


def _drag_cosine_pulse_class():
    """Import ``DragCosinePulse`` lazily so the package stays QUAM-free at import."""
    from quam_builder.architecture.superconducting.components.pulses import (
        DragCosinePulse,
    )

    return DragCosinePulse


class OperationSource(TypedDict):
    """Provenance record of one tomography operation.

    Attributes:
        name (str): Operation name on the qubit.
        source (str): One of ``loaded`` / ``created`` / ``calibrated``.
        amplitude (float): Amplitude stored on the operation.
        template_operation (str): Gate the operation is copied from.
        template_amplitude (float): Amplitude of that template gate.
    """

    name: str
    source: str
    amplitude: float
    template_operation: str
    template_amplitude: float


def _require(ops: Dict[str, Any], name: str) -> Any:
    """Return ``ops[name]`` or raise a message that lists the available names."""
    if name not in ops:
        raise KeyError(
            f"operation '{name}' is missing; available operations: {sorted(ops)}"
        )
    return ops[name]


def _create_operation(ops: Dict[str, Any], name: str, template, axis_angle: float, anharmonicity):
    """Copy ``template`` into ``ops[name]`` with the given rotation axis.

    Args:
        ops (Dict[str, object]): The ``qubit.xy.operations`` mapping.
        name (str): Name of the operation to create.
        template: Gate the fields are copied from.
        axis_angle (float): Rotation axis in radians (0 is X, pi/2 is Y).
        anharmonicity (float): Qubit anharmonicity used by the DRAG waveform.

    Returns:
        object: The newly created operation.
    """
    DragCosinePulse = _drag_cosine_pulse_class()
    ops[name] = DragCosinePulse(
        length=template.length,
        amplitude=template.amplitude,
        alpha=getattr(template, "alpha", 0.0),
        anharmonicity=anharmonicity,
        axis_angle=axis_angle,
        detuning=0.0,
    )
    return ops[name]


def amplitude_ratio(amplitude: float, template_amplitude: float):
    """Return an amplitude relative to its template gate, as ratio and percent.

    Args:
        amplitude (float): Amplitude currently stored on the operation.
        template_amplitude (float): Amplitude of the gate it is copied from.

    Returns:
        Tuple[float, float]: ``(ratio, percent_difference)`` where
        ``ratio = amplitude / template_amplitude`` and
        ``percent_difference = 100 * (ratio - 1)``.

    Raises:
        ZeroDivisionError: If ``template_amplitude`` is zero.
    """
    template = float(template_amplitude)
    if template == 0.0:
        raise ZeroDivisionError("template amplitude is zero; ratio is undefined")
    ratio = float(amplitude) / template
    return ratio, 100.0 * (ratio - 1.0)


def format_operation_provenance(qubit_name: str, role: str, record: OperationSource) -> str:
    """Build the one-line provenance log entry for a single tomography operation.

    Args:
        qubit_name (str): Name of the qubit the operation lives on.
        role (str): ``"prep"`` or ``"analysis"``.
        record (Dict[str, object]): Entry returned by
            :func:`ensure_tomography_operations_with_source`.

    Returns:
        str: Line stating the source label, the amplitude, the template value,
        the ratio and the percentage difference.
    """
    ratio, percent = amplitude_ratio(record["amplitude"], record["template_amplitude"])
    return (
        f"[{qubit_name}] 載入溯源 {role}={record['name']} 來源={record['source']} "
        f"振幅={float(record['amplitude']):.6g} "
        f"模板({record['template_operation']})={float(record['template_amplitude']):.6g} "
        f"比值={ratio:.6f} 差={percent:+.3f}%"
    )


def ensure_tomography_operations_with_source(qubit) -> Dict[str, OperationSource]:
    """Create ``prep_y90`` / ``analysis_y90`` if absent and report their origin.

    Same idempotent behaviour as :func:`ensure_tomography_operations`, but each
    entry also carries where the operation came from, so a node can log whether
    the state kept a calibrated value or the operation was just rebuilt from the
    template gate. ``"calibrated"`` means the operation was present in the state
    and its amplitude differs from the template.

    Args:
        qubit: QUAM qubit exposing ``xy.operations`` and ``anharmonicity``.

    Returns:
        Dict[str, Dict[str, object]]: ``{"prep": {...}, "analysis": {...}}`` with
        keys ``name``, ``source``, ``amplitude``, ``template_operation`` and
        ``template_amplitude``.

    Raises:
        KeyError: If ``y90`` / ``-y90`` are missing, or if the qubit has no
            ``anharmonicity`` attribute.
    """
    ops = qubit.xy.operations
    templates = {role: _require(ops, name) for role, name in TEMPLATE_OPERATIONS.items()}
    anharmonicity = getattr(qubit, "anharmonicity", None)
    if anharmonicity is None:
        raise KeyError(
            f"qubit {getattr(qubit, 'name', '?')} has no anharmonicity; "
            "DragCosinePulse needs it to build the waveform"
        )

    targets = {"prep": (PREP_OPERATION, PREP_AXIS_ANGLE), "analysis": (ANALYSIS_OPERATION, ANALYSIS_AXIS_ANGLE)}
    records: Dict[str, OperationSource] = {}
    for role, (name, axis_angle) in targets.items():
        template = templates[role]
        existed = name in ops
        if not existed:
            _create_operation(ops, name, template, axis_angle, anharmonicity)
        amplitude = float(ops[name].amplitude)
        template_amplitude = float(template.amplitude)
        if not existed:
            source = SOURCE_CREATED
        elif abs(amplitude - template_amplitude) <= AMPLITUDE_MATCH_REL_TOL * max(
            abs(amplitude), abs(template_amplitude), 1.0
        ):
            source = SOURCE_LOADED
        else:
            source = SOURCE_CALIBRATED
        records[role] = OperationSource(
            name=name,
            source=source,
            amplitude=amplitude,
            template_operation=TEMPLATE_OPERATIONS[role],
            template_amplitude=template_amplitude,
        )
    return records


def ensure_tomography_operations(qubit) -> Dict[str, str]:
    """Create ``prep_y90`` / ``analysis_y90`` on ``qubit`` if they are absent.

    Idempotent: existing operations are left untouched, so a calibrated
    amplitude survives repeated node runs.

    Args:
        qubit: QUAM qubit exposing ``xy.operations`` and ``anharmonicity``.

    Returns:
        Dict[str, str]: ``{"prep": "prep_y90", "analysis": "analysis_y90"}``.

    Raises:
        KeyError: If neither ``y90`` / ``-y90`` nor ``x90`` are present, or if the
            qubit has no ``anharmonicity`` attribute.
    """
    records = ensure_tomography_operations_with_source(qubit)
    return {role: record["name"] for role, record in records.items()}


def tomography_operation_names() -> Dict[str, str]:
    """Return the frozen operation names without touching a qubit.

    Returns:
        Dict[str, str]: ``{"prep": "prep_y90", "analysis": "analysis_y90"}``.
    """
    return {"prep": PREP_OPERATION, "analysis": ANALYSIS_OPERATION}
