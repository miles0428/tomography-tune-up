"""Creation of the two independent tomography operations on a qubit.

Both operations are parameter copies of the factory y pulses so that this node
family owns its own knobs and never touches ``x90`` / ``x180``:

* ``prep_y90``     -- ``axis_angle = +pi/2``, prepared from ``y90``  (Ry(+pi/2))
* ``analysis_y90`` -- ``axis_angle = -pi/2``, prepared from ``-y90`` (Ry(-pi/2))

Copying rather than writing back to ``y90`` / ``-y90`` is what decouples the
prep node from the analysis node (BLUEPRINT.md section 3, ruling 1).
"""

from __future__ import annotations

from typing import Dict

import numpy as np

#: Name of the state-preparation operation.
PREP_OPERATION = "prep_y90"
#: Name of the analysis (projection) operation.
ANALYSIS_OPERATION = "analysis_y90"
#: Rotation described by ``prep_y90`` (0 is X, pi/2 is Y).
PREP_AXIS_ANGLE = +np.pi / 2
#: Rotation described by ``analysis_y90``.
ANALYSIS_AXIS_ANGLE = -np.pi / 2


def _drag_cosine_pulse_class():
    """Import ``DragCosinePulse`` lazily so the package stays QUAM-free at import."""
    from quam_builder.architecture.superconducting.components.pulses import (
        DragCosinePulse,
    )

    return DragCosinePulse


def _require(ops: Dict[str, object], name: str) -> object:
    """Return ``ops[name]`` or raise a message that lists the available names."""
    if name not in ops:
        raise KeyError(
            f"operation '{name}' is missing; available operations: {sorted(ops)}"
        )
    return ops[name]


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
    DragCosinePulse = _drag_cosine_pulse_class()
    ops = qubit.xy.operations

    prep_source = _require(ops, "y90")
    analysis_source = _require(ops, "-y90")
    anharmonicity = getattr(qubit, "anharmonicity", None)
    if anharmonicity is None:
        raise KeyError(
            f"qubit {getattr(qubit, 'name', '?')} has no anharmonicity; "
            "DragCosinePulse needs it to build the waveform"
        )

    if PREP_OPERATION not in ops:
        ops[PREP_OPERATION] = DragCosinePulse(
            length=prep_source.length,
            amplitude=prep_source.amplitude,
            alpha=getattr(prep_source, "alpha", 0.0),
            anharmonicity=anharmonicity,
            axis_angle=PREP_AXIS_ANGLE,
            detuning=0.0,
        )
    if ANALYSIS_OPERATION not in ops:
        ops[ANALYSIS_OPERATION] = DragCosinePulse(
            length=analysis_source.length,
            amplitude=analysis_source.amplitude,
            alpha=getattr(analysis_source, "alpha", 0.0),
            anharmonicity=anharmonicity,
            axis_angle=ANALYSIS_AXIS_ANGLE,
            detuning=0.0,
        )
    return {"prep": PREP_OPERATION, "analysis": ANALYSIS_OPERATION}


def tomography_operation_names() -> Dict[str, str]:
    """Return the frozen operation names without touching a qubit.

    Returns:
        Dict[str, str]: ``{"prep": "prep_y90", "analysis": "analysis_y90"}``.
    """
    return {"prep": PREP_OPERATION, "analysis": ANALYSIS_OPERATION}
