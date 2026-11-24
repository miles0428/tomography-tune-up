"""Shared helpers for the PHY763 tomography tune-up nodes.

The package is deliberately QUAM-free so that the analysis chain can be imported
and tested on a machine without a chip ``state.json`` / ``wiring.json``.

Exports
-------
``confusion_elements``, ``readout_fidelity``, ``expectation`` (frozen
interfaces, see ``BLUEPRINT.md`` section 4) and the readout-model helpers.
"""

from .expectation import (
    ConfusionMatrixError,
    MIN_CONFUSION_CONTRAST,
    confusion_elements,
    d_max_from_confusion,
    expectation,
    parse_confusion_matrix,
    readout_fidelity,
)

__all__ = [
    "ConfusionMatrixError",
    "MIN_CONFUSION_CONTRAST",
    "confusion_elements",
    "d_max_from_confusion",
    "expectation",
    "parse_confusion_matrix",
    "readout_fidelity",
]
