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
from .result_handles import (
    EmptyHandleError,
    MissingHandleError,
    ResultHandleError,
    ShapeMismatchError,
    SweepLayout,
    degenerate_blocks,
    describe_axes,
    format_degenerate_report,
    read_shot_resolved_dataset,
    require_shot_count,
    split_stream_tag,
)

__all__ = [
    "ConfusionMatrixError",
    "EmptyHandleError",
    "MIN_CONFUSION_CONTRAST",
    "MissingHandleError",
    "ResultHandleError",
    "ShapeMismatchError",
    "SweepLayout",
    "confusion_elements",
    "d_max_from_confusion",
    "degenerate_blocks",
    "describe_axes",
    "expectation",
    "format_degenerate_report",
    "parse_confusion_matrix",
    "read_shot_resolved_dataset",
    "readout_fidelity",
    "require_shot_count",
    "split_stream_tag",
]
