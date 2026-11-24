"""Expectation values and readout-confusion handling for the tomography nodes.

All functions in this module are QUAM-free: ``confusion_elements`` only reads
the ``confusion_matrix`` attribute of whatever object it is handed, so a stub
object is enough for the synthetic tests.

Conventions (frozen, see BLUEPRINT.md section 4)
------------------------------------------------
* ``confusion_matrix`` is ``[[g_g, g_e], [e_g, e_e]]`` with rows = prepared
  state (row 0 prepared g, row 1 prepared e) and columns = discriminated result
  (column 0 read g, column 1 read e), matching
  ``calibration_utils/iq_blobs/analysis.py:170-173``.
* ``g_e`` is therefore "prepared g, read e" (false positive) and ``e_g`` is
  "prepared e, read g" (false negative).
* A shot-level 0/1 variable gives ``p = P(read e)`` and ``E = 1 - 2p``.
"""

from __future__ import annotations

from typing import Optional, Tuple

import numpy as np
import xarray as xr

#: Minimum required |e_e - e_g| for the confusion correction to be invertible.
MIN_CONFUSION_CONTRAST = 0.10


class ConfusionMatrixError(RuntimeError):
    """Raised when the readout confusion matrix is missing or unusable."""


def parse_confusion_matrix(confusion_matrix) -> Tuple[float, float, float, float]:
    """Convert a stored confusion matrix into its four elements.

    Args:
        confusion_matrix: Nested sequence ``[[g_g, g_e], [e_g, e_e]]`` as written
            by ``07_iq_blobs`` / ``08b_readout_power_optimization``.

    Returns:
        Tuple[float, float, float, float]: ``(g_g, g_e, e_g, e_e)``.

    Raises:
        ConfusionMatrixError: If the matrix is absent, not 2x2, non-finite, or
            has entries outside [0, 1].
    """
    if confusion_matrix is None:
        raise ConfusionMatrixError("qubit.resonator.confusion_matrix is None")
    try:
        array = np.asarray(confusion_matrix, dtype=float)
    except (TypeError, ValueError) as exc:  # pragma: no cover - defensive
        raise ConfusionMatrixError(f"confusion matrix is not numeric: {exc}") from exc
    if array.shape != (2, 2):
        raise ConfusionMatrixError(
            f"confusion matrix must be 2x2 [[g_g, g_e], [e_g, e_e]], got shape {array.shape}"
        )
    if not np.all(np.isfinite(array)):
        raise ConfusionMatrixError(f"confusion matrix contains non-finite values: {array}")
    if np.any(array < 0.0) or np.any(array > 1.0):
        raise ConfusionMatrixError(f"confusion matrix entries must lie in [0, 1]: {array}")
    g_g, g_e = float(array[0, 0]), float(array[0, 1])
    e_g, e_e = float(array[1, 0]), float(array[1, 1])
    return g_g, g_e, e_g, e_e


def confusion_elements(
    qubit, min_contrast: float = MIN_CONFUSION_CONTRAST
) -> Tuple[float, float, float, float]:
    """Read ``(g_g, g_e, e_g, e_e)`` from ``qubit.resonator.confusion_matrix``.

    Args:
        qubit: QUAM qubit (any object exposing ``resonator.confusion_matrix``).
        min_contrast: Minimum |e_e - e_g| for the correction to be invertible.

    Returns:
        Tuple[float, float, float, float]: ``(g_g, g_e, e_g, e_e)``.

    Raises:
        ConfusionMatrixError: If the matrix is missing, malformed, or the
            contrast ``e_e - e_g`` is below ``min_contrast``. The caller is
            expected to mark that qubit ``failed`` -- this function never
            returns a silent default.
    """
    resonator = getattr(qubit, "resonator", None)
    if resonator is None:
        raise ConfusionMatrixError(f"qubit {getattr(qubit, 'name', '?')} has no resonator")
    g_g, g_e, e_g, e_e = parse_confusion_matrix(getattr(resonator, "confusion_matrix", None))
    if abs(e_e - e_g) < min_contrast:
        raise ConfusionMatrixError(
            "confusion contrast |e_e - e_g| = "
            f"{abs(e_e - e_g):.4f} is below the required {min_contrast:.4f}; "
            "re-run 07_iq_blobs before this node"
        )
    return g_g, g_e, e_g, e_e


def readout_fidelity(g_g: float, e_e: float) -> float:
    """Return the readout fidelity ``f = (g_g + e_e) / 2``.

    Args:
        g_g: Probability of reading g given a prepared g.
        e_e: Probability of reading e given a prepared e.

    Returns:
        float: Readout fidelity in [0, 1].
    """
    return 0.5 * (float(g_g) + float(e_e))


def d_max_from_confusion(g_g: float, g_e: float, e_g: float, e_e: float) -> float:
    """Return the exact contrast ceiling ``4f - 2 = 2 (1 - g_e - e_g)``.

    Args:
        g_g: Probability of reading g given a prepared g.
        g_e: Probability of reading e given a prepared g (false positive).
        e_g: Probability of reading g given a prepared e (false negative).
        e_e: Probability of reading e given a prepared e.

    Returns:
        float: Largest achievable two-state difference for this readout.
    """
    del g_g, e_e  # the ceiling depends on the false-decision rates only
    return 2.0 * (1.0 - float(g_e) - float(e_g))


def _p_read_e(state_da) -> float:
    """Return ``P(read e)`` from a 0/1 array, averaging over ``shot`` if present."""
    if isinstance(state_da, xr.DataArray):
        if "shot" in state_da.dims:
            state_da = state_da.mean("shot")
        values = np.asarray(state_da.values, dtype=float)
    else:
        values = np.asarray(state_da, dtype=float)
    if values.size and not np.all(np.isfinite(values)):
        raise ValueError("state array contains non-finite values")
    if values.size and (np.nanmin(values) < -1e-9 or np.nanmax(values) > 1.0 + 1e-9):
        raise ValueError("state array is not 0/1 coded")
    return float(np.mean(values))


def expectation(state_da, g_e: float, e_g: float, corrected: bool) -> float:
    """Return the Pauli expectation value ``E = 1 - 2 p`` of a 0/1 state array.

    Args:
        state_da: 0/1 coded shots (``xarray.DataArray`` with a ``shot``
            dimension, or a plain array).
        g_e: False-positive rate ``P(read e | prepared g)``.
        e_g: False-negative rate ``P(read g | prepared e)``.
        corrected: If True apply the confusion correction
            ``E = 1 - 2 (p - e_g) / (e_e - e_g)``.

    Returns:
        float: The expectation value in [-1, 1].

    Notes:
        The frozen signature carries only ``(g_e, e_g)``, where ``g_e`` is the
        false positive rate P(read e | prepared g) and ``e_g`` the false
        negative rate P(read g | prepared e). The denominator
        ``P(read e|prep e) - P(read e|prep g)`` is therefore evaluated with the
        binary-readout complement ``P(read e|prep e) = 1 - e_g``. When the full
        matrix is available the node analysis uses :func:`_correct_p` with the
        measured ``e_e``; the two agree exactly for a row-normalised matrix and
        the synthetic test checks this.
    """
    p = _p_read_e(state_da)
    if corrected:
        # Denominator: P(read e|prep e) - P(read e|prep g) = 1 - g_e - e_g for a
        # row-normalised matrix. Numerator: the false-positive rate g_e.
        e_e = 1.0 - float(e_g)
        denom = e_e - float(g_e)
        p = (p - float(g_e)) / denom
    return 1.0 - 2.0 * p


def _correct_p(p, g_g: float, g_e: float, e_g: float, e_e: float):
    """Return ``p`` corrected with the full confusion matrix (internal helper).

    Args:
        p: Measured ``P(read e)`` (float or array).
        g_g: True-negative rate.
        g_e: False positive rate.
        e_g: False negative rate.
        e_e: True-positive rate.

    Returns:
        float | numpy.ndarray: ``(p - e_g) / (e_e - e_g)``.

    Raises:
        ConfusionMatrixError: If ``e_e - e_g`` is numerically zero.
    """
    del g_g
    denom = float(e_e) - float(g_e)
    if abs(denom) < 1e-12:
        raise ConfusionMatrixError("e_e - g_e is zero; correction is not invertible")
    if np.ndim(p) == 0:
        return (float(p) - float(g_e)) / denom
    return (np.asarray(p, dtype=float) - float(g_e)) / denom
