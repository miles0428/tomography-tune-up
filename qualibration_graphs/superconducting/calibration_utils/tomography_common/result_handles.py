"""Read per-shot QUA results straight from the job's result handles.

Why this module exists
----------------------
``XarrayDataFetcher`` (``qualibration_libs/data/fetcher.py``) is built for the
upstream node style, where every stream ends in ``save()`` and therefore carries
an *averaged* value per sweep point: its contract is

    ref_shape == axes_shape,  or  axes_shape[1:] == ref_shape

with ``axes_shape`` = ``(qubit, shot, <sweep>)`` (fetcher.py:190-228). The two
tomography nodes keep per-shot data -- ``buffer(len(factors)).save_all(tag)`` --
because the analysis layer needs the shot dimension (``process_raw_dataset``
expects dims ``(qubit, shot, <sweep>)``). A shot-resolved handle is therefore
``(num_shots, num_points)`` and the fetcher raises

    ValueError: Axes and arrays have incompatible shapes

before the node ever sees ``results["raw"]`` (pilot run 2). No parameter can fix
that: it is a contract conflict, and all 21 upstream nodes use ``save()``, so the
contract itself is the thing the tomography nodes cannot satisfy.

This module replaces the fetcher **only for the tomography nodes**: it walks the
stream tags the node itself created, waits for each handle, reads it with
``fetch_all()`` and assembles the very dataset the analysis layer already
expects. Everything the fetcher did silently (fill a missing handle with zeros,
re-order axes without telling anybody) is an explicit error here.

Delivery rules
--------------
* a tag with no handle              -> :class:`MissingHandleError`
* a handle returning ``None``       -> :class:`EmptyHandleError`
* a shape that is neither
  ``(shot, point)`` nor ``(point, shot)``
                                    -> :class:`ShapeMismatchError`
* a shot count different from the
  sweep axis                       -> :class:`ShapeMismatchError`
* a block that is constant over every shot and point -> reported by
  :func:`degenerate_blocks` (a constant 0/1 series is never a physical result,
  so the caller must not fit it; the value is still kept so the raw data of a
  healthy qubit is not lost with it).

The module never imports ``qm`` / ``quam`` / ``qualibration_libs``: it only
needs an object with ``result_handles``, which makes the whole path testable
offline with a fake job.
"""

from __future__ import annotations

import json
import logging
import re
from dataclasses import dataclass
from typing import Any, Callable, Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import xarray as xr

LOG = logging.getLogger(__name__)

#: A stream tag is ``<variable>_<one-based qubit index>``, e.g. ``state_Zplus_1``.
_TAG_PATTERN = re.compile(r"^(?P<variable>.+)_(?P<index>\d+)$")

#: Dimensions the assembled dataset always carries, in order.
DATASET_DIMS: Tuple[str, ...] = ("qubit", "shot")


class ResultHandleError(RuntimeError):
    """Base class for a data-delivery failure while reading result handles."""


class MissingHandleError(ResultHandleError):
    """The job has no result handle for a stream tag the node wrote."""


class EmptyHandleError(ResultHandleError):
    """A handle exists but returned ``None`` (nothing was ever saved)."""


class ShapeMismatchError(ResultHandleError):
    """A handle's array cannot be mapped onto the sweep axes."""


@dataclass(frozen=True)
class SweepLayout:
    """The sweep axes a node acquires, described in dataset terms.

    Attributes:
        qubit_names (Tuple[str, ...]): Qubit names in acquisition order; the
            position in this tuple is the one-based index used in the tags.
        num_shots (int): Shots per sweep point (the ``shot`` dimension).
        sweep_dim (str): Name of the swept dimension (``common_factor`` for
            node A, ``amplitude_factor`` for node B).
        sweep_values (Tuple[float, ...]): The swept values.
    """

    qubit_names: Tuple[str, ...]
    num_shots: int
    sweep_dim: str
    sweep_values: Tuple[float, ...]

    @property
    def num_points(self) -> int:
        """Return the number of sweep points."""
        return len(self.sweep_values)


def _axis_values(axis: Any) -> np.ndarray:
    """Return the values of one sweep axis as a 1-D array.

    Args:
        axis: ``xr.DataArray``, numpy array or sequence.

    Returns:
        np.ndarray: The axis values.
    """
    return np.asarray(getattr(axis, "values", axis))


def describe_axes(axes: Mapping[str, Any]) -> SweepLayout:
    """Turn a node's ``sweep_axes`` mapping into a :class:`SweepLayout`.

    Args:
        axes: Mapping dimension name -> axis, exactly as
            ``create_qua_program`` stores it under ``namespace["sweep_axes"]``.

    Returns:
        SweepLayout: Qubit names, shot count, sweep dimension and its values.

    Raises:
        ResultHandleError: If the mapping does not have exactly one ``qubit``
            axis, one ``shot`` axis and one swept axis.
    """
    names = list(axes)
    missing = [name for name in DATASET_DIMS if name not in axes]
    if missing:
        raise ResultHandleError(
            f"sweep axes are missing {missing}; got {names}. Expected the "
            "(qubit, shot, <sweep>) triple create_qua_program builds."
        )
    sweep_names = [name for name in names if name not in DATASET_DIMS]
    if len(sweep_names) != 1:
        raise ResultHandleError(
            f"sweep axes must hold exactly one swept dimension beside "
            f"{list(DATASET_DIMS)}; got {names}"
        )
    qubit_names = tuple(str(name) for name in _axis_values(axes["qubit"]))
    if not qubit_names:
        raise ResultHandleError("the qubit axis is empty; no handle can be read")
    num_shots = int(_axis_values(axes["shot"]).size)
    if num_shots < 1:
        raise ResultHandleError("the shot axis is empty; no per-shot data exists")
    sweep_values = tuple(_axis_values(axes[sweep_names[0]]).tolist())
    if not sweep_values:
        raise ResultHandleError(f"the {sweep_names[0]} axis is empty")
    return SweepLayout(
        qubit_names=qubit_names,
        num_shots=num_shots,
        sweep_dim=sweep_names[0],
        sweep_values=sweep_values,
    )


def split_stream_tag(tag: str) -> Tuple[str, int]:
    """Return ``(variable, one-based qubit index)`` of a stream tag.

    ``stream_tag(prefix, branch, index)`` builds ``<prefix>_<token>_<index>``, so
    the trailing integer is the only structural part. The variable name keeps the
    whole prefix (``state_Zplus``), which is exactly what the analysis layer
    renames onto ``stateL1``.

    Args:
        tag (str): Stream tag as written by ``save_all``.

    Returns:
        Tuple[str, int]: The variable name and the one-based qubit index.

    Raises:
        ResultHandleError: If the tag does not end with a positive integer.
    """
    matched = _TAG_PATTERN.match(str(tag))
    if matched is None:
        raise ResultHandleError(
            f"stream tag {tag!r} does not end with a qubit index; tags must come "
            "from stream_tag(prefix, branch, qubit_index)"
        )
    index = int(matched.group("index"))
    if index < 1:
        raise ResultHandleError(f"stream tag {tag!r} carries qubit index {index}; indices are one-based")
    return matched.group("variable"), index


def _result_handles(job: Any) -> Any:
    """Return ``job.result_handles`` or raise.

    Args:
        job: Object standing in for a ``QmJob``.

    Returns:
        The result-handle container.

    Raises:
        ResultHandleError: If the job exposes no result handles.
    """
    handles = getattr(job, "result_handles", None)
    if handles is None:
        raise ResultHandleError("job.result_handles is None; the QUA program produced no results")
    return handles


def _available_names(handles: Any) -> Sequence[str]:
    """Return the stream names known to the handle container, if it lists them."""
    keys = getattr(handles, "keys", None)
    if not callable(keys):
        return ()
    try:
        return sorted(str(name) for name in keys())
    except TypeError:  # pragma: no cover - defensive: exotic container
        return ()


def _handle_for(handles: Any, tag: str) -> Any:
    """Return the handle of one stream tag or raise :class:`MissingHandleError`.

    Args:
        handles: ``job.result_handles``.
        tag (str): Stream tag.

    Returns:
        The single-stream handle.

    Raises:
        MissingHandleError: If the container has no handle under ``tag``.
    """
    handle = None
    getter = getattr(handles, "get", None)
    if callable(getter):
        try:
            handle = getter(tag)
        except (KeyError, AttributeError):
            handle = None
    if handle is None:
        try:
            handle = getattr(handles, tag)
        except AttributeError:
            handle = None
    if handle is None:
        available = _available_names(handles)
        raise MissingHandleError(
            f"no result handle for stream tag {tag!r}; the program saved "
            f"{list(available) if available else 'no streams'}. A missing handle means "
            "the stream was never written (wrong tag, or the branch was skipped); "
            "it is never filled with zeros here."
        )
    return handle


def _wait_for_handle(handle: Any, tag: str) -> None:
    """Block until every value of one handle has been processed.

    Args:
        handle: Single-stream result handle.
        tag (str): Stream tag, for the error message.

    Raises:
        ResultHandleError: If the stream was closed before all values arrived.
    """
    waiter = getattr(handle, "wait_for_all_values", None)
    if not callable(waiter):
        return
    completed = waiter()
    if completed is False:
        raise ResultHandleError(
            f"stream {tag!r} was closed before all values were processed (the job "
            "failed or was cancelled); the data is incomplete"
        )


def _wait_for_container(handles: Any) -> None:
    """Wait once on ``job.result_handles`` before reading any single stream.

    ``StreamsManager.wait_for_all_values()`` waits for the job to report ``Done``
    and returns ``False`` when a stream closed early. Waiting here first keeps the
    per-handle reads off a job that is still processing, which the real container
    supports but a bare handle loop would not.

    Args:
        handles: ``job.result_handles``.

    Returns:
        None

    Raises:
        ResultHandleError: If the container reports an incomplete result set.
    """
    waiter = getattr(handles, "wait_for_all_values", None)
    if not callable(waiter):
        return
    completed = waiter()
    if completed is False:
        raise ResultHandleError(
            "job.result_handles.wait_for_all_values() reported an incomplete stream "
            "(the job failed or was cancelled); refusing to assemble a partial dataset"
        )


def _as_shots_by_points(array: Any, layout: SweepLayout, tag: str) -> np.ndarray:
    """Reshape one handle's array into ``(num_shots, num_points)``.

    The real stack returns shot-major arrays with a singleton axis in the middle
    (pilot run 2: ``(100, 1, 3)`` for 100 shots and 3 points), so singleton axes
    are removed before the orientation is decided. ``(shot, point)`` and
    ``(point, shot)`` are both accepted; anything else is a hard error, never a
    silent transpose.

    Args:
        array: Value returned by ``handle.fetch_all()``.
        layout (SweepLayout): Expected axes.
        tag (str): Stream tag, for the error message.

    Returns:
        np.ndarray: Array with shape ``(num_shots, num_points)``.

    Raises:
        ShapeMismatchError: If the shape cannot be mapped onto the axes.
    """
    values = np.asarray(array)
    if values.dtype == object:
        raise ShapeMismatchError(
            f"stream {tag!r} returned a ragged/object array of shape {values.shape}; "
            "the stream processing chain is not a plain (shot, point) buffer"
        )
    original = values.shape
    while values.ndim > 2 and 1 in values.shape:
        values = np.squeeze(values, axis=values.shape.index(1))
    if values.ndim == 1:
        if values.size == layout.num_shots and layout.num_points == 1:
            values = values.reshape(layout.num_shots, 1)
        elif values.size == layout.num_points and layout.num_shots == 1:
            values = values.reshape(1, layout.num_points)
    expected = (layout.num_shots, layout.num_points)
    if values.ndim != 2:
        raise ShapeMismatchError(
            f"stream {tag!r} returned shape {original}, which is not "
            f"(shot, point) = {expected} (nor its transpose)"
        )
    if values.shape == expected:
        return values
    if values.shape == expected[::-1]:
        LOG.debug("stream %s is point-major %s; transposing to %s", tag, values.shape, expected)
        return values.T
    raise ShapeMismatchError(
        f"stream {tag!r} returned shape {original}"
        + (f" (squeezed to {values.shape})" if values.shape != original else "")
        + f"; expected (shot, point) = {expected} or its transpose "
        f"({expected[::-1]}). {layout.num_shots} shots come from the shot axis and "
        f"{layout.num_points} points from the {layout.sweep_dim} axis."
    )


def read_shot_resolved_dataset(
    job: Any,
    tags: Sequence[str],
    axes: Mapping[str, Any],
    *,
    log: Optional[Callable[[str], Any]] = None,
) -> xr.Dataset:
    """Read every stream tag of a job into a per-shot ``xr.Dataset``.

    The dataset has dims ``(qubit, shot, <sweep>)`` and one variable per stream
    tag base (``state_Zplus``, ``state_plus``, ``I_...`` ...), i.e. exactly the
    shape :func:`calibration_utils.tomography_prep.analysis.process_raw_dataset`
    and its node-B twin already accept.

    Args:
        job: Finished ``QmJob`` (or a stand-in exposing ``result_handles``).
        tags (Sequence[str]): The stream tags the node wrote, built with
            ``stream_tag(prefix, branch, qubit_index)``.
        axes (Mapping[str, Any]): ``namespace["sweep_axes"]``.
        log (Optional[Callable[[str], Any]]): Sink for informational lines, e.g.
            ``node.log``. Defaults to the module logger.

    Returns:
        xr.Dataset: Per-shot dataset with dims ``(qubit, shot, <sweep>)``.

    Raises:
        MissingHandleError: A tag has no handle.
        EmptyHandleError: A handle returned ``None``.
        ShapeMismatchError: A handle's shot count or point count does not match
            the axes.
        ResultHandleError: Any other delivery failure (bad tag, empty axes).
    """
    emit = log if callable(log) else LOG.info
    layout = describe_axes(axes)
    tags = [str(tag) for tag in tags]
    if not tags:
        raise ResultHandleError("no stream tags were requested; nothing to read")
    duplicated = sorted({tag for tag in tags if tags.count(tag) > 1})
    if duplicated:
        raise ResultHandleError(f"duplicate stream tags requested: {duplicated}")

    handles = _result_handles(job)
    _wait_for_container(handles)
    #: variable -> one-based qubit index -> (shot, point) array
    collected: Dict[str, Dict[int, np.ndarray]] = {}
    raw_shapes: Dict[str, Tuple[int, ...]] = {}
    for tag in tags:
        variable, index = split_stream_tag(tag)
        if index > len(layout.qubit_names):
            raise ResultHandleError(
                f"stream tag {tag!r} refers to qubit position {index}, but the sweep "
                f"axis lists {len(layout.qubit_names)} qubits {list(layout.qubit_names)}"
            )
        handle = _handle_for(handles, tag)
        _wait_for_handle(handle, tag)
        fetch_all = getattr(handle, "fetch_all", None)
        if not callable(fetch_all):
            raise ResultHandleError(f"result handle {tag!r} has no fetch_all(); cannot read it")
        payload = fetch_all()
        if payload is None:
            raise EmptyHandleError(
                f"result handle {tag!r} returned None: the stream never received a value"
            )
        raw_shapes[tag] = tuple(np.shape(payload))
        collected.setdefault(variable, {})[index] = _as_shots_by_points(payload, layout, tag)

    data_vars: Dict[str, xr.DataArray] = {}
    coords = {
        "qubit": list(layout.qubit_names),
        "shot": np.arange(layout.num_shots),
        layout.sweep_dim: np.asarray(layout.sweep_values),
    }
    for variable, per_qubit in collected.items():
        missing = [index for index in range(1, len(layout.qubit_names) + 1) if index not in per_qubit]
        if missing:
            raise MissingHandleError(
                f"variable {variable!r} is missing the stream tags of qubit "
                f"positions {missing}; a partially filled variable would stack a "
                "shorter qubit axis than the sweep declares"
            )
        stacked = np.stack([per_qubit[index] for index in range(1, len(layout.qubit_names) + 1)])
        # QUA discriminated states arrive as bool; netCDF rejects boolean data
        # variables (h5netcdf CompatibilityError), so they are stored as int8 --
        # the same dtype the synthetic datasets use.
        if stacked.dtype == bool:
            stacked = stacked.astype(np.int8)
        data_vars[variable] = xr.DataArray(
            stacked,
            dims=DATASET_DIMS + (layout.sweep_dim,),
            coords=coords,
        )
    dataset = xr.Dataset(data_vars)
    dataset.attrs.update(
        {
            "dims_order": list(DATASET_DIMS + (layout.sweep_dim,)),
            "num_shots": layout.num_shots,
            "num_points": layout.num_points,
            "sweep_dim": layout.sweep_dim,
            "stream_tags": list(tags),
            # netCDF attrs accept only str / Number / ndarray / list of those, so the
            # per-tag shape mapping is stored as JSON text (dict attrs raise TypeError
            # at node.save()).
            "handle_shapes": json.dumps(
                {tag: list(shape) for tag, shape in raw_shapes.items()}, sort_keys=True
            ),
            "shot_source": "job.result_handles[tag].fetch_all()",
        }
    )
    emit(
        f"[result_handles] read {len(tags)} handles -> dims {dict(dataset.sizes)}; "
        f"variables {sorted(dataset.data_vars)}; handle shapes "
        f"{sorted(set(raw_shapes.values()))}"
    )
    return dataset


def require_shot_count(dataset: xr.Dataset, num_shots: int) -> None:
    """Fail loudly when the assembled dataset does not carry ``num_shots`` shots.

    The reader already enforces this per handle; this check is the node-level
    statement of the contract, so a future change in the reader cannot quietly
    deliver a shorter shot axis into the analysis layer.

    Args:
        dataset (xr.Dataset): Dataset returned by :func:`read_shot_resolved_dataset`.
        num_shots (int): Shots requested by the node parameters.

    Returns:
        None

    Raises:
        ShapeMismatchError: If the ``shot`` dimension is absent or differs.
    """
    if "shot" not in dataset.dims:
        raise ShapeMismatchError(
            f"raw dataset has dims {dict(dataset.sizes)}; the shot dimension is missing"
        )
    actual = int(dataset.sizes["shot"])
    if actual != int(num_shots):
        raise ShapeMismatchError(
            f"raw dataset carries {actual} shots but num_shots = {num_shots}; the "
            "per-shot axis would be silently truncated or padded"
        )


def degenerate_blocks(dataset: xr.Dataset) -> Dict[str, Tuple[str, ...]]:
    """Report constant blocks, i.e. streams that delivered no distribution.

    A 0/1 readout over a hundred shots and several points is never constant, and
    neither is an I/Q sample: a constant block means the handle arrived empty or
    the wrong stream was read. The analysis layer already fails such a qubit; this
    function is what lets the acquisition log name it while the raw data is still
    in hand.

    Args:
        dataset (xr.Dataset): Dataset returned by :func:`read_shot_resolved_dataset`.

    Returns:
        Dict[str, Tuple[str, ...]]: Variable name -> qubits whose block is
        constant everywhere (empty tuple when the block looks physical).
    """
    qubits = [str(name) for name in dataset.qubit.values]
    out: Dict[str, Tuple[str, ...]] = {}
    for variable in dataset.data_vars:
        data = dataset[variable]
        if "shot" not in data.dims:
            continue
        bad = []
        for qubit in qubits:
            values = np.asarray(data.sel(qubit=qubit).values, dtype=float)
            if values.size and np.all(values == values.ravel()[0]):
                bad.append(qubit)
        out[str(variable)] = tuple(bad)
    return out


def format_degenerate_report(report: Mapping[str, Sequence[str]]) -> str:
    """Return a one-line, human readable summary of :func:`degenerate_blocks`.

    Args:
        report: Output of :func:`degenerate_blocks`.

    Returns:
        str: ``""`` when every block looks physical, otherwise one clause per
        offending variable.
    """
    clauses = [
        f"{variable}: {list(qubits)}"
        for variable, qubits in report.items()
        if qubits
    ]
    if not clauses:
        return ""
    return (
        "constant per-shot blocks (a missing or dead stream, never a physical "
        "result): " + "; ".join(clauses)
    )


__all__ = [
    "DATASET_DIMS",
    "EmptyHandleError",
    "MissingHandleError",
    "ResultHandleError",
    "ShapeMismatchError",
    "SweepLayout",
    "degenerate_blocks",
    "describe_axes",
    "format_degenerate_report",
    "read_shot_resolved_dataset",
    "require_shot_count",
    "split_stream_tag",
]
