"""Adapter that runs stream tags through the real ``XarrayDataFetcher``.

Shared by the synthetic tests so that the tag rules live in one place: the
grouping pattern is read out of the installed ``qualibration_libs`` source, never
copied into a test. The fake job only provides what the fetcher touches
(``result_handles``, ``wait_for_values``, ``is_processing``, ``fetch_results``).

No hardware, no QOP, no Quam state.
"""

from __future__ import annotations

import inspect
import re

import xarray as xr


class _FakeHandle:
    """Stand-in for one result handle (``wait_for_values`` / ``is_processing``)."""

    def __init__(self, data):
        self._data = data

    def wait_for_values(self, number_of_values: int):
        """Return immediately: the fake job is already finished."""
        return None

    def is_processing(self) -> bool:
        """Return False: acquisition is over."""
        return False


class _FakeResultHandles:
    """Stand-in for ``job.result_handles``: names, handles and ``fetch_results``."""

    def __init__(self, arrays):
        self._arrays = dict(arrays)

    def keys(self):
        """Return the stream names of the fake job."""
        return list(self._arrays)

    def get(self, name: str) -> _FakeHandle:
        """Return the handle of one stream."""
        return _FakeHandle(self._arrays[name])

    def __getattr__(self, name: str) -> _FakeHandle:
        """Support ``hasattr(result_handles, stream_name)`` as ``fetching_tool`` does."""
        try:
            return _FakeHandle(self._arrays[name])
        except KeyError as exc:
            raise AttributeError(name) from exc

    def is_processing(self) -> bool:
        """Return False: nothing is left to process."""
        return False

    def fetch_results(self, wait_until_done: bool = False, stream_names=None):
        """Return the stored arrays for the requested streams."""
        names = list(stream_names) if stream_names is not None else list(self._arrays)
        return {name: self._arrays[name] for name in names}


class _FakeJob:
    """Stand-in for a ``QmJob`` with finished result handles."""

    def __init__(self, arrays):
        self.result_handles = _FakeResultHandles(arrays)


def grouping_pattern() -> str:
    """Return the grouping regex literally used by ``XarrayDataFetcher``.

    The pattern is a literal inside ``_update_qubit_data_arrays`` rather than a
    module constant, so it is read from the installed source. A copy of the regex
    in a test would only prove that the copy matches itself.

    Returns:
        str: The regex source used by the fetcher to group qubit-stacked handles.
    """
    from qualibration_libs.data.fetcher import XarrayDataFetcher

    source = inspect.getsource(XarrayDataFetcher._update_qubit_data_arrays)
    match = re.search(r're\.match\(r"([^"]+)"', source)
    assert match is not None, (
        "the grouping regex is no longer a literal in _update_qubit_data_arrays; "
        "re-derive the tests against the installed fetcher"
    )
    return match.group(1)


def fetch(arrays, axes) -> xr.Dataset:
    """Run ``arrays`` through the real ``XarrayDataFetcher``.

    Args:
        arrays: Mapping stream name -> ndarray, as ``save_all`` would return.
        axes: Sweep axes exactly as the node builds them.

    Returns:
        xr.Dataset: The last dataset yielded by the fetcher.
    """
    from qualibration_libs.data.fetcher import XarrayDataFetcher

    dataset = None
    for dataset in XarrayDataFetcher(_FakeJob(arrays), axes):
        pass
    assert dataset is not None, "the fetcher yielded no dataset"
    return dataset


def fake_job(arrays):
    """Return a fake QmJob whose result handles hold ``arrays``.

    Args:
        arrays: Mapping stream name -> ndarray.

    Returns:
        _FakeJob: Stand-in for ``QmJob`` with finished handles.
    """
    return _FakeJob(arrays)



def sweep_axes(qubit_names, n_shots: int, sweep_name: str, sweep_values):
    """Return the sweep axes of a tomography node.

    Args:
        qubit_names: Qubit names in acquisition order.
        n_shots: Shots per point.
        sweep_name: ``common_factor`` (node A) or ``amplitude_factor`` (node B).
        sweep_values: Sweep points.

    Returns:
        dict: Axes as ``create_qua_program`` builds them.
    """
    return {
        "qubit": xr.DataArray(list(qubit_names)),
        "shot": xr.DataArray(range(n_shots), attrs={"long_name": "shot index"}),
        sweep_name: xr.DataArray(list(sweep_values), attrs={"long_name": sweep_name}),
    }


__all__ = ["fetch", "grouping_pattern", "sweep_axes"]
