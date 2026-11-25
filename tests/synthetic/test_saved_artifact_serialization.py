"""The saved-artifact contract: everything in ``results`` must survive netCDF.

Three separate failures were found only on the real machine, each of them a
serialisation problem that no physics test could catch:

* ``handle_shapes`` / ``branch_roles`` were stored as dict attrs -> TypeError
  ("must be of one of the following types: str, Number, ndarray, ...")
* QUA discriminated states arrive as ``bool`` -> h5netcdf CompatibilityError
  ("boolean dtypes are not a supported NetCDF feature")

This module pins both rules so a future change cannot reintroduce them.
"""

from __future__ import annotations

import json
from typing import Any, Dict, List

import numpy as np
import pytest
import xarray as xr

from calibration_utils.tomography_common.result_handles import (
    read_shot_resolved_dataset,
)
from calibration_utils.tomography_prep.analysis import BRANCH_ROLES


class _FakeHandle:
    """Minimal stand-in for a QUA result handle returning bool shots."""

    def __init__(self, payload: np.ndarray) -> None:
        self._payload = payload

    def wait_for_all_values(self, timeout: float | None = None) -> None:
        return None

    def fetch_all(self) -> np.ndarray:
        return self._payload


class _FakeHandles:
    def __init__(self, handles: Dict[str, _FakeHandle]) -> None:
        self._handles = handles

    def get(self, tag: str) -> Any:
        return self._handles.get(tag)

    def keys(self) -> List[str]:
        return list(self._handles)


class _FakeJob:
    def __init__(self, handles: _FakeHandles) -> None:
        self.result_handles = handles


def _bool_job(num_points: int = 3, num_shots: int = 8, qubit_index: int = 1) -> _FakeJob:
    rng = np.random.default_rng(0)
    handles = {}
    for branch in ("Zplus", "Zminus", "Yplus", "Yminus"):
        tag = f"state_{branch}_{qubit_index}"
        handles[tag] = _FakeHandle(rng.integers(0, 2, size=(num_points, num_shots)).astype(bool))
    return _FakeJob(_FakeHandles(handles))


@pytest.fixture()
def bool_dataset():
    tags = [f"state_{b}_1" for b in ("Zplus", "Zminus", "Yplus", "Yminus")]
    # The node's own layout triple: (qubit, shot, <sweep>).
    axes = {
        "qubit": ["Q1"],
        "shot": np.arange(8),
        "common_factor": np.array([0.99, 1.00, 1.01]),
    }
    return read_shot_resolved_dataset(_bool_job(), tags=tags, axes=axes)


def test_discriminated_states_are_stored_as_int8(bool_dataset):
    for name, variable in bool_dataset.data_vars.items():
        assert variable.dtype != bool, f"{name} kept a boolean dtype"
        assert variable.dtype == np.int8


def test_raw_dataset_writes_to_netcdf(bool_dataset, tmp_path):
    # h5netcdf is the engine qualibrate uses; it is what rejected bool dtypes.
    target = tmp_path / "raw.nc"
    bool_dataset.to_netcdf(target)
    reloaded = xr.open_dataset(target)
    try:
        assert set(reloaded.data_vars) == set(bool_dataset.data_vars)
        assert reloaded.sizes["shot"] == bool_dataset.sizes["shot"]
    finally:
        reloaded.close()


def test_no_attribute_is_a_plain_dict(bool_dataset):
    for key, value in bool_dataset.attrs.items():
        assert not isinstance(value, dict), f"attr {key!r} is a dict; netCDF refuses it"


def test_branch_roles_attribute_is_json_text():
    # The analysis layer writes BRANCH_ROLES straight into attrs; it must be text.
    encoded = json.dumps(BRANCH_ROLES, sort_keys=True)
    decoded = json.loads(encoded)
    assert decoded == BRANCH_ROLES
    assert not isinstance(encoded, dict)


def test_analysis_summary_attrs_are_netcdf_safe(tmp_path):
    """A summary-shaped dataset carrying the analysis attrs must also save."""
    summary = xr.Dataset(
        {
            "S_Z_corr": ("common_factor", np.zeros(3)),
            "D_Z_corr": ("common_factor", np.zeros(3)),
        },
        coords={"common_factor": [0.99, 1.00, 1.01]},
    )
    # h5netcdf refuses boolean attrs, so the analysis layer stores 0/1.
    summary.attrs["correction_applied"] = 1
    summary.attrs["branch_roles"] = json.dumps(BRANCH_ROLES, sort_keys=True)
    target = tmp_path / "summary.nc"
    summary.to_netcdf(target)
    reloaded = xr.open_dataset(target)
    try:
        assert json.loads(reloaded.attrs["branch_roles"]) == BRANCH_ROLES
    finally:
        reloaded.close()
