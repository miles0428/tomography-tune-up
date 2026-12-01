"""Analysis chain for ``20_tomography_prep`` (node A).

Frozen physics, quoted from BLUEPRINT.md section 2 (do not re-derive here):

    |psi_1> = R_y(pi/2 + delta_y)|0>                       (1)
    |psi_2> = R_y(pi/2 + delta_y) R_x(pi + delta_x)|0>      (2)
    L1 = <Z>_1 = -sin(delta_y)                              (3)
    L2 = <Z>_2 = +sin(delta_y) cos(delta_x)                 (4)
    L3 = <Y>_1 = 0                                          (5)
    L4 = <Y>_2 = +sin(delta_x)                              (6)
    D_Z = L1 - L2 = -sin(delta_y) (1 + cos(delta_x))        (10)
    dD_Z/dc = -(pi/2)(1 + eps_y)(1 + cos(delta_x))          (11)

The node scans ``c`` (prep amplitude factor) and takes the zero of ``D_Z``,
which is the only target of this node. ``L4`` (hence ``delta_x``) and ``L3``
are acceptance lines.

The module never imports ``qm`` / ``quam``: the raw dataset is a plain xarray
object, so the whole chain is testable without a chip state.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Any, Dict, Mapping, Tuple

import numpy as np
import xarray as xr

from calibration_utils.tomography_common.expectation import (
    ConfusionMatrixError,
    _correct_p,
    d_max_from_confusion,
    readout_fidelity,
)

#: The four measured lines, in acquisition order.
BRANCHES: Tuple[str, ...] = ("L1", "L2", "L3", "L4")
#: Human readable role of each line.
BRANCH_ROLES: Dict[str, str] = {
    "L1": "<Z> of R_y(pi/2+d_y)|0>",
    "L2": "<Z> of R_y(pi/2+d_y)R_x(pi+d_x)|0>",
    "L3": "<Y> of R_y(pi/2+d_y)|0> (control line, identically 0)",
    "L4": "<Y> of R_y(pi/2+d_y)R_x(pi+d_x)|0> (acceptance: sin d_x)",
}
#: Letters-only stream-token per branch. The tokens are frozen: saved results,
#: the analysis renames and the synthetic tests all address the four lines by
#: these names. The letters-only rule itself was a requirement of
#: ``XarrayDataFetcher``'s grouping regex (``([a-zA-Z_]+?(?:_(c|t)+)?)(\d+)$``);
#: since PHY763-FIX-06 the nodes read ``job.result_handles`` directly, so the
#: rule is kept only because a digit token would now make ``state_L1_1``
#: indistinguishable from a ``state_L`` tag of qubit 1 in a human log. The tokens
#: also avoid the ``plus``/``minus`` words used by node B so that the two nodes
#: can never share a variable name.
BRANCH_STREAM_TAGS: Dict[str, str] = {
    "L1": "Zplus",
    "L2": "Zminus",
    "L3": "Yplus",
    "L4": "Yminus",
}


def stream_tag(prefix: str, branch: str, qubit_index: int) -> str:
    """Return the QUA stream tag of one line of one qubit.

    Args:
        prefix (str): ``state``, ``I`` or ``Q``.
        branch (str): One of :data:`BRANCHES`.
        qubit_index (int): One-based qubit position in the batch.

    Returns:
        str: A tag of the form ``state_Zplus_1``; the trailing integer is the
        one-based qubit index, and the base (``state_Zplus``) is the variable
        name :func:`process_raw_dataset` receives from the result-handle reader.
    """
    return f"{prefix}_{BRANCH_STREAM_TAGS[branch]}_{qubit_index}"


@dataclass
class PrepFitParameters:
    """Fit results for one qubit (field names are part of the interface)."""

    opt_common_factor: float = np.nan
    opt_common_factor_err: float = np.nan
    sum_at_opt: float = np.nan
    sum_slope: float = np.nan
    sum_at_opt_err: float = np.nan
    diff_at_opt: float = np.nan
    diff_slope: float = np.nan
    diff_at_opt_err: float = np.nan
    diff_chi2_red: float = np.nan
    x180_deviation_rad: float = np.nan
    x180_deviation_err: float = np.nan
    control_line_at_opt: float = np.nan
    control_line_err: float = np.nan
    sum_raw_offset: float = np.nan
    sum_raw_offset_mean: float = np.nan
    sum_raw_offset_mean_err: float = np.nan
    sum_raw_offset_expected: float = np.nan
    sum_raw_offset_residual: float = np.nan
    """``sum_raw_offset_mean - sum_raw_offset_expected`` (zero when the readout
    asymmetry is the one the confusion matrix predicts)."""
    sum_raw_offset_sigmas: float = np.nan
    """The same residual expressed in units of ``sum_raw_offset_mean_err``."""
    sum_corr_offset_mean: float = np.nan
    """Sweep mean of the corrected ``S_Z``: zero only if the correction removed
    the additive readout offset; a wrong correction numerator leaves
    ``-2 (e_g - g_e) / (e_e - g_e)`` here."""
    sum_corr_offset_mean_err: float = np.nan
    """Scan-only standard error of :attr:`sum_corr_offset_mean` (shot noise over
    the sweep)."""
    sum_sigma_confusion: float = np.nan
    """Standard deviation the confusion matrix alone puts on
    :attr:`sum_corr_offset_mean`, from the binomial error of its two rows."""
    sum_sigma_total: float = np.nan
    """``hypot(sum_corr_offset_mean_err, sum_sigma_confusion)``: the error the gate
    must use, because the correction inherits the matrix noise."""
    sum_gate_bound: float = np.nan
    """The bound the S_Z gate actually applied:
    ``min(hard_cap, max(nominal, sigmas * sum_sigma_total))``."""
    sum_offset_sigma_expected: float = np.nan
    """Standard deviation of the prediction ``2(e_g - g_e)``."""
    sum_offset_sigma_total: float = np.nan
    """Combined sigma of the residual ``measured - 2(e_g - g_e)``: scan plus the
    prediction's own matrix error."""
    degenerate_branches: str = ""
    """Comma separated branches whose per-shot data is identical in every shot
    and every sweep point (the fetcher fills a missing handle with zeros, so an
    all-zero state is a data-delivery failure, never a physical result)."""
    readout_fidelity: float = np.nan
    confusion_contrast: float = np.nan
    d_max: float = np.nan
    n_shots: int = 0
    amplitude_before: float = np.nan
    amplitude_after: float = np.nan
    status: str = "failed"
    success: bool = False
    failure_reason: str = ""


# --------------------------------------------------------------------------- #
# raw -> summary
# --------------------------------------------------------------------------- #
def _rename_qubit_stacked(ds: xr.Dataset) -> xr.Dataset:
    """Undo the ``X_<index>`` / ``X_`` names produced by ``XarrayDataFetcher``.

    ``XarrayDataFetcher`` stacks per-qubit result handles along a ``qubit``
    dimension and leaves a trailing underscore on the grouped name. Renaming it
    away keeps the analysis independent of the fetch details.

    Args:
        ds: Raw dataset as returned by the data fetcher.

    Returns:
        xr.Dataset: Dataset with canonical variable names.
    """
    renames = {name: name[:-1] for name in ds.data_vars if name.endswith("_")}
    if renames:
        ds = ds.rename(renames)
    return ds


def _canonical_branch_names(ds: xr.Dataset) -> xr.Dataset:
    """Map the fetched ``state_<token>`` variables onto ``stateL1`` .. ``stateL4``.

    The QUA stream tags carry the letters-only token (:data:`BRANCH_STREAM_TAGS`)
    because the fetcher grouping regex rejects digits in the base segment. The
    analysis keys stay the internal line names ``L1`` .. ``L4``, so the rename
    happens once, here, instead of being spread over the fit code.

    Args:
        ds: Dataset from ``XarrayDataFetcher`` with the trailing underscore of
            the grouped names already removed.

    Returns:
        xr.Dataset: Dataset whose branch variables use the internal line names.
    """
    renames = {}
    for branch, token in BRANCH_STREAM_TAGS.items():
        fetched = f"state_{token}"
        canonical = f"state{branch}"
        if fetched in ds.data_vars and canonical not in ds.data_vars:
            renames[fetched] = canonical
    if renames:
        ds = ds.rename(renames)
    return ds


def _expectations(
    ds: xr.Dataset, confusion: Mapping[str, Tuple[float, float, float, float]]
) -> xr.Dataset:
    """Add per-branch ``p1``, ``E_raw`` and ``E_corr`` to the summary dataset.

    Args:
        ds: Dataset with ``stateL1..stateL4`` (dims ``qubit``, ``shot``,
            ``common_factor``).
        confusion: Mapping qubit name -> ``(g_g, g_e, e_g, e_e)``. Missing
            entries fall back to an ideal readout and are flagged by the caller.

    Returns:
        xr.Dataset: The summary dataset with extra data variables.
    """
    out = ds.drop_vars([f"state{b}" for b in BRANCHES if f"state{b}" in ds], errors="ignore")
    qubits = [str(q) for q in ds.qubit.values]
    n_shots = int(ds.sizes.get("shot", 0))
    for branch in BRANCHES:
        state = ds[f"state{branch}"]
        p1 = state.mean("shot") if "shot" in state.dims else state
        p1.name = f"p1_{branch}"
        out[f"p1_{branch}"] = p1
        out[f"E_raw_{branch}"] = 1.0 - 2.0 * p1
        corrected = []
        for q in qubits:
            p = np.asarray(p1.sel(qubit=q).values, dtype=float)
            if q in confusion and confusion[q] is not None:
                g_g, g_e, e_g, e_e = confusion[q]
                corrected.append(1.0 - 2.0 * _correct_p(p, g_g, g_e, e_g, e_e))
            else:
                corrected.append(1.0 - 2.0 * p)
        other_dims = [dim for dim in p1.dims if dim != "qubit"]
        coords = {"qubit": ds.qubit.values}
        for dim in other_dims:
            coords[dim] = p1[dim].values
        out[f"E_corr_{branch}"] = xr.DataArray(
            np.stack(corrected), dims=("qubit", *other_dims), coords=coords
        )
    out["n_shots"] = xr.DataArray(n_shots)
    return out


def _degenerate_branches(
    ds: xr.Dataset, qubits: list[str]
) -> Dict[str, Tuple[str, ...]]:
    """Return the branches whose per-shot data is constant for each qubit.

    ``XarrayDataFetcher`` fills a missing result handle with zeros instead of
    NaN, so a qubit whose handle never arrived looks like a perfect ``|g>``
    (``p1 = 0``, ``E = +1``) and would be fitted like real data. A 0/1 readout
    is never constant over 500 shots and 41 points, so "every value equal" is a
    data-delivery failure, not a physical distribution.

    Args:
        ds: Dataset with ``stateL1..stateL4`` and dims ``qubit``, ``shot``,
            ``common_factor``.
        qubits (list[str]): Qubit names to check.

    Returns:
        Dict[str, Tuple[str, ...]]: qubit name -> branches that are constant
        (empty tuple when the qubit looks healthy).
    """
    out: Dict[str, Tuple[str, ...]] = {}
    for qubit in qubits:
        bad = []
        for branch in BRANCHES:
            state = ds[f"state{branch}"].sel(qubit=qubit)
            if "shot" not in state.dims:
                continue
            values = np.asarray(state.values, dtype=float)
            if values.size and np.all(values == values.ravel()[0]):
                bad.append(branch)
        out[qubit] = tuple(bad)
    return out


def process_raw_dataset(
    ds_raw: xr.Dataset,
    params: Any,
    confusion: Mapping[str, Tuple[float, float, float, float]],
) -> xr.Dataset:
    """Reduce per-shot shots to per-point expectation values.

    Args:
        ds_raw: Dataset with dims ``qubit``, ``shot``, ``common_factor`` and
            the branch variables ``state_Zplus`` .. ``state_Yminus`` as fetched
            from the stream tags, or the already canonical ``stateL1`` ..
            ``stateL4`` (0/1 per shot).
        params: Any object exposing ``use_confusion_correction``.
        confusion: Mapping qubit name -> ``(g_g, g_e, e_g, e_e)``.

    Returns:
        xr.Dataset: Summary with dims ``qubit``, ``common_factor`` and the
        variables ``p1_<branch>``, ``E_raw_<branch>``, ``E_corr_<branch>``,
        ``S_Z_raw``, ``S_Z_corr``, ``D_Z_raw``, ``D_Z_corr``, ``n_shots``.

    Raises:
        KeyError: If a required ``stateL*`` variable is missing.
    """
    ds = _canonical_branch_names(_rename_qubit_stacked(ds_raw))
    missing = [f"state{b}" for b in BRANCHES if f"state{b}" not in ds]
    if missing:
        raise KeyError(
            f"raw dataset is missing {missing}; got {sorted(ds.data_vars)} "
            f"(QUA stream tags must be built with stream_tag(), e.g. "
            f"'{stream_tag('state', 'L1', 1)}')"
        )
    summary = _expectations(ds, confusion if params.use_confusion_correction else {})

    qubit_names = [str(q) for q in ds.qubit.values]
    degenerate = _degenerate_branches(ds, qubit_names)
    for branch in BRANCHES:
        summary[f"degenerate_{branch}"] = xr.DataArray(
            [branch in degenerate[q] for q in qubit_names],
            dims=("qubit",),
            coords={"qubit": ds.qubit.values},
        )

    for suffix, key in (("raw", "E_raw"), ("corr", "E_corr")):
        summary[f"S_Z_{suffix}"] = summary[f"{key}_L1"] + summary[f"{key}_L2"]
        summary[f"D_Z_{suffix}"] = summary[f"{key}_L1"] - summary[f"{key}_L2"]
    # h5netcdf refuses boolean attrs; 0/1 keeps the value machine-readable.
    summary.attrs["correction_applied"] = int(bool(params.use_confusion_correction))
    # netCDF attrs cannot hold a dict; JSON text keeps the mapping readable.
    summary.attrs["branch_roles"] = json.dumps(BRANCH_ROLES, sort_keys=True)
    return summary


# --------------------------------------------------------------------------- #
# summary -> fit
# --------------------------------------------------------------------------- #
def _weighted_linear_fit(
    x: np.ndarray, y: np.ndarray, sigma: np.ndarray
) -> Tuple[float, float, np.ndarray, float, float]:
    """Weighted least squares ``y = b0 + b1 (x - x_center)`` at ``x_center = mean(x)``.

    Centering is not cosmetic: with ``x`` around 1 the intercept and the slope are
    almost perfectly anti-correlated, and the un-centred covariance gives a
    numerically meaningless zero-crossing error. In the centred basis the two
    parameters are orthogonal, so both the zero and its variance are stable.

    Args:
        x: Abscissa.
        y: Ordinate.
        sigma: Standard deviation of each ``y``.

    Returns:
        Tuple[float, float, np.ndarray, float, float]: ``(b0, b1, covariance(2x2),
        chi2, x_center)`` with ``b0`` the value of the line at ``x_center``.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x_center = float(np.mean(x))
    shifted = x - x_center
    w = 1.0 / np.asarray(sigma, dtype=float) ** 2
    design = np.vstack([np.ones_like(shifted), shifted]).T
    cov = np.linalg.inv(design.T @ (design * w[:, None]))
    beta = cov @ (design.T @ (w * y))
    resid = y - design @ beta
    chi2 = float(np.sum(w * resid**2))
    return float(beta[0]), float(beta[1]), cov, chi2, x_center


def _value_at(
    x0: float, b0: float, b1: float, cov: np.ndarray, x_center: float
) -> Tuple[float, float]:
    """Return the fitted value at ``x0`` and its standard error.

    Args:
        x0: Abscissa where the line is evaluated.
        b0: Value of the line at ``x_center``.
        b1: Slope.
        cov: 2x2 covariance of ``(b0, b1)`` in the centred basis.
        x_center: Center used by :func:`_weighted_linear_fit`.

    Returns:
        Tuple[float, float]: ``(y(x0), sigma_y(x0))``.
    """
    design = np.array([1.0, x0 - x_center])
    value = float(b0 + b1 * (x0 - x_center))
    var = float(design @ cov @ design)
    return value, float(np.sqrt(max(var, 0.0)))


def _zero_crossing(
    b0: float, b1: float, cov: np.ndarray, x_center: float
) -> Tuple[float, float]:
    """Return the zero of a weighted line and its standard error.

    Args:
        b0: Value of the line at ``x_center``.
        b1: Slope.
        cov: 2x2 covariance of ``(b0, b1)`` in the centred basis (C01 ~ 0).
        x_center: Center used by :func:`_weighted_linear_fit`.

    Returns:
        Tuple[float, float]: ``(x_zero, sigma_x_zero)``; ``sigma`` is NaN when
        the slope is numerically zero.
    """
    if abs(b1) < 1e-12:
        return float("nan"), float("nan")
    x0 = x_center - b0 / b1
    var = cov[0, 0] / b1**2 + b0**2 * cov[1, 1] / b1**4
    return float(x0), float(np.sqrt(max(var, 0.0)))


def _sigma_of_difference(p_a: np.ndarray, p_b: np.ndarray, n_shots: int) -> np.ndarray:
    """Binomial sigma of ``E_a - E_b`` for two independent shot sets.

    Args:
        p_a: ``P(read e)`` of the first line.
        p_b: ``P(read e)`` of the second line.
        n_shots: Shots per point per line.

    Returns:
        np.ndarray: ``sqrt(sigma_a^2 + sigma_b^2)`` with ``sigma = 2 sqrt(p(1-p)/N)``.
    """

    def sigma(p):
        p = np.clip(np.asarray(p, dtype=float), 0.0, 1.0)
        return 2.0 * np.sqrt(np.clip(p * (1.0 - p), 0.0, None) / max(n_shots, 1))

    return np.sqrt(sigma(p_a) ** 2 + sigma(p_b) ** 2)


def _binomial_sigma(p: float, n_shots: int) -> float:
    """Return ``sqrt(p (1 - p) / N)``, the sigma of a binomial fraction.

    Args:
        p: Measured fraction.
        n_shots: Shots that produced it.

    Returns:
        float: Standard deviation of the fraction (0 when ``N`` is 0).
    """
    p = float(np.clip(p, 0.0, 1.0))
    n = max(int(n_shots), 1)
    return float(np.sqrt(max(p * (1.0 - p), 0.0) / n))


def confusion_sigma_of_raw_offset(g_e: float, e_g: float, n_shots: int) -> float:
    """Return the sigma of the prediction ``2 (e_g - g_e)``.

    ``g_e`` (prepared g, read e) and ``e_g`` (prepared e, read g) come from two
    independent shot sets of ``n_shots`` shots each, so their binomial errors add
    in quadrature. The other two matrix entries are the complements of these two
    (a row of a confusion matrix sums to one), so they carry no independent
    error and the prediction has exactly this variance.

    Args:
        g_e: False positive rate ``P(read e | prepared g)``.
        e_g: False negative rate ``P(read g | prepared e)``.
        n_shots: Shots of the confusion-matrix run per prepared state.

    Returns:
        float: ``2 sqrt(sigma(g_e)^2 + sigma(e_g)^2)``.
    """
    sigma_g = _binomial_sigma(g_e, n_shots)
    sigma_e = _binomial_sigma(e_g, n_shots)
    return float(2.0 * np.sqrt(sigma_g**2 + sigma_e**2))


def confusion_sigma_of_corrected_sum(
    p_sum: float, g_e: float, e_g: float, e_e: float, n_shots: int
) -> float:
    """Return the sigma the confusion matrix puts on the corrected ``S_Z`` mean.

    The corrected sum is ``S_Z = 2 - 2 (p_sum - 2 g_e) / (e_e - g_e)``, with
    ``p_sum`` the sweep mean of ``P(read e)`` of the two lines. Both matrix
    entries enter the NUMERATOR (``g_e``) and the DENOMINATOR (``e_e - g_e``), so
    the correction amplifies their noise instead of averaging it away: on the
    archived Q2 matrix (0.933/0.067/0.059/0.941 at 1000 shots) this term is
    0.0249, i.e. 2.6x the scan error of 0.0097. Omitting it is what made a 2.6
    sigma residual look like 6.4 sigma.

    The two independent random variables are the two rows (``g_e`` and ``e_g``;
    each row is one binomial and its other entry is the complement), so the
    derivatives below include the denominator's dependence on both.

    Args:
        p_sum: Sweep mean of ``P(read e, line 1) + P(read e, line 2)``.
        g_e: False positive rate ``P(read e | prepared g)``.
        e_g: False negative rate ``P(read g | prepared e)``.
        e_e: True positive rate ``P(read e | prepared e)``; the denominator is
            ``e_e - g_e`` as measured, so a matrix that is not exactly
            row-normalised is handled the same way.
        n_shots: Shots of the confusion-matrix run per prepared state.

    Returns:
        float: Standard deviation of ``S_Z_corr`` induced by the matrix alone.
    """
    delta = float(e_e) - float(g_e)
    if abs(delta) < 1e-12:
        return float("nan")
    u = float(p_sum) - 2.0 * float(g_e)
    # dS/dg_e and dS/de_g with delta = e_e - g_e, e_e = 1 - e_g (row normalised):
    # changing g_e also moves the denominator, which is the dominant effect.
    d_g = 2.0 * (2.0 * delta - u) / delta**2
    d_e = -2.0 * u / delta**2
    sigma_g = _binomial_sigma(g_e, n_shots)
    sigma_e = _binomial_sigma(e_g, n_shots)
    return float(np.sqrt((d_g * sigma_g) ** 2 + (d_e * sigma_e) ** 2))


def sum_gate_bound(
    nominal: float, hard_cap: float, sigmas: float, sigma_total: float
) -> float:
    """Return the bound used by an ``S_Z`` acceptance gate.

    The gate is ``max(nominal, sigmas * sigma_total)`` capped by ``hard_cap``:

    * the ``sigmas * sigma_total`` term is the measurement: a gate below 3 sigma
      fails a perfect qubit about 0.3% of the time per sigma shortfall (the old
      fixed 0.05 was only 2.0 sigma on the archived matrix, i.e. ~4.5% false
      failures);
    * ``nominal`` keeps the physics floor when the statistics are very good, so a
      high-shot run does not start accepting offsets that are physically
      impossible;
    * ``hard_cap`` stops a large sigma from turning the gate off: without it a
      noisy matrix (a few hundred shots, poor contrast) would excuse any offset.

    Args:
        nominal: Fixed physics floor of the gate.
        hard_cap: Absolute ceiling of the gate, whatever the sigma is.
        sigmas: Number of combined sigmas the gate allows.
        sigma_total: Combined standard deviation of the tested quantity.

    Returns:
        float: The bound, guaranteed not to exceed ``hard_cap``.
    """
    sigma_total = float(sigma_total) if np.isfinite(sigma_total) else 0.0
    allowed = max(float(nominal), float(sigmas) * max(sigma_total, 0.0))
    return float(min(float(hard_cap), allowed))


def fit_raw_data(
    ds_summary: xr.Dataset, params: Any
) -> Tuple[xr.Dataset, Dict[str, PrepFitParameters]]:
    """Fit ``D_Z(c)`` and report the acceptance lines at ``c*``.

    Args:
        ds_summary: Output of :func:`process_raw_dataset`.
        params: Any object exposing ``min_abs_slope``, ``max_abs_slope``,
            ``max_abs_sum_at_opt``, ``success_tolerance_in_common_factor``,
            ``max_abs_x180_deviation`` and ``max_abs_control_line``.

    Returns:
        Tuple[xr.Dataset, Dict[str, PrepFitParameters]]: The input dataset
        annotated with the fitted curves, and one ``PrepFitParameters`` per
        qubit keyed by qubit name.
    """
    factors = np.asarray(ds_summary.common_factor.values, dtype=float)
    n_shots = int(ds_summary.n_shots.values)
    key = "corr" if bool(ds_summary.attrs.get("correction_applied", True)) else "raw"
    fitted: Dict[str, PrepFitParameters] = {}
    curves: Dict[str, np.ndarray] = {}

    for qubit in [str(q) for q in ds_summary.qubit.values]:
        sub = ds_summary.sel(qubit=qubit)
        result = PrepFitParameters(n_shots=n_shots)

        degenerate = [
            branch
            for branch in BRANCHES
            if f"degenerate_{branch}" in sub and bool(sub[f"degenerate_{branch}"].values)
        ]
        if degenerate:
            # A constant 0/1 series is a delivery failure (missing handle filled
            # with zeros), not a distribution: fitting it would manufacture a
            # beautiful c* out of nothing.
            result.degenerate_branches = ",".join(degenerate)
            curves[qubit] = np.full(len(factors), np.nan)
            fitted[qubit] = result
            continue

        d_z = np.asarray(sub[f"D_Z_{key}"].values, dtype=float)
        s_z = np.asarray(sub[f"S_Z_{key}"].values, dtype=float)
        l3 = np.asarray(sub[f"E_{key}_L3"].values, dtype=float)
        l4 = np.asarray(sub[f"E_{key}_L4"].values, dtype=float)
        p1, p2 = sub["p1_L1"].values, sub["p1_L2"].values

        sigma_d = _sigma_of_difference(p1, p2, n_shots)
        b0, b1, cov, chi2, x_center = _weighted_linear_fit(factors, d_z, sigma_d)
        c_star, c_err = _zero_crossing(b0, b1, cov, x_center)
        result.diff_slope = b1
        result.diff_at_opt, result.diff_at_opt_err = _value_at(c_star, b0, b1, cov, x_center)
        result.diff_chi2_red = chi2 / max(len(factors) - 2, 1)
        result.opt_common_factor = c_star
        result.opt_common_factor_err = c_err

        # S_Z acceptance. The value at c* is READ from the data at the grid point
        # nearest c*, never extrapolated: S_Z and D_Z are both proportional to
        # sin(delta_y(c)), so any straight-line extrapolation of S_Z to the D_Z
        # zero is identically zero and would accept every readout asymmetry.
        s0, s1, s_cov, _, s_center = _weighted_linear_fit(factors, s_z, sigma_d)
        result.sum_slope = s1
        opt_index = (
            int(np.argmin(np.abs(factors - c_star))) if np.isfinite(c_star) else 0
        )
        result.sum_at_opt = float(s_z[opt_index])
        result.sum_at_opt_err = float(sigma_d[opt_index])
        result.sum_corr_offset_mean = float(np.mean(s_z))
        result.sum_corr_offset_mean_err = float(
            np.sqrt(np.mean(sigma_d**2)) / np.sqrt(max(len(factors), 1))
        )

        # L4 -> delta_x (acceptance only), L3 -> control line
        l4_fit = _weighted_linear_fit(factors, l4, np.full_like(l4, 2.0 / np.sqrt(n_shots)))
        l3_fit = _weighted_linear_fit(factors, l3, np.full_like(l3, 2.0 / np.sqrt(n_shots)))
        l4_opt, sigma_l4_at_opt = _value_at(c_star, *l4_fit[:3], l4_fit[4])
        result.control_line_at_opt, result.control_line_err = _value_at(
            c_star, *l3_fit[:3], l3_fit[4]
        )
        result.x180_deviation_rad = float(np.arcsin(np.clip(l4_opt, -1.0, 1.0)))
        result.x180_deviation_err = float(
            sigma_l4_at_opt / np.sqrt(max(1.0 - l4_opt**2, 1e-6))
        )

        # S_Z raw offset (additive readout imprint, formula (15))
        raw_sum = np.asarray(sub["S_Z_raw"].values, dtype=float)
        result.sum_raw_offset = float(raw_sum[np.argmin(np.abs(factors - c_star))])
        result.sum_raw_offset_mean = float(np.mean(raw_sum))
        result.sum_raw_offset_mean_err = float(
            np.sqrt(np.mean(sigma_d**2)) / np.sqrt(len(factors))
        )

        curves[qubit] = b0 + b1 * (factors - x_center)
        fitted[qubit] = result

    ds_fit = ds_summary.copy()
    qubit_names = [str(q) for q in ds_summary.qubit.values]
    ds_fit["D_Z_fit"] = xr.DataArray(
        np.stack([curves[q] for q in qubit_names]),
        dims=("qubit", "common_factor"),
        coords={"qubit": qubit_names, "common_factor": factors},
    )
    return ds_fit, fitted


def apply_confusion_acceptance(
    fit_results: Mapping[str, PrepFitParameters],
    confusion: Mapping[str, Tuple[float, float, float, float]],
    params: Any,
) -> None:
    """Fill the readout-related fields and decide success for every qubit.

    Args:
        fit_results: Mapping qubit name -> :class:`PrepFitParameters` (mutated).
        confusion: Mapping qubit name -> ``(g_g, g_e, e_g, e_e)``.
        params: Any object exposing the tolerances listed in
            :func:`fit_raw_data`.

    Returns:
        None
    """
    for qubit, result in fit_results.items():
        if result.degenerate_branches:
            # Detected before any fit: report, never fit a constant series.
            result.status = "failed"
            result.success = False
            result.failure_reason = (
                f"degenerate readout: every shot is identical for "
                f"{result.degenerate_branches} (a missing stream handle is filled "
                "with zeros; check the stream tags and the fetcher shapes)"
            )
            continue
        entries = confusion.get(qubit)
        if entries is None:
            result.status = "failed"
            result.success = False
            result.failure_reason = "confusion matrix unavailable"
            continue
        g_g, g_e, e_g, e_e = entries
        result.readout_fidelity = readout_fidelity(g_g, e_e)
        result.confusion_contrast = float(e_e - e_g)
        result.d_max = d_max_from_confusion(g_g, g_e, e_g, e_e)
        result.sum_raw_offset_expected = 2.0 * (e_g - g_e)
        result.sum_raw_offset_residual = (
            result.sum_raw_offset_mean - result.sum_raw_offset_expected
        )

        # Both S_Z gates need the confusion matrix's own binomial error. 07_iq_blobs
        # measures each row of the matrix with a finite number of shots, and the
        # correction puts g_e in the numerator and (e_e - g_e) in the denominator,
        # so that noise enters S_Z_corr amplified (~2.6x the scan error on the
        # archived Q2 run). Without it a 2.6 sigma residual was reported as 6.4
        # sigma and the node failed a good calibration.
        n_confusion = int(getattr(params, "confusion_num_shots", 1000))
        gate_sigmas = float(getattr(params, "sum_gate_sigmas", 3.0))
        hard_cap = float(getattr(params, "max_abs_sum_hard_cap", 0.15))
        p_sum = 0.5 * (2.0 - result.sum_raw_offset_mean)
        result.sum_sigma_confusion = confusion_sigma_of_corrected_sum(
            p_sum, g_e, e_g, e_e, n_confusion
        )
        result.sum_sigma_total = float(
            np.hypot(
                result.sum_corr_offset_mean_err
                if np.isfinite(result.sum_corr_offset_mean_err)
                else 0.0,
                result.sum_sigma_confusion
                if np.isfinite(result.sum_sigma_confusion)
                else 0.0,
            )
        )
        result.sum_gate_bound = sum_gate_bound(
            params.max_abs_sum_at_opt, hard_cap, gate_sigmas, result.sum_sigma_total
        )
        result.sum_offset_sigma_expected = confusion_sigma_of_raw_offset(
            g_e, e_g, n_confusion
        )
        result.sum_offset_sigma_total = float(
            np.hypot(
                result.sum_raw_offset_mean_err
                if np.isfinite(result.sum_raw_offset_mean_err)
                else 0.0,
                result.sum_offset_sigma_expected
                if np.isfinite(result.sum_offset_sigma_expected)
                else 0.0,
            )
        )
        result.sum_raw_offset_sigmas = result.sum_raw_offset_residual / max(
            result.sum_offset_sigma_total, 1e-12
        )

        reasons = []
        if not np.isfinite(result.opt_common_factor):
            reasons.append("D_Z fit has no zero crossing")
        else:
            if abs(result.opt_common_factor - 1.0) > params.success_tolerance_in_common_factor:
                reasons.append(
                    f"|c*-1| = {abs(result.opt_common_factor - 1.0):.4f} exceeds "
                    f"{params.success_tolerance_in_common_factor:.4f}"
                )
            if abs(result.diff_slope) < params.min_abs_slope or abs(result.diff_slope) > params.max_abs_slope:
                reasons.append(
                    f"|dD_Z/dc| = {abs(result.diff_slope):.3f} outside "
                    f"[{params.min_abs_slope:.3f}, {params.max_abs_slope:.3f}]"
                )
            # (i) The corrected sum must lose the additive readout offset. This
            # is a measured quantity (sweep mean of S_Z_corr), not an
            # extrapolation of S_Z to the D_Z zero: a wrong correction leaves
            # -2(e_g - g_e)/(e_e - g_e) here while the raw offset is untouched.
            # The bound carries the sigma of both error sources (sweep and
            # matrix), with the nominal 0.05 kept as a physics floor and a hard
            # cap so a huge sigma cannot switch the gate off.
            if abs(result.sum_corr_offset_mean) > result.sum_gate_bound:
                reasons.append(
                    f"|S_Z_corr| sweep mean = {abs(result.sum_corr_offset_mean):.4f} "
                    f"exceeds {result.sum_gate_bound:.4f} "
                    f"[= min({hard_cap:.2f}, max({params.max_abs_sum_at_opt:.4f}, "
                    f"{gate_sigmas:.1f} x {result.sum_sigma_total:.4f}))]; "
                    f"sigma = {result.sum_corr_offset_mean_err:.4f} (sweep) + "
                    f"{result.sum_sigma_confusion:.4f} (confusion at {n_confusion} "
                    f"shots); the correction did not remove the additive readout "
                    "offset"
                )
            # (ii) The measured raw offset must be the one the confusion matrix
            # predicts. This is what makes the gate a measurement: it compares
            # data against 2(e_g - g_e), not data against a model of itself.
            tolerance = sum_gate_bound(
                params.max_abs_sum_at_opt,
                hard_cap,
                float(getattr(params, "sum_offset_tolerance_sigmas", 3.0)),
                result.sum_offset_sigma_total,
            )
            if abs(result.sum_raw_offset_residual) > tolerance:
                reasons.append(
                    f"S_Z_raw offset {result.sum_raw_offset_mean:+.4f} vs "
                    f"2(e_g-g_e) = {result.sum_raw_offset_expected:+.4f}: residual "
                    f"{result.sum_raw_offset_residual:+.4f} = "
                    f"{result.sum_raw_offset_sigmas:+.1f} sigma exceeds the bound "
                    f"{tolerance:.4f} (sigma = {result.sum_raw_offset_mean_err:.4f} "
                    f"sweep + {result.sum_offset_sigma_expected:.4f} confusion)"
                )
        result.success = not reasons
        result.failure_reason = "; ".join(reasons)

        warnings = []
        if abs(result.x180_deviation_rad) > params.max_abs_x180_deviation:
            warnings.append(
                f"|delta_x| = {abs(result.x180_deviation_rad):.4f} rad exceeds "
                f"{params.max_abs_x180_deviation:.4f}"
            )
        if abs(result.control_line_at_opt) > params.max_abs_control_line:
            warnings.append(
                f"|L3| = {abs(result.control_line_at_opt):.4f} exceeds "
                f"{params.max_abs_control_line:.4f}"
            )
        if result.success and warnings:
            result.status = "prerequisite_warning"
        elif result.success:
            result.status = "success"
        else:
            result.status = "failed"


def log_fitted_results(fit_results: Mapping[str, Any], log_callable) -> None:
    """Log one line per qubit with the calibrated factor and acceptance values.

    Args:
        fit_results: Mapping qubit name -> dict or dataclass-like result.
        log_callable: Callable accepting a string (e.g. ``node.log``).

    Returns:
        None
    """
    for qubit, result in fit_results.items():
        get = result.get if isinstance(result, dict) else lambda k, d=None: getattr(result, k, d)
        log_callable(
            f"[{qubit}] c* = {get('opt_common_factor'):.5f} "
            f"+/- {get('opt_common_factor_err'):.5f}, "
            f"dD_Z/dc = {get('diff_slope'):.3f}, "
            f"S_Z_corr(c*) = {get('sum_at_opt'):+.4f} (grid point), "
            f"S_Z_corr mean = {get('sum_corr_offset_mean'):+.4f} "
            f"+/- {get('sum_corr_offset_mean_err'):.4f} (sweep) + "
            f"{get('sum_sigma_confusion'):.4f} (confusion), bound "
            f"{get('sum_gate_bound'):.4f}, "
            f"S_Z_raw mean = {get('sum_raw_offset_mean'):+.4f} vs "
            f"2(e_g-g_e) = {get('sum_raw_offset_expected'):+.4f} "
            f"({get('sum_raw_offset_sigmas'):+.1f} sigma of "
            f"{get('sum_offset_sigma_total'):.4f}), "
            f"delta_x = {get('x180_deviation_rad'):+.4f} rad, "
            f"L3(c*) = {get('control_line_at_opt'):+.4f}, "
            f"f = {get('readout_fidelity'):.3f}, status = {get('status')}"
        )
        if get("failure_reason"):
            log_callable(f"[{qubit}] failure reason: {get('failure_reason')}")


__all__ = [
    "BRANCHES",
    "BRANCH_ROLES",
    "BRANCH_STREAM_TAGS",
    "ConfusionMatrixError",
    "PrepFitParameters",
    "apply_confusion_acceptance",
    "confusion_sigma_of_corrected_sum",
    "confusion_sigma_of_raw_offset",
    "fit_raw_data",
    "log_fitted_results",
    "process_raw_dataset",
    "stream_tag",
    "sum_gate_bound",
]
