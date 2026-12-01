"""Analysis chain for ``21_tomography_analysis`` (node B).

Frozen physics, quoted from BLUEPRINT.md section 2 (do not re-derive here):

    D_X(a) = M1 - M2 = (1 + cos(delta_x)) cos((pi/2)(a k - 1) - delta_y)   (17)
    ideal: D_X(a) = 2 sin((pi/2) a k), equal to 2 at a k = 1                 (18)

The node scans the analysis amplitude factor ``a`` and fits the whole fringe
with a free amplitude, so the extremum is located by the fit and not by
``argmax``.

Two amplitudes must never be confused, because the scan variable sits INSIDE the
fit argument:

* ``analysis_gain`` (``k``): the fitted coefficient of ``a``. It is "how many
  quarter turns the pulse really plays at the amplitude the run started from".
  It is NOT a position on the scan axis.
* ``amplitude_factor_opt`` (``a_opt``): the measured extremum of the fringe,
  ``a_opt = (1 + 2 phi/pi) / k``. When the phase is pinned to zero it equals
  ``1/k``.

The correction written back is ``write_back_factor = 1/k``: multiplying the pulse
amplitude by ``1/k`` makes the pulse play exactly ``pi/2`` at ``a = 1``. The old
code multiplied by ``k`` -- the coefficient -- which doubled the rotation error
instead of removing it (+2.4% -> +4.8% on the archived Q2 run) and, because the
fringe is extremal there (first derivative zero), cost only 0.0019 in D_X and
passed the 0.20 tolerance silently. ``write_back_direction`` therefore blocks
success for any factor that would move the predicted extremum further from
``a = 1``.

The module never imports ``qm`` / ``quam``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Mapping, Tuple

import numpy as np
import xarray as xr
from scipy.optimize import curve_fit

from calibration_utils.tomography_common.expectation import (
    _correct_p,
    d_max_from_confusion,
    readout_fidelity,
)

#: Branches of the node (plus = prep only, minus = x180 then prep).
BRANCHES: Tuple[str, ...] = ("plus", "minus")


def stream_tag(prefix: str, branch: str, qubit_index: int) -> str:
    """Return the QUA stream tag of one branch of one qubit.

    The tag is ``<prefix>_<branch>_<one-based qubit index>``; the trailing integer
    is split off by ``calibration_utils.tomography_common.result_handles``, so the
    rest (``state_plus``) is the variable name the analysis sees. Every
    ``save_all`` goes through this function so the node cannot drift from the
    contract the reader and the analysis share. The branch names are letters
    only (a frozen naming rule), which keeps a human reading the log from
    confusing ``state_plus_1`` with a branch that carries a digit.

    Args:
        prefix (str): ``state``, ``I`` or ``Q``.
        branch (str): One of :data:`BRANCHES`.
        qubit_index (int): One-based qubit position in the batch.

    Returns:
        str: A tag of the form ``state_plus_1``.
    """
    if branch not in BRANCHES:
        raise ValueError(f"unknown branch {branch!r}; expected one of {BRANCHES}")
    return f"{prefix}_{branch}_{qubit_index}"


@dataclass
class AnalysisFitParameters:
    """Fit results for one qubit (field names are part of the interface)."""

    analysis_gain: float = np.nan
    """Fitted coefficient ``k`` of the scan variable inside the argument,
    ``D_X(a) = S cos[(pi/2)(a k - 1) - phi]``. It is a GAIN (quarter turns at the
    starting amplitude), not a position on the scan axis. The correction is
    ``1/k``; see :attr:`write_back_factor`."""
    analysis_gain_err: float = np.nan
    amplitude_factor_opt: float = np.nan
    """Measured extremum of the fringe, ``a_opt = (1 + 2 phi/pi)/k``. Equal to
    ``1/k`` only when ``phi = 0``; a nonzero phase is node A's residual
    (``phi = delta_y``) and is not reachable by an amplitude knob."""
    amplitude_factor_opt_err: float = np.nan
    """Standard error of :attr:`amplitude_factor_opt`, propagated with the full
    ``(k, phi)`` covariance. A naive quadrature over the two marginal errors
    overestimates it by ~4x here, because ``corr(k, phi) ~ +0.96`` makes the two
    errors cancel along the direction that moves the peak."""
    write_back_factor: float = np.nan
    """The multiplicative correction actually applied to the pulse amplitude,
    ``1/k``. Never the raw coefficient."""
    write_back_direction_ok: bool = False
    """True only if applying :attr:`write_back_factor` moves the predicted
    extremum closer to ``a = 1``. False blocks success: at an extremum the first
    derivative vanishes, so a reversed write-back is invisible in D_X."""
    peak_factor_before: float = np.nan
    """Predicted extremum before the write-back, ``1/k`` (phase-pinned peak)."""
    peak_factor_after: float = np.nan
    """Predicted extremum after the write-back, ``1/(k * write_back_factor)``."""
    opt_amplitude_factor: float = np.nan
    """Deprecated alias of :attr:`analysis_gain`, kept only so results saved
    before PHY763-FIX-07 stay readable. Its name is misleading (it holds the
    coefficient, not the optimum), so new code must not read it."""
    opt_amplitude_factor_err: float = np.nan
    contrast_amplitude: float = np.nan
    contrast_amplitude_err: float = np.nan
    contrast_at_opt: float = np.nan
    """Fitted fringe maximum S cos(phi), i.e. D_X at a = 1/k (corrected scale)."""
    contrast_at_opt_raw: float = np.nan
    """Fringe maximum rescaled to the raw (uncorrected) scale: S cos(phi) (e_e - g_e)."""
    contrast_at_opt_raw_err: float = np.nan
    correction_applied: bool = False
    phase_offset: float = np.nan
    phase_offset_err: float = np.nan
    amplitude_factor_two_param: float = np.nan
    amplitude_factor_two_param_err: float = np.nan
    chi2_red: float = np.nan
    x180_asymmetry: float = np.nan
    """``E+ + E- = (1 - cos delta_x) cos delta_y`` at the optimum: it measures the
    x180 residual (node A's knob), NOT the prep residual, and it is second order
    in delta_y. Warning only."""
    x180_asymmetry_err: float = np.nan
    prep_asymmetry: float = np.nan
    """Deprecated alias of :attr:`x180_asymmetry`, kept so old saved results stay
    readable."""
    prep_asymmetry_err: float = np.nan
    contrast_threshold: float = np.nan
    """Effective lower bound used for ``S_raw``: ``min_contrast`` rescaled by the
    attenuation expected at the tolerance edge, minus a few sigma of the fit."""
    degenerate_branches: str = ""
    """Branches whose per-shot data is identical everywhere (missing handle)."""
    readout_fidelity: float = np.nan
    confusion_contrast: float = np.nan
    d_max: float = np.nan
    n_shots: int = 0
    amplitude_before: float = np.nan
    amplitude_after: float = np.nan
    status: str = "failed"
    success: bool = False
    failure_reason: str = ""


def _rename_qubit_stacked(ds: xr.Dataset) -> xr.Dataset:
    """Undo the ``X_`` grouped names produced by ``XarrayDataFetcher``.

    Args:
        ds: Raw dataset as returned by the data fetcher.

    Returns:
        xr.Dataset: Dataset with canonical variable names.
    """
    renames = {name: name[:-1] for name in ds.data_vars if name.endswith("_")}
    if renames:
        ds = ds.rename(renames)
    return ds


def process_raw_dataset(
    ds_raw: xr.Dataset,
    params: Any,
    confusion: Mapping[str, Tuple[float, float, float, float]],
) -> xr.Dataset:
    """Reduce per-shot shots to per-point expectation values and their difference.

    Args:
        ds_raw: Dataset with dims ``qubit``, ``shot``, ``amplitude_factor`` and
            data variables ``state_plus``, ``state_minus`` (0/1 per shot).
        params: Any object exposing ``use_confusion_correction``.
        confusion: Mapping qubit name -> ``(g_g, g_e, e_g, e_e)``.

    Returns:
        xr.Dataset: Summary with dims ``qubit``, ``amplitude_factor`` and the
        variables ``p1_plus``, ``p1_minus``, ``E_raw_plus``, ``E_raw_minus``,
        ``E_corr_plus``, ``E_corr_minus``, ``D_raw``, ``D_corr``, ``n_shots``.

    Raises:
        KeyError: If ``state_plus`` / ``state_minus`` are missing.
    """
    ds = _rename_qubit_stacked(ds_raw)
    missing = [f"state_{b}" for b in BRANCHES if f"state_{b}" not in ds]
    if missing:
        raise KeyError(f"raw dataset is missing {missing}; got {sorted(ds.data_vars)}")

    qubits = [str(q) for q in ds.qubit.values]
    summary = ds.drop_vars([f"state_{b}" for b in BRANCHES], errors="ignore")
    use_correction = bool(params.use_confusion_correction)
    for branch in BRANCHES:
        state = ds[f"state_{branch}"]
        p1 = state.mean("shot") if "shot" in state.dims else state
        summary[f"p1_{branch}"] = p1
        summary[f"E_raw_{branch}"] = 1.0 - 2.0 * p1
        corrected = []
        for q in qubits:
            p = np.asarray(p1.sel(qubit=q).values, dtype=float)
            if use_correction and confusion.get(q) is not None:
                g_g, g_e, e_g, e_e = confusion[q]
                corrected.append(1.0 - 2.0 * _correct_p(p, g_g, g_e, e_g, e_e))
            else:
                corrected.append(1.0 - 2.0 * p)
        other_dims = [dim for dim in p1.dims if dim != "qubit"]
        coords = {"qubit": ds.qubit.values}
        for dim in other_dims:
            coords[dim] = p1[dim].values
        summary[f"E_corr_{branch}"] = xr.DataArray(
            np.stack(corrected), dims=("qubit", *other_dims), coords=coords
        )
    for suffix in ("raw", "corr"):
        summary[f"D_{suffix}"] = summary[f"E_{suffix}_plus"] - summary[f"E_{suffix}_minus"]
    qubit_names = [str(q) for q in ds.qubit.values]
    for branch in BRANCHES:
        bad = []
        for q in qubit_names:
            state = ds[f"state_{branch}"].sel(qubit=q)
            if "shot" not in state.dims:
                bad.append(False)
                continue
            values = np.asarray(state.values, dtype=float)
            bad.append(bool(values.size and np.all(values == values.ravel()[0])))
        summary[f"degenerate_{branch}"] = xr.DataArray(
            bad, dims=("qubit",), coords={"qubit": ds.qubit.values}
        )
    summary["n_shots"] = xr.DataArray(int(ds.sizes.get("shot", 0)))
    # h5netcdf refuses boolean attrs; 0/1 keeps the value machine-readable.
    summary.attrs["correction_applied"] = int(bool(use_correction))
    return summary


def _model_three_param(a, s, k, phi):
    """``S cos((pi/2)(a k - 1) - phi)`` -- formula (17) with free amplitude."""
    return s * np.cos(0.5 * np.pi * (np.asarray(a) * k - 1.0) - phi)


def _model_two_param(a, s, k):
    """``S cos((pi/2)(a k - 1))`` -- phase pinned to zero."""
    return s * np.cos(0.5 * np.pi * (np.asarray(a) * k - 1.0))


def fringe_peak_from_gain(gain: float) -> float:
    """Return the predicted fringe extremum of the phase-pinned model, ``1/gain``.

    The scan variable sits inside the fit argument, so ``D_X`` is extremal where
    ``a k = 1``: with the phase pinned to zero the extremum is ``a = 1/k``. This
    is a POSITION on the scan axis; :func:`write_back_multiplier` returns the
    same number for a different purpose, and conflating the two is exactly the
    historical defect (multiplying by ``k`` instead of ``1/k``).

    Args:
        gain (float): Fitted coefficient ``k`` of the scan variable.

    Returns:
        float: ``1/k``, or NaN when ``k`` is not a usable number.
    """
    if not np.isfinite(gain) or gain == 0.0:
        return float("nan")
    return 1.0 / float(gain)


def optimal_amplitude_factor(gain: float, phase: float) -> float:
    """Return the measured extremum of the fringe, ``(1 + 2 phi/pi)/gain``.

    The free phase ``phi`` shifts the extremum of ``S cos[(pi/2)(a k - 1) - phi]``
    away from ``1/k`` by ``2 phi/pi``. ``phi`` is the preparation residual
    ``delta_y`` (node A's knob), so the shift is a prerequisite residual, not
    something the analysis amplitude can remove.

    Args:
        gain (float): Fitted coefficient ``k``.
        phase (float): Fitted phase ``phi`` in radians.

    Returns:
        float: ``a_opt``, or NaN when either input is unusable.
    """
    if not np.isfinite(gain) or not np.isfinite(phase) or gain == 0.0:
        return float("nan")
    return (1.0 + 2.0 * float(phase) / np.pi) / float(gain)


def write_back_multiplier(gain: float) -> float:
    """Return the factor the node multiplies the pulse amplitude by: ``1/gain``.

    Multiplying the amplitude by ``1/k`` makes the analysis pulse play exactly
    ``pi/2`` at ``a = 1`` (the rotation is strictly linear in the amplitude, see
    the review's waveform-area check). Multiplying by ``k`` squares the error
    instead of removing it.

    Args:
        gain (float): Fitted coefficient ``k``.

    Returns:
        float: ``1/k``, or NaN when ``k`` is not usable.
    """
    return fringe_peak_from_gain(gain)


def write_back_direction(
    gain: float, factor: float
) -> Tuple[bool, float, float]:
    """Check that ``factor`` moves the predicted extremum towards ``a = 1``.

    This is the non-silent guard for the historical defect. The fringe is
    extremal, so its first derivative vanishes there: a write-back in the wrong
    direction costs only a second-order amount of signal (0.0019 of 1.93 on the
    archived run) and every amplitude tolerance passes it. The direction can only
    be checked from the fit parameters, not from the data.

    Peak positions are compared in the phase-pinned convention ``a_peak = 1/k``
    (for ``phi != 0`` the measured extremum is :func:`optimal_amplitude_factor`;
    its offset from 1 is node A's phase residual and is recorded separately, it
    is not something the amplitude knob can cancel).

    Args:
        gain (float): Fitted coefficient ``k`` before the write-back.
        factor (float): Candidate multiplicative correction.

    Returns:
        Tuple[bool, float, float]: ``(ok, distance_before, distance_after)`` where
        the distances are ``|a_peak - 1|`` before and after applying ``factor``.
        ``ok`` is False whenever either distance is not finite, the factor is not
        positive, or the extremum does not move strictly closer to 1.
    """
    if not np.isfinite(gain) or gain <= 0.0:
        return False, float("nan"), float("nan")
    if not np.isfinite(factor) or factor <= 0.0:
        return False, float("nan"), float("nan")
    before = abs(fringe_peak_from_gain(gain) - 1.0)
    after = abs(fringe_peak_from_gain(gain * float(factor)) - 1.0)
    if not np.isfinite(before) or not np.isfinite(after):
        return False, before, after
    return bool(after < before), float(before), float(after)


def _sigma_of_difference(p_a: np.ndarray, p_b: np.ndarray, n_shots: int) -> np.ndarray:
    """Binomial sigma of ``E_a - E_b`` for two independent shot sets.

    Args:
        p_a: ``P(read e)`` of the first branch.
        p_b: ``P(read e)`` of the second branch.
        n_shots: Shots per point per branch.

    Returns:
        np.ndarray: ``sqrt(sigma_a^2 + sigma_b^2)``.
    """

    def sigma(p):
        p = np.clip(np.asarray(p, dtype=float), 0.0, 1.0)
        return 2.0 * np.sqrt(np.clip(p * (1.0 - p), 0.0, None) / max(n_shots, 1))

    return np.sqrt(sigma(p_a) ** 2 + sigma(p_b) ** 2)


def fit_raw_data(ds_summary: xr.Dataset, params: Any) -> Tuple[xr.Dataset, Dict[str, AnalysisFitParameters]]:
    """Fit the ``D_X(a)`` fringe for every qubit.

    Args:
        ds_summary: Output of :func:`process_raw_dataset`.
        params: Any object exposing ``fit_with_phase``.

    Returns:
        Tuple[xr.Dataset, Dict[str, AnalysisFitParameters]]: The summary dataset
        annotated with both fitted curves, and one result per qubit.
    """
    a_values = np.asarray(ds_summary.amplitude_factor.values, dtype=float)
    n_shots = int(ds_summary.n_shots.values)
    key = "corr" if bool(ds_summary.attrs.get("correction_applied", True)) else "raw"
    fitted: Dict[str, AnalysisFitParameters] = {}
    curve_three: Dict[str, np.ndarray] = {}
    curve_two: Dict[str, np.ndarray] = {}

    for qubit in [str(q) for q in ds_summary.qubit.values]:
        sub = ds_summary.sel(qubit=qubit)
        result = AnalysisFitParameters(n_shots=n_shots)
        degenerate = [
            branch
            for branch in BRANCHES
            if f"degenerate_{branch}" in sub and bool(sub[f"degenerate_{branch}"].values)
        ]
        if degenerate:
            result.degenerate_branches = ",".join(degenerate)
            curve_three[qubit] = np.full(len(a_values), np.nan)
            curve_two[qubit] = np.full(len(a_values), np.nan)
            fitted[qubit] = result
            continue
        d_values = np.asarray(sub[f"D_{key}"].values, dtype=float)
        p_plus = np.asarray(sub["p1_plus"].values, dtype=float)
        p_minus = np.asarray(sub["p1_minus"].values, dtype=float)
        sigma = _sigma_of_difference(p_plus, p_minus, n_shots)
        sigma = np.where(np.isfinite(sigma) & (sigma > 0), sigma, 1.0 / np.sqrt(n_shots))

        result.correction_applied = bool(ds_summary.attrs.get("correction_applied", True))
        start_k = float(a_values[int(np.argmax(np.abs(d_values)))])
        p0 = [max(float(np.max(np.abs(d_values))), 0.1), max(start_k, 0.1), 0.0]
        bounds = ([0.0, 0.1, -np.pi], [10.0, 3.0, np.pi])
        cov_kphi = None
        try:
            popt, pcov = curve_fit(
                _model_three_param,
                a_values,
                d_values,
                p0=p0,
                sigma=sigma,
                absolute_sigma=True,
                bounds=bounds,
                maxfev=20000,
            )
            perr = np.sqrt(np.diag(pcov))
            result.contrast_amplitude = float(popt[0])
            result.contrast_amplitude_err = float(perr[0])
            # The three-parameter coefficient keeps its historical field name so
            # results saved before PHY763-FIX-07 stay readable, but new code reads
            # ``analysis_gain`` below, which is the coefficient of the model that
            # actually decides the write-back.
            result.opt_amplitude_factor = float(popt[1])
            result.opt_amplitude_factor_err = float(perr[1])
            result.phase_offset = float(popt[2])
            result.phase_offset_err = float(perr[2])
            cov_kphi = np.asarray(pcov, dtype=float)[1:, 1:]
            residual = d_values - _model_three_param(a_values, *popt)
            result.chi2_red = float(
                np.sum((residual / sigma) ** 2) / max(len(a_values) - 3, 1)
            )
            curve_three[qubit] = _model_three_param(a_values, *popt)
            # Fringe maximum: the model evaluated where a k = 1, i.e. a = 1/k.
            result.contrast_at_opt = float(popt[0] * np.cos(popt[2]))
        except (RuntimeError, ValueError):
            curve_three[qubit] = np.full_like(a_values, np.nan)

        cov_two = None
        try:
            popt2, pcov2 = curve_fit(
                _model_two_param,
                a_values,
                d_values,
                p0=[p0[0], p0[1]],
                sigma=sigma,
                absolute_sigma=True,
                bounds=([0.0, 0.1], [10.0, 3.0]),
                maxfev=20000,
            )
            perr2 = np.sqrt(np.diag(pcov2))
            result.amplitude_factor_two_param = float(popt2[1])
            result.amplitude_factor_two_param_err = float(perr2[1])
            cov_two = np.asarray(pcov2, dtype=float)[1:, 1:]
            curve_two[qubit] = _model_two_param(a_values, *popt2)
            if not np.isfinite(result.contrast_at_opt):
                result.contrast_at_opt = float(popt2[0])
        except (RuntimeError, ValueError):
            curve_two[qubit] = np.full_like(a_values, np.nan)

        # The gain that decides the write-back is the one of the fit the node
        # trusts (three-parameter by default). It is kept in its own fields so
        # that "coefficient k" and "position a_opt" can never be swapped again.
        if params.fit_with_phase and np.isfinite(result.opt_amplitude_factor):
            gain = float(result.opt_amplitude_factor)
            gain_err = float(result.opt_amplitude_factor_err)
            phase = float(result.phase_offset)
        elif not params.fit_with_phase and np.isfinite(result.amplitude_factor_two_param):
            gain = float(result.amplitude_factor_two_param)
            gain_err = float(result.amplitude_factor_two_param_err)
            phase = 0.0
            cov_kphi = cov_two
        else:
            gain = gain_err = phase = float("nan")
        result.analysis_gain = gain
        result.analysis_gain_err = gain_err
        a_opt = optimal_amplitude_factor(gain, phase)
        result.amplitude_factor_opt = a_opt
        if np.isfinite(a_opt) and np.isfinite(gain) and gain != 0.0 and cov_kphi is not None:
            # d a_opt / d(k, phi); propagating with the covariance instead of
            # adding the two marginal sigmas in quadrature is what keeps the
            # error at the review's 0.6% rather than the naive 2.5%.
            jacobian = np.array([-a_opt / gain, 2.0 / (np.pi * gain)])
            variance = float(jacobian @ np.asarray(cov_kphi) @ jacobian)
            result.amplitude_factor_opt_err = float(np.sqrt(max(variance, 0.0)))
        else:
            result.amplitude_factor_opt_err = float("nan")
        result.write_back_factor = write_back_multiplier(gain)
        (
            result.write_back_direction_ok,
            result.peak_factor_before,
            result.peak_factor_after,
        ) = write_back_direction(gain, result.write_back_factor)

        # x180 asymmetry at the fitted optimum. This is E+ + E- =
        # (1 - cos delta_x) cos delta_y: it measures the pi-pulse residual
        # (node A's knob), NOT the prep residual, and delta_y only enters at
        # second order. It is therefore a warning, never a blocking reason.
        # The model makes this quantity independent of the scan variable, so the
        # grid point only fixes which sample is read; the point nearest the
        # fitted gain is kept (as before PHY763-FIX-07) so saved results and new
        # runs stay comparable.
        idx = int(np.argmin(np.abs(a_values - gain))) if np.isfinite(gain) else 0
        plus, minus = sub[f"E_{key}_plus"].values, sub[f"E_{key}_minus"].values
        value = float(plus[idx] + minus[idx]) if np.isfinite(gain) else np.nan
        error = float(_sigma_of_difference(p_plus, p_minus, n_shots)[idx])
        result.x180_asymmetry = value
        result.x180_asymmetry_err = error
        result.prep_asymmetry = value
        result.prep_asymmetry_err = error
        fitted[qubit] = result

    ds_fit = ds_summary.copy()
    qubit_names = [str(q) for q in ds_summary.qubit.values]
    ds_fit["D_fit_three_param"] = xr.DataArray(
        np.stack([curve_three[q] for q in qubit_names]),
        dims=("qubit", "amplitude_factor"),
        coords={"qubit": qubit_names, "amplitude_factor": a_values},
    )
    ds_fit["D_fit_two_param"] = xr.DataArray(
        np.stack([curve_two[q] for q in qubit_names]),
        dims=("qubit", "amplitude_factor"),
        coords={"qubit": qubit_names, "amplitude_factor": a_values},
    )
    return ds_fit, fitted


def apply_acceptance(
    fit_results: Mapping[str, AnalysisFitParameters],
    confusion: Mapping[str, Tuple[float, float, float, float]],
    params: Any,
) -> None:
    """Fill the readout fields and decide success for every qubit.

    Success uses the gain of the fit selected by ``params.fit_with_phase``
    (three-parameter by default). The amplitude ceiling ``S <= 4f - 2`` is
    acceptance only: a low ceiling points at the readout chain, not at the
    analysis pulse.

    The write-back direction is a blocking condition. ``D_X`` is extremal at the
    correction point, so its first derivative vanishes and a reversed
    write-back changes the fitted contrast by ~0.1% -- far inside any amplitude
    tolerance. The direction is therefore taken from the fit parameters
    (:func:`write_back_direction`) and a factor that does not move the predicted
    extremum towards ``a = 1`` fails the qubit regardless of how good D_X looks.

    Args:
        fit_results: Mapping qubit name -> :class:`AnalysisFitParameters` (mutated).
        confusion: Mapping qubit name -> ``(g_g, g_e, e_g, e_e)``.
        params: Any object exposing ``min_contrast``, ``min_contrast_sigmas``,
            ``max_abs_x180_deviation``, ``x180_asymmetry_sigmas``,
            ``success_tolerance_in_amplitude_factor``, ``max_abs_phase_offset``
            and ``fit_with_phase``.

    Returns:
        None
    """
    for qubit, result in fit_results.items():
        if result.degenerate_branches:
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

        gain = result.analysis_gain
        if not np.isfinite(gain):
            gain = (
                result.opt_amplitude_factor
                if params.fit_with_phase
                else result.amplitude_factor_two_param
            )
        # The factor is read from the result, not recomputed here: the guard has
        # to see the number that will actually be applied, otherwise it could
        # only ever confirm its own arithmetic.
        factor = result.write_back_factor
        if not np.isfinite(factor):
            factor = write_back_multiplier(gain)
            result.write_back_factor = factor
        ok, distance_before, distance_after = write_back_direction(gain, factor)
        result.write_back_direction_ok = ok
        result.peak_factor_before = distance_before
        result.peak_factor_after = distance_after
        # (22): the ceiling 4f - 2 is a statement about the RAW fringe, so the
        # fitted amplitude is rescaled by (e_e - g_e) before being compared.
        scale = (e_e - g_e) if result.correction_applied else 1.0
        result.contrast_at_opt_raw = float(result.contrast_at_opt * scale)
        result.contrast_at_opt_raw_err = float(
            (result.contrast_amplitude_err if params.fit_with_phase else 0.0) * scale
        )
        contrast_used = result.contrast_at_opt_raw

        # Effective lower bound. ``min_contrast = 1.6`` equals ``4f - 2`` only at
        # delta_x = phi = 0. At its own tolerance edge (delta_x = 0.10 rad,
        # |phi| = 0.10 rad) a perfect f = 0.90 qubit delivers
        # 1.6 * (1+cos 0.10)/2 * cos 0.10 = 1.590, so the nominal gate would fail
        # a good qubit by 0.6%. The bound follows the measured attenuation and
        # allows a few sigma of the fit error instead of a fixed 1.6.
        delta_x_edge = float(getattr(params, "max_abs_x180_deviation", 0.10))
        phi_edge = abs(float(result.phase_offset)) if np.isfinite(result.phase_offset) else 0.0
        attenuation = 0.5 * (1.0 + np.cos(delta_x_edge)) * np.cos(phi_edge)
        sigma_contrast = (
            result.contrast_at_opt_raw_err
            if np.isfinite(result.contrast_at_opt_raw_err)
            else 0.0
        )
        sigma_factor = float(getattr(params, "min_contrast_sigmas", 2.0))
        result.contrast_threshold = float(
            params.min_contrast * attenuation - sigma_factor * sigma_contrast
        )
        reasons = []
        if not np.isfinite(gain):
            reasons.append("D_X fit failed")
        else:
            if abs(gain - 1.0) > params.success_tolerance_in_amplitude_factor:
                reasons.append(
                    f"|k-1| = {abs(gain - 1.0):.4f} exceeds "
                    f"{params.success_tolerance_in_amplitude_factor:.4f}"
                )
            if not ok:
                reasons.append(
                    f"write-back direction rejected: factor {factor:.6f} would move "
                    f"the predicted fringe extremum from a = "
                    f"{fringe_peak_from_gain(gain):.5f} to a = "
                    f"{fringe_peak_from_gain(gain * factor):.5f}, i.e. |a_peak - 1| "
                    f"{distance_before:.5f} -> {distance_after:.5f}; the correct "
                    f"factor is 1/k = {write_back_multiplier(gain):.6f}. At an "
                    "extremum this defect is invisible in D_X, so it must fail here"
                )
            if not (contrast_used >= result.contrast_threshold):
                reasons.append(
                    f"raw fringe maximum = {contrast_used:.4f} below the effective "
                    f"bound {result.contrast_threshold:.4f} (min_contrast = "
                    f"{params.min_contrast:.4f} scaled by attenuation "
                    f"{attenuation:.4f} and {sigma_factor:.1f} sigma; 4f - 2 = "
                    f"{result.d_max:.4f})"
                )
            if contrast_used > result.d_max + 3.0 * max(result.contrast_at_opt_raw_err, 1e-9):
                reasons.append(
                    f"raw fringe maximum = {contrast_used:.4f} exceeds "
                    f"4f - 2 = {result.d_max:.4f}"
                )
        result.success = not reasons
        result.failure_reason = "; ".join(reasons)

        warnings = []
        if np.isfinite(result.phase_offset) and abs(result.phase_offset) > params.max_abs_phase_offset:
            warnings.append(
                f"|phi| = {abs(result.phase_offset):.4f} rad exceeds "
                f"{params.max_abs_phase_offset:.4f}; prep node residual"
            )
        if np.isfinite(result.x180_asymmetry):
            sigma_limit = float(getattr(params, "x180_asymmetry_sigmas", 3.0))
            limit = sigma_limit * max(result.x180_asymmetry_err, 1e-12)
            if abs(result.x180_asymmetry) > limit:
                warnings.append(
                    f"|E+ + E-| = {abs(result.x180_asymmetry):.4f} exceeds "
                    f"{limit:.4f} ({sigma_limit:.1f} sigma); this is "
                    "(1-cos delta_x) cos delta_y, i.e. the x180 residual owned by "
                    "node A, not the prep residual"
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
            f"[{qubit}] k = {get('analysis_gain'):.5f} "
            f"+/- {get('analysis_gain_err'):.5f} (fit coefficient), "
            f"a_opt = (1+2phi/pi)/k = {get('amplitude_factor_opt'):.5f} "
            f"+/- {get('amplitude_factor_opt_err'):.5f}, "
            f"write-back factor 1/k = {get('write_back_factor'):.6f}, "
            f"|1/k - 1| = {get('peak_factor_before'):.5f} -> "
            f"{get('peak_factor_after'):.5f} (direction {'ok' if get('write_back_direction_ok') else 'REJECTED'}), "
            f"k(2-param) = {get('amplitude_factor_two_param'):.5f} "
            f"+/- {get('amplitude_factor_two_param_err'):.5f}, "
            f"S = {get('contrast_amplitude'):.4f} (D_max = {get('d_max'):.4f}, "
            f"bound = {get('contrast_threshold'):.4f}), "
            f"phi = {get('phase_offset'):+.4f} rad, "
            f"|E+ + E-| = {abs(get('x180_asymmetry')):.4f} (delta_x), "
            f"status = {get('status')}"
        )
        if get("failure_reason"):
            log_callable(f"[{qubit}] failure reason: {get('failure_reason')}")


__all__ = [
    "BRANCHES",
    "AnalysisFitParameters",
    "apply_acceptance",
    "fit_raw_data",
    "fringe_peak_from_gain",
    "log_fitted_results",
    "optimal_amplitude_factor",
    "process_raw_dataset",
    "stream_tag",
    "write_back_direction",
    "write_back_multiplier",
]
