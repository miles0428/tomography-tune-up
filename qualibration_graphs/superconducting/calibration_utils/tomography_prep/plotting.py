"""Plotting for ``20_tomography_prep`` (no QUAM import, matplotlib only)."""

from __future__ import annotations

from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from .analysis import PrepFitParameters


def plot_expectation_maps(
    ds: xr.Dataset,
    qubits: Iterable,
    ds_fit: xr.Dataset,
    fit_results: dict[str, PrepFitParameters] | None = None,
) -> plt.Figure:
    """Plot ``D_Z`` (target), ``S_Z`` (acceptance) and the Y lines versus ``c``.

    Args:
        ds: Summary dataset from ``process_raw_dataset``.
        qubits: Active qubits (objects with ``name``, or plain names).
        ds_fit: Dataset from ``fit_raw_data`` (carries ``D_Z_fit``).
        fit_results: Optional mapping qubit name -> fit result for annotations.

    Returns:
        plt.Figure: Two-panel figure.
    """
    names = [getattr(q, "name", str(q)) for q in qubits]
    factors = np.asarray(ds.common_factor.values, dtype=float)
    key = "corr" if bool(ds.attrs.get("correction_applied", True)) else "raw"
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))

    for name in names:
        sub = ds.sel(qubit=name)
        axes[0].errorbar(
            factors,
            sub[f"D_Z_{key}"].values,
            yerr=2.0 / np.sqrt(max(int(sub.n_shots.values), 1)),
            marker="o",
            ms=3,
            lw=1,
            label=f"{name} data",
        )
        if "D_Z_fit" in ds_fit:
            axes[0].plot(factors, ds_fit["D_Z_fit"].sel(qubit=name).values, "--", label=f"{name} fit")
        axes[0].plot(factors, sub[f"S_Z_{key}"].values, ":", alpha=0.7, label=f"{name} S_Z")
        axes[1].plot(factors, sub[f"E_{key}_L4"].values, "-", label=f"{name} L4 = <Y>_2")
        axes[1].plot(factors, sub[f"E_{key}_L3"].values, "--", alpha=0.7, label=f"{name} L3 = <Y>_1")
        if fit_results and name in fit_results:
            c_star = fit_results[name].opt_common_factor
            if np.isfinite(c_star):
                for ax in axes:
                    ax.axvline(c_star, color="grey", lw=0.8, alpha=0.6)

    axes[0].axhline(0.0, color="k", lw=0.6)
    axes[1].axhline(0.0, color="k", lw=0.6)
    axes[0].set_xlabel("prep amplitude factor c")
    axes[0].set_ylabel("D_Z = L1 - L2  (target),  S_Z = L1 + L2")
    axes[0].set_title("Node A target: zero of D_Z")
    axes[0].legend(fontsize=7)
    axes[1].set_xlabel("prep amplitude factor c")
    axes[1].set_ylabel("acceptance lines <Y>")
    axes[1].set_title("Acceptance: L4 = sin(delta_x), L3 = 0")
    axes[1].legend(fontsize=7)
    fig.tight_layout()
    return fig
