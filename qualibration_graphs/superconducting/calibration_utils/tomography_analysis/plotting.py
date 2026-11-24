"""Plotting for ``21_tomography_analysis`` (no QUAM import, matplotlib only)."""

from __future__ import annotations

from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from .analysis import AnalysisFitParameters


def plot_tomography_contrast(
    ds: xr.Dataset,
    qubits: Iterable,
    ds_fit: xr.Dataset,
    fit_results: dict[str, AnalysisFitParameters] | None = None,
) -> plt.Figure:
    """Plot the ``D_X(a)`` fringe with both fitted models.

    Args:
        ds: Summary dataset from ``process_raw_dataset``.
        qubits: Active qubits (objects with ``name``, or plain names).
        ds_fit: Dataset from ``fit_raw_data`` (carries both fit curves).
        fit_results: Optional mapping qubit name -> fit result for annotations.

    Returns:
        plt.Figure: Single-panel figure.
    """
    names = [getattr(q, "name", str(q)) for q in qubits]
    a_values = np.asarray(ds.amplitude_factor.values, dtype=float)
    key = "corr" if bool(ds.attrs.get("correction_applied", True)) else "raw"
    fig, ax = plt.subplots(figsize=(7, 4.4))

    for name in names:
        sub = ds.sel(qubit=name)
        ax.errorbar(
            a_values,
            sub[f"D_{key}"].values,
            yerr=2.0 / np.sqrt(max(int(sub.n_shots.values), 1)),
            marker="o",
            ms=3,
            lw=1,
            label=f"{name} data",
        )
        if "D_fit_three_param" in ds_fit:
            ax.plot(
                a_values,
                ds_fit["D_fit_three_param"].sel(qubit=name).values,
                "-",
                label=f"{name} 3-param fit",
            )
        if "D_fit_two_param" in ds_fit:
            ax.plot(
                a_values,
                ds_fit["D_fit_two_param"].sel(qubit=name).values,
                "--",
                alpha=0.7,
                label=f"{name} 2-param fit",
            )
        if fit_results and name in fit_results:
            k = fit_results[name].opt_amplitude_factor
            if np.isfinite(k):
                ax.axvline(k, color="grey", lw=0.8, alpha=0.6)

    ax.set_xlabel("analysis amplitude factor a")
    ax.set_ylabel("D_X = M1 - M2")
    ax.set_title("Node B: D_X fringe, extremum at a k = 1")
    ax.legend(fontsize=7)
    fig.tight_layout()
    return fig
