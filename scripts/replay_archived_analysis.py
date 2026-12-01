#!/usr/bin/env python
"""Offline replay of the two tomography analysis chains on archived data.

No QPU, no submission, no state write: this script only reads a saved run
directory (``raw.h5``, ``data.json``, ``node.json``) and re-runs the analysis
section of the node on the archived per-shot data. It exists to answer
questions of the form "what would this node have decided if its analysis code
were different?" without spending machine time.

The parameters of the archived run are taken from ``node.json`` (the exact
values the node ran with), never from the current ``parameters.py``, so a replay
is reproducible after the defaults move.

Usage::

    PYTHONPATH=qualibration_graphs/superconducting \\
        python scripts/replay_archived_analysis.py <run_dir> [<run_dir> ...]

A run directory is one of ``local_env/data/<date>/#<id>_<node>_<time>``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import xarray as xr


def _parameters(run_dir: Path) -> SimpleNamespace:
    """Return the archived run's model parameters as a duck-typed namespace."""
    payload = json.loads((run_dir / "node.json").read_text())
    model = payload["data"]["parameters"]["model"]
    return SimpleNamespace(**model)


def _results(run_dir: Path) -> dict:
    """Return the archived ``node.results`` mapping."""
    return json.loads((run_dir / "data.json").read_text())


def _confusion(run_dir: Path, results: dict) -> dict:
    """Return qubit -> ``(g_g, g_e, e_g, e_e)`` as the run used it."""
    stored = results.get("confusion") or {}
    out = {}
    for name, entry in stored.items():
        if entry and entry.get("g_g") is not None:
            out[name] = (entry["g_g"], entry["g_e"], entry["e_g"], entry["e_e"])
    return out


def replay_prep(run_dir: Path) -> dict:
    """Re-run the ``20_tomography_prep`` analysis on the archived raw data."""
    from calibration_utils.tomography_prep.analysis import (
        apply_confusion_acceptance,
        fit_raw_data,
        process_raw_dataset,
    )

    params = _parameters(run_dir)
    results = _results(run_dir)
    confusion = _confusion(run_dir, results)
    raw = xr.open_dataset(run_dir / "raw.h5")
    summary = process_raw_dataset(raw, params, confusion)
    _, fits = fit_raw_data(summary, params)
    apply_confusion_acceptance(fits, confusion, params)

    out = {}
    for name, fit in fits.items():
        before = float((results.get("amplitude_before") or {}).get(name, np.nan))
        # The node only writes back on success; the candidate value is what it
        # would have written had the run passed.
        candidate = before * fit.opt_common_factor
        out[name] = {
            "node": "A",
            "status": fit.status,
            "success": bool(fit.success),
            "opt_common_factor": fit.opt_common_factor,
            "sum_corr_offset_mean": fit.sum_corr_offset_mean,
            "sum_corr_offset_mean_err": fit.sum_corr_offset_mean_err,
            "sum_sigma_confusion": getattr(fit, "sum_sigma_confusion", np.nan),
            "sum_sigma_total": getattr(fit, "sum_sigma_total", np.nan),
            "sum_gate_bound": getattr(fit, "sum_gate_bound", np.nan),
            "sum_raw_offset_residual": fit.sum_raw_offset_residual,
            "sum_raw_offset_sigma_total": getattr(fit, "sum_offset_sigma_total", np.nan),
            "amplitude_before": before,
            "candidate_amplitude_after": candidate,
            "amplitude_after": candidate if fit.success else before,
            "failure_reason": fit.failure_reason,
        }
    return out


def replay_analysis(run_dir: Path) -> dict:
    """Re-run the ``21_tomography_analysis`` analysis on the archived raw data."""
    from calibration_utils.tomography_analysis.analysis import (
        apply_acceptance,
        fit_raw_data,
        process_raw_dataset,
    )

    params = _parameters(run_dir)
    results = _results(run_dir)
    confusion = _confusion(run_dir, results)
    raw = xr.open_dataset(run_dir / "raw.h5")
    summary = process_raw_dataset(raw, params, confusion)
    _, fits = fit_raw_data(summary, params)
    apply_acceptance(fits, confusion, params)

    out = {}
    for name, fit in fits.items():
        before = float((results.get("amplitude_before") or {}).get(name, np.nan))
        factor = getattr(fit, "write_back_factor", fit.opt_amplitude_factor)
        out[name] = {
            "node": "B",
            "status": fit.status,
            "success": bool(fit.success),
            "analysis_gain": getattr(fit, "analysis_gain", fit.opt_amplitude_factor),
            "analysis_gain_err": getattr(
                fit, "analysis_gain_err", fit.opt_amplitude_factor_err
            ),
            "amplitude_factor_opt": getattr(fit, "amplitude_factor_opt", np.nan),
            "phase_offset": fit.phase_offset,
            "k_two_param": fit.amplitude_factor_two_param,
            "write_back_factor": factor,
            "peak_distance_before": getattr(fit, "peak_factor_before", np.nan),
            "peak_distance_after": getattr(fit, "peak_factor_after", np.nan),
            "amplitude_factor_opt_err": getattr(fit, "amplitude_factor_opt_err", np.nan),
            "direction_ok": getattr(fit, "write_back_direction_ok", None),
            "amplitude_before": before,
            "amplitude_after": before * float(factor),
            "amplitude_after_if_multiplied_by_k": before
            * float(getattr(fit, "analysis_gain", fit.opt_amplitude_factor)),
            "failure_reason": fit.failure_reason,
        }
    return out


def main(argv: list[str]) -> int:
    """Replay every run directory given on the command line and print JSON.

    ``--out PATH`` writes the JSON to a file as well. The QUA logger prints its
    session banner on stdout when ``qm`` is imported, so a file artifact must not
    be produced by redirecting stdout.
    """
    out_path = None
    if "--out" in argv:
        index = argv.index("--out")
        out_path = Path(argv[index + 1]).resolve()
        argv = argv[:index] + argv[index + 2 :]
    if not argv:
        print(__doc__)
        return 2
    payload = {}
    for argument in argv:
        run_dir = Path(argument).resolve()
        name = run_dir.name
        if "tomography_prep" in name:
            payload[name] = replay_prep(run_dir)
        elif "tomography_analysis" in name:
            payload[name] = replay_analysis(run_dir)
        else:
            print(f"skip {name}: not a tomography run directory", file=sys.stderr)
    text = json.dumps(payload, indent=2, default=float)
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
