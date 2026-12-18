# phy763-tomography-tuneup

Two Qualibrate nodes added for the PHY 763 final project (Tomography Tune Up). This repo **contains only the new nodes** — no chip state, no wiring, no `.venv`, and no measurement data.

## What this is

| Node | File | What it does | Writes back |
|---|---|---|---|
| A `20_tomography_prep` | `qualibration_graphs/superconducting/calibrations/1Q_calibrations/20_tomography_prep.py` | Sweeps the shared amplitude factor c of `prep_y90` so that the sum of the Z-basis two-state expectation values $D_Z(c)$ crosses zero (the other two lines serve only as controls); the zero crossing is the amplitude correction for π/2 preparation | `q.xy.operations["prep_y90"].amplitude` |
| B `21_tomography_analysis` | `qualibration_graphs/superconducting/calibrations/1Q_calibrations/21_tomography_analysis.py` | Sweeps the amplitude of `analysis_y90` and fits the whole fringe (the peak serves only as an initial value, because the first derivative is zero at an extremum); the criterion is contrast $S \approx 4f-2$ with a small residual phase | `q.xy.operations["analysis_y90"].amplitude` |

The interfaces, criteria, mathematical formulas, known limitations, and open-item list of both nodes are all frozen in `BLUEPRINT.md`. Read it before making changes; it is the sole contract.

## Prerequisites (prior calibrations)

The nodes in this repo do not redo the first two stages; the first two stages use the existing nodes from `qolab-start`:

1. `04b_power_rabi` — π pulse amplitude (x180). `07_iq_blobs.py:38` and `:42` list it as a prerequisite.
2. `07_iq_blobs` — discrimination threshold and confusion matrix, written back to `qubit.resonator.confusion_matrix` (`07_iq_blobs.py:259-260`).

Execution order: 04b → 07 → A → B. B writes back only `analysis_y90` (the analysis location) and does not touch the preparation angle, so after B there is **no need** to go back and rerun A;
conversely, once A changes the preparation amplitude, B must be rerun (B's criterion assumes the preparation is calibrated). For the rationale, see `BLUEPRINT.md` §4.2.

## Environment: point at qolab-start's .venv

This repo has no virtual environment of its own. All commands use the `.venv` under `qolab-start` (Python 3.12.14, qualibrate 1.5.1, qm-qua 1.4.1):

```
QOLAB="../qolab-start"
"$QOLAB/.venv/bin/python" --version
```

The node files import `quam_config` (`04b_power_rabi.py:15`) and `calibration_utils` (`:16-23`), both of which live under `qolab-start/qualibration_graphs/superconducting/`. Therefore the runtime sys.path must include the parent of those two directories, for example:

```
export PYTHONPATH="$QOLAB/qualibration_graphs/superconducting:$PYTHONPATH"
```

`Quam.load()` reads qualibrate's `[quam] state_path` or the cwd; **do not load the nodes from the `qolab-start` repo root**, where unrelated JSON under `Tutorials/` would be pulled in as well (observed error: `Unexpected attribute '_default' in Quam`).

## Putting the nodes into qolab-start

This repo's directory structure corresponds one-to-one with `qolab-start/qualibration_graphs/superconducting/`; deployment uses symlinks at the same relative paths (no copying, and no changes to qolab-start's git contents):

```
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --check  --qolab-start "$QOLAB"  # only lists the links that would be created
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --apply  --qolab-start "$QOLAB"  # creates symlinks
"$QOLAB/.venv/bin/python" scripts/uninstall_from_qolab_start.py --apply --qolab-start "$QOLAB"  # removes only links pointing to this repo
```

`--qolab-start` can also be provided by the `QOLAB_START`/`QOLAB` environment variables (the scripts have no hard-coded absolute paths). Five links: the two node files, `calibration_utils/tomography_common`, `tomography_prep`, `tomography_analysis`.

- Idempotent: rerunning `--apply` does not recreate existing links.
- Refuses to bypass: if the target already exists and is not a link pointing to this repo, both `--check` and `--apply` exit 1, and **the entire apply performs no writes**.
- Uninstall removes only links pointing to this repo; real files and other people's links are never touched.

For the full description of the environment (local offline vs. lab machine, `state.json` and `[quam] state_path`, first-run checkpoints), see **`SETUP.md`**.

Nodes inside `qolab-start` are auto-discovered as soon as they are placed in `calibrations/1Q_calibrations/`; no registration is needed (`calibrations/README.md:97`).

## Running the synthetic-data tests

No QOP, no `state.json`, and no GUI are needed. The tests only call `calibration_utils`'s `process_raw_dataset`/`fit_raw_data` and the deployment scripts' filesystem behavior (the analysis module must not import `qm.qua` or `quam`):

```
PYTHONPATH=qualibration_graphs/superconducting "$QOLAB/.venv/bin/python" -m pytest tests/synthetic -q
```

Currently **85 tests** (77 node and analysis tests + 8 deployment-script tests); actually run locally: `85 passed`. Acceptance numbers for injected errors, recovered values, tolerances, control groups, and measurements of the two nodes are in `BLUEPRINT.md` §6; deployment-script behavior (`--check` writes no files, idempotence, refusing to bypass, removing only its own links) is also in `SETUP.md` §B-4.

## What the repo does not contain

- No chip state (`state.json`, `wiring.json`, `quam_state/`): that lives on the lab side or in qualibrate's `[quam] state_path`, managed by `qolab-start`'s `init_repo.py` / `manage_state_and_wiring.py`.
- No `.venv`, no measurement data, no node execution results (stored in qualibrate's storage).
- No copies of `qolab-start` files; the only coupling is symlinks and import paths.

## Directory

```
qualibration_graphs/superconducting/calibrations/1Q_calibrations/   # the two node files
qualibration_graphs/superconducting/calibration_utils/tomography_prep/
qualibration_graphs/superconducting/calibration_utils/tomography_analysis/
scripts/                                                            # deployment scripts (install/uninstall into qolab-start)
SETUP.md                                                            # environment doc: local offline vs. lab machine
tests/synthetic/                                                    # synthetic-data generators and tests
tests/data/                                                         # generated test data (not version-controlled)
```
