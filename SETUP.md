# SETUP — Get the two nodes running

This document has two tracks; **do not mix them**:

| Track | Purpose | Needs QPU? | Needs `state.json`? | Verified locally? |
|---|---|---|---|---|
| (A) Local offline | Edit code, run synthetic tests, `py_compile` | No | No | ✅ All actually run |
| (B) Lab machine | Install the nodes into lab's `qolab-start`, calibrate on hardware | Yes | Yes | ⚠️ Only deployment scripts and config resolution verified locally; the rest is marked "not verified locally" |

This repo contains no `state.json`, no `.venv`, and no measurement data. All hardware-related steps must be done on the lab machine.

---

## (A) Local offline: no QPU, no state

In the node files, `Quam.load()` appears only inside the function bodies of `custom_param` / `create_qua_program` / `update_state` (noted at `20_tomography_prep.py:73-75`), so **importing and analysis-layer tests need no chip state at all**. The 85 synthetic tests touch only `calibration_utils`'s `process_raw_dataset` / `fit_raw_data` and the deployment scripts' filesystem behavior.

### A-1 Borrow `qolab-start`'s `.venv`

This repo has no virtual environment of its own (`.gitignore` also excludes `.venv/`). Use the sibling `qolab-start/.venv`:

```bash
cd phy763-tomography-tuneup
QOLAB="../qolab-start"
"$QOLAB/.venv/bin/python" --version          # → Python 3.12.14 (actually measured)
```

### A-2 Run the tests (the one command to remember)

```bash
cd phy763-tomography-tuneup
PYTHONPATH=qualibration_graphs/superconducting \
  ../qolab-start/.venv/bin/python -m pytest tests/synthetic -q
```

Locally actually measured last line: `85 passed, 25 warnings in 3.48s` (77 node/analysis tests + 8 deployment-script tests).

`PYTHONPATH` pointing at this repo's `qualibration_graphs/superconducting` is so that `calibration_utils.*` can be imported; upstream `calibration_utils` has no `__init__.py`, so the two roots merge into the same namespace package. Actually measured (with both roots given):

```
calibration_utils.tomography_common.expectation -> <repo>/qualibration_graphs/superconducting/calibration_utils/tomography_common/expectation.py
calibration_utils.tomography_prep.analysis      -> <repo>/qualibration_graphs/superconducting/calibration_utils/tomography_prep/analysis.py
calibration_utils.iq_blobs.analysis             -> <qolab-start>/.../calibration_utils/iq_blobs/analysis.py
quam_config                                     -> <qolab-start>/.../quam_config/__init__.py
```

The same `PYTHONPATH` is also what the lab-side node execution needs (see B-5).

### A-3 Syntax check

```bash
../qolab-start/.venv/bin/python -m py_compile \
  scripts/install_into_qolab_start.py scripts/uninstall_from_qolab_start.py \
  tests/synthetic/test_deploy_scripts.py
```

### A-4 What **cannot be verified** locally (do not take a green light as permission to run on hardware)

- Whether `Record_state_updates` really writes `prep_y90` / `analysis_y90` into `state.json` (BLUEPRINT §8.7).
- The dimension order returned by `buffer(N).save_all(tag)` on QOP (§8.2, §8.8).
- Whether `qubit.xy.play(op, amplitude_scale=a)` is accepted for a newly created operation (§8.4).
- Whether the nodes are discovered by the qualibrate library (requires a real `qolab-start` project).

---

## (B) Lab machine: rebuild environment → install nodes → run on hardware

### B-0 Pre-flight inventory (confirm these three things first, or you will get stuck later)

```bash
# 1. Python and package versions
cd /path/to/qolab-start && .venv/bin/python --version
# 2. qualibrate's active project (anything other than demo_project passes the first step)
.venv/bin/qualibrate project current
# 3. Whether state.json exists (an empty directory does not report an error, see B-3)
find /path/to/qolab-start -name state.json
```

Local status (for comparison): `~/.qualibrate/config.toml` has `project = "demo_project"`, `calibration_library.folder = ~/.qualibrate/calibrations`, and **no `[quam] state_path`**; `find` finds no `state.json` anywhere in `qolab-start`. That is: this local machine can run only (A); (B) must start from B-1 on the lab machine.

### B-1 Rebuild the Python environment (`uv sync`)

`qolab-start` manages its environment with uv, pinned in `pyproject.toml` (`uv.lock` is locked):

| Package | pin | Source |
|---|---|---|
| `quam` | `==0.6.0` | `pyproject.toml:13` |
| `qm-qua` | `==1.4.1` | `pyproject.toml:16` |
| `qualang-tools` | `==0.22.0` | `pyproject.toml:14` |
| `qualibrate` | `>=1.0.2` (locally installed 1.5.1) | `pyproject.toml:15` |
| Python | `>=3.11,<3.13` (locally 3.12.14) | `pyproject.toml:7` |

```bash
cd /path/to/qolab-start
git rev-parse HEAD          # local upstream HEAD is a0cff53; aligning on the lab side is recommended
uv sync                     # build .venv per uv.lock (qolab-start/README.md:34)
.venv/bin/python --version  # should be 3.12.x
```

> The first `uv sync` downloads hundreds of MB; a foreground shell may time out — run it in the background or increase the timeout. **Locally `uv sync` was not rerun (the existing `.venv` is reused); this step is `not verified locally, needs lab-side confirmation`.**
> Do not create a separate venv inside `phy763-tomography-tuneup`: the nodes do not import this repo's third-party packages; they need only `qolab-start`'s environment.

### B-2 qualibrate's three paths: project, calibration_library.folder, `[quam] state_path`

The platform defines "a project" as the folder `qolab-start/qualibration_graphs/superconducting/calibrations/<project-name>/`:

| Setting | Value (for these nodes) | Written by |
|---|---|---|
| `qualibrate.project` | `1Q_calibrations` (= that folder name) | `init_repo.py` → `qualibrate project create/switch` |
| `[qualibrate.calibration_library] folder` | `<qolab-start>/qualibration_graphs/superconducting/calibrations/1Q_calibrations` | Same as above |
| `[quam] state_path` | `<...>/calibrations/1Q_calibrations/quam_state` | Same as above (`--quam-state-path`) |
| `[qualibrate.storage] location` | `<...>/calibrations/1Q_calibrations/data` | Same as above (`--storage-location`) |

Official procedure (`qolab-start/README.md` Quick Start, `:34`, `:36`):

```bash
cd /path/to/qolab-start
source .venv/bin/activate
python3 init_repo.py        # asks whether to run iqcc-cloud setup, and registers each calibrations/* as a project one by one
```

The shape of the commands it actually runs (`init_repo.py:219-247`):

```bash
qualibrate project create <folder-name> \
  --storage-location      <calibrations>/<folder-name>/data \
  --calibration-library-folder <calibrations>/<folder-name> \
  --quam-state-path       <calibrations>/<folder-name>/quam_state \
  -y
qualibrate project switch <folder-name>
```

`qualibrate project create --quam-state-path` writes the value into `[quam] state_path` (`fill_project_quam_state_path` at `qualibrate_config/core/project/create.py:64-72` writes `["quam"]["state_path"]`).

**`[quam] state_path` is the key qualibrate actually reads**: verified locally by calling the resolver directly with a temporary config —

```
$ python -c "from qualibrate.core.config import get_settings, get_quam_state_path; ..."
resolved state_path: <temporary-directory>/quamprobe/state
```

Two things to note:

1. The `qualibrate config` CLI has **no** `--quam-state-path` option (`qualibrate config --help` actually measured); the state path is a project-level setting, so use `project create` or directly edit the `[quam]` section of `~/.qualibrate/config.toml`. Hand-editing the latter is `not verified locally, needs lab-side confirmation` (we deliberately do not touch `~/.qualibrate` locally).
2. Do not leave the lab machine on `demo_project`: its library folder points to `~/.qualibrate/calibrations` (demo nodes), which is unrelated to the two nodes you deploy into `qolab-start`.

Verification:

```bash
.venv/bin/qualibrate project current          # → 1Q_calibrations
grep -n -A3 '^\[quam\]' ~/.qualibrate/config.toml   # should contain state_path = "<...>/quam_state"
grep -n -A3 '^\[qualibrate.calibration_library\]' ~/.qualibrate/config.toml  # folder points to 1Q_calibrations
```

### B-3 Generate `state.json` / `wiring.json`

**An empty state directory does not raise an error**: `Quam.load()` prints only one line, `No JSON files found in directory …`, and the returned machine has no qubits. So "the node ran without crashing" does not mean the state is valid; you must check the qubit count.

Generation procedure (`qolab-start/qualibration_graphs/superconducting/quam_config/README.md:55-72`):

```bash
cd /path/to/qolab-start/qualibration_graphs/superconducting/quam_config
# 1) Paste the wiring_examples/ file matching the lab hardware in full into generate_quam.py and edit the IP / instruments / qubit id
python generate_quam.py          # generates wiring.json and a skeleton state.json into the state_path from B-2
# 2) Choose the populate script per the hardware and fill in reasonable initial values
python populate_quam_lf_mw_fems.py    # OPX1000; for OPX+/Octave use populate_quam_opxp_octave.py
```

(`populate_quam_lf_mw_fems.py:31` first calls `Quam.load()`; `:340-341` then calls `machine.save()`.)

**The two steps above require a QOP connection and real wiring: `not verified locally, needs lab-side confirmation`.** Passing criterion (run inside the `calibrations/1Q_calibrations/` directory, not at the repo root):

```bash
cd /path/to/qolab-start/qualibration_graphs/superconducting/calibrations/1Q_calibrations
ls "$STATE"/state.json "$STATE"/wiring.json
PYTHONPATH=.. /path/to/qolab-start/.venv/bin/python -c \
  "from quam_config import Quam; m=Quam.load(); print(len(m.qubits), bool(m.wiring))"
# must have qubits > 0 and non-empty wiring; 0 means no state, not "the node is broken"
```

> Why the nodes cannot be loaded from the `qolab-start` root: it recursively scans JSON under `Tutorials/`, and the error becomes `Unexpected attribute '_default' in Quam` (actually measured locally).

### B-4 Deployment: install the nodes into `qolab-start` with one command

The scripts use **symlinks at the same relative paths** (no copying, no changes to `qolab-start`'s git contents). Five payload items:

```
.../calibrations/1Q_calibrations/20_tomography_prep.py
.../calibrations/1Q_calibrations/21_tomography_analysis.py
.../calibration_utils/tomography_common/        (contains __init__.py, expectation, ops, replay)
.../calibration_utils/tomography_prep/
.../calibration_utils/tomography_analysis/
```

```bash
cd /path/to/phy763-tomography-tuneup
QOLAB=/path/to/qolab-start

# 1) First see what it intends to do (writes nothing; non-zero means a conflict)
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --check  --qolab-start "$QOLAB"

# 2) Create the links (lists each one and verifies it resolves into this repo)
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --apply  --qolab-start "$QOLAB"

# 3) Uninstall (removes only links pointing to this repo; touches nothing else)
"$QOLAB/.venv/bin/python" scripts/uninstall_from_qolab_start.py --apply --qolab-start "$QOLAB"
```

- `--qolab-start` can be omitted and supplied instead by the `QOLAB_START` or `QOLAB` environment variable; **the scripts have no hard-coded absolute paths**, and if neither is given they report an error and exit immediately.
- Idempotent: rerunning `--apply` returns `created 0 link(s)`, and existing links' mtime is unchanged.
- **Refuses to bypass**: if a target path already exists and is not a link pointing to this repo (a real file / a link pointing elsewhere), both `--check` and `--apply` exit 1, list the conflicting items, and **the entire apply performs no writes** (not merely skipping that item).
- Uninstall removes only links that resolve into this repo; real files and other people's links are marked `[skip]` and left in place.
- Locally, only `--check` was run against the real `qolab-start` (read-only; result: all 5 items `[create]`, 0 conflicts, and `qolab-start`'s `git status` is still empty).

Verify deployment success (no GUI needed):

```bash
ls -l "$QOLAB/qualibration_graphs/superconducting/calibrations/1Q_calibrations/" | grep tomography
cd "$QOLAB" && git status --porcelain      # only untracked symlinks will appear
```

### B-5 Execution order and `PYTHONPATH`

```
04b_power_rabi  →  07_iq_blobs  →  20_tomography_prep  →  21_tomography_analysis
(x180 amplitude)      (threshold + confusion)   (sweep the shared amplitude factor c, write back prep_y90.amplitude)
                                                 (sweep analysis_y90 amplitude, fit the whole fringe, write back analysis_y90.amplitude)
```

- 04b and 07 are prerequisites: `20` needs a sensible x180 and needs `confusion_matrix` (written back at `07_iq_blobs.py:259-260`); when confusion is missing, the node records `source` as `unknown` and carries a tier label in the result, and does not silently apply defaults.
- Once A changes the preparation amplitude, B must be rerun (B's criterion assumes the preparation is calibrated); conversely, B writes back only `analysis_y90` and does not touch the preparation angle, so after B there is no need to go back and rerun A (`BLUEPRINT.md` §4.2).
- For the GUI (`qualibrate start`), qualibrate sets sys.path itself; only **running the node files directly on the CLI** needs:

```bash
export PYTHONPATH="$QOLAB/qualibration_graphs/superconducting:$PYTHONPATH"
cd "$QOLAB/qualibration_graphs/superconducting/calibrations/1Q_calibrations"
```

### B-6 Three checkpoints for the first run

1. **Nodes discovered**: `20_tomography_prep` and `21_tomography_analysis` appear in the library list (files under `calibrations/1Q_calibrations/` are scanned automatically; no registration needed). `not verified locally` (requires a real qualibrate project).
2. **Provenance line**: at the start the node prints the origin of `prep_y90` / `analysis_y90` —
   - On the first run, `created` is expected (copied from the template `y90`, ratio 1.000);
   - On the second run, `loaded` is expected, with the value equal to the amplitude written back last time. Still `created` ⇒ persistence failed (BLUEPRINT §8.7).
3. **State written to file**: `grep -c prep_y90 "$STATE/state.json"` should be ≥ 1, and those entries have `length` / `axis_angle` / `amplitude`. This step is the one assumption that "does not blow up on failure"; you must read the log.

Also check two data-layer signals while you are at it (already built into the nodes): `results["raw"].sizes["shot"] == num_shots` (warns on mismatch), and "a qubit has the same value on every shot" is judged failed and not fitted (the `n` stream has been removed; see BLUEPRINT §11 F5-3).

---

## (C) Items not verified locally, needing lab-side confirmation

| Item | Why it cannot be verified locally |
|---|---|
| Rebuilding `uv sync` from scratch | Locally the existing `.venv` is reused; not reinstalled (installing packages is a restriction of this task) |
| Hand-editing `[quam] state_path` on an existing project (without `project create`) | Would touch `~/.qualibrate`; deliberately not done locally |
| `generate_quam.py` / `populate_quam_*.py` produce state | Requires a QOP connection and real wiring |
| `Quam.load()` reads a non-empty machine under the lab project | No state |
| qualibrate library picks up the two new nodes | Requires a real project and GUI |
| `record_state_updates()` writes the new operation into `state.json` | Requires hardware (BLUEPRINT §8.7) |
| Dimension order of `buffer(N).save_all(tag)`, and acceptance of `amplitude_scale` for a new operation | Requires QOP (§8.2, §8.8, §8.4) |

---

## (D) One-page quick reference

```bash
QOLAB=/path/to/qolab-start

# Local (no QPU / state needed)
cd phy763-tomography-tuneup
PYTHONPATH=qualibration_graphs/superconducting "$QOLAB/.venv/bin/python" -m pytest tests/synthetic -q

# Lab machine
cd "$QOLAB" && uv sync && python3 init_repo.py && .venv/bin/qualibrate project current
cd phy763-tomography-tuneup
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --check --qolab-start "$QOLAB"
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --apply --qolab-start "$QOLAB"

# Order: 04b → 07 → 20 → 21 (after rerunning 20 you must rerun 21; after 21 no need to go back)
```
