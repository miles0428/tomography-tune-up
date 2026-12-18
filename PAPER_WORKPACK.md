# PAPER WORKPACK — What can be written now

The dilution refrigerator is warming up from 11/24–11/30, and the QPU is unavailable. This document splits the manuscript into "can write now" and "must wait for hardware"; every number that can be written comes with its source for direct citation.

---

## A. The five sections that can be written now

### A-1 Introduction (writable, no new data needed)

Material:
- tomography consists of three stages, "preparation pulse → projection rotation → Z readout", and SPAM error lands in all four expectation values at once.
- The laboratory's existing nodes cover readout (`07_iq_blobs`) and π pulses (`04b_power_rabi`), and **do not cover the two ±π/2 rotations used by tomography**.
- The definition of novelty is "relative to the laboratory's existing code", as worded in the rubric.

Concrete facts that can be cited:
- `07_iq_blobs.py:259-260` writes back `qubit.resonator.confusion_matrix`.
- The operation list in `04b_power_rabi.py:153` includes `y90`/`-y90`, but the node only calibrates `x180`.

### A-2 Theory (all writable, numerically verified)

The closed forms ($S_Z$, $D_Z$, $D_X$ and the four lines) are frozen in `BLUEPRINT.md` §2; the maximum deviation between the independent rederivation and the unitary-matrix comparison is **4.4×10⁻¹⁶**, with the catalogue in `.task_state/math_tomography-criteria_20261123.md`.

Three key conclusions that can be written directly:
1. **A single basis is blind to the antisymmetric component of the sum** — the Jacobian has rank 1 ($S_Z$ is zero along the entire line $\varepsilon_+ = -\varepsilon_-$), so node A uses the zero of $D_Z$ rather than "sum = 0".
2. **The zero of $D_Z$ is unique**: the second zero lies at $c \approx 2.9$, so the 41-point window $[0.8, 1.2]$ will not catch it by mistake.
3. **$\delta_y$ and $\delta_x$ are separated by the algebraic structure**: the Jacobian is exactly upper triangular, with condition number 1.41.
4. The attainable upper bound is **$D_{\max} = 2(1 - g_e - e_g) = 4f - 2$** ($f$ = readout fidelity); the threshold 1.6 is equivalent to $f \ge 0.90$ only when $\delta_x = 0$, and the manuscript must state this explicitly, or it will contradict the tolerance boundary.

### A-3 Methods (writable, and now backed by hardware evidence)

- Node A: sweep $c \in [0.80, 1.20]$ over 41 points with 500 shots per point, collecting all four lines simultaneously; a weighted linear fit gives the zero of $D_Z$.
- Node B: sweep the analysis amplitude factor $a \in [0.50, 1.50]$ over 41 points, perform a least-squares fit to the entire fringe, using the peak only as an initial value.
- **All per-shot raw data are stored in `results["raw"]`**, with dims $(qubit, shot, sweep)$ and variables `state_Zplus`/`state_Zminus`/`state_Yplus`/`state_Yminus`.
- Three-state outcome (success/prerequisite_warning/failed); warning does not block.
- Three levels of replay provenance (results → namespace → machine), each record carrying a tier tag.

Four items verified on hardware (can be written as "implemented and verified on hardware"):
| Hypothesis | Actually measured |
|---|---|
| The shot dimension exists and equals `num_shots` | dims `{qubit:1, shot:100, common_factor:3}` |
| All four branch streams are present | `state_Zplus`/`state_Zminus`/`state_Yplus`/`state_Yminus` |
| No qubit has all-identical values (missing handle) | Passed |
| The operation written back reaches state | `prep_y90` saved to file |

### A-4 Results (can write "synthetic + hardware pipeline verification")

Synthetic verification (all actually run; source `.task_state/paper_claim_ledger_20261123.md`):
- $c^\ast$ recovery 0.96529 ± 0.00310; $\arcsin L_4$ = 0.05707 ± 0.01458; $k$ three-parameter 0.99251 ± 0.01406; two-parameter bias −3.34%.
- Machine time for 41 points × 500 shots: node A 4.52 s, node B 2.26 s (55.16 µs/shot); under active reset 1.24 s/0.62 s.

Hardware pipeline verification (2026-11-24, Q1 pilot + full 41-point sweep):
- 82 000 shots, wall clock 36.5 s, about 4.5 s of beam time; data landed on disk complete.
- The node itself judged **failed**: $|dD_Z/dc| = 0.076$ (should be about 3), sweep mean of $S_Z^{\rm corr}$ +0.595, $S_Z^{\rm raw}$ deviates from the readout prediction by **56σ**.
- **This failure is itself a writable result**: it proves the acceptance chain works — when readout fails, the node refuses to report success instead of giving a pretty wrong number.

### A-5 Reproducibility (writable, materials complete)

- 77 synthetic tests, 8 test files, one-line command: `PYTHONPATH=qualibration_graphs/superconducting ../qolab-start/.venv/bin/python -m pytest tests/synthetic -q`.
- Deployment script `scripts/install_into_qolab_start.py --check/--apply` (symlink, idempotent, refusing to bypass).
- Environment rebuild: `uv sync` (pins: `quam==0.6.0`, `qm-qua==1.4.1`, `qualang-tools==0.22.0`).
- Three bugs that only show up on hardware, with fixes, can be written as a short engineering notes subsection (all committed):
  1. The `XarrayDataFetcher` contract requires "no shot dimension", which conflicts with the per-shot requirement → read `job.result_handles[tag].fetch_all()` instead (commit `9567f68`).
  2. netCDF accepts neither dict attrs (`handle_shapes`, `branch_roles`) nor bool (neither data nor attrs) → JSON conversion and int8/0-1 (commit `815789a`).
  3. `use_state_discrimination` defaults to False; when off it stores only I/Q, and the analysis layer raises KeyError.

---

## B. Four items that must wait for hardware (write as pending first)

| Item | Suggested wording |
|---|---|
| $c^\ast$, $k$ recovery values on hardware | `Measurement pending: the dilution refrigerator is warm for scheduled maintenance (2026-11-24 to 2026-11-30); the calibration is scheduled for the first cold window.` |
| Before/after calibration comparison curves | Same as above, with a caption in the figure slot stating placeholder |
| Actually measured readout fidelity | Can only write "state logged value", cannot write "we measured" |
| Bloch reconstruction error | Omit entirely (this step is not in the study design either) |

---

## C. Two negative results from this hardware run (worth writing, do not waste)

**C-1 Readout drift:** The cloud 17:01 state readout contrast is 0.036 (fidelity 0.51), while the 16:10 record is 0.903 (0.938). Q2 re-measured 07 at 2026-11-24 21:31 and got contrast 0.010, fidelity 0.508 — the g and e clouds completely overlap. **When readout fails, any tomography criterion is merely fitting noise.**

**C-2 Rabi's silent wrong answer:** Running 04b on Q2 at the same time, the node reported `SUCCESSFUL` and changed the x180 amplitude from 0.09144 to 0.03540 (×0.39). Without readout contrast, the Rabi fit still forces out a period and "succeeds". This directly supports the rationale for putting three gates in the node.

---

## D. Suggested timeline wording (Limitations)

> All expectation values reported here are validated against synthetic per-shot data at production settings. A first hardware attempt on 2026-11-24 exercised the full acquisition and analysis path on a single qubit (82 000 shots, 4.5 s of beam time) and was aborted by the node's own acceptance gates: the readout showed no state discrimination (contrast 0.010), which the deposition of the preceding calibration run had already degraded. The dilution refrigerator then entered a scheduled six-day warm period (2026-11-24 to 2026-11-30); the calibration is scheduled for the first cold window after recalibration.

---

## E. Things I can do for you right away

1. Produce the A-4 curves with synthetic data first (already have `figures/make_figures.py`); for the hardware version, wait for the data to come back and only swap the data source.
2. Write C-1/C-2 as a half-page engineering note (can be merged directly into Discussion).
3. Add the cold-return gate and the 04b abort rule to RUNPLAN.
