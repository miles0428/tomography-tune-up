# RUNPLAN — How to spend 5 minutes of machine time

Everyone gets 5 minutes (300 s). This document governs **submission count**, not shots — because the former is what actually eats the budget.

## 0. Budget

| reset type | shot cycle | A: 41×4×500 | B: 41×2×500 | A+B |
|---|---|---|---|---|
| thermal, 5·T1 = 50 µs | 55.16 µs | 4.52 s | 2.26 s | 6.78 s |
| active, 10 µs | 15.16 µs | 1.24 s | 0.62 s | 1.86 s |

300 s minus A+B leaves 293 s (thermal). So the limiting factor is not machine time but **each compile + queue + retry**.
Plan: 3 submissions + 1 reserve. At an estimated 30–60 s per compile and queue, about 90–180 s total, still within budget.

---

## 1. Submission 0 (costs no machine time): four things before starting

Confirm these four items in the GUI or in Python first; if any one fails, do not make the first submission.

**(a) provenance line** — printed when the node is loaded; no execution needed:

```
[q1] load provenance prep=prep_y90 source=<loaded|created|calibrated> amplitude=… template(y90)=… ratio=…
```

On the first run, expect `created` (ratio 1.000). If you already see `calibrated`, someone has run this node on this machine — first confirm whether that is the state you want.

**(b) whether confusion is present and correct**:

```python
import json, pathlib
st = json.loads(pathlib.Path("quam_state/state.json").read_text())
for q, v in st["qubits"].items():
    cm = v.get("resonator", {}).get("confusion_matrix")
    print(q, cm)
```

Criterion: all four values (g_g, g_e, e_g, e_e) are in (0,1), and |e_e − e_g| ≥ 0.10 (the node's own `min_confusion_contrast` default). If confusion is missing, run `07_iq_blobs` first; that is a prerequisite, not this node's work.

**(c) x180 is fresh**: `st["qubits"][<q>]["xy"]["operations"]["x180"]["amplitude"]` is nonzero; also check it against the state's generation time (the cloud state is currently updated hourly). With a fresh state, **do not rerun `04b_power_rabi`**.

**(d) Check the GUI parameters against `parameters.py` once**. The qualibrate GUI keeps the values entered last time; pressing Run directly uses the leftover parameters instead of the defaults. This is the most common one-time waste.

---

## 2. Submission 1 — pilot (0.07 s machine time, thermal)

Do not change code for the pilot; just shrink the sweep with the existing parameters (node A):

| Parameter | Value |
|---|---|
| `num_shots` | `100` |
| `min_common_factor` | `0.99` |
| `max_common_factor` | `1.01` |
| `common_factor_step` | `0.01` |

→ 3 points, 4 lines, 100 shots per point = 3×4×100×55.16 µs ≈ **0.066 s**.

**Verify these four immediately after submitting** (this is the only reason the pilot exists — four assumptions that can only be checked on the machine are tested at once):

1. `results["raw"].sizes["shot"] == 100` (if there is no shot dimension, or the dimension is 3 rather than 100, the dimension-order assumption of `save_all`/the fetcher is wrong)
2. All four stream tags are in `results["raw"]`: `Zplus`/`Zminus`/`Yplus`/`Yminus` (node A's four lines; node B uses the two branches `plus`/`minus`, deliberately not sharing a basis)
3. No point has all-identical values (all 0 or all 1 means that qubit has no handle; the analysis will read $E$ as +1 without raising an error)
4. After write back, re-read `state.json`: the `prep_y90` operation should exist, and `amplitude` has been updated

**If any one of the four fails, stop** and bring back `results` and the log. Do not go on to submit a 2nd time — that only reproduces the same error with more machine time.

---

## 3. Submission 2 — node A full sweep (4.52 s, thermal)

Use all default parameters (41 points, 0.80→1.20, step 0.01, `num_shots=500`).

Acceptance (the node judges it itself, but check the numbers yourself):

| Check | Criterion |
|---|---|
| common-factor zero point | \|c\* − 1\| ≤ 0.20 (`success_tolerance_in_common_factor`) |
| slope | \|dD_Z/dc\| in [2.5, 3.7] (ideal value π) |
| sum after correction | sweep average \|S_Z\| ≤ 0.05 |
| sum before correction | sweep average S_Z agrees with `2(e_g − g_e)`, within 3σ |
| x180 deviation | \|arcsin L_4\| ≤ 0.10 rad is success; above that is only a warning |

---

## 4. Submission 3 — node B full sweep (2.26 s, thermal)

Use default parameters (`min_amplitude_factor` 0.50, `max_amplitude_factor` 1.50, `amplitude_factor_step` 0.025 → 41 points).

Acceptance: the fitted $k$ is within 1 ± 0.20; `contrast` ≥ `min_contrast` (1.6) minus 2σ; $\chi^2_{\rm red}$ is close to 1 (the model and the data are on the same scale; the previous fix addressed exactly this).

**A must be success before B**, because B's criterion assumes the preparation is calibrated. If A is only a warning (large residual $\delta_y$), B's $k$ is systematically biased ($k_{\rm fit}-1 = -2\delta_y/\pi$), and this shift will be misrecorded as an error in the analysis pulse.

---

## 5. Degradation order when only one submission remains

1. **Do A only** (4.52 s). A is the primary criterion and also the core of the assignment.
2. **Change B to 21 points**: `min_amplitude_factor=0.75`, `max_amplitude_factor=1.25`, `amplitude_factor_step=0.025` → 1.16 s. The fringe is still enough for a fit; only the uncertainty of $k$ becomes larger.
3. **If neither can be done, do only the pilot**, and bring the shape problem back and fix it. A usable 3-point dataset beats an unusable 41-point one.

---

## 6. Abort rules (stop when triggered; do not make the next submission)

- the pilot's shot dimension is not equal to `num_shots`
- an all-identical qubit appears (no handle)
- the `prep_y90` just written back is not found in `state.json`
- on the second run, provenance still shows `created` (meaning the state did not persist; all later write backs are untrustworthy)
- `outcome` is `failed` and the reason is missing confusion — first run `07_iq_blobs` to fill the gap
- **`04b_power_rabi` reports success but the calibrated x180 amplitude changes by more than ±50%** (actually measured case: 0.09144 → 0.03540, ×0.39). When the readout has no contrast, the Rabi fit still extracts a period and returns success — this is a silent wrong answer. On seeing such a ratio, revert to the original value and fix the readout first.
- **`07_iq_blobs` contrast < 0.80** (|e_e − e_g|). When actually measured and broken, it is 0.010 (fidelity 0.508); normal is 0.90 or above.

---

## 7. Things not to do within the 5 minutes

- **Do not rerun `04b_power_rabi` and `07_iq_blobs`**, unless Submission 0 finds a problem with x180 or confusion. Each takes one submission.
- **Do not run 100 points**. The "100 points, 40 s" written in the proposal is an estimate under the readout 2.0 µs parameter set; it cannot be mixed with the implemented 41 points, readout 2.5+2.5 µs.
- **Do not skip the pilot and go straight to the full sweep**.
- **Do not change parameters and code within the same machine time**: once the program is changed, previously submitted data can no longer be compared as the same batch.

---

## 8. Rollback

This node writes back only two fields (`prep_y90.amplitude`, `analysis_y90.amplitude`) and does not touch `x180`/`x90`/`y90`/`-y90`. To return to before calibration, set the `amplitude` of these two operations back to the template gate's value (the amplitude of `y90` and `-y90`), or directly restore the state at that point in time from qualibrate's state history.


---

## 9. Cold-return gate (the first window after the fridge warms up)

The fridge warmed up for six days from 2026-11-24 and returned cold on 11/30, followed by a recalibration period. After cold return, **do not run 20/21 directly**; follow this order:

| Step | Node | Pass condition |
|---|---|---|
| 1 | `02a_resonator_spectroscopy` | resonator dip in the expected frequency band, contrast visible |
| 2 | `02b_resonator_spectroscopy_vs_power` | the selected readout power is still in the linear region |
| 3 | `04b_power_rabi` | amplitude change within ±20%; a ratio like ×0.39 means the readout is not good yet |
| 4 | `07_iq_blobs` | **\|e_e − e_g\| ≥ 0.80**, otherwise stop |
| 5 | `20_tomography_prep` | slope in [2.5, 3.7], \|c*−1\| ≤ 0.20, after correction \|S_Z\| ≤ 0.05 |
| 6 | `21_tomography_analysis` | k ∈ [0.80, 1.20], contrast ≥ 4f−2 − 2σ |

If step 4 fails, stop — this is the only gate in this round that truly blocks "fitting on noise". Also, after cold return, rerun `pull_state.py` first; do not reuse the local state from before the warm-up (it carries the broken x180 and confusion).
