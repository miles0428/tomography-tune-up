# BLUEPRINT — phy763-tomography-tuneup (final version of nodes A/B)

- Version: v2 final (2026-11-23). Supersedes baseline 1 (same day). This version is rewritten from the four rulings of PHY763-CODE-01; every paragraph in the old version about "writing back y90/-y90, cutting the x90 reference" is void.
- Status: interfaces frozen. The code is already implemented per this document (`20_tomography_prep.py`, `21_tomography_analysis.py`).
- Upstream inputs (cited only, not re-derived): `spec_tomography-tuneup_20261117.md`, `math_tomography-criteria_20261123.md`, `survey_qolab-start_20261117.md`.
- Platform facts are as of `qolab-start` HEAD `a0cff53`; line numbers are in Appendix B.

## 0. The four rulings (this is where this version differs from the old one)

| # | Ruling | What it replaces from the old version |
|---|---|---|
| 1 | Two independent operations: `prep_y90` (axis_angle = +π/2) and `analysis_y90` (axis_angle = −π/2), created idempotently by `tomography_common.ops.ensure_tomography_operations` | Old version wrote back `y90`/`-y90` (which cuts the string reference to `x90`); old version node B swept the length of `-y90` |
| 2 | L4 (= `sin δ_x`) serves only as **acceptance**, not as a target | Old version treated the x180 error as the object of a second sweep (the d factor) |
| 3 | **D_Z is the sole target of node A**; the zero crossing gives `c*` | Old version's two-stage scheme "first sweep the sum (S_Z) to fix the common error, then sweep the difference (D_Z) to fix the asymmetry" |
| 4 | Node B uses the **D_X extrema** of \|±⟩ and sweeps the **amplitude factor a** of `analysis_y90` | Old version swept the duration of `-y90` (and required rerunning A after B) |

Rulings 2/3/4 yield directly: node A needs only one c sweep axis (no more 2D grid over d), node B needs only one a sweep axis, and the two nodes write back **different fields of different operations** (`prep_y90.amplitude`, `analysis_y90.amplitude`), never overwriting each other.

## 1. Symbol table (self-contained in this document; nothing is cited from earlier text)

| Symbol | Meaning | Range/unit |
|---|---|---|
| c | Amplitude factor of `prep_y90` (node A sweep axis) | 0.80–1.20 |
| δ_y | Deviation of `prep_y90`'s actual rotation angle minus π/2; δ_y = (π/2)(c(1+ε_y) − 1) | rad |
| ε_y | Intrinsic deviation at c = 1; δ_y(c=1) = (π/2)ε_y | dimensionless |
| δ_x | Deviation of `x180`'s actual rotation angle minus π | rad |
| a | Amplitude factor of `analysis_y90` (node B sweep axis) | 0.50–1.50 |
| k | Factor of `analysis_y90` to be calibrated; actual rotation angle = (π/2)·a·k | dimensionless, ideally 1 |
| δ_a | (π/2)(a·k − 1) | rad |
| n | Shots per point per state | 500 (default) |
| p | Fraction classified as \|1⟩ | 0–1 |
| E | Expectation value, E = 1 − 2p | −1–1 |
| g_g, g_e, e_g, e_e | Confusion elements, matrix `[[g_g, g_e], [e_g, e_e]]`, rows = prepared state, columns = discrimination result | 0–1 |
| f | Readout fidelity f = (g_g + e_e)/2 | 0–1 |
| L1…L4 | The four measurement lines of node A | −1–1 |
| S_Z, D_Z | Sum L1+L2, difference L1−L2 | −2–2 |
| D_X | Difference M1−M2 of node B | −2–2 |

Row/column semantics of the confusion elements (consistent with `iq_blobs/analysis.py:170-173`): `g_e = P(read e | prepared g)` (false positive), `e_g = P(read g | prepared e)` (false negative), `g_g = P(read g | prepared g)`, `e_e = P(read e | prepared e)`.

**Letter difference from the task card (ruled to implement per the physical quantity; see §7 D-1, D-2)**: the task card writes "S_Z_raw = 2(e_g − g_g)" and "p_corr = (p − e_g)/(e_e − e_g)". Under this document's row/column convention, the additive offset is 2(e_g − g_e) (= 2(false negative − false positive)), and the numerator of the correction formula must be the false positive `g_e`. Substituting g_e = 0.02, e_g = 0.03 literally per the card gives S_Z_raw = −1.90 (measured +0.02), so this document and the code use 2(e_g − g_e) and (p − g_e)/(e_e − g_e).

## 2. Formulas (frozen, not re-derived)

Prepared states (pulse order in time: `x180` first, then `prep_y90`; in matrix notation the rightmost acts first):

1. |psi_1⟩ = R_y(π/2 + δ_y)|0⟩
2. |psi_2⟩ = R_y(π/2 + δ_y) R_x(π + δ_x)|0⟩

Node A's four lines (numerically verified with an independent 2×2 unitary matrix; maximum deviation 4.4e-16; see `tests/synthetic/make_dataset.py::closed_form_check`):

3. L1 = ⟨Z⟩_1 = −sin(δ_y)
4. L2 = ⟨Z⟩_2 = +sin(δ_y)·cos(δ_x)
5. L3 = ⟨Y⟩_1 = 0 (control line, identically zero)
6. L4 = ⟨Y⟩_2 = +sin(δ_x)

Projection rules: 7. After R_x(+π/2), reading Z gives ⟨Y⟩; 8. after R_y(−π/2), reading Z gives ⟨X⟩. L3/L4 use the existing `x90` (axis_angle 0, R_x(+π/2)) as the projector; node B's D_X uses `analysis_y90` (R_y(−π/2)) as the projector.

Criterion quantities:

9. S_Z = L1 + L2 = −sin(δ_y)·(1 − cos δ_x)
10. D_Z = L1 − L2 = −sin(δ_y)·(1 + cos δ_x)
11. dD_Z/dc = −(π/2)(1 + ε_y)(1 + cos δ_x); at δ_x = 0 it is −π
12. Take the zero crossing of the linear least-squares fit in c to obtain c*; D_Z(c*) = 0 is equivalent to δ_y = 0 (since 1 + cos δ_x ≠ 0)
13. Write back: `prep_y90.amplitude *= c*`
14. Acceptance: δ_x = arcsin(L4)
15. Acceptance (readout side; both sides must close): (a) the **uncorrected** S_Z sweep average as actually measured must equal the confusion-predicted `2(e_g − g_e)`, with tolerance set to 3 times the **combined σ** (statistical error of the sweep average ⊕ the binomial error of the matrix's two columns `2√(σ²(g_e)+σ²(e_g))`), capped at `max_abs_sum_hard_cap = 0.15`; (b) after confusion correction the **sweep average** of S_Z must be ≤ `min(0.15, max(0.05, 3·σ_total))`, where `σ_total` likewise combines the sweep and matrix terms (the matrix term is amplified by the correction leverage; actually measured 0.0249, 2.6 times the sweep term). A fixed 0.05 is only worth 2.0σ and gives about 4.5% false failures on clean data; PHY763-FIX-07 has changed it to the σ form and retained the hard cap (see §12). Both are actually measured quantities; the linear fit of S_Z must not be extrapolated to the D_Z zero crossing as acceptance (S_Z and D_Z are both proportional to sin δ_y(c); that extrapolation is identically 0, see §11 F5-1).
16. Acceptance: L3 → 0 (control line)

Node B:

17. D_X(a) = M1 − M2 = (1 + cos δ_x)·cos((π/2)(a k − 1) − δ_y)
18. Ideal: D_X(a) = 2·sin((π/2)·a·k); at a·k = 1 it equals 2
19. Fit: D_X(a) = S·cos((π/2)(a k − 1) − φ), with S, k, φ as three free parameters; argmax serves only as the initial value. σ_k actually measured: 0.40% for the two-parameter version, 1.41% for the three-parameter version (41 points × 500 shots, measured in this repo, see §6). Default is three parameters (de-biased); the report also prints the two-parameter version.
20. Bias carried over from A to B (two-parameter version): k_fit − 1 = −(2/π)·δ_y; δ_y = 0.05 rad → 0.9682 (measured 0.9666 ± 0.0042; at 5000 shots 0.9706 ± 0.0010)
21. Write back: `analysis_y90.amplitude *= (1 / k)`. `k` is a **coefficient** (how many multiples of π/2 it actually rotates at a=1), not a position on the sweep axis: a multiplies inside the fit argument, and the peak is at `a_p = (1 + 2φ/π)/k`. Writing `k` back as a position (the `*= k` before PHY763-FIX-07) pushes the rotation-angle error from +2.39% to +4.84%, and because the first derivative is zero at an extremum, D_X drops only 0.0019 and the 0.20 tolerance cannot see it at all. The write-back direction must be guarded by the fit parameters (`write_back_direction`): if the predicted peak position after correction is not closer to 1, it must not be success.
22. Acceptance (readout-side upper bound, plus a lower bound): `S_raw ≤ 4f − 2 = 2(1 − g_e − e_g)` is still the upper bound; the lower bound is **not** the fixed 1.6 but `S_raw ≥ min_contrast·A − 2σ_S`, where `A = ½(1 + cos δ_x,edge)·cos|φ|` is the expected decay at the tolerance edge (δ_x = 0.10 rad, |φ| ≤ 0.10 rad) and σ_S is the error of the fitted amplitude. `min_contrast = 1.6` equals 4f − 2 only at δ_x = φ = 0; at the edge a good qubit with f = 0.90 gives 1.590, and the fixed threshold would fail it (see §11 F5-4). S_raw is a value on the **uncorrected scale** (the corrected amplitude sits near 2 and cannot be compared to the bound directly).

## 3. Shared modules and frozen interfaces

### 3.1 Paths (names must not change)

```
qualibration_graphs/superconducting/calibrations/1Q_calibrations/20_tomography_prep.py
qualibration_graphs/superconducting/calibrations/1Q_calibrations/21_tomography_analysis.py
qualibration_graphs/superconducting/calibration_utils/tomography_common/__init__.py
qualibration_graphs/superconducting/calibration_utils/tomography_common/ops.py
qualibration_graphs/superconducting/calibration_utils/tomography_common/expectation.py
qualibration_graphs/superconducting/calibration_utils/tomography_prep/{__init__,parameters,analysis,plotting}.py
qualibration_graphs/superconducting/calibration_utils/tomography_analysis/{__init__,parameters,analysis,plotting}.py
tests/synthetic/{make_dataset,test_prep_analysis,test_analysis_analysis}.py
```

### 3.2 Frozen signatures

| Function | Signature | Contract |
|---|---|---|
| `ops.ensure_tomography_operations` | `(qubit) -> dict` | Returns `{"prep": "prep_y90", "analysis": "analysis_y90"}`; creates missing ones (`DragCosinePulse`, with length/amplitude/alpha copied from `y90`/`-y90`, anharmonicity taken from `qubit.anharmonicity`, detuning 0, axis_angle +π/2/−π/2); existing ones are not overwritten — idempotent |
| `expectation.confusion_elements` | `(qubit, min_contrast=0.10) -> tuple` | Returns `(g_g, g_e, e_g, e_e)`; if the matrix is missing, not 2×2, non-finite, out of range, or \|e_e − e_g\| < min_contrast, it always raises `ConfusionMatrixError` and never returns a default |
| `expectation.expectation` | `(state_da, g_e, e_g, corrected) -> float` | `E = 1 − 2p`; when `corrected=True`, `p ← (p − g_e)/(e_e − g_e)`, where `e_e = 1 − e_g` (the signature does not carry e_e) |
| `expectation.readout_fidelity` | `(g_g, e_e) -> float` | `(g_g + e_e)/2` |

Public functions of each node's analysis module (internals free, but already implemented): `process_raw_dataset(ds_raw, params, confusion)`, `fit_raw_data(summary, params)`, `apply_confusion_acceptance` (A)/`apply_acceptance` (B), `log_fitted_results`, `plot_*`. `params` is duck-typed (`SimpleNamespace` in tests); the analysis modules do not import `qm` or `quam`.

### 3.3 Parameter classes (fields and defaults are external commitments)

Node A `NodeSpecificParameters`: `operation_prep="prep_y90"`, `operation_x180="x180"`, `operation_projection="x90"`, `num_shots=500`, `min_common_factor=0.80`, `max_common_factor=1.20`, `common_factor_step=0.01` (41 points, 1.00 lies on the grid), `use_confusion_correction=True`, `min_confusion_contrast=0.10`, `success_tolerance_in_common_factor=0.20`, `max_abs_sum_at_opt=0.05` (the **nominal floor** of the corrected S_Z gate, no longer the whole gate), `sum_gate_sigmas=3.0` (number of combined σ allowed by that gate), `max_abs_sum_hard_cap=0.15` (absolute cap for both S_Z gates), `confusion_num_shots=1000` (shots per state in the 07 run that produced the matrix, used to compute the binomial σ of the matrix elements), `sum_offset_tolerance_sigmas=3.0` (tolerance of the uncorrected S_Z average against 2(e_g − g_e), in combined σ), `min_abs_slope=2.5`, `max_abs_slope=3.7`, `max_abs_x180_deviation=0.10`, `max_abs_control_line=0.10`.

Node B `NodeSpecificParameters`: `operation_prep="prep_y90"`, `operation_x180="x180"`, `operation_analysis="analysis_y90"`, `num_shots=500`, `min_amplitude_factor=0.50`, `max_amplitude_factor=1.50`, `amplitude_factor_step=0.025` (41 points), `use_confusion_correction=True`, `min_confusion_contrast=0.10`, `fit_with_phase=True`, `min_contrast=1.6` (nominal 4f − 2; equality only under ideal prerequisites), `min_contrast_sigmas=2.0` (how many σ_S to subtract further from the lower bound), `max_abs_x180_deviation=0.10` (node A's δ_x tolerance, used only to estimate the contrast decay), `x180_asymmetry_sigmas=3.0` (**warning** threshold for `|E+ + E−|`, in σ), `success_tolerance_in_amplitude_factor=0.20`, `max_abs_phase_offset=0.10`.

Node B no longer has `max_abs_prep_asymmetry`: `E+ + E− = (1 − cos δ_x)·cos δ_y` measures δ_x (node A's knob), and δ_y appears only at second order, so it can only be a warning, never a blocking condition (see §11 F5-2).

The `Parameters` composition of both follows `power_rabi/parameters.py:40-46`: `(NodeParameters, CommonNodeParameters, NodeSpecificParameters, QubitsExperimentNodeParameters)`.

## 4. Sequences

### 4.1 Node A (per shot × per c, run the four lines; each line resets separately)

| Line | Sequence |
|---|---|
| L1 | reset → `prep_y90(amplitude_scale=c)` → readout |
| L2 | reset → `x180` → `prep_y90(amplitude_scale=c)` → readout |
| L3 | reset → `prep_y90(amplitude_scale=c)` → `x90` → readout |
| L4 | reset → `x180` → `prep_y90(amplitude_scale=c)` → `x90` → readout |

`reset` uses `qubit.reset(reset_type, simulate)`; `align()` between pulses; readout uses `qubit.readout_state(var)` (including the depletion wait).

### 4.2 Node B (per shot × per a, run the two branches)

| Branch | Sequence |
|---|---|
| plus (M1) | reset → `prep_y90` → `analysis_y90(amplitude_scale=a)` → readout |
| minus (M2) | reset → `x180` → `prep_y90` → `analysis_y90(amplitude_scale=a)` → readout |

Node B's `analysis_y90` appears only once, at the analysis position; it is not used for preparation, so writing back k does not change the next preparation angle (the old version's §8.2 item 4 restriction "A must be rerun after B" disappears).

## 5. Raw-data red line: the actual per-shot structure

The QUA side **does not use** `.average()`: each branch runs `stream.buffer(len(sweep_points)).save_all("name")`, so each shot emits a row whose length equals the number of sweep points (`save_all` is defined in `qm/qua/_dsl/stream_processing/stream_processing.py:160-166`; the precedent for `buffer` usage is `buffer(n_runs).save` in `07_iq_blobs.py:146-149`; this node switches to `save_all` to keep every shot).

`XarrayDataFetcher`'s sweep_axes therefore includes the `shot` dimension:

| Node | stream tag (QUA side) | analysis-side data_vars | dims | size (default) |
|---|---|---|---|---|
| A | `state_Zplus_1`, `state_Zminus_1`, `state_Yplus_1`, `state_Yminus_1` | `stateL1`, `stateL2`, `stateL3`, `stateL4` | (qubit, shot, common_factor) | (1, 500, 41) each |
| B | `state_plus_1`, `state_minus_1` | `state_plus`, `state_minus` | (qubit, shot, amplitude_factor) | (1, 500, 41) each |
| A/B non-discriminating branches | `I_<tag>_1`/`Q_<tag>_1` | `I_Zplus`, `Q_Zplus` … | same as above | same as above |

**Hard limit on stream tags (R-1)**: the grouping regex of `XarrayDataFetcher` is `([a-zA-Z_]+?(?:_(c|t)+)?)(\d+)$` (`fetcher.py:304`, the literal is inside `_update_qubit_data_arrays`). The base segment accepts only letters and underscores, and the trailing digits can only be the qubit index; therefore a tag must not be written as `stateL1_1` (the base contains a digit, the whole regex fails to match → the variable keeps its original name, has no `qubit` dimension, and `process_raw_dataset` is guaranteed to raise `KeyError`). Node A's tags are produced by `tomography_prep.analysis.stream_tag()`; the branch codes are `Zplus/Zminus/Yplus/Yminus` (letters only, and deliberately avoiding node B's `plus/minus`); the analysis side renames them once to `stateL1..L4` inside `process_raw_dataset`, so the key names of `results["summary"]` are unchanged.

The five keys of `node.results` (same structure for both nodes):

- `raw`: the per-shot Dataset from the table above (0/1 or I/Q).
- `summary`: per point, `p1_*`, `E_raw_*`, `E_corr_*`; A additionally has `S_Z_raw/corr`, `D_Z_raw/corr`, B additionally has `D_raw/corr`, plus `n_shots`.
- `fit`: the per-qubit fit dataclass (`asdict`). A's fields include `opt_common_factor`, `opt_common_factor_err`, `diff_slope`, `sum_at_opt` (**actually measured** corrected S_Z at the grid point nearest c*), `sum_corr_offset_mean(_err)`, `sum_raw_offset_mean(_err)`, `sum_raw_offset_expected`, `sum_raw_offset_residual`, `sum_raw_offset_sigmas`, `x180_deviation_rad`, `control_line_at_opt`, `degenerate_branches`, `amplitude_before/after`, `status`, `success`; B includes `opt_amplitude_factor(_err)`, `amplitude_factor_two_param(_err)`, `contrast_amplitude`, `contrast_at_opt(_raw)(_err)`, `contrast_threshold`, `phase_offset`, `x180_asymmetry(_err)` (old key `prep_asymmetry` kept as an alias), `degenerate_branches`, `d_max`, `amplitude_before/after`, `status`, `success`.
- `confusion`: `{g_g, g_e, e_g, e_e, source}`; for now `source` is always `unknown` (the platform does not record who wrote the field; see §8).
- `figures`: `{"expectation"}` (A)/`{"contrast"}` (B).

## 6. Acceptance numbers (synthetic data, actually run)

Environment: `qolab-start/.venv/bin/python` (3.12.14, qm-qua 1.4.1, qualibrate 1.5.1, xarray 2026.7.0, scipy 1.18.1, pytest 9.1.1). Command: `PYTHONPATH=qualibration_graphs/superconducting ../qolab-start/.venv/bin/python -m pytest tests/synthetic -q` → `13 passed` (the original 11 synthetic tests + 2 regression tests, see §10).

| Item | Injected | Recovered |
|---|---|---|
| Node A c* (δ_y=+0.05, δ_x=+0.05, g_e=.02, e_g=.03, n=500) | 0.96915 | 0.96529 ± 0.00310 |
| Residual δ_y after write-back | 0 | −0.00625 ± 0.00503 rad |
| δ_x = arcsin(L4) | +0.05 | +0.05707 ± 0.01458 rad |
| dD_Z/dc | −π(1+ε_y) = −3.24 | −3.2505 |
| S_Z_raw (sweep average) | 2(e_g−g_e) = +0.02 | +0.0125 ± 0.0097 (500 shots)/+0.0181 ± 0.0031 (5000 shots) |
| L3 control line | 0 | −0.0112 ± 0.0146 |
| Control group C0 (zero injection) c*−1 | 0 | −0.00731 ± 0.00309 (2.4σ) |
| Node B k, three-parameter (δ_y=0, k=1) | 1.000 | 0.99251 ± 0.01406 |
| Node B k, two-parameter (δ_y=0, k=1) | 1.000 | 0.99581 ± 0.00399 |
| Node B two-parameter bias (δ_y=+0.05) | −3.18% | −3.34% (500 shots, σ 0.42%)/−2.94% (5000 shots, σ 0.10%) |
| Node B three-parameter (δ_y=+0.05) | 1.000 | 1.00638 ± 0.01393 |
| φ (should equal δ_y) | +0.05 | +0.0669 ± 0.0225 |
| Readout upper bound (g_e=e_g=0.10, f=0.90) | S_raw = 1.60 | 1.5951 (corrected scale 1.9938); effective lower bound 1.5760 → success (see §11 F5-4) |
| Control group D0 (zero injection) k−1 | 0 | +0.00261 ± 0.01185 (three-parameter)/+0.00362 ± 0.00309 (two-parameter) |

Machine time (default parameters; shot period = reset + readout 2.5 µs + depletion 2.5 µs + gate ≤ 0.16 µs). There are two reset types whose shot periods differ by 3.6×; compute with whichever type is actually used:

| Reset type | Reset duration | Shot period | Node A (41 points × 4 lines × 500 shots) | Node B (41 points × 2 branches × 500 shots) |
|---|---|---|---|---|
| thermal (`5·T1`; with T1 = 10 µs) | 50 µs | 55.16 µs | 82,000 shots × 55.16 µs ≈ **4.52 s** | 41,000 shots × 55.16 µs ≈ **2.26 s** |
| active (a single measure + conditional π, about 10 µs, already including its own readout) | 10 µs | 15.16 µs | 82,000 shots × 15.16 µs ≈ **1.24 s** | 41,000 shots × 15.16 µs ≈ **0.62 s** |

`thermalization_time = 5·T1` (substitute 10 µs when T1 is not given, `base_transmon.py:126-131`); if T1 is 100 µs, the thermal reset becomes 500 µs and the shot period 505.16 µs, and that whole row of the table must be multiplied by 9.2. The old version wrote the "T1 not given, reset 10 µs" case as A ≈ 2.2 s/B ≈ 1.1 s, which amounts to using a 27 µs period; corrected.

## 7. Deviations from the card (found only after measurement; recorded here)

- **D-1 (letters of the S_Z additive offset)**: the card writes `S_Z_raw = 2(e_g − g_g)`. With g_g as defined by `f = (g_g + e_e)/2` (= true negative 0.98), that expression at g_e=0.02, e_g=0.03 equals −1.90, while the measured S_Z_raw is +0.02. The additive term of the readout model is `e_g − g_e` (false negative − false positive), and the code and §2(15) use the latter. The target (the D_Z zero crossing) is unaffected.

- **D-2 (numerator of the correction formula)**: the card writes `p_corr = (p − e_g)/(e_e − e_g)`. With the platform matrix `[[g_g, g_e], [e_g, e_e]]` (rows = prepared state), the numerator must be the false positive `g_e`, i.e. `(p − g_e)/(e_e − g_e)`. The two expressions at g_e=0.02, e_g=0.03, p=0.54 give E = −0.0947 and −0.0851 respectively; the ground truth of the synthetic data is −0.0947. If YC's letter intent is "first subscript = readout result" (then e_g = false positive, g_e = false negative), the formula is correct as written, only the order is reversed from how `iq_blobs` builds the matrix; in that case only the two assignment lines in `parse_confusion_matrix` need changing.

- **D-3 (node A's Y projector)**: §2(7) requires R_x(+π/2), whereas `analysis_y90` is R_y(−π/2) (node B's X projector). So L3/L4 borrow the existing `x90`, whose own residual contaminates L4 (first-order `cos(πδ_p/2)` scaling, plus Z leakage of `sin(πδ_p/2)·L2`). δ_x = arcsin(L4) is therefore a "joint residual of x180 and x90", not a clean δ_x. This is the benefit of acceptance items not writing back: the contamination never gets written into the state.

## 8. Unverified assumptions (no state on this machine; all await the lab machine)

1. Field names and required arguments of `DragCosinePulse`: instantiation has been verified with the venv (`length, amplitude, alpha, anharmonicity, axis_angle` required, `detuning` defaults to 0), and idempotence has been tested with a stub qubit; but "a new operation really lands in `state.json` after `record_state_updates()`, and axis_angle/amplitude come back unchanged after reload" is unverified.
2. Whether `buffer(N).save_all(tag)` on QOP really returns a 2D array of shape (n_shots, N) (that is what the documentation says; there is no precedent in the repo — the closest is `buffer(n_runs).save` in `07_iq_blobs.py:146-149`).
3. `XarrayDataFetcher`'s behavior with the "extra shot dimension": **grouping and dimensions have been verified locally with a fake job** (`tests/synthetic/test_regressions.py` feeds the tags of the four branches directly into the real fetcher and asserts the `qubit` dimension and that `process_raw_dataset` can consume it); the only remaining unverified item is the return shape of `save_all` in item 2 itself.
4. Whether `qubit.xy.play(op, amplitude_scale=a)` accepts a newly created operation (the precedent is `04b_power_rabi.py:127`, but that is an existing gate).
5. The source node of `confusion` cannot be determined automatically (`07_iq_blobs.py:259-260` and `08b_readout_power_optimization.py:237` write the same field), so `source` is always `unknown`.
6. When a node file is **executed as a script**, the framework immediately runs the action chain (this session's smoke test actually showed `Running action custom_param`), so executing directly from the repo root trips pitfall 2 of the skill (the `_default` error). "Import does not load QUA" holds only for static compilation: `Quam.load()` appears only inside the two function bodies `custom_param` and `create_qua_program`.
7. The second-layer restriction of `record_state_updates(interactive_only=True)` is unverified (the compiled file is unreadable): GUI/orchestrator is a non-interactive path, and if it records not even simple types, `update_state`'s amplitude write-back may never reach disk on the app machine. FIX-05 only moved object creation into the context so that it has a chance to be recorded; whether it actually lands in `state.json` can still only be verified on the lab machine (first run: `grep -c prep_y90 state.json`, then check for `length`/`axis_angle`; second run: check whether the provenance is `loaded` or `created`).
8. After deleting the `n` scalar stream, "the first `update_dataset()` does not throw" has been verified locally with the real fetcher + a fake job (`tests/synthetic/test_fetch_and_degenerate.py`); still unverified is whether the dimension order actually returned by `save_all` on the QOP side (`shot` × `factor`) is as the documentation says; after execution the node prints `results["raw"].sizes` and warns when `shot != num_shots`.

## 9. File layout and deployment (unchanged)

The path prefix `qualibration_graphs/superconducting/` in this repo maps directly to `qolab-start/qualibration_graphs/superconducting/`; deployment uses symlinks at the same relative paths (`scripts/install_into_qolab_start.py --check/--apply`, not implemented in this ticket). `calibration_utils` has no `__init__.py` on either side, so the namespace packages merge naturally, and pointing `PYTHONPATH` at both sides lets you import this repo's modules.

## 10. Review-fix record (PHY763-FIX-01, 2026-11-23)

The three required fixes come from `.task_state/reviewer_phy763-nodes_20261123.md`; this section records only "what was changed and what blocks a recurrence"; the physics criteria (L1..L4, D_Z, S_Z, c*, k in §2) are untouched.

| # | Original defect | Fix | Test that blocks recurrence |
|---|---|---|---|
| R-1 | Node A's tags `stateL1_1`/`I_L1_1` are not grouped by the fetcher (the base contains a digit) | Tags are now produced by `stream_tag()` (`state_Zplus_1` etc.); the analysis side renames them back to `stateL1..L4` inside `process_raw_dataset` | `test_stream_tags_are_grouped_by_the_real_fetcher`: the regex is taken directly from the `fetcher.py` source, all 12 tags match + the legacy tag must be NO MATCH + after stacking the `qubit` dimension is present + `process_raw_dataset` can consume it |
| R-2 | `update_state` indexed a namespace key that only exists in `create_qua_program` | Changed to `ensure_tomography_operations(qubit)` + the machine's current amplitude; `confusion`/`confusion_note` are re-read from the machine state in `analyse_data` when the key is missing | No automation (needs a Qualibrate node object); actually run and verified with a harness that extracts the real `update_state` source and replays a namespace of the same shape |
| R-3 | The `expectation.py` docstring wrote `(p − e_g)/(e_e − e_g)` while the code is `(p − g_e)/(e_e − g_e)` | Both docstring spots changed to the code version (numerator `g_e`) | `test_confusion_correction_uses_the_false_positive_numerator`: comparison against the analytic value for an asymmetric confusion at the 1e-12 level + distance 0.1818 from the wrong version + a literal docstring assertion |

## 11. Review-fix record (PHY763-FIX-05, 2026-11-23, fourth review round)

Sources: `.task_state/reviewer4a-physics_20261123.md`, `reviewer4b-platform_20261123.md`, `reviewer4c-tests_20261123.md`. The physics criteria (L1..L4, D_Z, S_Z, c\*, k, 4f − 2 definitions) are untouched; only the **computation** of the acceptance thresholds and the data flow changed.

| # | Original defect | Fix | Test that blocks recurrence |
|---|---|---|---|
| F5-1 (NEW-1) | `sum_at_opt` was a linear S_Z fit extrapolated to the D_Z zero crossing; S_Z and D_Z are both proportional to sin δ_y(c), so that extrapolation is identically 0 (with a measured readout asymmetry of 2(e_g−g_e)=0.10 it still gave 0.000000 and status=success) | Removed the extrapolation acceptance. Replaced with (a) measured uncorrected S_Z sweep average vs `2(e_g−g_e)`, tolerance 3σ (`sum_offset_tolerance_sigmas`); (b) corrected S_Z sweep average ≤ 0.05. Both values and their difference are written into `results["fit"]` and the log | The two G1 tests in `test_acceptance_guards.py`; the FIX-05 report's mutations M-A1/A2 and the mutation replacing the numerator of `_correct_p` with `e_g` (actually measured `sum_corr_offset_mean` changes from −0.003 to +0.222 → failed) |
| F5-2 (NEW-2) | Node B's `prep_asymmetry` was named prep yet was a blocking condition; it measures `E+ + E− = (1−cos δ_x)cos δ_y` (δ_y at second order); for δ_x ≤ 0.10 the true value is ≤ 0.005, yet a fixed 0.05 threshold caused about 2% false failures on clean data | Renamed to `x180_asymmetry`, demoted to a warning, and the threshold changed to `x180_asymmetry_sigmas = 3.0` times its own statistical error; the text states explicitly that it measures δ_x | `test_prerequisite_warning_is_produced_and_never_blocks`, `test_prep_error_alone_never_fails_node_b` (12 seeds, δ_y = 0.30, δ_x = 0.05, all succeed and at least once |E+ + E−| > 0.05, proving the old threshold only bit noise), `test_prep_asymmetry_is_gone_from_the_blocking_path` |
| F5-3 (P-1/P-2/P-3) | The handle of `n_st.save("n")` is `(N,)`, which does not match `save_all`'s `(N,F)`, so the first `update_dataset()` must throw `ValueError`; `get("n", 0)` is always 0; missing handles were filled with 0, so an all-0 state was fitted as E=+1 | Deleted the `n` stream; progress reads `dataset.sizes["shot"]`; `process_raw_dataset` detects a branch that is "identical on every shot and every point" and marks it failed before `fit_raw_data` | `test_fetch_and_degenerate.py`: with the real fetcher + a fake job the first `update_dataset` does not throw, the `(N,)` control group must throw, and both A and B mark a degenerate qubit failed without fitting; an AST guard keeps `n_st`/`get("n")` from coming back (mutation M-P1 red) |
| F5-4 (NEW-4) | `S_raw ≥ 1.6` equals 4f − 2 only when δ_x = φ = 0; at the tolerance edge (δ_x = 0.10, φ = 0.10) a good qubit gives 1.590 and was wrongly judged failed | Lower bound changed to `1.6·½(1+cos δ_x,edge)·cos|φ| − 2σ_S`, and `contrast_threshold` is written into the results and the log | `test_contrast_bound_follows_the_tolerance_edge` (f = 0.90, δ_x = δ_y = 0.10, S_raw = 1.5957, bound = 1.5760 → success) |
| F5-5 (Q-1/Q-2) | The object for the new operation was created outside `record_state_updates()` (the stub records only simple types), so the object never had a chance to enter the state; the provenance line in `custom_param` was skipped in `modes.external`, so it was not visible in the GUI on the lab machine | In `custom_param`, `create_qua_program`, and `update_state` every `ensure_tomography_operations*` was moved inside `record_state_updates()`; added a `log_operation_provenance` action (`skip_if=not node.modes.external`) to cover the GUI path | `test_both_nodes_log_provenance_in_custom_param` (existing) + an AST check of the node source; real persistence can only be verified on the lab machine (see §8) |
| F5-6 (BLUEPRINT machine time) | The "T1 not given, reset 10 µs" case was written as A ≈ 2.2 s/B ≈ 1.1 s (equal to a 27 µs period), 1.8× off from 15.16 µs; and only one reset type was written | §6 changed to a table of two types (thermal 5·T1 → 55.16 µs; active 10 µs → 15.16 µs), total times 4.52/2.26 s and 1.24/0.62 s respectively | The document's numbers are recomputed with `41×lines×500×period` (see the report) |

## 12. Review-fix record (PHY763-FIX-07, 2026-12-01, lab-machine re-review)

Source: `.task_state/reviewer_phy763-AB-theory_20261201.md` (independently re-derived node B's theory and recomputed the archived per-shot data with a self-written least-squares/MC analysis). The physics criteria (L1..L4, D_Z, S_Z, c\*, 4f − 2, k/m/φ definitions) are untouched; what changed is the **write-back direction** and the **error model of acceptance**.

| # | Original defect | Fix | Test that blocks recurrence |
|---|---|---|---|
| F7-1 | `update_state` wrote back `amplitude *= k`, but the model multiplies `a` inside the argument and the optimum is at `a = 1/k`. Measured on Q2: peak position 0.9971 ± 0.0057, k = 1.02446, and the write-back pushed the rotation-angle error from +2.39% to +4.84% while D_X dropped only 0.0019 (the first derivative is zero at the extremum) → `success_tolerance = 0.20` cannot see it at all | Write-back changed to `amplitude *= (1/k)`; `AnalysisFitParameters` is split into `analysis_gain` (the coefficient k) and `amplitude_factor_opt = (1 + 2φ/π)/k` (the measured peak position), with `write_back_factor = 1/k` stored separately; `opt_amplitude_factor` is demoted to a deprecated alias that only reads old archives | `test_writeback_direction.py`: a synthetic fringe with its peak at a=0.98 must be multiplied by 1/k (mutation: `write_back_multiplier` returns k → 3 tests red), and the real `update_state` call site (mutation: the node multiplies by `analysis_gain` → red) |
| F7-2 | A wrong write-back direction was still judged success (silently) | `write_back_direction(gain, factor)`: judged by the change of `\|1/k − 1\|` before and after the correction; if it did not get closer, the result is failed; `apply_acceptance` lists the direction as a blocking reason and `update_state` does not write back | `test_reversed_write_back_is_not_success` (replacing factor back with k must fail, and fail only because of the direction; mutation: removing `if not ok` → red) |
| F7-3 | Node A's S_Z acceptance was **fixed 0.05, with no σ**, and the second gate's σ had only the sweep term. With σ_matrix = 0.0249/combined 0.0267, 0.05 is only worth 2.0σ (about 4.5% false failures on perfect data); this time the 6.45σ combined became 2.63σ yet was still judged failed | Both S_Z gates changed to `min(0.15, max(0.05, 3σ_total))`: σ_total is combined as the square root of the sum of squares of the sweep-average statistical error and the binomial errors of the confusion matrix's two columns (`confusion_sigma_of_corrected_sum` / `confusion_sigma_of_raw_offset`), keeping the 0.05 physical floor and the 0.15 hard cap (so a large σ does not shut the gate); the matrix shots are declared by `confusion_num_shots` | `test_sigma_gates.py`: a case at 2.6σ exceeding the old 0.05 must succeed (mutation: gate (i) back to 0.05 → red; gate (ii) σ with only the sweep term → red), 5σ must fail, a 50-shot matrix must be stopped by the hard cap (mutation: removing min(hard_cap) → red), and the two σ formulas are pinned at the review's 0.0249/0.0217 |

Offline replay (the same archived per-shot data, `scripts/replay_archived_analysis.py`):

| Node | Before the fix | After the fix |
|---|---|---|
| A `#14_20_tomography_prep_230815` | `failed` (S_Z_corr 0.0717 > 0.05; raw residual 6.4σ) | `success` (σ_total 0.0268, bound 0.0803; residual 2.63σ) |
| B `#15_21_tomography_analysis_001208` | `success`, multiply by k → 0.046324 (rotation angle +4.84%) | `success`, multiply by 1/k = 0.976128 → 0.044139 (rotation angle 0), direction guard ok |

## Appendix A: qolab-start facts (line numbers)

| Fact | Source |
|---|---|
| readout 2.5 µs, depletion 2.5 µs | `quam_config/populate_quam_lf_mw_fems.py:202`, `:203` |
| x180 40 ns | same file `:212` |
| x90 amplitude = half of x180 | `quam_builder/.../add_default_pulses.py:164` |
| y90/-y90 amplitude points to x90, length points to x180 | same file `:190-200` |
| Six gate names and set_gate_shape | `base_transmon.py:191` |
| readout_state and depletion | `base_transmon.py:199-223` |
| thermal reset = 5·T1 (10 µs when T1 is not given) | `base_transmon.py:88`, `:273` |
| 04b's amplitude_scale and write-back | `04b_power_rabi.py:127`, `:252-255` |
| 07 writes back confusion_matrix | `07_iq_blobs.py:259-260` |
| confusion matrix order and the f definition | `iq_blobs/analysis.py:125-128`, `:135`, `:170-173` |
| precedent for per-shot buffer+save | `07_iq_blobs.py:146-149` |
| save_all semantics | `qm/qua/_dsl/stream_processing/stream_processing.py:160-166` |
| Z projection = play nothing, X projection = play −y90 | `19_state_tomography.py:200-206` |
| E = −2(p − 0.5) convention | `19_state_tomography.py:251-252` |
| parameter class composition | `power_rabi/parameters.py:40-46` |
