# BLUEPRINT — phy763-tomography-tuneup（節點 A／B 的最終版）

- 版本：v2 final（2026-11-23）。取代 baseline 1（同日）。本版以 PHY763-CODE-01 的四個裁定重寫；舊版裡「寫回 y90／-y90、切斷 x90 參照」的段落全部作廢。
- 狀態：介面凍結。程式已照本文件實作（`20_tomography_prep.py`、`21_tomography_analysis.py`）。
- 上游輸入（只引用，不重推）：`spec_tomography-tuneup_20261117.md`、`math_tomography-criteria_20261123.md`、`survey_qolab-start_20261117.md`。
- 平台事實以 `qolab-start` HEAD `a0cff53` 為準，行號見附錄 B。

## 0. 四個裁定（本版與舊版的差別就在此）

| # | 裁定 | 取代舊版的什麼 |
|---|---|---|
| 1 | 兩顆獨立 operation：`prep_y90`（axis_angle = +π/2）與 `analysis_y90`（axis_angle = −π/2），由 `tomography_common.ops.ensure_tomography_operations` 幂等建立 | 舊版寫回 `y90`／`-y90`（會切斷對 `x90` 的字串參照）、舊版節點 B 掃 `-y90` 的長度 |
| 2 | L4（＝`sin δ_x`）只當**驗收**，不當目標 | 舊版把 x180 誤差當第二段掃描對象（d 因子） |
| 3 | **D_Z 是節點 A 唯一目標**；零點給 `c*` | 舊版「先掃和（S_Z）定共同誤差、再掃差（D_Z）定不對稱」的兩段式 |
| 4 | 節點 B 用 \|±⟩ 的 **D_X 極值**，掃 `analysis_y90` 的**振幅因子 a** | 舊版掃 `-y90` 的 duration（並要求 B 之後重跑 A） |

由裁定 2／3／4 直接得到：節點 A 只需一條 c 掃描軸（不再有 d 的 2D 網格），節點 B 只需一條 a 掃描軸，且兩顆節點寫回的是**不同 operation 的不同欄位**（`prep_y90.amplitude`、`analysis_y90.amplitude`），互不覆蓋。

## 1. 符號表（本文件自帶，不引用前文）

| 符號 | 意義 | 範圍／單位 |
|---|---|---|
| c | `prep_y90` 的振幅因子（節點 A 掃描軸） | 0.80–1.20 |
| δ_y | `prep_y90` 實際旋轉角減 π/2 的偏差；δ_y = (π/2)(c(1+ε_y) − 1) | rad |
| ε_y | c = 1 時的內在偏差；δ_y(c=1) = (π/2)ε_y | 無因次 |
| δ_x | `x180` 實際旋轉角減 π 的偏差 | rad |
| a | `analysis_y90` 的振幅因子（節點 B 掃描軸） | 0.50–1.50 |
| k | `analysis_y90` 待校因子；實際轉角 = (π/2)·a·k | 無因次，理想 1 |
| δ_a | (π/2)(a·k − 1) | rad |
| n | 每點每態 shot 數 | 500（預設） |
| p | 判為 \|1⟩ 的比例 | 0–1 |
| E | 期望值，E = 1 − 2p | −1–1 |
| g_g, g_e, e_g, e_e | confusion 元素，矩陣 `[[g_g, g_e], [e_g, e_e]]`，列＝製備態、行＝判別結果 | 0–1 |
| f | 讀取保真度 f = (g_g + e_e)/2 | 0–1 |
| L1…L4 | 節點 A 的四條量測線 | −1–1 |
| S_Z, D_Z | 和 L1+L2、差 L1−L2 | −2–2 |
| D_X | 節點 B 的差 M1−M2 | −2–2 |

confusion 元素的行／列語意（與 `iq_blobs/analysis.py:170-173` 一致）：`g_e = P(read e | prepared g)`（偽陽性）、`e_g = P(read g | prepared e)`（偽陰性）、`g_g = P(read g | prepared g)`、`e_e = P(read e | prepared e)`。

**與任務卡的字母差異（已裁定照物理量實作，見 §7 D-1、D-2）**：任務卡寫「S_Z_raw = 2(e_g − g_g)」與「p_corr = (p − e_g)/(e_e − e_g)」。以本文件的列／行約定，加性偏移是 2(e_g − g_e)（＝2(偽陰性 − 偽陽性)），修正式的分子必須是偽陽性 `g_e`。若照卡片字面代入 g_e = 0.02、e_g = 0.03，會得到 S_Z_raw = −1.90（實測 +0.02），故本文件與程式採 2(e_g − g_e) 與 (p − g_e)/(e_e − g_e)。

## 2. 公式（凍結，不重推）

製備態（脈衝在時間上的順序：先 `x180`，後 `prep_y90`；矩陣寫法的最右邊先作用）：

1. |psi_1⟩ = R_y(π/2 + δ_y)|0⟩
2. |psi_2⟩ = R_y(π/2 + δ_y) R_x(π + δ_x)|0⟩

節點 A 四條線（已用獨立 2×2 么正矩陣數值驗過，最大偏差 4.4e-16，見 `tests/synthetic/make_dataset.py::closed_form_check`）：

3. L1 = ⟨Z⟩_1 = −sin(δ_y)
4. L2 = ⟨Z⟩_2 = +sin(δ_y)·cos(δ_x)
5. L3 = ⟨Y⟩_1 = 0（控制線，恆零）
6. L4 = ⟨Y⟩_2 = +sin(δ_x)

投影規則：7. R_x(+π/2) 之後讀 Z 得 ⟨Y⟩；8. R_y(−π/2) 之後讀 Z 得 ⟨X⟩。L3／L4 用既有的 `x90`（axis_angle 0，R_x(+π/2)）當投影器；節點 B 的 D_X 用 `analysis_y90`（R_y(−π/2)）當投影器。

判準量：

9. S_Z = L1 + L2 = −sin(δ_y)·(1 − cos δ_x)
10. D_Z = L1 − L2 = −sin(δ_y)·(1 + cos δ_x)
11. dD_Z/dc = −(π/2)(1 + ε_y)(1 + cos δ_x)；δ_x = 0 時為 −π
12. 對 c 線性最小平方擬合取零點得 c*；D_Z(c*) = 0 等價於 δ_y = 0（因 1 + cos δ_x ≠ 0）
13. 寫回：`prep_y90.amplitude *= c*`
14. 驗收：δ_x = arcsin(L4)
15. 驗收（讀端，兩側都要閉合）：(a) 實測的**未修正** S_Z 掃描平均必須等於 confusion 預測的 `2(e_g − g_e)`，容差取**合成 σ**（掃描平均的統計誤差 ⊕ 矩陣兩列的 binomial 誤差 `2√(σ²(g_e)+σ²(e_g))`）的 3 倍，上限 `max_abs_sum_hard_cap = 0.15`；(b) confusion 修正後 S_Z 的**掃描平均**必須 ≤ `min(0.15, max(0.05, 3·σ_total))`，其中 `σ_total` 同樣合成掃描與矩陣兩項（矩陣項經修正槓桿放大，實測 0.0249，是掃描項的 2.6 倍）。固定 0.05 只值 2.0σ，在乾淨資料上約 4.5% 假失敗，PHY763-FIX-07 已改為 σ 形式並保留硬上限（見 §12）。兩者都是實測量；不得把 S_Z 的直線擬合外插到 D_Z 零點當驗收（S_Z 與 D_Z 同為 sin δ_y(c) 的正比，該外插恆為 0，見 §11 F5-1）。
16. 驗收：L3 → 0（控制線）

節點 B：

17. D_X(a) = M1 − M2 = (1 + cos δ_x)·cos((π/2)(a k − 1) − δ_y)
18. 理想：D_X(a) = 2·sin((π/2)·a·k)，a·k = 1 時等於 2
19. 擬合：D_X(a) = S·cos((π/2)(a k − 1) − φ)，S、k、φ 三個自由參數，argmax 只當初值。σ_k 實測：兩參數版 0.40%、三參數版 1.41%（41 點 × 500 shots，本 repo 實測，見 §6）。預設三參數（去偏），報告同時印兩參數版。
20. A 殘留到 B 的偏量（兩參數版）：k_fit − 1 = −(2/π)·δ_y；δ_y = 0.05 rad → 0.9682（實測 0.9666 ± 0.0042；5000 shots 時 0.9706 ± 0.0010）
21. 寫回：`analysis_y90.amplitude *= (1 / k)`。`k` 是**係數**（a=1 時實際轉了幾倍 π/2），不是掃描軸上的位置：a 乘在擬合引數內，峰在 `a_p = (1 + 2φ/π)/k`。把 `k` 當位置寫回（PHY763-FIX-07 前的 `*= k`）會把旋轉角誤差從 +2.39% 推到 +4.84%，且因極值處一階導數為零，D_X 只掉 0.0019、0.20 容差完全看不到。寫回方向必須由擬合參數守門（`write_back_direction`）：修正後預測峰位沒有更靠近 1 就不得 success。
22. 驗收（讀端上限，另加下界）：`S_raw ≤ 4f − 2 = 2(1 − g_e − e_g)` 仍是上限；下界**不是**固定 1.6，而是 `S_raw ≥ min_contrast·A − 2σ_S`，其中 `A = ½(1 + cos δ_x,edge)·cos|φ|` 是在容差邊界（δ_x = 0.10 rad、|φ| ≤ 0.10 rad）的預期衰減，σ_S 是擬合振幅的誤差。`min_contrast = 1.6` 只在 δ_x = φ = 0 時等於 4f − 2；邊界上 f = 0.90 的好 qubit 給 1.590，固定門檻會把它判 failed（見 §11 F5-4）。S_raw 是**未修正尺度**的值（修正後的振幅固定在 2 附近，不能直接比上限）。

## 3. 共用模組與介面凍結

### 3.1 路徑（不得改名）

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

### 3.2 凍結簽名

| 函式 | 簽名 | 契約 |
|---|---|---|
| `ops.ensure_tomography_operations` | `(qubit) -> dict` | 回 `{"prep": "prep_y90", "analysis": "analysis_y90"}`；缺就建（`DragCosinePulse`，length/amplitude/alpha 複製自 `y90`／`-y90`，anharmonicity 取 `qubit.anharmonicity`，detuning 0，axis_angle +π/2／−π/2）；已存在不覆寫，幂等 |
| `expectation.confusion_elements` | `(qubit, min_contrast=0.10) -> tuple` | 回 `(g_g, g_e, e_g, e_e)`；矩陣缺、非 2×2、非有限、越界、或 \|e_e − e_g\| < min_contrast 一律拋 `ConfusionMatrixError`，不回預設值 |
| `expectation.expectation` | `(state_da, g_e, e_g, corrected) -> float` | `E = 1 − 2p`；`corrected=True` 時 `p ← (p − g_e)/(e_e − g_e)`，其中 `e_e = 1 − e_g`（簽名不帶 e_e） |
| `expectation.readout_fidelity` | `(g_g, e_e) -> float` | `(g_g + e_e)/2` |

各節點 analysis 模組的公開函式（內部自由但已實作）：`process_raw_dataset(ds_raw, params, confusion)`、`fit_raw_data(summary, params)`、`apply_confusion_acceptance`（A）／`apply_acceptance`（B）、`log_fitted_results`、`plot_*`。`params` 是 duck-typed（測試用 `SimpleNamespace`），analysis 模組不 import `qm` 或 `quam`。

### 3.3 參數類別（欄位與預設為對外承諾）

節點 A `NodeSpecificParameters`：`operation_prep="prep_y90"`、`operation_x180="x180"`、`operation_projection="x90"`、`num_shots=500`、`min_common_factor=0.80`、`max_common_factor=1.20`、`common_factor_step=0.01`（41 點，1.00 在格點上）、`use_confusion_correction=True`、`min_confusion_contrast=0.10`、`success_tolerance_in_common_factor=0.20`、`max_abs_sum_at_opt=0.05`（修正後 S_Z 閘的**標稱下限**，不再是整道閘）、`sum_gate_sigmas=3.0`（該閘允許的合成 σ 數）、`max_abs_sum_hard_cap=0.15`（兩道 S_Z 閘的絕對上限）、`confusion_num_shots=1000`（產生矩陣那次 07 的每態 shots，用來算矩陣元素的 binomial σ）、`sum_offset_tolerance_sigmas=3.0`（未修正 S_Z 平均對 2(e_g − g_e) 的容差，以合成 σ 計）、`min_abs_slope=2.5`、`max_abs_slope=3.7`、`max_abs_x180_deviation=0.10`、`max_abs_control_line=0.10`。

節點 B `NodeSpecificParameters`：`operation_prep="prep_y90"`、`operation_x180="x180"`、`operation_analysis="analysis_y90"`、`num_shots=500`、`min_amplitude_factor=0.50`、`max_amplitude_factor=1.50`、`amplitude_factor_step=0.025`（41 點）、`use_confusion_correction=True`、`min_confusion_contrast=0.10`、`fit_with_phase=True`、`min_contrast=1.6`（標稱 4f − 2，只在理想前置下等號）、`min_contrast_sigmas=2.0`（下界再減幾個 σ_S）、`max_abs_x180_deviation=0.10`（節點 A 的 δ_x 容差，只用來估對比衰減）、`x180_asymmetry_sigmas=3.0`（`|E+ + E−|` 的**警告**門檻，以 σ 計）、`success_tolerance_in_amplitude_factor=0.20`、`max_abs_phase_offset=0.10`。

節點 B 不再有 `max_abs_prep_asymmetry`：`E+ + E− = (1 − cos δ_x)·cos δ_y` 量的是 δ_x（節點 A 的旋鈕），δ_y 只以二階出現，因此它只能是 warning，不能是阻斷條件（見 §11 F5-2）。

兩者的 `Parameters` 組成照 `power_rabi/parameters.py:40-46`：`(NodeParameters, CommonNodeParameters, NodeSpecificParameters, QubitsExperimentNodeParameters)`。

## 4. 序列

### 4.1 節點 A（每個 shot × 每個 c 跑四條線，每條線各自 reset）

| 線 | 序列 |
|---|---|
| L1 | reset → `prep_y90(amplitude_scale=c)` → readout |
| L2 | reset → `x180` → `prep_y90(amplitude_scale=c)` → readout |
| L3 | reset → `prep_y90(amplitude_scale=c)` → `x90` → readout |
| L4 | reset → `x180` → `prep_y90(amplitude_scale=c)` → `x90` → readout |

`reset` 用 `qubit.reset(reset_type, simulate)`；脈衝之間 `align()`；readout 用 `qubit.readout_state(var)`（含 depletion 等待）。

### 4.2 節點 B（每個 shot × 每個 a 跑兩個分支）

| 分支 | 序列 |
|---|---|
| plus（M1） | reset → `prep_y90` → `analysis_y90(amplitude_scale=a)` → readout |
| minus（M2） | reset → `x180` → `prep_y90` → `analysis_y90(amplitude_scale=a)` → readout |

節點 B 的 `analysis_y90` 只出現在分析位置一次，不用它製備，所以寫回 k 不會改變下一次的製備角（舊版 §8.2 第 4 條「B 之後必須重跑 A」的限制消失）。

## 5. raw 資料紅線：per-shot 的實際結構

QUA 端**不用** `.average()`：每個分支 `stream.buffer(len(掃描點)).save_all("name")`，因此每個 shot 送出一列長度等於掃描點數的陣列（`save_all` 的定義見 `qm/qua/_dsl/stream_processing/stream_processing.py:160-166`；`buffer` 的用法先例見 `07_iq_blobs.py:146-149` 的 `buffer(n_runs).save`，本節點改成 `save_all` 以保留全部 shot）。

`XarrayDataFetcher` 的 sweep_axes 因此含 `shot` 維：

| 節點 | stream tag（QUA 端） | analysis 端 data_vars | dims | 大小（預設） |
|---|---|---|---|---|
| A | `state_Zplus_1`、`state_Zminus_1`、`state_Yplus_1`、`state_Yminus_1` | `stateL1`, `stateL2`, `stateL3`, `stateL4` | (qubit, shot, common_factor) | (1, 500, 41) each |
| B | `state_plus_1`、`state_minus_1` | `state_plus`, `state_minus` | (qubit, shot, amplitude_factor) | (1, 500, 41) each |
| A/B 非 discriminating 分支 | `I_<tag>_1`／`Q_<tag>_1` | `I_Zplus`、`Q_Zplus` … | 同上 | 同上 |

**stream tag 的硬限制（R-1）**：`XarrayDataFetcher` 的分組正則是 `([a-zA-Z_]+?(?:_(c|t)+)?)(\d+)$`（`fetcher.py:304`，字面值寫在 `_update_qubit_data_arrays` 內）。base 段只吃字母與底線，結尾的數字只能是 qubit 索引；因此 tag 不可寫成 `stateL1_1`（base 含數字，整條正則不匹配 → 變數保留原名、不帶 `qubit` 維、`process_raw_dataset` 必 `KeyError`）。節點 A 的 tag 由 `tomography_prep.analysis.stream_tag()` 產生，分支代號是 `Zplus/Zminus/Yplus/Yminus`（純字母，且刻意避開節點 B 的 `plus/minus`）；analysis 端在 `process_raw_dataset` 內一次改名為 `stateL1..L4`，因此 `results["summary"]` 的鍵名不變。

`node.results` 的五個鍵（兩顆節點相同結構）：

- `raw`：上表的 per-shot Dataset（0/1 或 I/Q）。
- `summary`：每點的 `p1_*`、`E_raw_*`、`E_corr_*`，A 另有 `S_Z_raw/corr`、`D_Z_raw/corr`，B 另有 `D_raw/corr`，以及 `n_shots`。
- `fit`：每 qubit 的 fit dataclass（`asdict`）。A 的欄位含 `opt_common_factor`、`opt_common_factor_err`、`diff_slope`、`sum_at_opt`（c* 最近格點的**實測**修正後 S_Z）、`sum_corr_offset_mean(_err)`、`sum_raw_offset_mean(_err)`、`sum_raw_offset_expected`、`sum_raw_offset_residual`、`sum_raw_offset_sigmas`、`x180_deviation_rad`、`control_line_at_opt`、`degenerate_branches`、`amplitude_before/after`、`status`、`success`；B 含 `opt_amplitude_factor(_err)`、`amplitude_factor_two_param(_err)`、`contrast_amplitude`、`contrast_at_opt(_raw)(_err)`、`contrast_threshold`、`phase_offset`、`x180_asymmetry(_err)`（舊鍵 `prep_asymmetry` 保留為別名）、`degenerate_branches`、`d_max`、`amplitude_before/after`、`status`、`success`。
- `confusion`：`{g_g, g_e, e_g, e_e, source}`；`source` 現階段一律 `unknown`（平台沒有記錄欄位是誰寫的，見 §8）。
- `figures`：`{"expectation"}`（A）／`{"contrast"}`（B）。

## 6. 驗收數字（合成資料，實跑）

環境：`qolab-start/.venv/bin/python`（3.12.14、qm-qua 1.4.1、qualibrate 1.5.1、xarray 2026.7.0、scipy 1.18.1、pytest 9.1.1）。指令：`PYTHONPATH=qualibration_graphs/superconducting ../qolab-start/.venv/bin/python -m pytest tests/synthetic -q` → `13 passed`（原 11 支合成測試＋2 支回歸測試，見 §10）。

| 項目 | 注入 | 回收 |
|---|---|---|
| 節點 A c*（δ_y=+0.05、δ_x=+0.05、g_e=.02、e_g=.03、n=500） | 0.96915 | 0.96529 ± 0.00310 |
| 寫回後殘留 δ_y | 0 | −0.00625 ± 0.00503 rad |
| δ_x = arcsin(L4) | +0.05 | +0.05707 ± 0.01458 rad |
| dD_Z/dc | −π(1+ε_y) = −3.24 | −3.2505 |
| S_Z_raw（掃描平均） | 2(e_g−g_e) = +0.02 | +0.0125 ± 0.0097（500 shots）／+0.0181 ± 0.0031（5000 shots） |
| L3 控制線 | 0 | −0.0112 ± 0.0146 |
| 控制組 C0（零注入）c*−1 | 0 | −0.00731 ± 0.00309（2.4σ） |
| 節點 B k 三參數（δ_y=0、k=1） | 1.000 | 0.99251 ± 0.01406 |
| 節點 B k 兩參數（δ_y=0、k=1） | 1.000 | 0.99581 ± 0.00399 |
| 節點 B 兩參數偏量（δ_y=+0.05） | −3.18% | −3.34%（500 shots，σ 0.42%）／−2.94%（5000 shots，σ 0.10%） |
| 節點 B 三參數（δ_y=+0.05） | 1.000 | 1.00638 ± 0.01393 |
| φ（應等於 δ_y） | +0.05 | +0.0669 ± 0.0225 |
| 讀取上限（g_e=e_g=0.10、f=0.90） | S_raw = 1.60 | 1.5951（修正尺度 1.9938）；有效下界 1.5760 → success（見 §11 F5-4） |
| 控制組 D0（零注入）k−1 | 0 | +0.00261 ± 0.01185（三參數）／+0.00362 ± 0.00309（兩參數） |

機時（預設參數，shot 週期 ＝ reset ＋ readout 2.5 µs ＋ depletion 2.5 µs ＋ gate ≤ 0.16 µs）。reset 有兩種型態，shot 週期差 3.6 倍，兩個都要照實際用的那一種算：

| reset 型態 | reset 時長 | shot 週期 | 節點 A（41 點 × 4 線 × 500 shots） | 節點 B（41 點 × 2 分支 × 500 shots） |
|---|---|---|---|---|
| thermal（`5·T1`；T1 = 10 µs 時） | 50 µs | 55.16 µs | 82,000 shots × 55.16 µs ≈ **4.52 s** | 41,000 shots × 55.16 µs ≈ **2.26 s** |
| active（單次 measure＋條件 π，約 10 µs，已含它自己的那次 readout） | 10 µs | 15.16 µs | 82,000 shots × 15.16 µs ≈ **1.24 s** | 41,000 shots × 15.16 µs ≈ **0.62 s** |

`thermalization_time = 5·T1`（T1 未給時以 10 µs 代入，`base_transmon.py:126-131`）；T1 若為 100 µs，thermal reset 變 500 µs、shot 週期 505.16 µs，上表整列要乘 9.2。舊版把「T1 未給、reset 10 µs」那組寫成 A ≈ 2.2 s／B ≈ 1.1 s，等於用 27 µs 的週期，已更正。

## 7. 與本卡的偏離（實測後才發現，已在此記錄）

- **D-1（S_Z 加性偏移的字母）**：卡片寫 `S_Z_raw = 2(e_g − g_g)`。以 `f = (g_g + e_e)/2` 所定義的 g_g（＝真陰性 0.98），該式在 g_e=0.02、e_g=0.03 下等於 −1.90，實測 S_Z_raw 為 +0.02。讀取模型的加性項是 `e_g − g_e`（偽陰性 − 偽陽性），程式與 §2(15) 採後者。目標（D_Z 零點）不受影響。

- **D-2（修正式分子）**：卡片寫 `p_corr = (p − e_g)/(e_e − e_g)`。以平台矩陣 `[[g_g, g_e], [e_g, e_e]]`（列＝製備態），分子必須是偽陽性 `g_e`，即 `(p − g_e)/(e_e − g_e)`。兩式在 g_e=0.02、e_g=0.03、p=0.54 下分別給 E = −0.0947 與 −0.0851；合成資料的真值為 −0.0947。若 YC 的字母意圖是「第一個下標＝讀出結果」（則 e_g＝偽陽性、g_e＝偽陰性），公式原樣即正確，只是與 `iq_blobs` 建矩陣的順序相反；屆時只需改 `parse_confusion_matrix` 的兩行指派。

- **D-3（節點 A 的 Y 投影器）**：§2(7) 要求 R_x(+π/2)，而 `analysis_y90` 是 R_y(−π/2)（節點 B 的 X 投影器）。故 L3／L4 借用既有 `x90`，其自身殘留會污染 L4（一階 `cos(πδ_p/2)` 縮放，另有 `sin(πδ_p/2)·L2` 的 Z 洩漏）。δ_x = arcsin(L4) 因此是「x180 與 x90 的聯合殘留」，不是乾淨的 δ_x。這是驗收項不寫回的好處：污染不會被寫進 state。

## 8. 未驗證假設（本機無 state，全部待上機）

1. `DragCosinePulse` 的欄位名與必填項：已用 venv 實例化驗過（`length, amplitude, alpha, anharmonicity, axis_angle` 必填、`detuning` 預設 0），幂等性也用 stub qubit 測過；但「新 operation 經 `record_state_updates()` 之後真的落進 `state.json`、重載後 axis_angle/amplitude 原樣回來」未驗。
2. `buffer(N).save_all(tag)` 在 QOP 上是否真的回傳 (n_shots, N) 的 2D 陣列（文件語意如此，repo 內無先例；最接近的是 `07_iq_blobs.py:146-149` 的 `buffer(n_runs).save`）。
3. `XarrayDataFetcher` 對「額外 shot 維」的行為：**分組與維度已於本機以假 job 驗過**（`tests/synthetic/test_regressions.py` 直接把四條分支的 tag 餵進真 fetcher，斷言 `qubit` 維與 `process_raw_dataset` 可消費）；剩下的未驗項只有第 2 條的 `save_all` 回傳形狀本身。
4. `qubit.xy.play(op, amplitude_scale=a)` 對新建 operation 是否接受（先例是 `04b_power_rabi.py:127`，但那是既有 gate）。
5. `confusion` 的來源節點無法自動判定（`07_iq_blobs.py:259-260` 與 `08b_readout_power_optimization.py:237` 寫同一欄位），`source` 一律 `unknown`。
6. 節點檔以**腳本方式執行**時框架會立刻跑 action 鏈（本次 smoke test 實見 `Running action custom_param`），所以在 repo root 直接 exec 會踩 skill 的陷阱 2（`_default` 錯誤）。「import 不載入 QUA」只對靜態編譯成立：`Quam.load()` 只出現在 `custom_param` 與 `create_qua_program` 兩個函式體內。
7. `record_state_updates(interactive_only=True)` 的第二層限制未驗（編譯檔不可讀）：GUI／orchestrator 是非 interactive 路徑，若它連簡單型別都不記，`update_state` 的振幅寫回在 app 上機時可能完全不落檔。FIX-05 只把物件建立移進 context，讓它有機會被記；實際是否落進 `state.json` 仍只能上機驗（首跑：`grep -c prep_y90 state.json`，再看有無 `length`／`axis_angle`，第二次執行看 provenance 是 `loaded` 還是 `created`）。
8. 刪掉 `n` 這條 scalar stream 後，「第一次 `update_dataset()` 不拋」已用真 fetcher ＋ 假 job 在本機驗過（`tests/synthetic/test_fetch_and_degenerate.py`）；仍未驗的是 QOP 端 `save_all` 實際回傳的維序（`shot` × `factor`）是否如文件所述，節點在執行後會印 `results["raw"].sizes` 並在 `shot != num_shots` 時警告。

## 9. 檔案佈局與部署（不變）

repo 內路徑前綴 `qualibration_graphs/superconducting/` 直接對到 `qolab-start/qualibration_graphs/superconducting/`；部署用同相對路徑的 symlink（`scripts/install_into_qolab_start.py --check/--apply`，本單未實作）。`calibration_utils` 在兩邊都沒有 `__init__.py`，因此 namespace package 會自然合併，`PYTHONPATH` 同時指向兩邊即可 import 到本 repo 的模組。

## 10. 審查修正紀錄（PHY763-FIX-01，2026-11-23）

三條必修來自 `.task_state/reviewer_phy763-nodes_20261123.md`；本節只記錄「改了什麼、用什麼擋住復發」，物理判準（§2 的 L1..L4、D_Z、S_Z、c*、k）一字未動。

| # | 原缺陷 | 修正 | 擋住復發的測試 |
|---|---|---|---|
| R-1 | 節點 A 的 tag `stateL1_1`／`I_L1_1` 不被 fetcher 分組（base 含數字） | tag 改由 `stream_tag()` 產生（`state_Zplus_1` 等），analysis 端在 `process_raw_dataset` 內改名回 `stateL1..L4` | `test_stream_tags_are_grouped_by_the_real_fetcher`：正則直接從 `fetcher.py` 原始碼取出，12 條 tag 全匹配＋legacy tag 必須 NO MATCH＋stacking 後含 `qubit` 維＋`process_raw_dataset` 可消費 |
| R-2 | `update_state` 索引只在 `create_qua_program` 才有的 namespace key | 改為 `ensure_tomography_operations(qubit)` ＋機器當前 amplitude；`confusion`／`confusion_note` 在 `analyse_data` 缺鍵時從機器 state 重讀 | 無自動化（需 Qualibrate 節點物件）；以抽取真實 `update_state` 原始碼＋replay 形狀 namespace 的 harness 實跑驗過 |
| R-3 | `expectation.py` docstring 寫 `(p − e_g)/(e_e − e_g)`，程式是 `(p − g_e)/(e_e − g_e)` | docstring 兩處改成程式版（分子 `g_e`） | `test_confusion_correction_uses_the_false_positive_numerator`：非對稱 confusion 解析值 1e-12 級比對＋錯版距離 0.1818＋docstring 字面斷言 |

## 11. 審查修正紀錄（PHY763-FIX-05，2026-11-23，第四輪複審）

來源：`.task_state/reviewer4a-physics_20261123.md`、`reviewer4b-platform_20261123.md`、`reviewer4c-tests_20261123.md`。物理判準（L1..L4、D_Z、S_Z、c\*、k、4f − 2 的定義）一字未動；只改驗收門檻的**計算方式**與資料流。

| # | 原缺陷 | 修正 | 擋住復發的測試 |
|---|---|---|---|
| F5-1（NEW-1） | `sum_at_opt` 是 S_Z 直線擬合外插到 D_Z 零點；S_Z 與 D_Z 同為 sin δ_y(c) 的正比，該外插恆為 0（實測讀出不對稱 2(e_g−g_e)=0.10 仍給 0.000000、status=success） | 移除外插驗收。改為 (a) 實測未修正 S_Z 掃描平均 vs `2(e_g−g_e)`，容差 3σ（`sum_offset_tolerance_sigmas`）；(b) 修正後 S_Z 掃描平均 ≤ 0.05。兩值與差都寫進 `results["fit"]` 與 log | `test_acceptance_guards.py` 的 G1 兩支；FIX-05 報告的突變 M-A1／A2，及把 `_correct_p` 分子換成 `e_g` 的突變（實測 `sum_corr_offset_mean` 由 −0.003 變 +0.222 → failed） |
| F5-2（NEW-2） | 節點 B 的 `prep_asymmetry` 名為 prep 卻是阻斷條件；它量的是 `E+ + E− = (1−cos δ_x)cos δ_y`（δ_y 二階），δ_x ≤ 0.10 時真值 ≤ 0.005，卻以固定 0.05 門檻在乾淨資料上造成約 2% 假失敗 | 改名 `x180_asymmetry`，降為 warning，門檻改成其自身統計誤差的 `x180_asymmetry_sigmas = 3.0` 倍；文字明說它量的是 δ_x | `test_prerequisite_warning_is_produced_and_never_blocks`、`test_prep_error_alone_never_fails_node_b`（12 seeds，δ_y = 0.30、δ_x = 0.05，全部成功且至少一次 |E+ + E−| > 0.05，證明舊門檻只咬雜訊）、`test_prep_asymmetry_is_gone_from_the_blocking_path` |
| F5-3（P-1／P-2／P-3） | `n_st.save("n")` 的 handle 是 `(N,)`，與 `save_all` 的 `(N,F)` 不符，第一次 `update_dataset()` 必拋 `ValueError`；`get("n", 0)` 恆 0；缺 handle 以 0 補，全 0 state 被當成 E=+1 擬合 | 刪掉 `n` 這條 stream；進度改讀 `dataset.sizes["shot"]`；`process_raw_dataset` 偵測「每一 shot、每一點都相同」的分支並在 `fit_raw_data` 前判 failed | `test_fetch_and_degenerate.py`：真 fetcher ＋ 假 job 的第一次 `update_dataset` 不拋、`(N,)` 對照組必須拋、A/B 都能把退化 qubit 判 failed 且不擬合；AST 守 `n_st`/`get("n")` 不得回來（突變 M-P1 紅） |
| F5-4（NEW-4） | `S_raw ≥ 1.6` 只在 δ_x = φ = 0 等於 4f − 2；容差邊界（δ_x = 0.10、φ = 0.10）的好 qubit 給 1.590，被誤判 failed | 下界改為 `1.6·½(1+cos δ_x,edge)·cos|φ| − 2σ_S`，並把 `contrast_threshold` 寫進結果與 log | `test_contrast_bound_follows_the_tolerance_edge`（f = 0.90、δ_x = δ_y = 0.10、S_raw = 1.5957、bound = 1.5760 → success） |
| F5-5（Q-1／Q-2） | 新 operation 的物件建立在 `record_state_updates()` 之外（stub 只記簡單型別），物件永無機會進 state；`custom_param` 的溯源行在 `modes.external` 被跳過，GUI 上機看不到 | `custom_param`、`create_qua_program`、`update_state` 內的 `ensure_tomography_operations*` 全部移進 `record_state_updates()`；新增 `log_operation_provenance` action（`skip_if=not node.modes.external`）補上 GUI 路徑 | `test_both_nodes_log_provenance_in_custom_param`（既有）＋ 節點原始碼 AST 檢查；真持久化只能上機驗（見 §8） |
| F5-6（BLUEPRINT 機時） | 「T1 未給、reset 10 µs」那組寫成 A ≈ 2.2 s／B ≈ 1.1 s（等於 27 µs 週期），與 15.16 µs 差 1.8 倍；且只寫了一種 reset | §6 改為兩種型態的表格（thermal 5·T1 → 55.16 µs；active 10 µs → 15.16 µs），總時分別 4.52/2.26 s 與 1.24/0.62 s | 文件數字以 `41×線數×500×週期` 複算（見報告） |

## 12. 審查修正紀錄（PHY763-FIX-07，2026-12-01，實機複審）

來源：`.task_state/reviewer_phy763-AB-theory_20261201.md`（獨立重推節點 B 理論、自寫最小平方／MC 重算存檔 per-shot 資料）。物理判準（L1..L4、D_Z、S_Z、c\*、4f − 2、k/m/φ 的定義）一字未動；改的是**寫回方向**與**驗收的誤差模型**。

| # | 原缺陷 | 修正 | 擋住復發的測試 |
|---|---|---|---|
| F7-1 | `update_state` 寫回 `amplitude *= k`，但模型把 `a` 乘在引數內，最佳點在 `a = 1/k`。實測 Q2：峰位 0.9971 ± 0.0057、k = 1.02446，寫回把旋轉角誤差由 +2.39% 推到 +4.84%，D_X 只掉 0.0019（極值處一階導數為零）→ `success_tolerance = 0.20` 完全看不到 | 寫回改為 `amplitude *= (1/k)`；`AnalysisFitParameters` 分成 `analysis_gain`（係數 k）與 `amplitude_factor_opt = (1 + 2φ/π)/k`（實測峰位）兩個名字，`write_back_factor = 1/k` 另存；`opt_amplitude_factor` 降為只讀舊存檔的 deprecated 別名 | `test_writeback_direction.py`：峰值在 a=0.98 的合成 fringe 必須乘 1/k（突變：`write_back_multiplier` 回傳 k → 3 支紅）、真實 `update_state` 呼叫點（突變：節點改乘 `analysis_gain` → 紅） |
| F7-2 | 寫回方向錯了也判 success（靜默） | `write_back_direction(gain, factor)`：以 `\|1/k − 1\|` 在修正前後的變化為準，沒有變近就判 failed；`apply_acceptance` 把方向列為阻斷理由，`update_state` 不寫回 | `test_reversed_write_back_is_not_success`（把 factor 換回 k 必須 failed，且只因方向而 failed；突變：拿掉 `if not ok` → 紅） |
| F7-3 | 節點 A 的 S_Z 驗收是**固定 0.05、不帶 σ**，第二道閘的 σ 也只有掃描項。σ_matrix = 0.0249／合成 0.0267 下，0.05 只值 2.0σ（完美資料約 4.5% 假失敗）；本次 6.45σ 合成後是 2.63σ 卻仍判 failed | 兩道 S_Z 閘都改為 `min(0.15, max(0.05, 3σ_total))`：σ_total 由掃描平均統計誤差與 confusion 兩列 binomial 誤差平方和合成（`confusion_sigma_of_corrected_sum` / `confusion_sigma_of_raw_offset`），保留 0.05 物理下限與 0.15 硬上限（避免大 σ 把閘關掉）；矩陣 shots 由 `confusion_num_shots` 宣告 | `test_sigma_gates.py`：2.6σ 且超過舊 0.05 的案例必須 success（突變：閘(i) 改回 0.05 → 紅；閘(ii) σ 只留掃描項 → 紅）、5σ 必須 failed、50-shot 矩陣必須被硬上限擋住（突變：拿掉 min(hard_cap) → 紅）、兩條 σ 公式釘在複審的 0.0249／0.0217 |

離線回放（同一份存檔 per-shot 資料，`scripts/replay_archived_analysis.py`）：

| 節點 | 修前 | 修後 |
|---|---|---|
| A `#14_20_tomography_prep_230815` | `failed`（S_Z_corr 0.0717 > 0.05；raw 殘差 6.4σ） | `success`（σ_total 0.0268、bound 0.0803；殘差 2.63σ） |
| B `#15_21_tomography_analysis_001208` | `success`，乘 k → 0.046324（旋轉角 +4.84%） | `success`，乘 1/k = 0.976128 → 0.044139（旋轉角 0），方向守門 ok |

## 附錄 A：qolab-start 事實（行號）

| 事實 | 出處 |
|---|---|
| readout 2.5 µs、depletion 2.5 µs | `quam_config/populate_quam_lf_mw_fems.py:202`、`:203` |
| x180 40 ns | 同檔 `:212` |
| x90 amplitude = x180 一半 | `quam_builder/.../add_default_pulses.py:164` |
| y90／-y90 amplitude 指向 x90、length 指向 x180 | 同檔 `:190-200` |
| 六個閘名與 set_gate_shape | `base_transmon.py:191` |
| readout_state 與 depletion | `base_transmon.py:199-223` |
| thermal reset = 5·T1（T1 未給 10 µs） | `base_transmon.py:88`、`:273` |
| 04b 的 amplitude_scale 與寫回 | `04b_power_rabi.py:127`、`:252-255` |
| 07 寫回 confusion_matrix | `07_iq_blobs.py:259-260` |
| confusion 矩陣順序與 f 定義 | `iq_blobs/analysis.py:125-128`、`:135`、`:170-173` |
| per-shot 的 buffer+save 先例 | `07_iq_blobs.py:146-149` |
| save_all 語意 | `qm/qua/_dsl/stream_processing/stream_processing.py:160-166` |
| Z 投影＝不播、X 投影＝播 −y90 | `19_state_tomography.py:200-206` |
| E = −2(p − 0.5) 約定 | `19_state_tomography.py:251-252` |
| 參數類別組成 | `power_rabi/parameters.py:40-46` |
