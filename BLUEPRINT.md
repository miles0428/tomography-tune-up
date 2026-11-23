# BLUEPRINT — phy763-tomography-tuneup（節點 A 與節點 B 的介面與判準凍結）

- 版本：baseline 1（2026-11-23）
- 狀態：介面凍結。後續 coding 單照本文件寫程式，不得再問設計問題。
- 上游輸入（本文件只引用，不重推）：`spec_tomography-tuneup_20261117.md`（規格單）、`math_tomography-criteria_20261123.md`（數學驗算，以下簡稱 MATH）、`survey_qolab-start_20261117.md`（勘查，以下簡稱 SURVEY）。
- 被校準的對象：`qolab-start`（HEAD a0cff53），本文件所有 qolab-start 事實皆附檔名與行號；沒有行號的斷言已刪除。

## 0. 文件純度與用語

本文件只含三類內容：定義、可直接驗證的等式、以及在 `qolab-start` 內可指到行號的事實。不含設計辯護、不含評價、不含替代方案比較。凡「為何選這個」的句子一律改寫成「本專案裁定的值是什麼」。

### 0.1 符號表

| 符號 | 讀作 | 定義 | 取值範圍 |
|---|---|---|---|
| θ+ | 正態製備角 | 製備 \|+x⟩ 所播放脈衝的實際旋轉角 | 實數，理想 π/2 |
| θ− | 負態製備角 | 製備 \|−x⟩ 所播放脈衝的實際旋轉角 | 實數，理想 −π/2 |
| g+ | 正態增益 | θ+ ＝ (π/2)·g+·s+ 中的裝置乘性增益 | 實數，理想 1 |
| g− | 負態增益 | θ− ＝ −(π/2)·g−·s− 中的裝置乘性增益 | 實數，理想 1 |
| s+ | 正態施加量 | 節點播放正態脈衝時的 amplitude_scale（乘上寫回的振幅） | 0 到 2 |
| s− | 負態施加量 | 節點播放負態脈衝時的 amplitude_scale | 0 到 2 |
| ε+ | 正態角誤差 | ε+ ＝ g+·s+ − 1 | 實數 |
| ε− | 負態角誤差 | ε− ＝ g−·s− − 1 | 實數 |
| u | 共同誤差 | u ＝ (ε+ ＋ ε−)/2 | 實數 |
| v | 不對稱誤差 | v ＝ (ε+ − ε−)/2 | 實數 |
| c | 共同振幅因子 | 節點 A 第一段掃的參數，s± ＝ c·(1 ± d) | 0.80 到 1.20 |
| d | 差動振幅因子 | 節點 A 第二段掃的參數 | −0.10 到 0.10 |
| S_Z | Z 基底和 | 兩個備態在 Z 基底期望值之和 | −2 到 2 |
| D_Z | Z 基底差 | 兩個備態在 Z 基底期望值之差 | −2 到 2 |
| D_X | X 基底差 | 播放分析脈衝後兩個態期望值之差 | −2 到 2 |
| f | 讀取保真度 | f ＝ (gg ＋ ee)/2，即 `iq_blobs/analysis.py:135` 的 `100*(gg+ee)/2` 除以 100 | 0 到 1 |
| ge | 讀取 ge | 製備 g 卻判為 e 的比例（confusion matrix 的 [0][1]） | 0 到 1 |
| eg | 讀取 eg | 製備 e 卻判為 g 的比例（confusion matrix 的 [1][0]） | 0 到 1 |
| N | 每點 shot 數 | 節點參數 num_shots | 正整數 |
| N_pts | 掃描點數 | 節點 A 第一段 41、第二段 21；節點 B 9 | 正整數 |
| σ_E | 期望值標準差 | 單點期望值的統計標準差 | 正實數 |
| σ_a | 振幅因子標準差 | 線性擬合零點（或極值）的統計標準差 | 正實數 |
| a0 | 執行前振幅 | 節點啟動時 `q.xy.operations` 內該 operation 的 amplitude 讀值 | 實數 |

### 0.2 旋轉約定

R_y(φ) 為繞 y 軸轉 φ 角的么正算子，作用在 |0⟩ 上得 (cos(φ/2), sin(φ/2))。製備為 R_y(θ±)|0⟩，其中 θ+ 取正、θ− 取負，兩者同軸反向（YC 已裁定，見 §5.1）。此約定與 MATH §2 第 30 行一致。

---

## 1. 空間、算子、觀測量

### 1.1 狀態空間

單一量子位元的二維希爾伯特空間。可寫的只有脈衝參數（amplitude、length），不可寫的是量子態本身；每次量測都重新製備。初值固定為 |0⟩（reset 之後）。

### 1.2 算子

- 製備算子 P± ＝ R_y(θ±)，θ± ＝ ±(π/2)·g±·s±。
- 讀取算子 M：把 Z 基底投影成 0/1 判別結果，`base_transmon.py:199-223` 實作（門檻在 `:220`，判別後等 depletion，`:223`）。
- 分析算子 A ＝ R_y(−(π/2)·g_A·s_A)，只在節點 B 出現，g_A 為分析脈衝的裝置增益（與 g− 同一個 operation，見 §8）。

算子合成照執行順序**反向**書寫：序列「先製備、後分析、再讀取」對應 M∘A∘P。

### 1.3 觀測量

單點量測量到的是 p_e（判為 e 的 shot 比例），換成期望值：E ＝ 1 − 2·p_e。此約定與 `19_state_tomography.py:251-252` 的 `state = -2 * (states - 0.5)` 同式。

---

## 2. 三個量的封閉式

以下三式引用 MATH §5.3 的推導結果（sympy 恆等式，MATHEMATICS 報告 §3、§4、§5 已驗算），本文件只把它們寫成節點要用的形式。

### 2.1 S_Z（Z 基底和）

S_Z ＝ −2·sin(π u / 2)·cos(π v / 2)

- 量測什麼：兩個備態「是否互為對徑點」。
- 對什麼誤差一階靈敏：對共同誤差 u 一階（∂S_Z/∂u 在原點為 −π/2，MATH §5.3 的 Jacobian 第 197-199 行）；對不對稱誤差 v 只有交叉項（二階），單獨 v 不動 S_Z 的一階。
- 節點 A 第一段用它：S_Z ＝ 0 的解集含 u ＝ 0（且 cos(πv/2) 在 |v| 小於 1 時不為零），故掃 c 找零點即定 u。

### 2.2 D_Z（Z 基底差）

D_Z ＝ −2·sin(π v / 2)·cos(π u / 2)

- 量測什麼：兩個備態的角誤差是否對稱。
- 對什麼誤差一階靈敏：對 v 一階（Jacobian 為 (−π/2, ＋π/2)，MATH 第 199 行）；對 u 二階（交叉項）。
- 節點 A 第二段用它：D_Z ＝ 0 的解集含 v ＝ 0。

節點 A 的第二段之所以在第一段之後跑，是因為 c 與 d 的定義把 s± 綁成 c·(1 ± d)：d 不動時 u 只由 c 決定，c 固定後 v 只由 d 決定。兩段都取零點。

### 2.3 D_X（X 基底差，節點 B）

D_X ＝ 2·cos(π δ / 2)，δ 為分析脈衝角度相對 π/2 的相對偏差。

- 量測什麼：分析脈衝的面積是否為 π/2（把 X 分量完整轉到 Z 讀取軸）。
- 對什麼誤差一階靈敏：對 δ 是偶函數、無一階項（∂D_X/∂δ 在原點為 0），因此**沒有零點可解，只能取極值**。這一點與 MATH §4.4 對備態誤差的結論同形（D_X(ε) ＝ 2cos(πε/2)，MATH 第 135 行）。
- 上游未驗算分析脈衝版（MATH §5.3 只算備態誤差）；同形性由本專案 §9 的合成測試驗證，不由本文件斷言。

---

## 3. D 的上限與門檻

### 3.1 精確上限

D_max ＝ 2·(1 − ge − eg) ＝ 4f − 2

- 推導：設真態 z ＝ ±1，測得 |0⟩ 的機率為 p0(1 − ge) ＋ p1·eg，則 E_meas ＝ (1 − ge − eg)·z ＋ (eg − ge)。相減得 D_max ＝ 2(1 − ge − eg)。（MATH §6.3，sympy 差值 0、MC 1.8000。）
- 這個量測什麼：讀取誤差對「差」的壓縮係數；不對稱項 (eg − ge) 只平移、不壓縮。

### 3.2 數值與門檻

| f | 4f − 2 |
|---|---|
| 1.00 | 2.00 |
| 0.95 | 1.80 |
| 0.90 | 1.60 |

節點 B 的通過門檻凍結為 D_max ≥ 1.6。解 4f − 2 ＝ 1.6 得 f ＝ 0.90，因此「門檻 1.6」與「要求 f ≥ 0.90」是同一件事。規格單 §0 第 4 條原本寫的「上限約 2f」是錯的（MATH §1 判定 REFUTED，f ＝ 0.95 時高估 5.6%），本文件與節點程式一律用 4f − 2。

### 3.3 上限的形式限制

D_max 只依賴 f，不依賴 ge 與 eg 各自的大小（MATH §6.3 第 269 行：ge、eg 各自被消去）。因此節點 B 不能用「D_max 偏低」反推讀取不對稱。

---

## 4. σ_a 的估算

單點：σ_a ＝ sqrt(2)·σ_E / π ＝ sqrt(2) / (π·sqrt(N))。
線性擬合零點（41 點）：σ_a ＝ σ_S / (π·sqrt(N_pts))，σ_S ＝ sqrt(2)·σ_E。

N ＝ 500、N_pts ＝ 41 時：σ_E ＝ 0.0447、σ_S ＝ 0.0632、σ_a ＝ 0.0031（MATH §7.3，MC 0.00319）。

- 這個量測什麼：判準零點的可解析度。
- 對什麼一階靈敏：與 sqrt(N) 成反比、與 sqrt(N_pts) 成反比；不含系統項。
- 規格單 §3.5 的「41 點時 σ_a ≈ 0.01」是錯的（0.01 對應 50 shots；MATH §7.3 判定「有條件成立」）。本文件與節點程式用 0.0031。
- 適用範圍：純統計。系統項另計（讀取不對稱造成的零點偏移 ε* ＝ 2(eg − ge)/(π(1 − ge − eg))，MATH §6.3；ge ＝ 0.02、eg ＝ 0.03 時 ε* ＝ 0.0067）。

---

## 5. 節點 A 規格：`20_tomography_prep`

### 5.1 職責與已裁定的三件事

一句話：掃共同振幅因子使 Z 基底兩態期望值之和為零，再掃差動因子使 Z 基底兩態期望值之差為零，把結果寫回 y90 與 -y90 的 amplitude。

已裁定、不得改：

1. 備態用兩個 operation：`y90` 製備 |+x⟩、`-y90` 製備 |−x⟩（同軸反向）。
2. 第一段掃共同振幅因子 c（s± ＝ c·(1 ± d)，第一段 d 固定為 0），定共同誤差 u。
3. 第二段掃差動因子 d（c 固定為第一段結果 c*），定不對稱 v；寫回 `y90.amplitude` 與 `-y90.amplitude`。

### 5.2 檔案路徑

- 節點檔：`qualibration_graphs/superconducting/calibrations/1Q_calibrations/20_tomography_prep.py`
- 參數與分析：`qualibration_graphs/superconducting/calibration_utils/tomography_prep/`（`__init__.py`、`parameters.py`、`analysis.py`、`plotting.py`）
- 節點名（QualibrationNode 的 name）：`20_tomography_prep`

編號 `20` 已查無撞名：`1Q_calibrations/` 現有 21 個 .py，最大編號為 `11b`（同目錄 `ls`）；全 repo `qualibration_graphs/superconducting/` 內 `tomography` 只出現在 `calibration_utils/bell_state_tomography/`，而該目錄沒有節點檔（SURVEY §3 第 83 行）。

### 5.3 參數類別（全部欄位）

`class NodeSpecificParameters(RunnableParameters)`：

| 欄位 | 型別 | 預設 | 說明 |
|---|---|---|---|
| operation_plus | Literal["y90"] | "y90" | 正態製備 operation；凍結為單一值 |
| operation_minus | Literal["-y90"] | "-y90" | 負態製備 operation；凍結為單一值 |
| num_shots | int | 500 | 每點每態的 shot 數（N） |
| min_common_factor | float | 0.80 | 第一段 c 的下界 |
| max_common_factor | float | 1.20 | 第一段 c 的上界（含端點） |
| common_factor_step | float | 0.01 | 第一段步長，端點內插得 41 點 |
| min_differential_factor | float | -0.10 | 第二段 d 的下界 |
| max_differential_factor | float | 0.10 | 第二段 d 的上界（含端點） |
| differential_factor_step | float | 0.01 | 第二段步長，得 21 點 |
| use_confusion_correction | bool | True | 是否套 confusion 修正（§5.6） |
| min_confusion_contrast | float | 0.10 | |ee − ge| 的下限，低於此值不做修正並判 failed |
| success_tolerance_in_common_factor | float | 0.20 | |c* − 1| 的上限 |
| success_tolerance_in_differential_factor | float | 0.05 | |d*| 的上限 |
| max_abs_sum_at_opt | float | 0.05 | 極值處 |S_Z| 的上限 |
| min_abs_sum_slope | float | 2.5 | 第一段擬合斜率的絕對值下界 |
| max_abs_sum_slope | float | 3.7 | 第一段擬合斜率的絕對值上界 |

`class Parameters(NodeParameters, CommonNodeParameters, NodeSpecificParameters, QubitsExperimentNodeParameters)`：組成方式照 `calibration_utils/power_rabi/parameters.py:40-46`。繼承而來的欄位固定為：simulate、simulation_duration_ns、use_waveform_report、timeout、load_data_id（`qualibration_libs/parameters/common.py:5-16`）；multiplexed、use_state_discrimination、reset_type（`qualibration_libs/parameters/experiment.py:15-22`）；qubits（同檔 `:28`）。

點數的取法（寫進程式，不是建議）：`np.round(np.arange(lo, hi + step/2, step), 6)`。要求 c ＝ 1.00 與 d ＝ 0.00 落在格點上（0.80 加 20 步、−0.10 加 10 步）。不可照 `04b_power_rabi.py:84-88` 用不帶端點的 `np.arange`，那裡 1.20 與 0.10 取不到。

### 5.4 序列（逐步）

每個 shot、每個格點 (c, d) 播放兩次完整序列（正態一次、負態一次），次序固定為先正後負：

1. reset：`qubit.reset(node.parameters.reset_type, node.parameters.simulate)`（照 `04b_power_rabi.py:119`）。thermal 的等待時間為 5·T1（`base_transmon.py:88` 的 factor、`:126-131` 的 ns 換算與 4 ns 對齊）。
2. 製備正態：`qubit.xy.play(operation_plus, amplitude_scale=c*(1+d))`。
3. **不播分析脈衝**（Z 基底，SURVEY 引 `19_state_tomography.py:200-206` 的 Z 投影就是「不播放」）。
4. 讀取：`qubit.readout_state(state_plus)`（`base_transmon.py:199-223`）。
5. save 到 `state_plus` 的 stream。
6. 再 reset 一次，製備負態：`qubit.xy.play(operation_minus, amplitude_scale=c*(1-d))`，讀取存入 `state_minus` 的 stream。

QUA 端的平均：兩個 stream 各 `buffer(len(common_factors)).buffer(len(differential_factors)).average().save(...)`，形照 `04b_power_rabi.py:146-148`。實作上把 d 放內層、c 放外層，stream buffer 次序必須與 sweep_axes 次序一致。

### 5.5 判準（兩段式）

第一段（定 c*）：取 d ＝ 0 那一列的 S_Z(c)，在 c ＝ 1 附近做**線性**最小平方擬合（不用 cosine：41 點只覆蓋 ±10%，cosine 參數不可辨識，規格單 §2.1 同結論），零點 c* ＝ −截距/斜率。

第二段（定 d*）：在 c ＝ c* 處沿 c 內插（線性）得到 D_Z(d) 曲線，對 d 做線性擬合，零點 d*。

兩段皆為零點量測，不是極值量測。第二段的資料點來自同一張 2D 網格，不需第二次 QPU 執行。

二階殘差（寫進 log，不修正）：嚴格照「先和後差」的順序，在 (c*, d*) 上 u 會留下 −(v/(1+u))² 量級的殘差；注入 u ＝ ＋0.05、v ＝ ＋0.03 時殘差 u ＝ −0.000816、|S_Z| ＝ 0.0026，小於統計誤差 0.0031 對應的判準位移。這個殘差是「兩段式順序」的算術後果，不做迭代修正；重跑節點會把它再降一階。

### 5.6 期望值與 confusion 修正

- p_e 來自 discriminated shots（`use_state_discrimination`，`04b_power_rabi.py:101-103,132-134`）。
- 修正公式：p_corr ＝ (p_meas − eg) / (ee − eg)，E ＝ 1 − 2·p_corr。元素順序照 `iq_blobs/analysis.py:170-173` 建出的 [[gg, ge], [eg, ee]]（列＝製備態、行＝判別結果，定義在 `:125-128`）。
- 讀取位置：`qubit.resonator.confusion_matrix`（寫入點 `07_iq_blobs.py:259-260`，欄位宣告於 `readout_resonator.py:39`）。矩陣為 None、或 |ee − eg| 小於 min_confusion_contrast 時：不修正、log 標註、該 qubit 判 failed。
- 注意 `08b_readout_power_optimization.py:237` 也寫同一欄位，log 必須印出用到的四個元素與來源節點名。

### 5.7 成功／失敗判定

全部成立才算 successful，否則 failed 且不回寫（沿用 `04b_power_rabi.py:249-250` 的 continue）：

1. c* 落在掃描區間內部（非端點），且 |c* − 1| ≤ success_tolerance_in_common_factor。
2. d* 落在區間內部，且 |d*| ≤ success_tolerance_in_differential_factor。
3. |S_Z(c*, 0)| ≤ max_abs_sum_at_opt。
4. 第一段擬合斜率的絕對值落在 [min_abs_sum_slope, max_abs_sum_slope]。理論斜率 −π，MATH §3.4 實算 41 點最小平方斜率 −3.1092。
5. confusion 對比足夠（§5.6）。

### 5.8 寫回

在 `with node.record_state_updates()` 內（`04b_power_rabi.py:247`）：

- `q.xy.operations["y90"].amplitude = a0 * c* * (1 + d*)`
- `q.xy.operations["-y90"].amplitude = a0 * c* * (1 - d*)`

a0 是節點啟動時兩個 operation 的 amplitude 讀值（兩者相同，見 §8）。寫法照 `04b_power_rabi.py:252-253` 的 `operation.欄位 = 值`。不動 length、不動 x90、不動 x180、不動 y180（y180 的處置見 §8.2 第 7 條與 §10 第 8 項，預設不寫）。

### 5.9 與 04b 的重疊

重疊：掃描對象（y 脈衝振幅）、節點骨架、寫回機制、amplitude_scale 用法（`04b_power_rabi.py:84-88,127,252-255`；`:153` 已接受 `y90`／`-y90`）。

不重疊：判準（04b 是 cosine 擬合取 π 翻轉點，`calibration_utils/power_rabi/analysis.py`；本節點是兩態期望值的零點）、輸入（需 07 的 confusion matrix）、回寫對象（y90／-y90 而非 x180／x90）。論文寫成「新判準」，不寫成「新掃描」。

---

## 6. 節點 B 規格：`21_tomography_analysis`

### 6.1 職責與已裁定的事

一句話：用節點 A 校好的振幅，掃 `-y90` 的 length，判準是加分析脈衝後 X 投影下兩態之差最大（理想 2），寫回 `-y90.length`。

已裁定、不得改：B 不動 amplitude（與 A 同欄位會覆蓋）；判準是 D_X 極值，不是零點。

### 6.2 檔案路徑

- 節點檔：`qualibration_graphs/superconducting/calibrations/1Q_calibrations/21_tomography_analysis.py`
- 參數與分析：`qualibration_graphs/superconducting/calibration_utils/tomography_analysis/`（`__init__.py`、`parameters.py`、`analysis.py`、`plotting.py`）
- 節點名：`21_tomography_analysis`

編號 `21` 同樣查無撞名（同 §5.2 的 `ls` 與 grep 依據）。

### 6.3 參數類別（全部欄位）

`class NodeSpecificParameters(RunnableParameters)`：

| 欄位 | 型別 | 預設 | 說明 |
|---|---|---|---|
| operation_prep_plus | Literal["y90"] | "y90" | 正態製備，固定長度（不覆寫） |
| operation_analysis | Literal["-y90"] | "-y90" | 兼作負態製備與分析脈衝的 operation |
| num_shots | int | 500 | 每點每態 shot 數 |
| min_duration_in_ns | int | 24 | 掃描長度下界（4 ns 的整數倍） |
| max_duration_in_ns | int | 56 | 掃描長度上界（含端點） |
| duration_step_in_ns | int | 4 | 步長，得 9 點 |
| analysis_amplitude_scale | float | 1.0 | 分析脈衝的 amplitude_scale；凍結為 1.0，B 不改振幅 |
| use_confusion_correction | bool | True | 同 A |
| min_confusion_contrast | float | 0.10 | 同 A |
| min_contrast | float | 1.6 | D_max 的通過門檻（§3.2） |
| max_abs_prep_asymmetry | float | 0.05 | 極值處 |E+ ＋ E−| 的上限（兩態符號要各自正確） |

`class Parameters(...)` 同 A 的組成與繼承欄位。

### 6.4 序列（逐步）

每個 shot、每個長度 t 播放兩次：

1. reset（同 A）。
2. 正態分支：`qubit.xy.play(operation_prep_plus)`，amplitude_scale 不給（等於 1），length 用 state 內儲存值。
3. 分析：`qubit.xy.play(operation_analysis, amplitude_scale=analysis_amplitude_scale, duration=t)`。執行期 duration 的寫法照 `04a_rabi_chevron.py:129`（`qubit.xy.play("x180", duration=t)`），掃描值來源同檔 `:84-86`、迴圈 `:118`（該處以 4 ns 為單位 `pulse_durations // 4`）。
4. 讀取存入 `state_x_plus` stream。
5. 負態分支：reset 後 `qubit.xy.play(operation_analysis)`（**不給 duration**，用 state 內儲存長度）製備 |−x⟩，再播 `qubit.xy.play(operation_analysis, duration=t)` 作分析，讀取存入 `state_x_minus` stream。

第 5 步的關鍵：同一個 operation 在一條序列裡出現兩次，只有第二次覆寫 duration。製備那一次若也吃 t，掃描會同時改動製備角，判準失效。

### 6.5 判準

D_X(t) ＝ E+(t) − E−(t)，取 argmax（不找零點：D_X 對誤差是偶函數，MATH §4.4）。argmax 的取法先例是 `drag_calibration_180_minus180/analysis.py:81` 的 `argmin`。

最佳值再做一次拋物線擬合取頂點，頂點落在格點之間時以擬合值為 t*；擬合退化（二次項係數 ≥ 0、或點數少於 3）時退回 argmax 的格點值並在 log 標註。

### 6.6 成功／失敗判定

1. t* 落在掃描區間內部（非 24 與 56 端點）。
2. D_X(t*) ≥ min_contrast（預設 1.6，等價 f ≥ 0.90）。
3. 極值處 |E+ ＋ E−| ≤ max_abs_prep_asymmetry（防「兩態都錯但差值大」，規格單 §2.2 第 3 條）。
4. confusion 對比足夠（同 A）。
5. amplitude 未被改動：寫回前後 `q.xy.operations["-y90"].amplitude` 讀值必須相同，不同則整個 qubit 判 failed。

### 6.7 寫回

- `q.xy.operations["-y90"].length = t*`
- 不動 y90.length、不動任何 amplitude。

### 6.8 與既有節點的重疊

重疊：duration 執行期掃描（`04a_rabi_chevron.py:118,129`）、極值取法（`10b` 的 argmin）、骨架與寫回機制。

不重疊：repo 內沒有任何節點以「兩態期望值之差」為判準，也沒有任何節點校準過 y 分析脈衝（`19_state_tomography.py:178-184` 的 `-y90` 是寫死的）。

---

## 7. 介面凍結

### 7.1 檔案清單（對外承諾：路徑不得改）

```
qualibration_graphs/superconducting/calibrations/1Q_calibrations/20_tomography_prep.py
qualibration_graphs/superconducting/calibrations/1Q_calibrations/21_tomography_analysis.py
qualibration_graphs/superconducting/calibration_utils/tomography_prep/__init__.py
qualibration_graphs/superconducting/calibration_utils/tomography_prep/parameters.py
qualibration_graphs/superconducting/calibration_utils/tomography_prep/analysis.py
qualibration_graphs/superconducting/calibration_utils/tomography_prep/plotting.py
qualibration_graphs/superconducting/calibration_utils/tomography_analysis/__init__.py
qualibration_graphs/superconducting/calibration_utils/tomography_analysis/parameters.py
qualibration_graphs/superconducting/calibration_utils/tomography_analysis/analysis.py
qualibration_graphs/superconducting/calibration_utils/tomography_analysis/plotting.py
```

### 7.2 節點 A 的簽名（純文字）

`class NodeSpecificParameters(RunnableParameters)`：欄位見 §5.3，名稱與預設值為對外承諾。

`class Parameters(NodeParameters, CommonNodeParameters, NodeSpecificParameters, QubitsExperimentNodeParameters)`：對外承諾。

`class FitParameters`（dataclass）：

- `opt_common_factor: float` — 第一段零點 c*
- `opt_differential_factor: float` — 第二段零點 d*
- `opt_amp_plus: float` — 寫回的正態振幅（＝ a0·c*·(1＋d*)）
- `opt_amp_minus: float` — 寫回的負態振幅
- `sum_at_opt: float` — 在 (c*, 0) 的 S_Z 擬合值
- `sum_slope: float` — 第一段擬合斜率
- `diff_at_opt: float` — 在 (c*, d*) 的 D_Z 值
- `confusion_contrast: float` — 用到的 |ee − eg|
- `success: bool` — §5.7 全部條件

以上九個欄位名稱與意義為**對外承諾**（下游評分腳本與論文表格會讀它們）。新增欄位屬內部自由，但不得改名、不得改變既有欄位的意義。

`def apply_confusion_correction(p_e: float, confusion_matrix: list, min_contrast: float) → float`

- 回傳修正後的 p_e。confusion_matrix 為 None 或對比不足時，回傳原值並在標準輸出以外的 log 標註（此函式本身不呼叫 node）。
- 對外承諾。

`def process_raw_dataset(ds: xr.Dataset, node: QualibrationNode) → xr.Dataset`

- 輸入 dims：qubit、amp_common、amp_differential；輸入 data_vars：state_plus、state_minus（0/1 平均後的 p_e）。
- 輸出加上 coords：p_e_plus、p_e_minus、E_plus、E_minus、S、D；不使用 `convert_IQ_to_V`。
- 對外承諾：dims 名稱、輸出的五個 coord 名稱。

`def fit_raw_data(ds: xr.Dataset, node: QualibrationNode) → Tuple[xr.Dataset, dict]`

- 回傳 (ds_fit, fit_results)，fit_results 以身分鍵 qubit 名稱為鍵、值為 FitParameters 實例。
- 對外承諾：回傳型別與鍵語意。內部的擬合權重、去除離群點、內插方式為內部自由。

`def log_fitted_results(fit_results: dict, log_callable: Callable) → None`：對外承諾（簽名），輸出格式內部自由。

`def plot_expectation_maps(ds: xr.Dataset, qubits, ds_fit: xr.Dataset) → matplotlib.figure.Figure`：對外承諾（簽名與回傳單一 Figure）。圖上有幾張子圖、colormap 為內部自由。

### 7.3 節點 B 的簽名（純文字）

`class NodeSpecificParameters(RunnableParameters)`：欄位見 §6.3，對外承諾。

`class Parameters(...)`：同 A。

`class FitParameters`（dataclass）：

- `opt_duration_in_ns: int` — 寫回的 -y90.length
- `opt_amplitude: float` — 極值處 -y90 的振幅讀值（僅記錄，不寫回）
- `contrast_max: float` — D_X(t*)
- `contrast_at_plus: float` — 極值處 E+
- `contrast_at_minus: float` — 極值處 E−
- `parabola_curvature: float` — 拋物線二次項係數（負值代表極大）
- `success: bool`

以上七個欄位為對外承諾。

`def process_raw_dataset(ds: xr.Dataset, node: QualibrationNode) → xr.Dataset`

- 輸入 dims：qubit、pulse_duration；data_vars：state_x_plus、state_x_minus。
- 輸出 coords：p_e_plus、p_e_minus、E_plus、E_minus、D。
- 對外承諾。

`def fit_raw_data(ds: xr.Dataset, node: QualibrationNode) → Tuple[xr.Dataset, dict]`：同 A 的契約形狀。
`def log_fitted_results(fit_results: dict, log_callable: Callable) → None`：同上。
`def plot_tomography_contrast(ds: xr.Dataset, qubits, ds_fit: xr.Dataset) → matplotlib.figure.Figure`：同上。

### 7.4 內部自由清單

以下不算介面，第二單可自由決定：analysis.py 內的私有函式與其命名、擬合的加權方式、內插實作、log 文字、圖的樣式、`__init__.py` 的 `__all__` 次序、是否另開 `model.py`（若另開，僅 analysis.py 可 import 它，節點檔不得 import）。

### 7.5 禁止的耦合

- 兩個 `analysis.py` 不得 import `qm.qua` 或 `quam`（理由是可測性：§9 的測試要能在無 QOP、無 state.json 的機器上跑）。
- 節點檔不得 import 另一個節點的 calibration_utils 子目錄。

---

## 8. state 寫回的位置與已知限制

### 8.1 現況（附行號）

- `y90` 與 `-y90` 的 amplitude 是**字串參照**，指向 x90：`add_default_pulses.py:191`（y90）與 `:200`（-y90）皆為 `amplitude="#../x90_DragCosine/amplitude"`。
- 兩者的 length 也是字串參照，指向 x180：同檔 `:190`（y90）與 `:199`（-y90）為 `length="#../x180_DragCosine/length"`。
- x90 的 amplitude 在 populate 時是 x180 的一半：同檔 `:164`（`amplitude=amplitude / 2`）；04b 會再把它設成 x180 的一半：`04b_power_rabi.py:254-255`。
- 六個閘名 `x180/x90/-x90/y180/y90/-y90` 在 `base_transmon.py:191` 被 `set_gate_shape` 映射成 `#./閘名_DragCosine` 的字串參照，因此節點看到的 `q.xy.operations["y90"]` 也是參照。
- 因此節點 A 寫入時，`-y90.amplitude` 這條參照會被常數覆寫。

### 8.2 已知限制（不是建議）

1. 寫回 y90／-y90 的 amplitude 會**切斷**它們對 x90 的參照。此後四個 π/2 脈衝不再共用同一個振幅值，`x90` 的改動不再傳到 y 脈衝。
2. 重跑 04b 會把 x90 設成 x180 的一半（`04b_power_rabi.py:254-255`），但**不會**重設 y90／-y90；本節點的校準值在那之後與 x 脈衝脫鉤，y 與 x 的振幅關係失效。也就是說：**重跑 04b 會抹掉本校准的物理意義**（數值仍在 state 裡，但已不對應同一個旋轉角）。
3. 節點 B 寫 `-y90.length` 會切斷它對 x180 長度的參照（`:199`）。切斷後改 x180 的長度不再傳到 -y90。
4. `-y90` 同時是 B 的負態製備脈衝與分析脈衝（§6.4 第 5 步）。B 寫回 length 之後，下一次執行的負態製備角不再是 π/2，兩態不再是對徑點；因此**B 之後必須重跑 A 才能再取得有效的備態**。這是 YC 裁定的「備態用 y90 與 -y90 兩個 operation」與「B 寫回 -y90.length」兩條的直接交集。
5. 執行順序事實：04b → 07 → A → B → （若重跑 B）→ A。寫進節點 description 與論文 Methods 的 prerequisite 段。
6. 04b 的 operation 型別不含 y180（`calibration_utils/power_rabi/parameters.py:25` 的 `operation: Literal["x180", "x90", "-x90", "y90", "-y90"]`），因此既有節點不會動到 y180；y180 的 amplitude 與 length 在 populate 時是從 x180 照抄的參照（`add_default_pulses.py:181-182`）。
7. 四個 π/2 與 y180 的出廠值都來自 x180 的 propagate，其中只有 π/2 的 amplitude 被折半（`add_default_pulses.py:38-39` 的 docstring，折半實作在同檔 `:164`）。節點 A 只寫回 y90 與 -y90 的 amplitude，y180 不跟著改，因此家族比例（y180 的振幅應為 y90 的兩倍）在 A 之後不再嚴格成立。
8. 字串參照被賦值時的實際語意（是改寫該 operation 的欄位，還是寫回上游目標）在本機**未實測**：QUAM 的解析在 `Quam.load()` 之後，需要真 state 才能驗。這一條列在 §10 未決清單第 1 項；在上面的敘述中一律採「賦值寫在該 operation 上、切斷參照」的讀法，因為那是唯一能讓 A 與 B 各自獨立寫回不同欄位的讀法。

理由（寫成事實而非辯護）：YC 裁定的寫回欄位就是 y90／-y90 的 amplitude 與 -y90 的 length；這兩個欄位在 state 內是葉節點，不牽動 x180 與 x90 的既有校準值。

---

## 9. 測試與控制組計畫（本階段只寫計畫）

執行環境：`qolab-start/.venv/bin/python`（Python 3.12.14、qualibrate 1.5.1、qm-qua 1.4.1）。測試不得載入 QUAM、不得連 QOP。測試檔放 `tests/synthetic/`，資料以 xarray 直接造。

### 9.1 合成資料產生器（`tests/synthetic/make_dataset.py`）

模型：θ± ＝ ±(π/2)·g±·s±，g± ＝ 1 ＋ u ± v，s± ＝ c·(1 ± d)。每個 shot 以 Bernoulli(p_e) 抽樣，p_e ＝ (1 − E)/2，E 為理想期望值再套 confusion：

- 判為 e 的機率 ＝ (1 − p_true)·ge ＋ p_true·(1 − eg)，其中 p_true ＝ (1 − z)/2。
- 隨機種子固定（0 起始的整數），N 與 N_pts 由參數給。

注入的標準情境（必做）：

| 參數 | 值 |
|---|---|
| u | ＋0.05 |
| v | ＋0.03 |
| ge | 0.02 |
| eg | 0.03 |
| N | 500 |
| N_pts | 節點 A 41 × 21、節點 B 9 |

### 9.2 節點 A 的預期回收值

g+ ＝ 1.08、g− ＝ 1.02 時：

| 量 | 期望值 | 容差 |
|---|---|---|
| c* | 0.9524（＝ 1/1.05） | ±0.010 |
| d* | −0.0286（＝ −v/(1＋u)） | ±0.010 |
| 寫回正態振幅（a0 ＝ 1 時） | 0.9252 | ±0.010 |
| 寫回負態振幅 | 0.9796 | ±0.010 |
| |S_Z(c*, 0)| | ≤ 0.01 | 上限 0.05 |
| |D_Z(c*, d*)| | ≤ 0.01 | 上限 0.05 |
| success | True | 必須 |

容差的來源：σ_a ＝ 0.0031（§4），0.010 約 3σ。d* 的容差放寬到 0.010 是因為殘差與內插誤差，不是因為 σ 變大。

### 9.3 節點 A 的控制組

| 控制組 | 注入 | 預期 |
|---|---|---|
| C0 零注入 | u ＝ 0、v ＝ 0、ge ＝ 0、eg ＝ 0 | c* ＝ 1.000、d* ＝ 0.000，兩者皆在 ±0.010 內；寫回振幅等於 a0（差值 ≤ 0.01） |
| C1 只注入讀取誤差、開啟修正 | u ＝ 0、v ＝ 0、ge ＝ 0.02、eg ＝ 0.03 | c* ＝ 1.000、d* ＝ 0.000（±0.010）：證明修正确實把讀取不對稱拿掉 |
| C2 同 C1 但關閉修正 | use_confusion_correction ＝ False | c* 偏移約 ＋0.0067（ε* ＝ 2(eg − ge)/(π(1 − ge − eg))，MATH §6.3），與 C1 的差值在 0.0067 ± 0.010 內：證明修正的方向與量級 |
| C3 純不對稱 | u ＝ 0、v ＝ ＋0.03 | c* ＝ 1.000（±0.010）、d* ＝ −0.0286（±0.010）：兩段判準互不串擾 |

C0 是任務要求的「沒注入誤差時應回收 0」控制組；C3 驗證第一段對 v 不敏感（§2.1 的一階結構）；C2 驗證修正不是恆等映射。

### 9.4 節點 B 的預期回收值

注入分析脈衝的面積偏差 δ ＝ ＋0.05（長度與角度成正比、理想最優 40 ns）：

| 量 | 期望值 | 容差 |
|---|---|---|
| t* | 38.1 ns（＝ 40/1.05） | ±2.0 ns |
| D_X(t*) | 1.90（f ＝ 1 − (ge＋eg)/2 ＝ 0.975，4f − 2） | ±0.05 |
| 極值處 |E+ ＋ E−| | ≤ 0.05 | 上限 0.05 |
| -y90.amplitude 寫回前後 | 完全相同 | 必須 |
| success | True（1.90 ≥ 1.6） | 必須 |

t* 的容差 ±2 ns 大於格點間距 4 ns 的一半，是因為 9 點掃描靠拋物線插值取頂點，格點本身解析度不足。

### 9.5 節點 B 的控制組

| 控制組 | 注入 | 預期 |
|---|---|---|
| D0 零注入 | δ ＝ 0、ge ＝ 0、eg ＝ 0 | t* ＝ 40.0 ns（±2.0）、D_X ＝ 2.00（±0.05） |
| D1 只注入讀取誤差 | δ ＝ 0、ge ＝ 0.02、eg ＝ 0.03 | t* ＝ 40.0 ns（±2.0）、D_X ＝ 1.90（±0.05）：證明讀取只壓低對比、不移動頂點 |
| D2 門檻邊界 | ge ＝ eg ＝ 0.05（f ＝ 0.90） | D_X ＝ 1.60，success 由 min_contrast 的比較決定（等號算通過） |

### 9.6 測試流程（第二單實作）

1. `make_dataset.py` 產生 6 份資料集（A 的 C0/C1/C2/C3 ± 標準情境，B 的 D0/D1/D2 ± 標準情境），存成 `tests/data/` 下的 .nc 或 .npz；檔名帶參數雜湊，避免覆蓋。
2. 測試腳本以 `pytest` 跑：載入資料集、呼叫 `process_raw_dataset` 與 `fit_raw_data`（node 參數用假的參數物件，只帶 analysis 需要的欄位）、比對 §9.2 至 §9.5 的期望值。
3. 全部斷言通過才算測試通過；控制組任一失敗即代表判準或修正有實作錯，不得只調容差。
4. 測試不需要 QOP、不需要 state.json、不需要 GUI；繪圖函式不進測試。

---

## 10. 未決清單

| # | 未決項 | 誰能定 | 不定的後果 |
|---|---|---|---|
| 1 | QUAM 對字串參照欄位賦值的實際語意（改葉節點、或寫回上游目標）在本機未實測 | execution-agent（需 lab 的 state.json 或 `generate_config` 實跑） | A 寫 amplitude、B 寫 length 的範圍可能比 §8.2 描述的大：若賦值寫回上游，A 會連帶改 x90、B 會連帶改 x180，04b 的 x180＝2×x90 關係被破壞。實作時必須在 update_state 內外各印一次 x90 與 x180 的讀值，把結果補回本文件 |
| 2 | `play(operation, duration=t)` 對 DragCosine 的實際語意（拉伸、截斷、或只允許等長）未實測 | execution-agent（QOP 或 simulate 模式） | 若 duration 只能等長，節點 B 的整個掃描軸不成立；`04a_rabi_chevron.py:129` 是現成先例，但那一支的行為未在本機驗過 |
| 3 | B 寫回 `-y90.length` 後，負態製備角不再是 π/2（§8.2 第 4 條） | YC（研究設計：是否接受「B 之後必須重跑 A」） | 若不接受，B 的寫回欄位必須改（例如另存一個 analysis operation），那會改到介面凍結的 §7.3 與 §6.7 |
| 4 | 節點 A 的 2D 網格是否要 41 × 21（機時約 47 秒）或縮成 21 × 11 | YC（Q6 未裁定） | 縮小後 σ_c 由 0.0031 變 0.0043、σ_d 同比例；判準不變，但論文要重算不確定度 |
| 5 | 節點 A 的第二段是否要用 c* 內插（本文件凍結的做法）或改用 c 的鄰格 | 無（本文件已凍結） | 不適用；列在此僅供複審時定位 |
| 6 | `qualibrate` 1.5.1 是否支援「calibration_library.folder 指到本 repo、`[quam] state_path` 指到 qolab-start 的 state」的組合 | execution-agent（config 檔與 `QualibrateLibrary` 實跑） | 不支援就得改用 §11.3 的 symlink 部署；部署方式改變不影響節點介面，但影響 README 的操作步驟 |
| 7 | 分析脈衝版的 D_X 同形性（§2.3）未在上游 MATH 驗算 | math-agent（sympy 三行） | 若不同形，B 的判準曲線不是 cos，極值位置可能不在面積 ＝ π/2 處；合成測試會先暴露，但論文的公式要改 |
| 8 | A 只寫回 y90 與 -y90 的 amplitude，y180 維持 populate 時從 x180 照抄的值（`add_default_pulses.py:38-39`、`:181-182`），家族比例（y180 的振幅應為 y90 的兩倍）在 A 之後不再嚴格成立。若要維持一致，得在 update_state 額外把 y180 設成 y90 的兩倍，但那是把「π : π/2 ＝ 2 倍」當假設寫回 state，須在論文 limitation 標明。**預設實作為「不寫 y180」**（YC 尚未裁定） | YC（研究設計：家族比例是否要維持） | 不定則照預設走：y180 與 y90 的比例在 A 之後不嚴格成立；本專案兩個節點都不用 y180，偏差只落在 state 的一致性上，論文 limitation 段必須寫明 |

---

## 11. 檔案佈局與部署

### 11.1 本 repo 的佈局（與 qolab-start 的目的路徑一一對應）

```
phy763-tomography-tuneup/
  README.md
  BLUEPRINT.md
  .gitignore
  qualibration_graphs/superconducting/calibrations/1Q_calibrations/
  qualibration_graphs/superconducting/calibration_utils/tomography_prep/
  qualibration_graphs/superconducting/calibration_utils/tomography_analysis/
  scripts/
  tests/synthetic/
  tests/data/
```

目的路徑 ＝ 本 repo 內的相對路徑前綴 `qualibration_graphs/superconducting/` 直接對到 `qolab-start/qualibration_graphs/superconducting/`。因此部署是「同相對路徑的 symlink」，不需複製、不需改 qolab-start 的 git 內容。

### 11.2 兩個節點的入口

- 節點 A：`phy763-tomography-tuneup/qualibration_graphs/superconducting/calibrations/1Q_calibrations/20_tomography_prep.py`
- 節點 B：`phy763-tomography-tuneup/qualibration_graphs/superconducting/calibrations/1Q_calibrations/21_tomography_analysis.py`

### 11.3 部署脚本的介面（第二單實作）

`python scripts/install_into_qolab_start.py --check`：列出將建立的每一個 symlink 的兩端絕對路徑，不寫任何檔案，exit 0。

`python scripts/install_into_qolab_start.py --apply`：建立 symlink（目標已存在且不是本 repo 的 symlink 時，拒絕並以非零 exit 結束，不做部分覆寫）。

`python scripts/uninstall_from_qolab_start.py --apply`：只刪除指向本 repo 的 symlink。

以上三個 CLI 形式為對外承諾；實作細節為內部自由。

### 11.4 README 必含的六件事

repo 是什麼、前提是 04b 與 07、如何指向 qolab-start 的 `.venv`、兩個節點的入口、如何跑合成資料測試、repo 內不含晶片 state。

---

## 附錄 A：04b 模板的 run_action 次序（行號）

`custom_param` `04b_power_rabi.py:59`、`create_qua_program` `:72`、`simulate_qua_program` `:164`、`execute_qua_program` `:178`、`load_data` `:204`、`analyse_data` `:216`、`plot_data` `:232`、`update_state` `:244`、`save_results` `:259`。

節點 A 與 B 照同一順序，只在 `load_data` 之後插入 §5.5 的第二段分析（A 不需要，因為 2D 網格一次收完）。節點實例化的形狀照 `:49-54`（`QualibrationNode[Parameters, Quam](name=..., description=..., parameters=Parameters(), machine=Quam.load())`）。

## 附錄 B：本文件引用到的 qolab-start 事實

| 事實 | 出處 |
|---|---|
| readout 2.5 µs、depletion 2.5 µs | `quam_config/populate_quam_lf_mw_fems.py:202`、`:203` |
| x180 40 ns、初始 amplitude 由 populate 給 | 同檔 `:209-219`（`length=40` 在 `:212`） |
| x90 amplitude ＝ x180 一半 | `quam_builder/.../add_default_pulses.py:164` |
| y90／-y90 amplitude 指向 x90 | 同檔 `:191`、`:200` |
| y90／-y90 length 指向 x180 | 同檔 `:190`、`:199` |
| y90 axis_angle ＝ ＋π/2、-y90 ＝ −π/2 | 同檔 `:196`、`:205` |
| 六個閘名與 set_gate_shape 的參照 | `base_transmon.py:191` |
| readout_state 的門檻與 depletion 等待 | `base_transmon.py:199-223`、`:220`、`:223` |
| thermal reset 時間 ＝ 5·T1（T1 未給時 10 µs） | `base_transmon.py:88`、`:126-131`、`:273` |
| 04b 的掃描與 amplitude_scale 用法 | `04b_power_rabi.py:84-88`、`:127` |
| 04b 寫回 amplitude（x90 ＝ x180/2） | `04b_power_rabi.py:252-255` |
| 04b 的 failed 跳過 | `04b_power_rabi.py:249-250` |
| 07 寫回 confusion_matrix | `07_iq_blobs.py:259-260` |
| confusion matrix 的元素順序與 fidelity 定義 | `calibration_utils/iq_blobs/analysis.py:125-128`、`:135`、`:170-173` |
| confusion 受 x180 fidelity 影響 | `07_iq_blobs.py:38`、`:42` |
| 執行期 duration 的寫法 | `04a_rabi_chevron.py:84-86`、`:118`、`:129` |
| argmin 取最佳值的先例 | `calibration_utils/drag_calibration_180_minus180/analysis.py:81` |
| Z 投影＝不播分析脈衝、X 投影＝播 −y90 | `19_state_tomography.py:178-184`、`:200-206` |
| 期望值約定 E ＝ −2(p − 0.5) | `19_state_tomography.py:251-252` |
| 節點放進 calibrations 目錄即自動被發現 | `calibrations/README.md:97` |
| 參數類別的組成方式 | `calibration_utils/power_rabi/parameters.py:40-46` |
| 繼承欄位清單 | `qualibration_libs/parameters/common.py:5-16`、`.../experiment.py:15-22`、`:28` |
