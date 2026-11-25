# RUNPLAN — 5 分鐘機時怎麼花

每個人 5 分鐘（300 s）。這份文件管的是**投稿次數**，不是 shots —— 因為前者才是真正吃掉預算的東西。

## 0. 預算

| reset 型態 | shot 週期 | A：41×4×500 | B：41×2×500 | A+B |
|---|---|---|---|---|
| thermal，5·T1 = 50 µs | 55.16 µs | 4.52 s | 2.26 s | 6.78 s |
| active，10 µs | 15.16 µs | 1.24 s | 0.62 s | 1.86 s |

300 s 扣掉 A+B 還剩 293 s（thermal）。所以限制不是機時，是**每一次 compile + 排隊 + 重試**。
規劃：3 次投稿 + 1 次保留。以每次 compile 與排隊 30–60 s 估，總計約 90–180 s，仍在預算內。

---

## 1. 投稿 0（不花機時）：開跑前四件事

在 GUI 或 Python 裡先確認這四項，任何一項不過就不要投第一次。

**(a) provenance 行** —— 節點載入時就印，不必執行：

```
[q1] 載入溯源 prep=prep_y90 來源=<loaded|created|calibrated> 振幅=… 模板(y90)=… 比值=…
```

首跑預期 `created`（比值 1.000）。若已經看到 `calibrated`，代表這台機器上有人跑過本節點 —— 先確認是不是你要的狀態。

**(b) confusion 在不在、對不對**：

```python
import json, pathlib
st = json.loads(pathlib.Path("quam_state/state.json").read_text())
for q, v in st["qubits"].items():
    cm = v.get("resonator", {}).get("confusion_matrix")
    print(q, cm)
```

判準：四個值（g_g、g_e、e_g、e_e）都在 (0,1)，且 |e_e − e_g| ≥ 0.10（節點自己的 `min_confusion_contrast` 預設值）。沒有 confusion 就先跑 `07_iq_blobs`，那是前置，不是本節點的工作。

**(c) x180 是新鮮的**：`st["qubits"][<q>]["xy"]["operations"]["x180"]["amplitude"]` 非零；並對照 state 的產生時間（雲端 state 目前每小時更新）。使用新鮮 state 就**不要重跑 `04b_power_rabi`**。

**(d) GUI 參數與 `parameters.py` 對一次**。qualibrate 的 GUI 會留上次填過的值；直接按 Run 會用到殘留參數而不是預設值。這是最常見的一次性浪費。

---

## 2. 投稿 1 — pilot（0.07 s 機時，thermal）

不要為了 pilot 改 code，用既有參數把掃描縮小即可（節點 A）：

| 參數 | 值 |
|---|---|
| `num_shots` | `100` |
| `min_common_factor` | `0.99` |
| `max_common_factor` | `1.01` |
| `common_factor_step` | `0.01` |

→ 3 個點、4 條線、每點 100 shots = 3×4×100×55.16 µs ≈ **0.066 s**。

**投完立刻驗這四條**（這是 pilot 存在的唯一理由 —— 四個「只能上機驗」的假設同時被打出來）：

1. `results["raw"].sizes["shot"] == 100`（若沒有 shot 維，或維度是 3 不是 100，`save_all`／fetcher 的維序假設就是錯的）
2. 四個 stream tag 都在 `results["raw"]` 裡：`Zplus`／`Zminus`／`Yplus`／`Yminus`（節點 A 的四條線；節點 B 用的是 `plus`／`minus` 兩個分支，刻意不共用基底）
3. 每個點不是全同值（全 0 或全 1 表示該 qubit 沒有 handle，分析會把 $E$ 讀成 +1 而不報錯）
4. 寫回後重讀 `state.json`：`prep_y90` 這個 operation 應該存在，且 `amplitude` 已被更新

**四條有一條不過就停手**，把 `results` 與 log 帶回來。不要接著投第 2 次 —— 那只是用更多機時重現同一個錯。

---

## 3. 投稿 2 — 節點 A 全掃（4.52 s，thermal）

參數全部用預設（41 點，0.80→1.20、步長 0.01、`num_shots=500`）。

驗收（節點自己會判，但要自己看數字）：

| 檢查 | 判準 |
|---|---|
| 共同因子零點 | \|c\* − 1\| ≤ 0.20（`success_tolerance_in_common_factor`） |
| 斜率 | \|dD_Z/dc\| 在 [2.5, 3.7]（理想值 π） |
| 修正後和 | 掃描平均 \|S_Z\| ≤ 0.05 |
| 未修正和 | 掃描平均 S_Z 與 `2(e_g − g_e)` 相符，誤差在 3σ 內 |
| x180 偏差 | \|arcsin L_4\| ≤ 0.10 rad 為 success，超過只給 warning |

---

## 4. 投稿 3 — 節點 B 全掃（2.26 s，thermal）

參數用預設（`min_amplitude_factor` 0.50、`max_amplitude_factor` 1.50、`amplitude_factor_step` 0.025 → 41 點）。

驗收：擬合得到的 $k$ 在 1 ± 0.20；`contrast` ≥ `min_contrast`（1.6）扣掉 2σ；$\chi^2_{\rm red}$ 接近 1（模型與資料同一量，前一次修的就是這條）。

**B 之前 A 必須是 success**，因為 B 的判準假設製備已校準。A 若只是 warning（殘留 $\delta_y$ 大），B 的 $k$ 會被系統性拉偏（$k_{\rm fit}-1 = -2\delta_y/\pi$），這個偏移會被誤記成分析脈衝的誤差。

---

## 5. 只剩一次投稿時的降級順序

1. **只做 A**（4.52 s）。A 是主判準，也是題目的核心。
2. **B 改 21 點**：`min_amplitude_factor=0.75`、`max_amplitude_factor=1.25`、`amplitude_factor_step=0.025` → 1.16 s。fringe 仍夠擬合，只是 $k$ 的不確定度變大。
3. **兩者都做不了就只做 pilot**，把形狀問題帶回來修。一份能用的 3 點資料，勝過一份不能用的 41 點。

---

## 6. Abort 規則（觸發就停，不要投下一次）

- pilot 的 shot 維不等於 `num_shots`
- 出現全同值的 qubit（沒有 handle）
- `state.json` 裡找不到剛寫回的 `prep_y90`
- 第二次執行時 provenance 仍顯示 `created`（表示 state 沒落地，後面所有寫回都不可信）
- `outcome` 是 `failed` 且原因是 confusion 缺失 —— 先補 `07_iq_blobs`
- **`04b_power_rabi` 回報 success 但校準後的 x180 振幅變化超過 ±50%**（實測案例：0.09144 → 0.03540，×0.39）。讀出沒有對比時 Rabi 擬合仍會套出一個周期並回 success，這是 silent wrong answer —— 看到這種倍率就退回原值，先修讀出。
- **`07_iq_blobs` 的對比 < 0.80**（|e_e − e_g|）。實測壞掉時是 0.010（fidelity 0.508），正常是 0.90 以上。

---

## 7. 不要在 5 分鐘內做的事

- **不重跑 `04b_power_rabi` 與 `07_iq_blobs`**，除非投稿 0 查出 x180 或 confusion 有問題。它們各佔一次投稿。
- **不跑 100 點**。提案寫的「100 點、40 s」是 readout 2.0 µs 那組參數下的估法，跟實作的 41 點、readout 2.5+2.5 µs 不可混用。
- **不跳過 pilot 直接全掃**。
- **不在同一次機時裡同時改參數與改 code**：一旦程式改了，前面投過的資料就不能再當同一批比對。

---

## 8. 回滾

本節點只寫回兩個欄位（`prep_y90.amplitude`、`analysis_y90.amplitude`），不動 `x180`／`x90`／`y90`／`-y90`。要回到校準前，把這兩個 operation 的 `amplitude` 設回模板閘的值（`y90` 與 `-y90` 的 amplitude），或直接從 qualibrate 的 state 歷史還原該時間點的 state。


---

## 9. 冷回閘門（冰箱暖機後的第一個窗口）

冰箱在 2026-11-24 起暖機六天，11/30 冷回，之後有一段重新校準期。冷回後**不要直接跑 20/21**，按這個順序：

| 步 | 節點 | 通過條件 |
|---|---|---|
| 1 | `02a_resonator_spectroscopy` | 共振腔凹陷在預期頻段、對比可見 |
| 2 | `02b_resonator_spectroscopy_vs_power` | 選定的讀出功率仍在線性區 |
| 3 | `04b_power_rabi` | 振幅變化在 ±20% 內；×0.39 這種倍率代表讀出還沒好 |
| 4 | `07_iq_blobs` | **\|e_e − e_g\| ≥ 0.80**，否則停 |
| 5 | `20_tomography_prep` | 斜率在 [2.5, 3.7]、\|c*−1\| ≤ 0.20、修正後 \|S_Z\| ≤ 0.05 |
| 6 | `21_tomography_analysis` | k ∈ [0.80, 1.20]、contrast ≥ 4f−2 − 2σ |

第 4 步不過就停 —— 這條是本輪唯一真正擋下「在雜訊上擬合」的閘門。另外冷回後先重新 `pull_state.py`，不要沿用暖機前那份本機 state（它帶著壞掉的 x180 與 confusion）。
