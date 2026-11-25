# PAPER WORKPACK — 現在能寫的部分

冰箱 11/24–11/30 暖機，QPU 不可用。這份文件把稿子切成「現在就能寫」與「必須等硬體」，每個可寫的數字都附來源，方便直接引用。

---

## A. 現在就能寫的五節

### A-1 Introduction（可寫，不需新數據）

素材：
- tomography 由「製備脈衝 → 投影旋轉 → Z 讀出」三段組成，SPAM 誤差同時落進四個期望值。
- 實驗室現有節點覆蓋讀出（`07_iq_blobs`）與 π 脈衝（`04b_power_rabi`），**不覆蓋 tomography 用到的兩個 ±π/2 旋轉**。
- novelty 定義是「相對實驗室現有程式」，rubric 原文如此。

可引用的具體事實：
- `07_iq_blobs.py:259-260` 寫回 `qubit.resonator.confusion_matrix`。
- `04b_power_rabi.py:153` 的 operation 清單含 `y90`／`-y90`，但節點只校準 `x180`。

### A-2 Theory（全部可寫，已數值驗證）

封閉式（$S_Z$、$D_Z$、$D_X$ 與四條線）在 `BLUEPRINT.md` §2 凍結；獨立重推與么正矩陣對照的最大偏差 **4.4×10⁻¹⁶**，catalogue 在 `.task_state/math_tomography-criteria_20261123.md`。

可直接寫入的三個關鍵結論：
1. **單一基底的和對不對稱分量是盲的**——雅可比秩 1（$S_Z$ 對 $\varepsilon_+ = -\varepsilon_-$ 整條線為零），所以節點 A 用 $D_Z$ 的零點而不是「和 = 0」。
2. **$D_Z$ 零點唯一**：第二個零點在 $c \approx 2.9$，41 點窗 $[0.8, 1.2]$ 不會誤抓。
3. **$\delta_y$ 與 $\delta_x$ 由代數結構分離**：雅可比精確上三角，條件數 1.41。
4. 可達上限 **$D_{\max} = 2(1 - g_e - e_g) = 4f - 2$**（$f$ ＝讀出 fidelity）；門檻 1.6 等價於 $f \ge 0.90$ 只在 $\delta_x = 0$ 時成立，這一點要在稿中指名，否則會與容差邊界矛盾。

### A-3 Methods（可寫，且現在有真機證據支撐）

- 節點 A：掃 $c \in [0.80, 1.20]$ 41 點、每點 500 shots、四條線同時收；權重直線擬合取 $D_Z$ 零點。
- 節點 B：掃 analysis 振幅因子 $a \in [0.50, 1.50]$ 41 點、對整條 fringe 最小平方擬合，峰值只當初值。
- **per-shot raw 全部保存在 `results["raw"]`**，dims $(qubit, shot, sweep)$，變數為 `state_Zplus`／`state_Zminus`／`state_Yplus`／`state_Yminus`。
- 三態 outcome（success／prerequisite_warning／failed），warning 不阻斷。
- replay 溯源三層（results → namespace → machine），每筆帶 tier 標籤。

真機已驗證的四項（可寫成「implemented and verified on hardware」）：
| 假設 | 實測 |
|---|---|
| shot 維存在且等於 `num_shots` | dims `{qubit:1, shot:100, common_factor:3}` |
| 四條分支 stream 都在 | `state_Zplus`／`state_Zminus`／`state_Yplus`／`state_Yminus` |
| 沒有全同值（缺 handle）的 qubit | 通過 |
| 寫回的 operation 進得了 state | `prep_y90` 落檔 |

### A-4 Results（可寫「合成 + 真機管線驗證」）

合成驗證（全部實跑，來源 `.task_state/paper_claim_ledger_20261123.md`）：
- $c^\ast$ 回收 0.96529 ± 0.00310；$\arcsin L_4$ = 0.05707 ± 0.01458；$k$ 三參 0.99251 ± 0.01406；兩參偏量 −3.34%。
- 41 點 × 500 shots 的機時：節點 A 4.52 s、節點 B 2.26 s（55.16 µs/shot）；active reset 下 1.24 s／0.62 s。

真機管線驗證（2026-11-24，Q1 pilot + 41 點全掃）：
- 82 000 shots、牆鐘 36.5 s、照射約 4.5 s，資料完整落盤。
- 節點自行判定 **failed**：$|dD_Z/dc| = 0.076$（應約 3）、$S_Z^{\rm corr}$ 掃描平均 +0.595、$S_Z^{\rm raw}$ 偏離讀出預測 **56σ**。
- **這個失敗本身是可寫的結果**：它證明驗收鏈有效——在讀出失效時節點拒絕回報 success，而不是給一個漂亮的錯誤數字。

### A-5 Reproducibility（可寫，材料齊全）

- 77 支合成測試、8 個測試檔，指令一行：`PYTHONPATH=qualibration_graphs/superconducting ../qolab-start/.venv/bin/python -m pytest tests/synthetic -q`。
- 部署腳本 `scripts/install_into_qolab_start.py --check/--apply`（symlink、冪等、拒繞）。
- 環境重建：`uv sync`（pins：`quam==0.6.0`、`qm-qua==1.4.1`、`qualang-tools==0.22.0`）。
- 三個只會在真機現形的 bug 與修法，可寫成一小節 engineering notes（全部有 commit）：
  1. `XarrayDataFetcher` 契約要求「無 shot 維」，與 per-shot 需求衝突 → 改讀 `job.result_handles[tag].fetch_all()`（commit `9567f68`）。
  2. netCDF 不收 dict attr（`handle_shapes`、`branch_roles`）與 bool（資料與 attr 都不收）→ JSON 化與 int8／0-1（commit `815789a`）。
  3. `use_state_discrimination` 預設 False，關著只存 I/Q，分析層會 KeyError。

---

## B. 必須等硬體的四項（先寫成 pending）

| 項目 | 建議寫法 |
|---|---|
| 硬體上的 $c^\ast$、$k$ 回收值 | `Measurement pending: the dilution refrigerator is warm for scheduled maintenance (2026-11-24 to 2026-11-30); the calibration is scheduled for the first cold window.` |
| 校準前後的對照曲線 | 同上，並在圖位留 caption 說明佔位 |
| 讀出 fidelity 實測 | 只能寫「state 記錄值」，不能寫「我們量到」 |
| Bloch 重建誤差 | 完全不寫（研究設計裡也沒有這一步） |

---

## C. 這次真機跑出來的兩個負結果（值得寫，別浪費）

**C-1 讀出漂移：** 雲端 17:01 的 state 讀出對比 0.036（fidelity 0.51），而 16:10 那筆是 0.903（0.938）。Q2 在 2026-11-24 21:31 重測 07 得到對比 0.010、fidelity 0.508 —— g 與 e 兩團完全重疊。**讀出失效時，任何 tomography 判準都只是在雜訊上擬合。**

**C-2 Rabi 的 silent wrong answer：** 同一時間對 Q2 跑 04b，節點回報 `SUCCESSFUL` 並把 x180 振幅由 0.09144 改成 0.03540（×0.39）。在沒有讀出對比的情況下，Rabi 擬合仍會套出一個周期並「成功」。這件事直接支撐我們在節點裡放三道 gate 的設計理由。

---

## D. 建議的時間線措辭（Limitations）

> All expectation values reported here are validated against synthetic per-shot data at production settings. A first hardware attempt on 2026-11-24 exercised the full acquisition and analysis path on a single qubit (82 000 shots, 4.5 s of beam time) and was aborted by the node's own acceptance gates: the readout showed no state discrimination (contrast 0.010), which the deposition of the preceding calibration run had already degraded. The dilution refrigerator then entered a scheduled six-day warm period (2026-11-24 to 2026-11-30); the calibration is scheduled for the first cold window after recalibration.

---

## E. 我可以馬上幫你做的事

1. 把 A-4 的曲線圖先用合成資料出好（已有 `figures/make_figures.py`），硬體版等數據回來只換資料來源。
2. 把 C-1／C-2 寫成一段半頁的 engineering note（可直接併入 Discussion）。
3. 把 RUNPLAN 加上冷回閘門與 04b 的 abort 規則。
