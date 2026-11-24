# phy763-tomography-tuneup

PHY 763 期末專案（Tomography Tune Up）新增的兩個 Qualibrate 節點。本 repo **只含新節點**，不含晶片 state、不含 wiring、不含 `.venv`、不含任何量測資料。

## 這是什麼

| 節點 | 檔案 | 做什麼 | 寫回 |
|---|---|---|---|
| A `20_tomography_prep` | `qualibration_graphs/superconducting/calibrations/1Q_calibrations/20_tomography_prep.py` | 掃 `prep_y90` 的共同振幅因子 c，使 Z 基底兩態期望值之和 $D_Z(c)$ 過零（另兩條線只當控制），零點即製備 π/2 的振幅修正 | `q.xy.operations["prep_y90"].amplitude` |
| B `21_tomography_analysis` | `qualibration_graphs/superconducting/calibrations/1Q_calibrations/21_tomography_analysis.py` | 掃 `analysis_y90` 的振幅並對整條 fringe 擬合（峰值只當初值，因為極值點一階導數為零），判準是對比 $S \approx 4f-2$ 且相位殘留小 | `q.xy.operations["analysis_y90"].amplitude` |

兩節點的介面、判準、數學式、已知限制與未決清單全部凍結在 `BLUEPRINT.md`。改動前先讀它；它是唯一契約。

## 前提（前置校準）

本 repo 的節點不重做前兩段，前兩段用 `qolab-start` 的既有節點：

1. `04b_power_rabi` — π 脈衝振幅（x180）。`07_iq_blobs.py:38`、`:42` 把它列為 prerequisite。
2. `07_iq_blobs` — 判別門檻與 confusion matrix，寫回 `qubit.resonator.confusion_matrix`（`07_iq_blobs.py:259-260`）。

執行順序：04b → 07 → A → B。B 只寫回 `analysis_y90`（分析位置），不動製備角，所以 B 之後**不必**回頭重跑 A；
反過來，A 改了製備振幅就必須重跑 B（B 的判準假設製備已校準）。理由見 `BLUEPRINT.md` §4.2。

## 環境：指向 qolab-start 的 .venv

本 repo 沒有自己的虛擬環境。所有指令都用 `qolab-start` 底下的 `.venv`（Python 3.12.14、qualibrate 1.5.1、qm-qua 1.4.1）：

```
QOLAB="/Volumes/YC_SSD_1TB/Projects/PHY763 Final/qolab-start"
"$QOLAB/.venv/bin/python" --version
```

節點檔要 import `quam_config`（`04b_power_rabi.py:15`）與 `calibration_utils`（`:16-23`），兩者都在 `qolab-start/qualibration_graphs/superconducting/` 底下。因此執行時的 sys.path 必須含那兩個目錄的父層，例如：

```
export PYTHONPATH="$QOLAB/qualibration_graphs/superconducting:$PYTHONPATH"
```

`Quam.load()` 讀的是 qualibrate 的 `[quam] state_path` 或 cwd；**不要在 `qolab-start` 的 repo 根目錄載節點**，那裡會把 `Tutorials/` 的無關 JSON 一起吃進來（實測錯誤：`Unexpected attribute '_default' in Quam`）。

## 把節點放進 qolab-start

本 repo 的目錄結構與 `qolab-start/qualibration_graphs/superconducting/` 一一對應，部署是同相對路徑的 symlink（不複製、不改 qolab-start 的 git 內容）：

```
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --check  --qolab-start "$QOLAB"  # 只列出將建立的連結
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --apply  --qolab-start "$QOLAB"  # 建立 symlink
"$QOLAB/.venv/bin/python" scripts/uninstall_from_qolab_start.py --apply --qolab-start "$QOLAB"  # 只刪指向本 repo 的連結
```

`--qolab-start` 也可由 `QOLAB_START`／`QOLAB` 環境變數提供（脚本沒有硬編絕對路徑）。連結五項：兩個節點檔、`calibration_utils/tomography_common`、`tomography_prep`、`tomography_analysis`。

- 幂等：重跑 `--apply` 不重建既有連結。
- 拒繞：目標已存在且不是指向本 repo 的連結時，`--check`／`--apply` 都回 exit 1，**整個 apply 不做任何寫入**。
- 反安裝只刪指向本 repo 的連結；真檔案與別人的連結一律不碰。

環境的完整說明（本機離線 vs 實驗室機、`state.json` 與 `[quam] state_path`、首跑檢查點）見 **`SETUP.md`**。

`qolab-start` 內的節點只要放進 `calibrations/1Q_calibrations/` 就會被自動發現，不需註冊（`calibrations/README.md:97`）。

## 跑合成資料測試

不需要 QOP、不需要 `state.json`、不需要 GUI。測試只呼叫 `calibration_utils` 的 `process_raw_dataset`／`fit_raw_data` 與部署脚本的檔案系統行為（analysis 模組不得 import `qm.qua` 或 `quam`）：

```
PYTHONPATH=qualibration_graphs/superconducting "$QOLAB/.venv/bin/python" -m pytest tests/synthetic -q
```

目前 **51 支**（43 支節點與分析測試 ＋ 8 支部署脚本測試），本機實跑 `51 passed`。注入誤差、回收值、容差、控制組與兩顆節點實測的驗收數字見 `BLUEPRINT.md` §6；部署脚本的行為（`--check` 不寫檔、幂等、拒繞、只刪自己的連結）另見 `SETUP.md` §B-4。

## repo 內不含什麼

- 不含晶片 state（`state.json`、`wiring.json`、`quam_state/`）：那些在 lab 端或 qualibrate 的 `[quam] state_path`，由 `qolab-start` 的 `init_repo.py` / `manage_state_and_wiring.py` 管理。
- 不含 `.venv`、不含量測資料、不含節點執行結果（存到 qualibrate 的 storage）。
- 不含 `qolab-start` 的檔案副本；唯一的耦合是 symlink 與 import 路徑。

## 目錄

```
qualibration_graphs/superconducting/calibrations/1Q_calibrations/   # 兩個節點檔
qualibration_graphs/superconducting/calibration_utils/tomography_prep/
qualibration_graphs/superconducting/calibration_utils/tomography_analysis/
scripts/                                                            # 部署脚本（install／uninstall 進 qolab-start）
SETUP.md                                                            # 環境文件：本機離線 vs 實驗室機
tests/synthetic/                                                    # 合成資料產生器與測試
tests/data/                                                         # 產生的測試資料（不進版控）
```
