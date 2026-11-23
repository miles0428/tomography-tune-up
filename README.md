# phy763-tomography-tuneup

PHY 763 期末專案（Tomography Tune Up）新增的兩個 Qualibrate 節點。本 repo **只含新節點**，不含晶片 state、不含 wiring、不含 `.venv`、不含任何量測資料。

## 這是什麼

| 節點 | 檔案 | 做什麼 | 寫回 |
|---|---|---|---|
| A `20_tomography_prep` | `qualibration_graphs/superconducting/calibrations/1Q_calibrations/20_tomography_prep.py` | 掃共同振幅因子使 Z 基底兩態期望值之和為零（定共同誤差 u），再掃差動因子使 Z 基底兩態期望值之差為零（定不對稱 v） | `q.xy.operations["y90"].amplitude`、`q.xy.operations["-y90"].amplitude` |
| B `21_tomography_analysis` | `qualibration_graphs/superconducting/calibrations/1Q_calibrations/21_tomography_analysis.py` | 用 A 校好的振幅，掃 `-y90` 的 length，判準是加分析脈衝後 X 投影下兩態之差最大（理想 2，可達上限 4f−2） | `q.xy.operations["-y90"].length` |

兩節點的介面、判準、數學式、已知限制與未決清單全部凍結在 `BLUEPRINT.md`。改動前先讀它；它是唯一契約。

## 前提（前置校準）

本 repo 的節點不重做前兩段，前兩段用 `qolab-start` 的既有節點：

1. `04b_power_rabi` — π 脈衝振幅（x180）。`07_iq_blobs.py:38`、`:42` 把它列為 prerequisite。
2. `07_iq_blobs` — 判別門檻與 confusion matrix，寫回 `qubit.resonator.confusion_matrix`（`07_iq_blobs.py:259-260`）。

執行順序：04b → 07 → A → B →（若重跑 B）→ A。理由見 `BLUEPRINT.md` §8.2。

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
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --check    # 只列出將建立的連結
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --apply    # 建立 symlink
"$QOLAB/.venv/bin/python" scripts/uninstall_from_qolab_start.py --apply  # 只刪除指向本 repo 的連結
```

（部署脚本的介面見 `BLUEPRINT.md` §11.3；本階段只凍結介面，脚本實作在下一單。）

`qolab-start` 內的節點只要放進 `calibrations/1Q_calibrations/` 就會被自動發現，不需註冊（`calibrations/README.md:97`）。

## 跑合成資料測試

不需要 QOP、不需要 `state.json`、不需要 GUI。測試只呼叫 `calibration_utils` 的 `process_raw_dataset` 與 `fit_raw_data`（這兩個模組不得 import `qm.qua` 或 `quam`）：

```
"$QOLAB/.venv/bin/python" -m pytest tests/synthetic
```

測試計畫（注入誤差、預期回收值、容差、控制組）見 `BLUEPRINT.md` §9。標準情境是 u ＝ ＋0.05、v ＝ ＋0.03、ge ＝ 0.02、eg ＝ 0.03、N ＝ 500；節點 A 應回收 c* ＝ 0.9524、d* ＝ −0.0286，節點 B 應回收 t* ≈ 38.1 ns、D_X ≈ 1.90。零注入的控制組應回收 c* ＝ 1、d* ＝ 0。

## repo 內不含什麼

- 不含晶片 state（`state.json`、`wiring.json`、`quam_state/`）：那些在 lab 端或 qualibrate 的 `[quam] state_path`，由 `qolab-start` 的 `init_repo.py` / `manage_state_and_wiring.py` 管理。
- 不含 `.venv`、不含量測資料、不含節點執行結果（存到 qualibrate 的 storage）。
- 不含 `qolab-start` 的檔案副本；唯一的耦合是 symlink 與 import 路徑。

## 目錄

```
qualibration_graphs/superconducting/calibrations/1Q_calibrations/   # 兩個節點檔
qualibration_graphs/superconducting/calibration_utils/tomography_prep/
qualibration_graphs/superconducting/calibration_utils/tomography_analysis/
scripts/                                                            # 部署脚本（介面已凍結）
tests/synthetic/                                                    # 合成資料產生器與測試
tests/data/                                                         # 產生的測試資料（不進版控）
```
