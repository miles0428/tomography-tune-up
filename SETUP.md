# SETUP — 把兩個節點跑起來

本文件分兩條線，**不要混用**：

| 線 | 目的 | 需要 QPU？ | 需要 `state.json`？ | 本機是否已驗 |
|---|---|---|---|---|
| (A) 本機離線 | 改 code、跑合成測試、`py_compile` | 否 | 否 | ✅ 全部實跑過 |
| (B) 實驗室機 | 把節點掛進 lab 的 `qolab-start`、上機校準 | 是 | 是 | ⚠️ 只有部署脚本與 config 解析在本機驗過；其餘標「未在本機驗証」 |

本 repo 不含 `state.json`、不含 `.venv`、不含量測資料。所有硬體相關步驟都要在實驗室機做。

---

## (A) 本機離線：不需要 QPU、不需要 state

節點檔的 `Quam.load()` 只出現在 `custom_param` / `create_qua_program` / `update_state` 的函式體內（`20_tomography_prep.py:73-75` 有註記），所以**匯入與分析層測試完全不需要晶片狀態**。合成的 51 支測試只碰 `calibration_utils` 的 `process_raw_dataset` / `fit_raw_data` 與部署脚本的檔案系統行為。

### A-1 借用 `qolab-start` 的 `.venv`

本 repo 沒有自己的虛擬環境（`.gitignore` 亦排除 `.venv/`）。用同層的 `qolab-start/.venv`：

```bash
cd "/Volumes/YC_SSD_1TB/Projects/PHY763 Final/phy763-tomography-tuneup"
QOLAB="../qolab-start"
"$QOLAB/.venv/bin/python" --version          # → Python 3.12.14（實測）
```

### A-2 跑測試（唯一需要記的一條）

```bash
cd "/Volumes/YC_SSD_1TB/Projects/PHY763 Final/phy763-tomography-tuneup"
PYTHONPATH=qualibration_graphs/superconducting \
  ../qolab-start/.venv/bin/python -m pytest tests/synthetic -q
```

本機實測尾行：`51 passed, 17 warnings in 4.01s`（43 支節點／分析測試 ＋ 8 支部署脚本測試）。

`PYTHONPATH` 指本 repo 的 `qualibration_graphs/superconducting` 是為了讓 `calibration_utils.*` 可 import；上游的 `calibration_utils` 沒有 `__init__.py`，所以兩個根會併成同一個 namespace package。實測（兩根同時給）：

```
calibration_utils.tomography_common.expectation -> <repo>/qualibration_graphs/superconducting/calibration_utils/tomography_common/expectation.py
calibration_utils.tomography_prep.analysis      -> <repo>/qualibration_graphs/superconducting/calibration_utils/tomography_prep/analysis.py
calibration_utils.iq_blobs.analysis             -> <qolab-start>/.../calibration_utils/iq_blobs/analysis.py
quam_config                                     -> <qolab-start>/.../quam_config/__init__.py
```

同一條 `PYTHONPATH` 也是 lab 端節點執行時要的東西（見 B-5）。

### A-3 語法檢查

```bash
../qolab-start/.venv/bin/python -m py_compile \
  scripts/install_into_qolab_start.py scripts/uninstall_from_qolab_start.py \
  tests/synthetic/test_deploy_scripts.py
```

### A-4 本機**驗不到**的事（別把綠燈當上機許可）

- `Record_state_updates` 是否真的把 `prep_y90` / `analysis_y90` 寫進 `state.json`（BLUEPRINT §8.7）。
- `buffer(N).save_all(tag)` 在 QOP 上回傳的維序（§8.2、§8.8）。
- `qubit.xy.play(op, amplitude_scale=a)` 對新建 operation 是否接受（§8.4）。
- 節點被 qualibrate library 掃描到的行為（需要真的 `qolab-start` 專案）。

---

## (B) 實驗室機：重建環境 → 掛節點 → 上機

### B-0 前置盤點（先確認這三件事，不然後面一定卡）

```bash
# 1. Python 與套件版本
cd /path/to/qolab-start && .venv/bin/python --version
# 2. qualibrate 的 active project（不是 demo_project 就算過第一步）
.venv/bin/qualibrate project current
# 3. 有沒有 state.json（空目錄不會報錯，見 B-3）
find /path/to/qolab-start -name state.json
```

本機現況（供對照）：`~/.qualibrate/config.toml` 是 `project = "demo_project"`、`calibration_library.folder = /Users/ycchung/.qualibrate/calibrations`，且 **沒有 `[quam] state_path`**；整個 `qolab-start` 內 `find` 不到任何 `state.json`。也就是說：本機這台只能跑 (A)，(B) 要在 lab 機從 B-1 做起。

### B-1 重建 Python 環境（`uv sync`）

`qolab-start` 用 uv 管環境，pin 在 `pyproject.toml`（`uv.lock` 已鎖）：

| 套件 | pin | 來源 |
|---|---|---|
| `quam` | `==0.6.0` | `pyproject.toml:13` |
| `qm-qua` | `==1.4.1` | `pyproject.toml:16` |
| `qualang-tools` | `==0.22.0` | `pyproject.toml:14` |
| `qualibrate` | `>=1.0.2`（本機裝到 1.5.1） | `pyproject.toml:15` |
| Python | `>=3.11,<3.13`（本機 3.12.14） | `pyproject.toml:7` |

```bash
cd /path/to/qolab-start
git rev-parse HEAD          # 本機上游 HEAD 為 a0cff53，lab 端建議對齊
uv sync                     # 依 uv.lock 建 .venv（qolab-start/README.md:34）
.venv/bin/python --version  # 應為 3.12.x
```

> `uv sync` 首次要下載數百 MB，前景 shell 可能逾時 — 改用背景執行或加長 timeout。**本機未重跑 `uv sync`（沿用它既有的 `.venv`），這一步屬 `未在本機驗証，需 lab 端確認`。**
> 不要在 `phy763-tomography-tuneup` 內另建 venv：節點不 import 本 repo 的第三方套件，它只需要 `qolab-start` 的環境。

### B-2 qualibrate 的三個路徑：project、calibration_library.folder、`[quam] state_path`

平台把「一個專案」定義成 `qolab-start/qualibration_graphs/superconducting/calibrations/<專案名>/` 這個資料夾：

| 設定 | 值（本節點的情況） | 由誰寫入 |
|---|---|---|
| `qualibrate.project` | `1Q_calibrations`（＝該資料夾名） | `init_repo.py` → `qualibrate project create/switch` |
| `[qualibrate.calibration_library] folder` | `<qolab-start>/qualibration_graphs/superconducting/calibrations/1Q_calibrations` | 同上 |
| `[quam] state_path` | `<...>/calibrations/1Q_calibrations/quam_state` | 同上（`--quam-state-path`） |
| `[qualibrate.storage] location` | `<...>/calibrations/1Q_calibrations/data` | 同上（`--storage-location`） |

官方做法（`qolab-start/README.md` Quick Start，`:34`、`:36`）：

```bash
cd /path/to/qolab-start
source .venv/bin/activate
python3 init_repo.py        # 會問是否跑 iqcc-cloud setup，並逐一把 calibrations/* 註冊成專案
```

它實際執行的命令形狀（`init_repo.py:219-247`）：

```bash
qualibrate project create <資料夾名> \
  --storage-location      <calibrations>/<資料夾名>/data \
  --calibration-library-folder <calibrations>/<資料夾名> \
  --quam-state-path       <calibrations>/<資料夾名>/quam_state \
  -y
qualibrate project switch <資料夾名>
```

`qualibrate project create --quam-state-path` 會把值寫進 `[quam] state_path`（`qualibrate_config/core/project/create.py:64-72` 的 `fill_project_quam_state_path` 寫 `["quam"]["state_path"]`）。

**`[quam] state_path` 是 qualibrate 真正讀的那個鍵**：本機用一份臨時 config 直接呼叫 resolver 驗過 —

```
$ python -c "from qualibrate.core.config import get_settings, get_quam_state_path; ..."
resolved state_path: <臨時目錄>/quamprobe/state
```

注意兩件事：

1. `qualibrate config` CLI **沒有** `--quam-state-path` 選項（`qualibrate config --help` 實測），state path 是專案層級的設定，要走 `project create` 或直接編輯 `~/.qualibrate/config.toml` 的 `[quam]` 段。後者手改屬 `未在本機驗証，需 lab 端確認`（本機刻意不動 `~/.qualibrate`）。
2. 不要讓 lab 機停在 `demo_project`：它的 library folder 指向 `~/.qualibrate/calibrations`（demo 節點），跟你部署進 `qolab-start` 的兩個節點無關。

驗證：

```bash
.venv/bin/qualibrate project current          # → 1Q_calibrations
grep -n -A3 '^\[quam\]' ~/.qualibrate/config.toml   # 應有 state_path = "<...>/quam_state"
grep -n -A3 '^\[qualibrate.calibration_library\]' ~/.qualibrate/config.toml  # folder 指到 1Q_calibrations
```

### B-3 產生 `state.json` / `wiring.json`

**空的 state 目錄不會報錯**：`Quam.load()` 只印一行 `No JSON files found in directory …`，回傳的 machine 沒有 qubits。所以「節點跑起來沒炸」不代表 state 正常，一定要看 qubits 數量。

生成流程（`qolab-start/qualibration_graphs/superconducting/quam_config/README.md:55-72`）：

```bash
cd /path/to/qolab-start/qualibration_graphs/superconducting/quam_config
# 1) 把 wiring_examples/ 中符合實驗室硬體的那份，整份貼進 generate_quam.py 並改 IP／儀器／qubit id
python generate_quam.py          # 產生 wiring.json 與骨架 state.json 到 B-2 的 state_path
# 2) 依硬體選 populate 脚本，填上合理的初始值
python populate_quam_lf_mw_fems.py    # OPX1000；OPX+/Octave 用 populate_quam_opxp_octave.py
```

（`populate_quam_lf_mw_fems.py:31` 先 `Quam.load()`，`:340-341` 再 `machine.save()`。）

**上述兩步需要 QOP 連線與真實 wiring，`未在本機驗証，需 lab 端確認`。** 通過判準（在 `calibrations/1Q_calibrations/` 目錄下執行，不要站在 repo 根）：

```bash
cd /path/to/qolab-start/qualibration_graphs/superconducting/calibrations/1Q_calibrations
ls "$STATE"/state.json "$STATE"/wiring.json
PYTHONPATH=.. /path/to/qolab-start/.venv/bin/python -c \
  "from quam_config import Quam; m=Quam.load(); print(len(m.qubits), bool(m.wiring))"
# 必須 qubits > 0 且 wiring 非空；0 就是沒有 state，不是「節點寫壞了」
```

> 為什麼不能站在 `qolab-start` 根目錄載節點：會遞迴掃到 `Tutorials/` 的 JSON，錯誤變成 `Unexpected attribute '_default' in Quam`（本機實測）。

### B-4 部署：一行指令把節點掛進 `qolab-start`

腳本用**同相對路徑的 symlink**（不複製、不改 `qolab-start` 的 git 內容）。payload 五項：

```
.../calibrations/1Q_calibrations/20_tomography_prep.py
.../calibrations/1Q_calibrations/21_tomography_analysis.py
.../calibration_utils/tomography_common/        (含 __init__.py、expectation、ops、replay)
.../calibration_utils/tomography_prep/
.../calibration_utils/tomography_analysis/
```

```bash
cd /path/to/phy763-tomography-tuneup
QOLAB=/path/to/qolab-start

# 1) 先看它打算做什麼（不寫任何東西，非 0 代表有衝突）
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --check  --qolab-start "$QOLAB"

# 2) 建立連結（會逐條列出並驗證 resolve 到本 repo）
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --apply  --qolab-start "$QOLAB"

# 3) 反安裝（只刪指向本 repo 的連結，其他一概不碰）
"$QOLAB/.venv/bin/python" scripts/uninstall_from_qolab_start.py --apply --qolab-start "$QOLAB"
```

- `--qolab-start` 可省略，改由 `QOLAB_START` 或 `QOLAB` 環境變數提供；**脚本沒有硬編任何絕對路徑**，兩者都沒給就直接報錯退出。
- 幂等：重跑 `--apply` 回 `created 0 link(s)`，既有連結的 mtime 不變。
- **拒繞**：目標路徑若已存在且不是指向本 repo（真檔案／指別處的連結），`--check` 與 `--apply` 都回 exit 1、列出衝突項、**整個 apply 不做任何寫入**（不是只跳過那一項）。
- 反安裝只移除 resolve 進本 repo 的連結；真檔案與別人的連結會標 `[skip]` 留著。
- 本機對真 `qolab-start` 只跑過 `--check`（唯讀，結果：5 項皆 `[create]`、0 衝突、`qolab-start` 的 `git status` 仍為空）。

驗證部署成功（不需要 GUI）：

```bash
ls -l "$QOLAB/qualibration_graphs/superconducting/calibrations/1Q_calibrations/" | grep tomography
cd "$QOLAB" && git status --porcelain      # 只會多出未追蹤的 symlink
```

### B-5 執行順序與 `PYTHONPATH`

```
04b_power_rabi  →  07_iq_blobs  →  20_tomography_prep  →  21_tomography_analysis
（x180 振幅）      （門檻＋confusion）   （掃共同振幅因子 c，寫回 prep_y90.amplitude）
                                          （掃 analysis_y90 振幅、擬合整條 fringe，寫回 analysis_y90.amplitude）
```

- 04b 與 07 是前置：`20` 需要 x180 合理、需要 `confusion_matrix`（`07_iq_blobs.py:259-260` 寫回）；缺 confusion 時節點會把 `source` 記成 `unknown` 並在結果裡帶 tier 標籤，不會默默套預設。
- A 改了製備振幅就必須重跑 B（B 的判準假設製備已校準）；反過來 B 只寫回 `analysis_y90`、不動製備角，所以 B 之後不必回頭重跑 A（`BLUEPRINT.md` §4.2）。
- GUI（`qualibrate start`）由 qualibrate 自己設定 sys.path；**在 CLI 直接跑節點檔**時才需要：

```bash
export PYTHONPATH="$QOLAB/qualibration_graphs/superconducting:$PYTHONPATH"
cd "$QOLAB/qualibration_graphs/superconducting/calibrations/1Q_calibrations"
```

### B-6 首跑的三個檢查點

1. **節點被發現**：library 清單裡出現 `20_tomography_prep`、`21_tomography_analysis`（`calibrations/1Q_calibrations/` 下的檔案會被自動掃描，不需註冊）。`未在本機驗証`（需要真的 qualibrate 專案）。
2. **provenance 行**：節點開頭會印 `prep_y90` / `analysis_y90` 的來源 —
   - 首跑預期 `created`（用模板 `y90` 複製，比值 1.000）；
   - 第二次執行預期 `loaded`，且值等於上次寫回的振幅。仍是 `created` ⇒ 持久化失敗（BLUEPRINT §8.7）。
3. **state 落檔**：`grep -c prep_y90 "$STATE/state.json"` 應 ≥ 1，且該 entries 有 `length`／`axis_angle`／`amplitude`。這一步是唯一「失敗不會自己炸開」的假設，必須看 log。

順手再看兩個資料層訊號（節點已內建）：`results["raw"].sizes["shot"] == num_shots`（不符會警告），以及「某 qubit 每個 shot 都同值」會被判 failed 而不擬合（`n` 條 stream 已移除，見 BLUEPRINT §11 F5-3）。

---

## (C) 未在本機驗証、需 lab 端確認的清單

| 項目 | 為什麼本機驗不到 |
|---|---|
| `uv sync` 從零重建 | 本機沿用既有 `.venv`，未重裝（不裝套件是本單限制） |
| `[quam] state_path` 手改到既有專案（不用 `project create`） | 會動 `~/.qualibrate`，本機刻意不做 |
| `generate_quam.py` / `populate_quam_*.py` 產 state | 需 QOP 連線與真實 wiring |
| `Quam.load()` 在 lab 專案下讀到非空 machine | 無 state |
| qualibrate library 掃到兩個新節點 | 需真的專案與 GUI |
| `record_state_updates()` 把新 operation 寫進 `state.json` | 需上機（BLUEPRINT §8.7） |
| `buffer(N).save_all(tag)` 的維序、`amplitude_scale` 對新 operation 的接受度 | 需 QOP（§8.2、§8.8、§8.4） |

---

## (D) 一頁速查

```bash
QOLAB=/path/to/qolab-start

# 本機（不需 QPU／state）
cd phy763-tomography-tuneup
PYTHONPATH=qualibration_graphs/superconducting "$QOLAB/.venv/bin/python" -m pytest tests/synthetic -q

# 實驗室機
cd "$QOLAB" && uv sync && python3 init_repo.py && .venv/bin/qualibrate project current
cd phy763-tomography-tuneup
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --check --qolab-start "$QOLAB"
"$QOLAB/.venv/bin/python" scripts/install_into_qolab_start.py --apply --qolab-start "$QOLAB"

# 順序：04b → 07 → 20 → 21（重跑 20 之後要重跑 21；21 之後不必回頭）
```
