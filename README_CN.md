# NeuroFlow Ephys (`neuroflow_ephys` / 多通道在体细胞外电生理尖峰脉冲分选套件)

[![Python 3.10–3.11](https://img.shields.io/badge/python-3.10%20%7C%203.11-blue.svg)](pyproject.toml)
[![SpikeInterface](https://img.shields.io/badge/SpikeInterface-%E2%89%A50.105.0-teal.svg)](https://github.com/SpikeInterface/spikeinterface)
[![Phy 2.1](https://img.shields.io/badge/Phy-2.1.0-orange.svg)](https://github.com/cortex-lab/phy)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

> **语言切换 (Language)**: [English (README.md)](README.md) | **简体中文 (当前)**

**v2.0.0 (`neuroflow_ephys`, CLI: `nf-ephys`)**：面向在体细胞外多通道电生理记录的模块化、支持 NAS 跨机迁移与数据库编排的尖峰脉冲分选（Spike Sorting）、MClust 无损迁移与 Phy 2.1 交互式核验套件，完整覆盖**高密度刚性硅探针**、**连续宽频微丝四极管**、**在线阈值截断切片（`.plx`）**以及 **MClust 4.4 历史归档数据**。

---

## 0. v2.0.0 (`neuroflow_ephys`) 核心升级

- **四层解耦架构**：
  1. **存储 / NAS 路径层**（`.env` / `core/paths.py`）：通过 `EPHYS_DATA_ROOT`、`EPHYS_OUTPUT_ROOT`、`EPHYS_SCRATCH_ROOT`、`EPHYS_CATALOG_DB` 实现基于相对路径的跨主机与实验室 NAS 无缝迁移。
  2. **纯计算核心包**（`src/neuroflow_ephys/`）：拆分 `config/`、`io/`、`probes/`、`preprocess/`、`sort/`、`postprocess/`、`export/`、`pipeline/`，以 Pydantic v2 (`PipelineConfig`) 与确定性 `param_hash()` 保障可复现性，并提供 `recipes/*.yaml` 标准配方。
  3. **本地 SQLModel 目录库**（`catalog/models.py`、`catalog/store.py`）：10 张核心表（`Lab`、`Subject`、`Session`、`ProbeInsertion`、`Recording`、`ParamSet`、`PreprocessingRun`、`SortingRun`、`Curation`、`UnitMetric`），支持 `nf-ephys catalog sync-phy` 与 `nf-ephys catalog rebuild`。
  4. **可选 DataJoint + Elements 关系层**（`catalog/dj_pipeline.py`、`docker/docker-compose.yml`）：支持 MySQL 8.0 与 `element-lab` / `element-animal` / `element-session`，并通过 `activate_pipeline()` 接入 `ProbeInsertion`、`Recording`、`ParamSet`、`SortingRun`。
- **连续分选管线升级**：
  - 新增 `highpass` / `bandpass` 滤波、`destripe`（IBL 空间去条纹）、`detect_and_remove_artifacts`（`saturation` / `envelope` + `artifact_method_kwargs`）及 `max_bad_channel_fraction` 熔断器（`allow_high_bad_fraction`）。
  - 新增官方 **SpyKING CIRCUS 2 (`spykingcircus2`)** 与 **Lupin (`lupin`)** 分选引擎，并加入 `amplitude_scalings`、`l1` 模板相似度及 `remove_redundant_units` 后处理。
- **零回归遗产保护**：5 套切片/MClust 引擎（`src/neuroflow_ephys/engines/`）与 Phy 插件（`plugins/invivo_tetrode_plugins.py`）保持逐字节不变，通过适配器与 `scripts/` 兼容封装接入新体系。
- **跨 Agent 工程规范**：新增 `AGENTS.md`、`CLAUDE.md` 与架构决策记录（`docs/adr/0001..0004.md`）；退役手工 `.zip` 打包，全面采用 `pip install -e .` 与 GitHub Releases（完整保留 `v1.0.0` 与 `v1.1.0` 标签）。

---

## 目录

- [1. 套件架构与管线选型决策矩阵](#1-套件架构与管线选型决策矩阵)
- [2. 物理模态与生物物理安全机制](#2-物理模态与生物物理安全机制)
- [3. 安装部署与依赖版本兼容策略](#3-安装部署与依赖版本兼容策略)
- [4. 刚性硅微针连续宽频分选 (`sort_silicon_probe.py`)](#4-刚性硅微针连续宽频分选-sort_silicon_probepy)
- [5. 离散微丝四极管连续宽频分选 (`sort_continuous_tetrode.py`)](#5-离散微丝四极管连续宽频分选-sort_continuous_tetrodepy)
- [6. 在线截断四极管切片分选（四大脚本变体全解）](#6-在线截断四极管切片分选四大脚本变体全解)
  - [6.1 核心物理机制与零失真保障](#61-核心物理机制与零失真保障)
  - [6.2 `sort_tetrode_snippets_ms5_aligned.py`（默认推荐主线）](#62-sort_tetrode_snippets_ms5_alignedpy默认推荐主线)
  - [6.3 `sort_tetrode_snippets_ms5_scheme1.py`（原生 MS5 Scheme 1）](#63-sort_tetrode_snippets_ms5_scheme1py原生-ms5-scheme-1)
  - [6.4 `sort_tetrode_snippets_waveclus3.py`（Wave_clus 3.0 + SPC）](#64-sort_tetrode_snippets_waveclus3pywave_clus-30--spc)
  - [6.5 `sort_tetrode_snippets.py`（严格四丝交集基线）](#65-sort_tetrode_snippetspy严格四丝交集基线)
- [7. MClust 4.4 → Phy 2.1.0 官方格式转换器 (`convert_mclust_to_phy.py`)](#7-mclust-44--phy-210-官方格式转换器-convert_mclust_to_phypy)
- [8. 辅助诊断与部署工具脚本](#8-辅助诊断与部署工具脚本)
- [9. Phy 2.1 交互式核验与九大全参数再分选插件 (`invivo_tetrode_plugins.py`)](#9-phy-21-交互式核验与九大全参数再分选插件-invivo_tetrode_pluginspy)
- [10. 输出数据结构与文件规格说明](#10-输出数据结构与文件规格说明)
- [11. 质控指标与生理学自动化分类标准](#11-质控指标与生理学自动化分类标准)
- [12. 学术引用、GitHub PR 协作与故障排查](#12-学术引用github-pr-协作与故障排查)

---

## 1. 套件架构与管线选型决策矩阵

### 仓库目录结构

```text
in_vivo_ephys_suite/
├── README.md                              # 英文主文档（GitHub 仓库首页）
├── README_CN.md                           # 简体中文完整文档（当前文件）
├── AGENTS.md                              # 跨 Agent 统一架构与维护规范
├── CLAUDE.md                              # 指向 AGENTS.md 的兼容入口
├── LICENSE                                # MIT 开源协议与第三方 GPL 组件声明
├── pyproject.toml                         # PEP 621 包定义（neuroflow-ephys, CLI: nf-ephys）
├── requirements.txt                       # 经实测锁定的 pip 依赖清单
├── environment.yml                        # 完整 Conda 虚拟环境配置文件
├── .env.example                           # NAS / 存储四根目录环境变量模板
├── CHANGELOG.md                           # 版本变更日志
├── CONTRIBUTING.md                        # GitHub 贡献与依赖升级 PR 规范
├── src/neuroflow_ephys/
│   ├── core/                              # 兼容垫片、日志、清单、四根目录路径解析
│   ├── config/                            # Pydantic v2 模型、param_hash()、YAML 加载
│   ├── io/, probes/, preprocess/          # 数据读取、探针构建、滤波/去条纹/伪迹剔除
│   ├── sort/, postprocess/, export/       # KS4/MS5/TDC2/SC2/Lupin、分析器、Phy 导出与钩子
│   ├── pipeline/                          # 统一管线调度器
│   ├── catalog/                           # 10 表 SQLModel SQLite 库 + DataJoint 管线层
│   ├── engines/                           # 受保护的逐字节不变切片/MClust 遗产引擎
│   └── cli.py                             # nf-ephys 命令（run, schema, catalog, sort-continuous, sort-snippets, convert-mclust, install-plugins）
├── scripts/                               # 向后兼容的 CLI 薄封装与 Phy 辅助工具
├── plugins/invivo_tetrode_plugins.py      # Phy 2.1.0 插件：9 大全参数再分选引擎 + 动态指标
├── recipes/                               # 标准 YAML 配方（四极管、硅探针、切片、MClust）
├── docker/docker-compose.yml              # 可选 DataJoint MySQL 8.0 容器编排
├── env/                                   # 拆分环境定义（env-core.yml, env-phy.yml）
├── tests/                                 # Pytest 测试集（配置路径、目录库、慢速端到端）
├── docs/                                  # SCRIPT_ITERATION_HISTORY.md + docs/adr/0001..0004.md
└── third_party/                           # wave_clus/, bin/klustakwik.exe, wTEMP.npz
```

### 管线选型快速决策矩阵

| 物理输入模态 | 数据格式 | 推荐脚本 | 核心算法与机制 | 核心输出 |
| :--- | :--- | :--- | :--- | :--- |
| **高密度刚性硅微针探针** | SpikeGLX, Open Ephys, Intan, Plexon, Binary | `sort_silicon_probe.py` | Kilosort 4 (`nblocks>=1`), MountainSort 5 (`1/2/3`), Tridesclous 2 (可选 DREDge) | `phy_export/` + `sorting_analyzer/` + `sorting_metadata.json` |
| **离散微丝四极管连续宽频** | Plexon WB, Intan, Neuralynx, Open Ephys, Binary | `sort_continuous_tetrode.py` | Kilosort 4 (`nblocks=0`, `templates_from_data=False`), MS5 (`1/2/3`), TDC2 (按 Shank 隔离) | Shank 隔离 `phy_export/` + `sorting_analyzer/` |
| **在线切片数据（主推默认）** | Plexon `.plx` (56 点 `TETSPK`) | `sort_tetrode_snippets_ms5_aligned.py` | Plan A 并集 + 5x `CubicSpline` 波谷对齐 + MS5 Scheme 1/3 + `SortingAnalyzer` | 物理 $\mu\text{V}$ Phy + 9 项 SI 扩展 + `alignment_diagnostics.tsv` |
| **在线切片数据（原生 Scheme 1）** | Plexon `.plx` (56 点 `TETSPK`) | `sort_tetrode_snippets_ms5_scheme1.py` | Plan A 并集 + 基线归零 + MS5 Scheme 1 | Phy + `si.NumpySorting` |
| **在线切片数据（Wave_clus 3.0）** | Plexon `.plx` (56 点 `TETSPK`) | `sort_tetrode_snippets_waveclus3.py` | Plan A 并集 + 4 层 Haar 小波 + MATLAB `cluster_64.exe` SPC | Phy + `waveclus_native_outputs/` (`times_*.mat`, 图表) |
| **在线切片数据（严格交集基线）** | Plexon `.plx` (56 点 `TETSPK`) | `sort_tetrode_snippets.py` | 四丝严格同时戳交集 `intersect1d` + MS5 核心 | 原始基线 Phy 工程 |
| **MClust 4.4 目录转 Phy 2.1.0** | `.ntt` + `FD/*.clu` / `.t64` (`-CluQual.mat`) + 可选 `.plx` | `convert_mclust_to_phy.py` | 按四极管自动混合识别人工核验与 `RunClustBatch`，`.plx` 头定标 + `SortingAnalyzer`/`export_to_phy` | 完整 Phy 2.1 + `L_Ratio` / `IsolationDistance` TSV |
| **Phy 核验与辅助工具** | `params.py`, `phy_export/`, `.plx` | `launch_phy.py`, `install_phy_plugins.py`, `invivo_tetrode_plugins.py`, `cache_phy_waveforms.py`, `check_plx_duration.py` | 9 大全参数 Qt5 再分选引擎 + 动态 `ClusterView` 生理指标 | 人工核验后 `good` / `mua` / `noise` |

---

## 2. 物理模态与生物物理安全机制

1. **刚性硅微针探针 (`sort_silicon_probe.py`)**：触点间距 $10\text{–}25\,\mu\text{m}$，单神经元电场跨 5–10 个位点，组织存在纵向相对漂移，必须开启连续漂移校正（Kilosort 4 `nblocks >= 1` 或 Tridesclous 2 `--tdc2-motion-correction`）。
2. **连续宽频微丝四极管 (`sort_continuous_tetrode.py`)**：4 根微丝绞合（间距 $25\,\mu\text{m}$），四极管束之间相距 $\ge 300\,\mu\text{m}$。脚本为每束分配独立 `shank_id` / `group`，**强制锁定 `nblocks = 0`** 并使用 Kilosort 4 内置通用模板（`templates_from_data=False`, `wTEMP.npz`），杜绝跨束误插值。
3. **在线硬件截断切片 (`sort_tetrode_snippets*.py`)**：仅保存离散 56 点波形，不存在连续背景电压时序 $V(t)$：
   - **零白化红线 (Zero-Whitening Guard)**：严禁对离散切片构造跨通道伪白化矩阵，`whitening_mat.npy` 严格为单位阵 $I$；
   - **物理微伏保真**：`templates.npy`、`amplitudes.npy` 与 `raw_waveforms.npy` 全程保留真实物理 $\mu\text{V}$ 量纲；
   - **预触发基线归零**：逐脉冲扣除触发前静息段中位数/均值，消除慢漂移；
   - **100% 脉冲保留**：未达标或子阈值事件路由至各四极管 `noise` 簇，便于在 Phy 中复核找回。
4. **MClust 4.4 → Phy 2.1.0 无损迁移 (`convert_mclust_to_phy.py`)**：支持同一目录下部分四极管已完成 MClust GUI 人工核验（`.t64`/`.t` + `-CluQual.mat`）、其余四极管保持 `RunClustBatch`（`FD/*.KKmat.*` + `FD/*.clu.*`）的混合目录，并能在 $< 2\,\text{ms}$ 内从同源 `.plx` 文件头恢复精确微伏增益与总时长。

---

## 3. 安装部署与依赖版本兼容策略

### Conda 一键创建环境（推荐）

```bash
conda env create -f environment.yml
conda activate neurobiology_workflow
pip install -e .
```

亦提供拆分环境定义：[`env/env-core.yml`](env/env-core.yml) 与 [`env/env-phy.yml`](env/env-phy.yml)。

### NAS 存储接入与 `nf-ephys` 快速命令

将 `.env.example` 复制为 `.env` 并配置四根目录（`EPHYS_DATA_ROOT`、`EPHYS_OUTPUT_ROOT`、`EPHYS_SCRATCH_ROOT`、`EPHYS_CATALOG_DB`）后，即可使用标准配方或管理本地 SQLite 目录库：

```bash
nf-ephys run recipes/continuous_tetrode_ms5.yaml --set input.data_path=recording.rhd --set export.output_dir=out/session01
nf-ephys catalog list
nf-ephys catalog sync-phy --run-id <RUN_ID> --phy-dir out/session01/phy_export
nf-ephys catalog rebuild
```

如需启用可选的 DataJoint + MySQL 8.0 关系型编排，可执行 `docker compose -f docker/docker-compose.yml up -d`。

### Pip 安装步骤（Python 3.10–3.11）

```bash
conda create -n neurobiology_workflow python=3.11 -y
conda activate neurobiology_workflow
pip install torch torchvision torchaudio --index-url https://download.pytorch.org/whl/cu121
pip install -r requirements.txt
```

### 环境自检

```bash
python -c "import torch, spikeinterface as si, mountainsort5, phylib; print('CUDA:', torch.cuda.is_available(), '| SI:', si.__version__, '| NumPy:', __import__('numpy').__version__)"
```

### 依赖锁定与上游冲突规避说明

- `numpy>=1.24.0,<2.0.0`：`numba` 与 `spikeinterface==0.105.x` 的 `np.argsort(..., stable=True)` 存在 NumPy 1.x/2.x 边界差异；`sort_silicon_probe.py` 与 `sort_continuous_tetrode.py` 已内置 `_si_numpy1_from_samples_compat()` 上下文兼容垫片，确保 `tridesclous2` 在 NumPy 1.26.x 上零报错运行。
- `zarr>=2.16.0,<3.0.0`：SpikeInterface `0.105` 在 `zarr>=3.0` 环境下写入 `templates.zarr` 会触发 `NotImplementedError`；本套件调用 `tridesclous2` 时默认设置 `"save_array": False`，即使环境中安装了 `zarr 3.x` 也能稳定完成分选与最终导出。

---

## 4. 刚性硅微针连续宽频分选 (`sort_silicon_probe.py`)

标准 7 阶段流程：`load_raw_recording` → `create_silicon_probe` → 带通滤波 (300–6000 Hz) + `detect_bad_channels` + 全局 CMR → **Kilosort 4 / MountainSort 5 / Tridesclous 2** → `SortingAnalyzer` (`binary_folder`) → 生理学自动质控 → `export_to_phy` + `sorting_metadata.json`。

### 三大引擎完整运行命令

#### 1. Kilosort 4（GPU，支持刚体/非刚体漂移校正）
```powershell
python sort_silicon_probe.py `
  --data-path "D:\data\silicon_probe.bin" `
  --output-dir "D:\data\phy_silicon_ks4" `
  --data-format binary `
  --n-channels 64 `
  --probe-type linear `
  --probe-pitch 20.0 `
  --sorter kilosort4 `
  --nblocks 1 `
  --sampling-frequency 30000.0
```

#### 2. MountainSort 5（CPU，支持 Scheme 1 / 2 / 3）
```powershell
python sort_silicon_probe.py `
  --data-path "D:\data\spikeglx_ap_folder" `
  --output-dir "D:\data\phy_silicon_ms5" `
  --data-format spikeglx `
  --probe-type staggered `
  --probe-pitch 20.0 `
  --sorter mountainsort5 `
  --ms5-scheme 2 `
  --detect-threshold 5.5
```

#### 3. Tridesclous 2（CPU SVD + Peeler，支持可选 DREDge 漂移校正）
```powershell
python sort_silicon_probe.py `
  --data-path "D:\data\silicon_probe.bin" `
  --output-dir "D:\data\phy_silicon_tdc2" `
  --data-format binary `
  --n-channels 64 `
  --probe-type linear `
  --probe-pitch 20.0 `
  --sorter tridesclous2 `
  --detect-threshold 5.0 `
  --tdc2-peak-sign neg `
  --tdc2-motion-correction `
  --tdc2-motion-preset dredge_fast `
  --tdc2-n-peaks-per-channel 5000 `
  --tdc2-min-firing-rate 0.1 `
  --sampling-frequency 30000.0
```

### 全量参数详解 (`sort_silicon_probe.py`)

#### 数据读取、并行运行时与探针几何
| 参数 | 默认值 | 可选值 / 类型 | 参数含义与物理作用 |
| :--- | :--- | :--- | :--- |
| `--data-path` | 必填 | `str` | 连续宽频原始文件或文件夹路径。 |
| `--output-dir` | `./silicon_sorted_results` | `str` | 输出目录（含 `phy_export/`、`sorting_analyzer/`、`sorting_summary_table.tsv`、`sorting_metadata.json`）。 |
| `--data-format` | `auto` | `str` | 数据格式：`auto`, `spikeglx`, `openephys`, `intan_rhd`, `intan_rhs`, `plexon`, `plexon2`, `neuralynx`, `binary`, `binary_folder`。 |
| `--n-channels` | `None` | `int` | 通道总数（仅 `--data-format binary` 时必需）。 |
| `--sampling-frequency` | `None` | `float` | 采样率 Hz（仅 `--data-format binary` 时必需）。 |
| `--stream-id` | `None` | `str` | 多流数据流的 `stream_id`（如 Intan `'0'`、SpikeGLX `'imec0.ap'`）。 |
| `--binary-dtype` | `int16` | `str` | 二进制文件采样数据类型（如 `int16`、`uint16`、`float32`）。 |
| `--gain-to-uv` | `None` | `float` | 二进制文件微伏缩放系数（自动配置 `offset_to_uV=0.0`，使 `template_metrics` 以 $\mu\text{V}$ 计算）。 |
| `--start-sec` / `--end-sec` | `None` | `float` | 可选截取时间区间（秒），通过 `rec.frame_slice(...)` 快速测试长时程片段。 |
| `--n-jobs` | `1` | `int` | SpikeInterface 全局并行进程数（`si.set_global_job_kwargs`，`-1` 表示使用全部核心）。 |
| `--chunk-duration` | `1s` | `str` | 并行分块大小。 |
| `--probe-type` | `linear` | `linear`, `staggered` | 内置硅探针几何布局（单列线性或双列交错）。 |
| `--probe-pitch` | `20.0` | `float` | 垂直相邻触点物理间距（$\mu\text{m}$）。 |
| `--probe-file` | `None` | `str` | 可选自定义 ProbeInterface `.json` 或 `.prb` 探针文件（覆盖 `--probe-type`）。 |

#### 预处理与分选引擎参数
| 参数 | 默认值 | 可选值 / 类型 | 参数含义与物理作用 |
| :--- | :--- | :--- | :--- |
| `--freq-min` / `--freq-max` | `300.0` / `6000.0` | `float` | `si.bandpass_filter` 带通滤波截止频率（Hz）。 |
| `--notch-freq` / `--notch-q` | `None` / `30.0` | `float` | 可选工频陷波频率（如 `50` 或 `60` Hz）及品质因数 Q（`si.notch_filter`）。 |
| `--apply-phase-shift` | `False` | flag | 当记录含 `inter_sample_shift` 属性时执行 `si.phase_shift` 采样时间偏斜校正。 |
| `--skip-bad-channel-detection` | `False` | flag | 跳过自动 `si.detect_bad_channels` 坏通道筛查。 |
| `--remove-channels` | `None` | `str` | 逗号分隔的通道 ID 或 0-based 序号，在参考前手动剔除已知坏通道。 |
| `--car-mode` | `global` | `global`, `local`, `none` | 公共参考模式（`si.common_reference`）。 |
| `--car-operator` | `median` | `median`, `average` | 公共参考算子。 |
| `--cache-preprocessed` | `False` | flag | 分选前将预处理信号缓存至 `preprocessed_cache/`（3 小时以上多段 RHD 强烈推荐）。 |
| `--sorter` | `kilosort4` | `kilosort4`, `mountainsort5`, `tridesclous2` | 分选算法引擎。 |
| `--nblocks` | `1` | `int` | Kilosort 4 漂移校正块数（`1` = 刚体漂移，`5` = 非刚体漂移）。 |
| `--ks4-th-universal` / `--ks4-th-learned` | `9.0` / `8.0` | `float` | Kilosort 4 通用模板与学习模板检测阈值。 |
| `--ks4-batch-size` | `60000` | `int` | Kilosort 4 每批处理采样点数。 |
| `--ks4-dmin` / `--ks4-artifact-threshold` | `None` | `float` | 可选 Kilosort 4 垂直模板间距（$\mu\text{m}$）与伪迹截幅阈值。 |
| `--ks4-templates-from-data` | `True` | `--ks4-templates-from-data` / `--no-ks4-templates-from-data` | 是否从数据中估计通用模板（硅探针默认 `True`）。 |
| `--ms5-scheme` | `2` | `1`, `2`, `3` | MountainSort 5 方案（`1` 全量，`2` 分类器训练，`3` 时间块漂移追踪）。 |
| `--detect-sign` | `-1` | `-1`, `0`, `1` | MS5/TDC2 检测极性（`-1` 仅负向波谷，`0` 正负双向/含倒置波形，`1` 仅正向波峰）。 |
| `--detect-threshold` | `None` | `float` | 阈值倍数（MAD $\sigma$）；留空时 MS5 默认 `5.5`，TDC2 默认 `5.0`。 |
| `--ms5-detect-time-radius-ms` | `0.5` | `float` | MountainSort 5 时间去重半径（ms）。 |
| `--ms5-npca-per-channel` / `--ms5-npca-per-subdivision` | `3` / `10` | `int` | MountainSort 5 单通道 PCA 维数与 IsoSplit 子空间维数。 |
| `--ms5-scheme3-block-duration-sec` | `1800` | `int` | MountainSort 5 Scheme 3 时间分块时长（秒）。 |
| `--tdc2-peak-sign` | `None` | `neg`, `pos`, `both` | 显式覆盖 Tridesclous 2 检测极性（留空时由 `--detect-sign` 自动映射）。 |
| `--tdc2-motion-correction` | `False` | flag | 启用 Tridesclous 2 内置 DREDge 组织漂移校正（自动改用未全局 CMR 的干净通道流并由 TDC2 内部预处理）。 |
| `--tdc2-motion-preset` | `dredge_fast` | `str` | 启用 `--tdc2-motion-correction` 时使用的 DREDge 预设。 |
| `--tdc2-n-peaks-per-channel` | `5000` | `int` | Tridesclous 2 每通道用于 SVD 聚类的最大峰值抽样数。 |
| `--tdc2-min-firing-rate` | `0.1` | `float` | Tridesclous 2 保留单元的最低平均放电率（Hz）。 |

#### 后处理、质量筛选与 Phy 导出控制
| 参数 | 默认值 | 可选值 / 类型 | 参数含义与物理作用 |
| :--- | :--- | :--- | :--- |
| `--remove-duplicated-spikes` | `False` | flag | 分选后执行官方 `si.remove_duplicated_spikes(..., method="keep_first")`。 |
| `--duplicate-censored-ms` | `0.3` | `float` | `--remove-duplicated-spikes` 的不应期去重窗口（ms）。 |
| `--max-spikes-per-unit` | `300` | `int` | `random_spikes` / 波形 / PCA 每单元最大抽样数。 |
| `--qc-max-isi` / `--qc-max-amp-cutoff` | `0.5` / `0.1` | `float` | 自动判定 `good` 单单元的 ISI 违例率上限与幅值截断上限。 |
| `--qc-min-presence` / `--qc-min-snr` | `0.8` / `2.0` | `float` | 自动判定 `good` 单单元的存在率下限与信噪比下限。 |
| `--no-apply-auto-groups` | `False` | flag | 将 Phy `cluster_group.tsv` 保持为 `unsorted`（仍会在 `curation_report.csv` 与 `sorting_summary_table.tsv` 保存自动质控结果）。 |
| `--no-copy-binary` | `False` | flag | 不复制 `recording.dat` 至 `phy_export/`（大幅节省长时程录音磁盘空间）。 |
| `--no-waveforms` | `False` | flag | 不导出 `_phy_spikes_subset.*` 单次波形叠加缓存。 |

> **正相/倒置波形提示**：若记录中存在正相或倒置脉冲，推荐使用 **MountainSort 5（`--detect-sign 0`）** 或 **Kilosort 4**；SpikeInterface `0.105.4` 的 `tridesclous2` 内部 `MatchedFilteringPeakDetector` 会断言模板原型为负向峰值（`prototype[nbefore] < 0`），建议配合默认 `--detect-sign -1` 使用。

---

## 5. 离散微丝四极管连续宽频分选 (`sort_continuous_tetrode.py`)

自动按每 4 通道构建独立 `shank_id`（束内 `--probe-pitch` 默认 $25\,\mu\text{m}$，束间 `--inter-tetrode-spacing` 默认 $300\,\mu\text{m}$），Kilosort 4 强制锁定 `nblocks=0`、`do_CAR=False` 与 `templates_from_data=False`（`wTEMP.npz`），MountainSort 5 与 Tridesclous 2 通过 `si.run_sorter_by_property(..., grouping_property="group")` 严格按四极管物理隔离运行。

### 三大引擎完整运行命令

```powershell
# Kilosort 4 (nblocks=0, wTEMP.npz)
python sort_continuous_tetrode.py `
  --data-path "E:\data\continuous_tetrode.plx" `
  --output-dir "E:\data\phy_cont_ks4" `
  --data-format plexon `
  --n-channels 64 `
  --probe-pitch 25.0 `
  --inter-tetrode-spacing 300.0 `
  --sorter kilosort4 `
  --sampling-frequency 40000.0

# MountainSort 5 (按组隔离运行, 双向极性检测 + 预处理缓存)
python sort_continuous_tetrode.py `
  --data-path "E:\data\continuous_tetrode.plx" `
  --output-dir "E:\data\phy_cont_ms5" `
  --data-format plexon `
  --sorter mountainsort5 `
  --ms5-scheme 1 `
  --detect-sign 0 `
  --cache-preprocessed

# Tridesclous 2 (按组隔离运行, CPU SVD + Peeler)
python sort_continuous_tetrode.py `
  --data-path "E:\data\continuous_tetrode.plx" `
  --output-dir "E:\data\phy_cont_tdc2" `
  --data-format plexon `
  --sorter tridesclous2
```

### 全量参数详解 (`sort_continuous_tetrode.py`)

`sort_continuous_tetrode.py` 完整支持第 4 节中列出的数据读取/并行、预处理（`--freq-min`/`--freq-max`、`--notch-freq`、`--apply-phase-shift`、`--skip-bad-channel-detection`、`--remove-channels`、`--car-mode`/`--car-operator`、`--cache-preprocessed`）、KS4/MS5/TDC2 引擎参数与后处理/质控/Phy 导出参数，以下为四极管专属几何与默认值差异：

| 参数 | 默认值 | 可选值 / 类型 | 参数含义与物理作用 |
| :--- | :--- | :--- | :--- |
| `--output-dir` | `./continuous_tetrode_results` | `str` | 输出目录（含 `phy_export/`、`sorting_analyzer/`、`sorting_summary_table.tsv`、`sorting_metadata.json`）。 |
| `--n-channels` | `None` | `int` | 总通道数（未传 `--probe-file` 时必须为 4 的倍数；`binary` 格式必需）。 |
| `--probe-pitch` | `25.0` | `float` | 同一四极管束内 4 根微丝的物理间距（$\mu\text{m}$）。 |
| `--inter-tetrode-spacing` | `300.0` | `float` | 不同四极管束之间的物理间距（$\mu\text{m}$）。 |
| `--probe-file` | `None` | `str` | 可选自定义 ProbeInterface `.json` 或 `.prb` 探针文件（用于非标准通道映射转接板）。 |
| `--ms5-scheme` | `1` | `1`, `2`, `3` | MountainSort 5 方案（`1` 无抽样精确聚类，四极管推荐；`2` 分类器训练；`3` 分块漂移追踪）。 |
| `--ks4-templates-from-data` | `False` | `--ks4-templates-from-data` / `--no-ks4-templates-from-data` | 是否从数据中估计模板（四极管默认 `False` 使用内置 `wTEMP.npz`，避免跨独立四极管间距的二维卷积崩溃）。 |
| `--tdc2-peak-sign` | `None` | `neg`, `pos`, `both` | 显式覆盖 Tridesclous 2 检测极性（默认由 `--detect-sign` 自动映射）。 |
| `--tdc2-n-peaks-per-channel` | `5000` | `int` | Tridesclous 2 每通道用于 SVD 聚类的最大峰值抽样数。 |
| `--tdc2-min-firing-rate` | `0.1` | `float` | Tridesclous 2 保留单元的最低平均放电率（Hz）。 |

> **Phy `sh` 列、0-based ID 对齐与 `ch` 排序提示**：`sort_continuous_tetrode.py` 与 `sort_silicon_probe.py` 均通过 `cluster_si_unit_ids.tsv` 严格对齐 0-based `cluster_id` 写出 `cluster_group.tsv`，自动导出 `channel_shanks.npy` 使 `sh` 列正确显示 `0..N-1`，计算 `template_similarity` + `template_metrics` + `correlograms`，在 `copy_binary=True` 时使用相对路径 `recording.dat`，并在导出后调用 `phylib.io.model.load_model` 自动验真；另外 Phy 的 `ch` 列按字符串字典序排序（`'60'` 会排在 `'7'` 前），建议点击 **`depth`** 列按电极物理顺序排序。

---

## 6. 在线截断四极管切片分选（四大脚本变体全解）

### 6.1 核心物理机制与零失真保障
1. **Plan A 时窗容差并集融合 (`--tolerance-samples`, 默认 `6` ticks = $150\,\mu\text{s}$ @ 40 kHz)**：对四根微丝异步触发事件做时窗并集对齐，100% 保留所有原始触发切片；
2. **预触发基线归零 (`--subtract-baseline`, 默认 `True`)**：扣除触发前静息段基线，消除慢直流漂移；
3. **零白化红线**：离散切片不计算伪白化矩阵，`whitening_mat.npy` 严格为单位阵 $I$；
4. **可选组内 CMR (`--apply-car`, 默认 `False`)**：默认关闭以保护四丝真实物理幅值。

---

### 6.2 `sort_tetrode_snippets_ms5_aligned.py`（默认推荐主线）

集成了 5 倍 `CubicSpline` 亚采样波谷对齐（`taper` 边界平滑衰减）、MountainSort 5 Scheme 1/3 跨块漂移追踪（支持 `--scheme3-memory-blocks` 历史活跃原型记忆与 `--large-cluster-classifier {knn,ms5}`）以及官方无连续流稀疏 `SortingAnalyzer`（全 9 项官方扩展）+ `export_to_phy`。

```powershell
python sort_tetrode_snippets_ms5_aligned.py `
  --data-path "E:\data\recording.plx" `
  --output-dir "E:\data\phy_ms5_aligned" `
  --n-channels 64 `
  --block-duration-sec 1800 `
  --scheme3-memory-blocks 2 `
  --large-cluster-classifier knn `
  --max-threads 4
```

<details>
<summary><strong>点击展开：<code>sort_tetrode_snippets_ms5_aligned.py</code> 全部 33 项 CLI 参数表</strong></summary>

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--data-path` | 必填 | Plexon `.plx` 切片文件路径。 |
| `--output-dir` | `./tetrode_ms5_aligned_results` | Phy 输出目录。 |
| `--n-channels` | `64` | 总通道数（4 的倍数）。 |
| `--tetrodes` | `None` | 可选 1-based 四极管子集（如 `'1,2'` 或 `'1-4'`）。 |
| `--probe-pitch` | `25.0` | ProbeInterface/Phy 布局的束内微丝间距（$\mu\text{m}$）。 |
| `--npca-per-channel` | `3` | 每根微丝保留 PCA 维数（$3\times 4 = 12\text{D}$）。 |
| `--npca-per-subdivision` | `10` | MS5 `isosplit6` 每次二分使用的 PCA 维数。 |
| `--detect-threshold-sigma` | `0.0` | 基线 MAD 噪声倍数门控（`>0` 时亚阈值脉冲路由至各四极管 `noise`）。 |
| `--min-amplitude-uv` | `None` | 显式峰峰值 $\mu\text{V}$ 门限（若设置则覆盖 `--detect-threshold-sigma`）。 |
| `--detect-sign` | `-1` | 检测极性（`-1` 负向波谷，`1` 正向波峰）。 |
| `--waveform-samples-per-cluster` | `500` | 供 `SortingAnalyzer`/Phy 使用的每簇抽样波形数（`<=0` 导出全量）。 |
| `--all-waveforms` | `False` | 向 `_phy_spikes_subset.*` 导出 100% 全量波形云。 |
| `--align-target-sample` | `None` | 对齐目标波谷点索引（默认自动 `PreThr + 1`，56 点 PLX 为 `17`）。 |
| `--align-search-left` | `4` | 围绕 `PreThr` 向左搜索主波谷点数。 |
| `--align-search-right` | `8` | 围绕 `PreThr` 向右搜索主波谷点数（防晚期爆发劫持）。 |
| `--align-oversample` | `5` | `CubicSpline` 亚采样倍频因子（5 倍 = 0.2 样本精度）。 |
| `--edge-pad-mode` | `taper` | 平移边缘补齐策略：`taper`（余弦回归 0 基线）、`edge`、`roll`、`zero`。 |
| `--max-template-shift` | `6` | Stage 2 MS5 模板/波峰对齐最大允许移位帧数。 |
| `--skip-alignment` | `False` | 同时禁用 Stage 1 样条对齐与 Stage 2 MS5 对齐。 |
| `--skip-stage1-alignment` | `False` | 仅跳过 Stage 1 样条对齐（保留 Stage 2 MS5 对齐）。 |
| `--save-full-waveforms` | `False` | 额外保存 100% 物理 $\mu\text{V}$ 波形至 `raw_waveforms.npy`。 |
| `--apply-auto-groups` / `--no-apply-auto-groups` | `True` | 自动写入 `good`/`mua`/`noise` 至 `cluster_group.tsv`。 |
| `--subtract-baseline` / `--no-subtract-baseline` | `True` | 逐脉冲扣除触发前基线中位数（`0..PreThr`）。 |
| `--recording-duration-sec` | `None` | 显式指定记录总时长（秒）。 |
| `--tolerance-samples` | `6` | Plan A 四丝并集时窗容差（ticks）。 |
| `--apply-car` / `--no-apply-car` | `False` | 可选四极管内 4 丝 SpikeInterface CAR/CMR（默认关闭）。 |
| `--car-operator` | `median` | 启用 `--apply-car` 时的算子（`median`, `average`）。 |
| `--online-car-groups` | `None` | 声明采集前硬件在线 CAR 通道分组（如 `'1-32;33-64'`）。 |
| `--block-duration-sec` | `1800.0` | MS5 Scheme 3 漂移追踪分块时长（秒，`0` 表示单块）。 |
| `--classifier-max-snippets` | `200` | 送入官方 `SnippetClassifier` 的每单元最大代表波形原型数。 |
| `--scheme3-memory-blocks` | `1` | Scheme 3 历史活跃原型记忆块数（`1` 严格官方上一块；`>1` 跨块续接；`0` 全记录记忆）。 |
| `--large-cluster-classifier` | `knn` | 块内超过 `--max-cluster-samples` 时的扩展分类器：`knn` 或 `ms5`。 |
| `--normalize-wires` / `--no-normalize-wires` | `True` | 仅在聚类特征空间按各丝 MAD 归一化（Phy 导出保持真实 $\mu\text{V}$）。 |
| `--max-cluster-samples` | `300000` | 原生 `isosplit6` 直接聚类的最大脉冲数上限。 |
| `--max-threads` | `None` | 限制 BLAS/OpenMP/KNN 最大线程数。 |
| `--random-seed` | `42` | 可复现随机种子。 |

</details>

---

### 6.3 `sort_tetrode_snippets_ms5_scheme1.py`（原生 MS5 Scheme 1）

```powershell
python sort_tetrode_snippets_ms5_scheme1.py `
  --data-path "E:\data\recording.plx" `
  --output-dir "E:\data\phy_ms5_scheme1" `
  --n-channels 64 `
  --tolerance-samples 6 `
  --max-threads 4
```

<details>
<summary><strong>点击展开：<code>sort_tetrode_snippets_ms5_scheme1.py</code> 全部 21 项 CLI 参数表</strong></summary>

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--data-path` | 必填 | Plexon `.plx` 文件路径。 |
| `--output-dir` | `./tetrode_sorted_results` | 输出 Phy 目录。 |
| `--n-channels` | `64` | 总通道数。 |
| `--probe-pitch` | `25.0` | Phy 2D 布局四极管触点间距（$\mu\text{m}$）。 |
| `--npca-per-channel` | `3` | 每丝 PCA 维数（$3\times 4 = 12\text{D}$）。 |
| `--npca-per-subdivision` | `10` | MS5 `isosplit6` 递归细分 PCA 维数。 |
| `--detect-threshold-sigma` | `0.0` | 基线噪声 MAD 倍数阈值（`>0` -> Cluster 0 Noise）。 |
| `--min-amplitude-uv` | `None` | 显式峰峰值 $\mu\text{V}$ 阈值（覆盖 `--detect-threshold-sigma`）。 |
| `--detect-sign` | `-1` | 检测极性（`-1` 负向，`1` 正向）。 |
| `--waveform-samples-per-cluster` | `500` | Phy `WaveformView` 每簇抽样波形数（`0` 或 `-1` 导出全量）。 |
| `--all-waveforms` | `False` | 向 `_phy_spikes_subset.*` 导出 100% 原始波形。 |
| `--skip-alignment` | `False` | 跳过 MS5 模板对齐步骤。 |
| `--save-full-waveforms` | `False` | 保存全部 4 通道微伏波形至 `raw_waveforms.npy`。 |
| `--apply-auto-groups` / `--no-apply-auto-groups` | `True` | 写入 `good`/`mua`/`noise` 至 `cluster_group.tsv`。 |
| `--subtract-baseline` / `--no-subtract-baseline` | `True` | 扣除每波形触发前均值（`0..15`）。 |
| `--recording-duration-sec` | `None` | 显式记录总时长（秒）。 |
| `--tolerance-samples` | `6` | Plan A 四丝并集时窗容差（ticks）。 |
| `--apply-car` / `--no-apply-car` | `False` | 可选组内 4 丝 CAR/CMR（默认关闭）。 |
| `--car-operator` | `median` | CAR 算子（`median`, `average`）。 |
| `--max-cluster-samples` | `300000` | 送入原生 `isosplit6` 的最大抽样数，超限自动启用 12D KNN 扩展。 |
| `--max-threads` | `None` | 最大 BLAS/OpenMP 线程数。 |
| `--random-seed` | `42` | 随机种子。 |

</details>

---

### 6.4 `sort_tetrode_snippets_waveclus3.py`（Wave_clus 3.0 + SPC）

按四极管沙箱调用官方 MATLAB Wave_clus 3.0.3（4 层 Haar 小波分解 + KS/Lilliefors 特征筛选 + 官方 `cluster_64.exe` 超顺磁聚类），导出 Phy 2.1 与原生 `waveclus_native_outputs/`。需本机安装 MATLAB（或在 `--matlab-exe` 指定路径）。

```powershell
python sort_tetrode_snippets_waveclus3.py `
  --data-path "E:\data\recording.plx" `
  --output-dir "E:\data\phy_waveclus3" `
  --n-channels 64 `
  --matlab-workers 4 `
  --features wav `
  --template-type center
```

<details>
<summary><strong>点击展开：<code>sort_tetrode_snippets_waveclus3.py</code> 全部 42 项 CLI 参数表</strong></summary>

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--data-path` | 必填 | Plexon `.plx` 文件路径。 |
| `--output-dir` | `./phy_waveclus3_results` | 输出 Phy 目录。 |
| `--n-channels` | `64` | 总通道数（4 的倍数）。 |
| `--tetrodes` | `None` | 可选 1-based 四极管子集（如 `'1,2'` 或 `'1-4'`）。 |
| `--probe-pitch` | `25.0` | 束内微丝间距（$\mu\text{m}$）。 |
| `--tolerance-samples` | `6` | Plan A 四丝并集时窗容差（ticks）。 |
| `--subtract-baseline` / `--no-subtract-baseline` | `True` | 扣除前 16 点基线均值。 |
| `--apply-car` / `--no-apply-car` | `False` | 可选 4 丝组内 CAR/CMR。 |
| `--car-operator` | `median` | CAR 算子（`median`, `average`）。 |
| `--detect-threshold-sigma` | `0.0` | 基线 MAD 倍数门控（`>0` -> Cluster 0 Noise）。 |
| `--min-amplitude-uv` | `None` | 显式峰峰值 $\mu\text{V}$ 阈值。 |
| `--detect-sign` | `-1` | 极性（`-1` 负向，`1` 正向）。 |
| `--npca-per-channel` | `3` | Phy `FeatureView` 每丝 PCA 维数。 |
| `--waveform-samples-per-cluster` | `500` | Phy `WaveformView` 每簇抽样数（`<=0` 导出全量）。 |
| `--all-waveforms` | `False` | 导出 100% 原始波形至 `_phy_spikes_subset.*`。 |
| `--save-full-waveforms` | `False` | 保存 100% 波形至 `raw_waveforms.npy`。 |
| `--apply-auto-groups` / `--no-apply-auto-groups` | `True` | 写入 `good`/`mua`/`noise` 至 `cluster_group.tsv`。 |
| `--recording-duration-sec` | `None` | 显式记录时长（秒）。 |
| `--max-threads` | `None` | BLAS/OpenMP 线程上限。 |
| `--random-seed` | `42` | 随机种子。 |
| `--waveclus-path` | `None` | 官方 `wave_clus` 目录路径（默认自动发现）。 |
| `--matlab-exe` | `None` | `matlab.exe` 路径（默认自动发现）。 |
| `--matlab-workers` | `1` | 并行隔离 MATLAB Worker 进程数（建议 2–4）。 |
| `--legacy-matlab-cli` | `False` | 为 MATLAB < R2019a 启用旧版 `-nosplash -nodesktop -wait -r` 启动方式。 |
| `--features` | `wav` | 特征类型：`wav`（Haar 小波）或 `pca`。 |
| `--scales` | `4` | 小波分解层数（`par.scales`）。 |
| `--min-inputs` | `10` | 最少筛选特征数（`par.min_inputs`）。 |
| `--max-inputs` | `0.75` | 最大特征比例（`<1`）或数量（`>=1`）（`par.max_inputs`）。 |
| `--mintemp` | `0.0` | SPC 最低温度（`par.mintemp`）。 |
| `--maxtemp` | `0.251` | SPC 最高温度（`par.maxtemp`）。 |
| `--tempstep` | `0.01` | SPC 温度步长（`par.tempstep`）。 |
| `--sw-cycles` | `100` | 每温度 Swendsen-Wang 蒙特卡洛步数（`par.SWCycles`）。 |
| `--k-near-neighb` | `11` | SPC 相互作用图近邻数（`par.KNearNeighb`）。 |
| `--min-clus` | `20` | SPC 最小成簇脉冲数（`par.min_clus`）。 |
| `--c-ov` | `0.7` | 跨温度包含重叠率阈值（`par.c_ov`）。 |
| `--elbow-min` | `0.4` | 顺磁-铁磁相变拐点阈值（`par.elbow_min`）。 |
| `--max-spk` | `40000` | 直接送入 `cluster_64.exe` 的最大随机抽样数。 |
| `--template-sdnum` | `3.0` | 模板匹配最大标准差半径（`par.template_sdnum`）。 |
| `--template-type` | `center` | 官方模板匹配器（`center`, `nn`, `ml`, `mahal`）。 |
| `--force-feature` | `spk` | 模板匹配特征空间（`spk`, `wav`）。 |
| `--force-auto` / `--no-force-auto` | `True` | 自动通过模板匹配归并边缘/未归类脉冲（`par.force_auto`）。 |
| `--max-matlab-spikes` | `500000` | 单次序列化给 MATLAB `.mat` 的安全上限。 |
| `--make-waveclus-plots` / `--no-make-waveclus-plots` | `True` | 生成官方 `fig2print_*.png` 温度/ISI 诊断图。 |
| `--save-waveclus-outputs` / `--no-save-waveclus-outputs` | `True` | 在 `waveclus_native_outputs/` 保留原生 `times_*.mat`、`.dg_01` 与日志。 |

</details>

---

### 6.5 `sort_tetrode_snippets.py`（严格四丝交集基线）

原始基线管线：对四根微丝执行严格同时戳交集（`np.intersect1d`）+ MS5 核心聚类。支持标准 17 项参数（`--data-path`, `--output-dir`, `--n-channels`, `--probe-pitch`, `--npca-per-channel`, `--npca-per-subdivision`, `--detect-threshold-sigma`, `--min-amplitude-uv`, `--detect-sign`, `--waveform-samples-per-cluster`, `--all-waveforms`, `--skip-alignment`, `--save-full-waveforms`, `--apply-auto-groups`/`--no-apply-auto-groups`, `--subtract-baseline`/`--no-subtract-baseline`, `--recording-duration-sec`, `--max-threads`, `--random-seed`）。

```powershell
python sort_tetrode_snippets.py `
  --data-path "E:\data\recording.plx" `
  --output-dir "E:\data\phy_baseline" `
  --n-channels 64
```

---

## 7. MClust 4.4 → Phy 2.1.0 官方格式转换器 (`convert_mclust_to_phy.py`)

将 MATLAB **MClust 4.4**（`RunClustBatch` KlustaKwik 与/或 MClust GUI 人工核验）输出目录无损转换为完整 Phy 2.1.0 工程，基于官方 `probeinterface` + 无连续流稀疏 `SortingAnalyzer`（全 9 项扩展）+ `export_to_phy` 构建：

- **按四极管自动混合识别 (`--mode auto`)**：若某个四极管存在人工核验 T 文件（`.t64`, `.t32`, `.t`, `.raw64`, `.raw32` 及 MUA 下划线变体 `._t64`），优先读取并导出 `good`/`mua` 以及来自 `*-CluQual.mat` 的 `L_Ratio` / `IsolationDistance` 自定义列；其余未核验四极管自动回退读取 `FD/<stem>.KKmat.<k>` + `FD/<stem>.clu.<k>`（`unsorted`）。
- **兼容标准头与无头 `.ntt` + 毫秒级同源 `.plx` 定标**：同时识别 16,384 字节 Neuralynx ASCII 头与无头 `Mat2NlxTT`（`FieldSelection=[1 1 0 0 1 0]`），并在 $< 2\,\text{ms}$ 内直接解析同目录 `.plx` 的 `GlobalHeader` + `DspChannelHeader` 恢复物理 $\mu\text{V}$ 增益、采样率与会话时长。

```powershell
python convert_mclust_to_phy.py `
  --input-dir "E:\1_56 test" `
  --output-dir "E:\1_56 test\phy_mclust_converted" `
  --mode auto `
  --overlap-policy duplicate
```

### 全量参数详解 (`convert_mclust_to_phy.py`)

| 参数 | 默认值 | 可选值 / 类型 | 参数含义与物理作用 |
| :--- | :--- | :--- | :--- |
| `--input-dir` | 必填 | `str` | MClust 4.4 目录（含 `.ntt`、`FD/*.clu` 与/或 `.t64`/`.t`）。 |
| `--output-dir` | 必填 | `str` | 目标 Phy 2.1.0 输出目录。 |
| `--mode` | `auto` | `auto`, `curated`, `kkwik` | 按四极管识别模式（`auto` 优先人工核验并回退 `FD/*.clu`）。 |
| `--overlap-policy` | `duplicate` | `duplicate`, `smallest-wins`, `last-wins`, `first-wins` | 人工核验多簇重叠脉冲处理策略：`duplicate`（完整保留各 `.t64` 脉冲数）、`smallest-wins`（最小簇优先一对一划分）。 |
| `--curated-only` | `False` | flag | 仅导出人工核验入选脉冲（不将未入选 `.ntt` 脉冲放入 `noise` 簇）。 |
| `--n-channels` | `None` | `int` | 总通道数（留空自动从 `.ntt`/`.plx` 推断）。 |
| `--tetrodes` | `None` | `str` | 可选 1-based 四极管编号筛选（如 `'1,2'` 或 `'1-4'`）。 |
| `--ntt-stems` | `None` | `str` | 可选逗号分隔 `.ntt` 文件前缀筛选（如 `'TETSPK01U,TETSPK05U'`）。 |
| `--plx-path` | `None` | `str` | 显式指定同源 `.plx` 文件用于头定标。 |
| `--no-plx-calibration` | `False` | flag | 禁用 `.plx` 头定标（纯 `.ntt` 模式）。 |
| `--uv-per-bit` | `None` | `float` | 手动指定 ADC→$\mu\text{V}$ 倍率（覆盖 `.ntt`/`.plx` 头）。 |
| `--sampling-rate` | `None` | `float` | 采样率 Hz（默认自动从 `.plx`/`.ntt` 读取，否则 `40000.0`）。 |
| `--recording-duration-sec` | `None` | `float` | 会话总时长（秒，默认自动从 `.plx` 或最大 `.ntt` 时间戳获取）。 |
| `--no-subtract-baseline` | `False` | flag | 关闭 32 点波形前 5 点静息基线中位数归零。 |
| `--t-match-tolerance-us` | `150.0` | `float` | T 文件（`0.1 ms` 量化）与 `.ntt` 微秒时间戳 `searchsorted` 匹配容差（$\mu\text{s}$）。 |
| `--npca-per-channel` | `3` | `int` | 每丝提取 PCA 维数（$3\times 4 = 12\text{D}$）。 |
| `--waveform-samples-per-cluster` | `500` | `int` | 供 `SortingAnalyzer` 使用的每簇抽样波形数。 |
| `--all-waveforms` | `False` | flag | 向 Phy `_phy_spikes_subset.*` 导出 100% 全量波形。 |
| `--save-full-waveforms` | `False` | flag | 额外保存 `raw_waveforms.npy` 以支持 Phy `Alt+W` 小波模式。 |
| `--probe-pitch` | `25.0` | `float` | 束内微丝间距（$\mu\text{m}$）。 |
| `--max-threads` | `None` | `int` | 限制 BLAS/OpenMP/Numba 工作线程数。 |
| `--random-seed` | `42` | `int` | 可复现随机种子。 |

---

## 8. 辅助诊断与部署工具脚本

| 脚本 | 运行命令 | 参数与功能说明 |
| :--- | :--- | :--- |
| **`install_phy_plugins.py`** | `python install_phy_plugins.py` | 自动部署 `invivo_tetrode_plugins.py` → `~/.phy/plugins/`、`bin/klustakwik.exe` → `~/.phy/klustakwik.exe`、`wave_clus/SPC/cluster_64.exe` → `~/.phy/bin/cluster_64.exe`，对两个 C++ 可执行程序做子进程冒烟测试并配置 `~/.phy/phy_config.py`。 |
| **`launch_phy.py`** | `python launch_phy.py "path/to/params.py" --n-spikes-waveforms 5000` | 绕过 Windows WDAC/Device Guard 拦截，自动注入 Traitlets 5.x `LazyConfigValue` 补丁，并设置 `--n-spikes-waveforms`（默认 `5000`），透传 `--clear-state` / `--clear-cache`。 |
| **`cache_phy_waveforms.py`** | `python cache_phy_waveforms.py --result-dir "path/to/output"` | 必填 `--result-dir`：为已有 `sorting_analyzer/` + `phy_export/` 补算 `_phy_spikes_subset.*.npy`，消除 Phy 磁盘寻道卡顿。 |
| **`check_plx_duration.py`** | `python check_plx_duration.py "path/to/file.plx"` | 位置参数 `plx_path`：快速检查 Plexon `.plx` 时钟频率、总脉冲数、Stop 事件与连续 LFP 时长。 |

---

## 9. Phy 2.1 交互式核验与九大全参数再分选插件 (`invivo_tetrode_plugins.py`)

全部 9 个快捷键引擎均支持**单簇**或**多簇联合**再分选（兼容四极管与稀疏硅探针）。触发任意快捷键后会弹出可滚动 **PyQt5 参数配置框**：顶部设 **`全部使用默认参数 (Use All Defaults)`** 主复选框与 **`恢复默认 (Reset Defaults)`** 按钮（默认全勾选，直接按 `Enter` 秒跑官方默认；取消主开关或任意单行左侧 **`[默认]`** 即可仅修改所需参数并在当前 Phy 会话内记忆）。

| 快捷键 | 引擎名称 | 全量可调参数及默认值 |
| :--- | :--- | :--- |
| **`Alt + K`** | **KlustaKwik Auto BIC** (`MaskedKlustaKwik` C++) | `min_clusters=2`, `max_clusters=12`, `max_possible_clusters=20`, `n_starts=1`, `penalty_k=0.0`, `penalty_k_log_n=1.0`, `split_first=20`, `split_every=40`, `full_step_every=20`, `max_iter=10000`, `changed_thresh=0.05`, `subset=1`, `random_seed=42`, `timeout_sec=300` |
| **`Alt + T`** | **KlustaKwik Custom K** (*Nat Neurosci* 2026) | 与 `Alt+K` 相同 14 项参数，默认预设 `min_clusters=20`, `max_clusters=20`, `max_possible_clusters=20` |
| **`Alt + W`** | **纯官方 Wave_clus 3.0 SPC** (`cluster_64.exe`) | 21 项参数：`features='auto'` (`auto`/`pca`/`wav`), `mintemp=0.0`, `maxtemp=0.251`, `tempstep=0.01`, `SWCycles=100`, `KNearNeighb=11`, `min_clus=20`, `c_ov=0.7`, `elbow_min=0.4`, `max_spk=15000`, `permut='y'`, `randomseed=0`, `force_auto=True`, `template_type='center'` (`center`/`nn`/`mahal`/`ml`), `template_sdnum=3.0`, `template_k=10`, `template_k_min=10`, `scales=4`, `min_inputs=10`, `max_inputs=0.75`, `timeout_sec=300` |
| **`Alt + Q`** | **标准化 K-Means** | `n_clusters=2`, `init='k-means++'`, `n_init=10`, `max_iter=300`, `tol=0.0001`, `standardize=True`, `random_state=42` |
| **`U`** | **UMAP + HDBSCAN** | `n_neighbors=15`, `min_dist=0.1`, `n_components=2`, `umap_metric='euclidean'`, `min_cluster_size=0`, `min_samples=0`, `cluster_selection_epsilon=0.0`, `cluster_selection_method='eom'`, `max_output_clusters=3`, `max_umap_samples=50000`, `random_state=42` |
| **`I`** | **生理不应期剥离器** | `refr_ms=1.5`, `distance_metric='euclidean'` (`euclidean`/`mahalanobis`), `centroid_method='median'` (`median`/`mean`) |
| **`X`** | **马氏距离光晕剥离器** | `percentile_threshold=99.0`, `estimator='auto'` (`auto`/`mcd`/`ledoit_wolf`/`empirical`), `support_fraction=0.0`, `use_chi2_floor=True`, `random_state=42` |
| **`B`** | **贝叶斯 BIC-GMM** | `max_components=2` (`2..12`), `delta_bic_threshold=-10.0`, `covariance_type='full'`, `reg_covar=0.001`, `n_init=1`, `max_iter=100`, `min_cluster_fraction=0.05`, `min_cluster_spikes=5`, `random_state=42` |
| **`Y`** | **MS5 ISO-SPLIT 6** | `mode='subdivision'` (`subdivision`/`direct`), `npca_per_subdivision=3`, `max_output_clusters=3`, `max_isosplit_samples=300000` |
| **`Ctrl + Z`** | **原子级无损撤销** | 通过 `controller.supervisor.actions` 瞬时回退任意切分或合簇操作。 |

**ClusterView 动态实时生理指标列 (`InVivoTetrodeMetricsPlugin`)**：`isi_viol`（$< 1.5\,\text{ms}$）、`fr`（Hz）、`t2p_ms`（谷峰间期 ms）、`burst_idx`（$\text{mean}(\text{ACG}_{3\text{–}5\,\text{ms}}) / \text{mean}(\text{ACG}_{200\text{–}300\,\text{ms}})$）、`cell_type`（`Pyr` / `Int` / `SUA` / `MUA`）。

---

## 10. 输出数据结构与文件规格说明

```text
output_phy_dir/
├── spike_times.npy                   # (N,) 脉冲整数采样时间戳
├── spike_clusters.npy                # (N,) 聚类 ID (0..K-1)
├── spike_templates.npy               # (N,) 模板 ID
├── templates.npy                     # (K, T, C) 平均波形模板 (μV)
├── amplitudes.npy                    # (N, 1) 真实物理峰峰值 μV (aligned/mclust) 或模板缩放比
├── whitening_mat.npy                 # (C, C) 离散切片下严格为单位阵 I
├── pc_features.npy                   # (N, n_pca, 4) 每丝主成分特征
├── pc_feature_ind.npy                # (K, 4) 模板对应通道索引
├── channel_map.npy / channel_positions.npy / channel_shanks.npy
├── params.py                         # Phy 核心入口配置
├── cluster_group.tsv                 # good / mua / noise / unsorted
├── cluster_l_ratio.tsv               # [convert_mclust_to_phy] MClust CluSep L_Ratio
├── cluster_isolation_distance.tsv    # [convert_mclust_to_phy] MClust IsolationDistance
├── _phy_spikes_subset.*.npy          # WaveformView 预缓存波形云
├── spikeinterface_analyzer/          # 持久化 SortingAnalyzer（全 9 项官方扩展）
├── spikeinterface_sorting/           # 原生 SpikeInterface NumpySorting
└── sorting_metadata.json / conversion_metadata.json
```

---

## 11. 质控指标与生理学自动化分类标准

- **绝对不应期违例率 ($\text{ISI} < 1.5\,\text{ms}$)**：$< 1.5\%$（连续流程 SpikeInterface `isi_violation` 比值 $< 0.5$）
- **物理信噪比 ($\text{SNR}$)**：$> 2.5$（切片）/ $> 2.0$（连续）
- **振幅截断率 (`amplitude_cutoff`)**：$< 0.1$
- **存在时间比例 (`presence_ratio`)**：$> 0.8$

---

## 12. 学术引用、GitHub PR 协作与故障排查

### 核心文献引用
- **SpikeInterface**: Buccino et al., *eLife* 9:e61834 (2020)
- **MountainSort 5**: Chung, Magland et al., *Neuron* 95(6):1381–1394 (2017)
- **Kilosort 4**: Pachitariu et al., *Nature Methods* (2024)
- **Wave_clus 3**: Chaure, Rey & Quian Quiroga, *J. Neurophysiol.* 120(4):1859–1871 (2018)
- **Phy**: Rossant et al., *Nature Neuroscience* 19(4):634–641 (2016)

### GitHub 协作与依赖冲突更新 PR
当上游 `spikeinterface`、`numpy`、`zarr`、`kilosort` 或 `phylib` 发布更新需要同步兼容或升级分发包版本时，请按 [`CONTRIBUTING.md`](CONTRIBUTING.md) 与 [`.github/PULL_REQUEST_TEMPLATE.md`](.github/PULL_REQUEST_TEMPLATE.md) 流程同步更新 `pyproject.toml`、`requirements.txt`、`environment.yml`、双语 README 与 `invivo_ephys_preprocessing.zip` 后提交 Pull Request。

### 常见故障排查
1. **Phy 报错 `PermissionError: [WinError 32]`**：Windows 上残留 Phy 进程占用 `.npy` 内存映射锁；结束残留 Python 进程后改用 `python launch_phy.py "path/to/params.py"` 启动。
2. **Phy 快捷键（`G`/`M`/`N`/`W`）无响应**：切换 Windows 输入法为纯英文（`ENG`）、关闭 `Caps Lock`，并点击 `ClusterView` 表格获取焦点。
3. **`tridesclous2` 在 NumPy 1.x / Zarr 3.x 下报错**：`sort_silicon_probe.py` 与 `sort_continuous_tetrode.py` 已内置 `_si_numpy1_from_samples_compat()` 与 `save_array=False`，可直接规避。
