# NeuroFlow Ephys (`neuroflow_ephys` / In-Vivo Electrophysiology Suite)

[![Python 3.10–3.11](https://img.shields.io/badge/python-3.10%20%7C%203.11-blue.svg)](pyproject.toml)
[![SpikeInterface](https://img.shields.io/badge/SpikeInterface-%E2%89%A50.105.0-teal.svg)](https://github.com/SpikeInterface/spikeinterface)
[![Phy 2.1](https://img.shields.io/badge/Phy-2.1.0-orange.svg)](https://github.com/cortex-lab/phy)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

> **Language**: **English (Current)** | [简体中文 (README_CN.md)](README_CN.md)

**v2.0.0 (`neuroflow_ephys`, CLI: `nf-ephys`)**: A modular, NAS-portable, database-backed spike sorting, MClust-to-Phy conversion, and Phy 2.1 interactive curation suite for multi-channel in-vivo extracellular electrophysiology (**Silicon Probes**, **Continuous Microwire Tetrodes**, **Online-Filtered Tetrode Snippets**, and **Legacy MClust 4.4 Archives**).

---

## 0. What's New in v2.0.0 (`neuroflow_ephys`)

- **4-Layer Decoupled Architecture**:
  1. **Storage / NAS Layer** (`.env` / `core/paths.py`): Portable relative-path resolution across `EPHYS_DATA_ROOT`, `EPHYS_OUTPUT_ROOT`, `EPHYS_SCRATCH_ROOT`, and `EPHYS_CATALOG_DB`.
  2. **Pure Compute Package** (`src/neuroflow_ephys/`): Composable modules (`config/`, `io/`, `probes/`, `preprocess/`, `sort/`, `postprocess/`, `export/`, `pipeline/`) validated by Pydantic v2 (`PipelineConfig`, deterministic `param_hash()`), plus `recipes/*.yaml`.
  3. **Local SQLModel Catalog** (`catalog/models.py`, `catalog/store.py`): 10-table SQLite catalog (`Lab`, `Subject`, `Session`, `ProbeInsertion`, `Recording`, `ParamSet`, `PreprocessingRun`, `SortingRun`, `Curation`, `UnitMetric`) with `nf-ephys catalog sync-phy` and `nf-ephys catalog rebuild`.
  4. **Optional DataJoint + Elements Relational Layer** (`catalog/dj_pipeline.py`, `docker/docker-compose.yml`): MySQL 8.0 + `element-lab`, `element-animal`, `element-session`, plus `ProbeInsertion`, `Recording`, `ParamSet`, and `SortingRun` via `activate_pipeline()`.
- **Continuous Pipeline Upgrades**:
  - `highpass` / `bandpass` filtering, `destripe` (IBL spatial destriping), `detect_and_remove_artifacts` (`saturation` / `envelope` + `artifact_method_kwargs`), and `max_bad_channel_fraction` circuit breaker (`allow_high_bad_fraction` override).
  - Official **SpyKING CIRCUS 2 (`spykingcircus2`)** and **Lupin (`lupin`)** sorters alongside `kilosort4`, `mountainsort5`, and `tridesclous2`.
  - `amplitude_scalings`, `l1` template similarity, and `remove_redundant_units` post-processing.
- **Zero-Regression Legacy Preservation**: All 5 snippet/MClust engines (`src/neuroflow_ephys/engines/`) and the Phy plugin (`plugins/invivo_tetrode_plugins.py`) remain bit-for-bit untouched via Strangler-Fig adapters and thin CLI wrappers in `scripts/`.
- **Agent-Agnostic Documentation**: Added `AGENTS.md`, `CLAUDE.md`, and Architecture Decision Records (`docs/adr/0001..0004.md`). Manual `.zip` distribution is retired in favor of `pip install -e .` and GitHub Releases (`v1.0.0` and `v1.1.0` tags preserved).

---

## Table of Contents

- [1. Suite Architecture & Pipeline Decision Matrix](#1-suite-architecture--pipeline-decision-matrix)
- [2. Physical Modalities & Biophysical Safeguards](#2-physical-modalities--biophysical-safeguards)
- [3. Installation, Environment & Dependency Policy](#3-installation-environment--dependency-policy)
- [4. Silicon Probe Continuous Sorting (`sort_silicon_probe.py`)](#4-silicon-probe-continuous-sorting-sort_silicon_probepy)
- [5. Continuous Microwire Tetrode Sorting (`sort_continuous_tetrode.py`)](#5-continuous-microwire-tetrode-sorting-sort_continuous_tetrodepy)
- [6. Online Tetrode Snippet Sorting (4 Pipeline Variants)](#6-online-tetrode-snippet-sorting-4-pipeline-variants)
  - [6.1 Core Biophysical Safeguards](#61-core-biophysical-safeguards)
  - [6.2 `sort_tetrode_snippets_ms5_aligned.py` (Recommended Default)](#62-sort_tetrode_snippets_ms5_alignedpy-recommended-default)
  - [6.3 `sort_tetrode_snippets_ms5_scheme1.py` (Native MS5 Scheme 1)](#63-sort_tetrode_snippets_ms5_scheme1py-native-ms5-scheme-1)
  - [6.4 `sort_tetrode_snippets_waveclus3.py` (Wave_clus 3.0 + SPC)](#64-sort_tetrode_snippets_waveclus3py-wave_clus-30--spc)
  - [6.5 `sort_tetrode_snippets.py` (Strict 4-Wire Intersection Baseline)](#65-sort_tetrode_snippets_py-strict-4-wire-intersection-baseline)
- [7. MClust 4.4 → Phy 2.1.0 Converter (`convert_mclust_to_phy.py`)](#7-mclust-44--phy-210-converter-convert_mclust_to_phypy)
- [8. Utility & Diagnostic Tools](#8-utility--diagnostic-tools)
- [9. Phy 2.1 Interactive Curation & 9 Full-Parameter Plugin Engines (`invivo_tetrode_plugins.py`)](#9-phy-21-interactive-curation--9-full-parameter-plugin-engines-invivo_tetrode_pluginspy)
- [10. Output Directory Structure & File Specifications](#10-output-directory-structure--file-specifications)
- [11. Quality Control Metrics & Curation Thresholds](#11-quality-control-metrics--curation-thresholds)
- [12. Citation, Contributing (GitHub PRs) & Troubleshooting](#12-citation-contributing-github-prs--troubleshooting)

---

## 1. Suite Architecture & Pipeline Decision Matrix

### Repository Layout

```text
in_vivo_ephys_suite/
├── README.md                              # English documentation (GitHub landing page)
├── README_CN.md                           # Chinese documentation (full mirror)
├── AGENTS.md                              # Canonical repository spec for all AI agents
├── CLAUDE.md                              # Thin pointer to AGENTS.md
├── LICENSE                                # MIT License + third-party GPL notices
├── pyproject.toml                         # PEP 621 package (neuroflow-ephys, CLI: nf-ephys)
├── requirements.txt                       # Tested pip dependency pins
├── environment.yml                        # Full Conda environment specification
├── .env.example                           # NAS / storage 4-root template
├── CHANGELOG.md                           # Versioned release notes
├── CONTRIBUTING.md                        # GitHub PR & dependency-upgrade workflow
├── src/neuroflow_ephys/
│   ├── core/                              # Compat guards, logging, manifest, 4-root paths
│   ├── config/                            # Pydantic v2 models, param_hash(), YAML loader
│   ├── io/, probes/, preprocess/          # Readers, probe builders, filter/destripe/artifacts
│   ├── sort/, postprocess/, export/       # KS4/MS5/TDC2/SC2/Lupin, analyzer, Phy + hooks
│   ├── pipeline/                          # Unified runner orchestrating all tracks
│   ├── catalog/                           # 10-table SQLModel SQLite store + DataJoint layer
│   ├── engines/                           # Protected bit-for-bit legacy snippet/MClust engines
│   └── cli.py                             # nf-ephys CLI (run, schema, catalog, sort-continuous, sort-snippets, convert-mclust, install-plugins)
├── scripts/                               # Thin backward-compatible CLI wrappers & Phy tools
├── plugins/invivo_tetrode_plugins.py      # Phy 2.1.0 plugin: 9 full-param engines + ClusterView
├── recipes/                               # Standard YAML recipes (tetrode, silicon, snippets, mclust)
├── docker/docker-compose.yml              # Optional DataJoint MySQL 8.0 service
├── env/                                   # Split Conda specs (env-core.yml, env-phy.yml)
├── tests/                                 # Pytest suite (config/paths, catalog, slow E2E)
├── docs/                                  # SCRIPT_ITERATION_HISTORY.md + docs/adr/0001..0004.md
└── third_party/                           # wave_clus/, bin/klustakwik.exe, wTEMP.npz
```

### Quick Pipeline Decision Matrix

| Recording / Input Modality | Raw Format | Script | Core Algorithms | Key Output |
| :--- | :--- | :--- | :--- | :--- |
| **High-Density Silicon Probes** | SpikeGLX, Open Ephys, Intan, Plexon, Binary | `sort_silicon_probe.py` | Kilosort 4 (`nblocks>=1`), MountainSort 5 (`1/2/3`), Tridesclous 2 (optional DREDge) | `phy_export/` + `sorting_analyzer/` + `sorting_metadata.json` |
| **Continuous Microwire Tetrodes** | Plexon WB, Intan, Neuralynx, Open Ephys, Binary | `sort_continuous_tetrode.py` | Kilosort 4 (`nblocks=0`, `templates_from_data=False`), MS5 (`1/2/3`), TDC2 (by shank) | Shank-isolated `phy_export/` + `sorting_analyzer/` |
| **Online Tetrode Snippets (Recommended)** | Plexon `.plx` (56-pt `TETSPK`) | `sort_tetrode_snippets_ms5_aligned.py` | Plan A union + 5x `CubicSpline` alignment + MS5 Scheme 1/3 + `SortingAnalyzer` | Physical $\mu\text{V}$ Phy + 9 SI extensions + `alignment_diagnostics.tsv` |
| **Online Tetrode Snippets (Native MS5)** | Plexon `.plx` (56-pt `TETSPK`) | `sort_tetrode_snippets_ms5_scheme1.py` | Plan A union + baseline zeroing + MS5 Scheme 1 | Phy + `si.NumpySorting` |
| **Online Tetrode Snippets (Wave_clus 3.0)** | Plexon `.plx` (56-pt `TETSPK`) | `sort_tetrode_snippets_waveclus3.py` | Plan A union + 4-level Haar wavelets + MATLAB `cluster_64.exe` SPC | Phy + `waveclus_native_outputs/` (`times_*.mat`, figs) |
| **Online Tetrode Snippets (Baseline)** | Plexon `.plx` (56-pt `TETSPK`) | `sort_tetrode_snippets.py` | Strict 4-wire `intersect1d` + MS5 core | Baseline Phy project |
| **MClust 4.4 Archive → Phy 2.1.0** | `.ntt` + `FD/*.clu` / `.t64` (`-CluQual.mat`) + optional `.plx` | `convert_mclust_to_phy.py` | Per-tetrode mixed `auto` loader + `.plx` header gain + `SortingAnalyzer`/`export_to_phy` | Full Phy 2.1 + `L_Ratio` & `IsolationDistance` TSVs |
| **Phy Curation & Utilities** | `params.py`, `phy_export/`, `.plx` | `launch_phy.py`, `install_phy_plugins.py`, `invivo_tetrode_plugins.py`, `cache_phy_waveforms.py`, `check_plx_duration.py` | 9 full-parameter Qt5 re-clustering engines + dynamic `ClusterView` metrics | Curated Phy `good` / `mua` / `noise` units |

---

## 2. Physical Modalities & Biophysical Safeguards

1. **Rigid Silicon Probes (`sort_silicon_probe.py`)**:
   - Contact pitch is $10\text{–}25\,\mu\text{m}$ along rigid shanks. Extracellular fields span 5–10 contacts, and brain tissue exhibits vertical drift relative to the probe. Drift correction (`nblocks >= 1` in Kilosort 4, or `--tdc2-motion-correction` DREDge in Tridesclous 2) is enabled.
2. **Continuous Microwire Tetrodes (`sort_continuous_tetrode.py`)**:
   - 4-wire twisted bundles ($25\,\mu\text{m}$ intra-bundle pitch) spaced $\ge 300\,\mu\text{m}$ apart across brain regions. Each bundle receives an isolated `shank_id` / `group`. **Tissue drift correction is strictly disabled (`nblocks = 0`)** and Kilosort 4 uses `templates_from_data = False` (`wTEMP.npz`) to prevent cross-bundle interpolation artifacts.
3. **Online-Filtered Tetrode Snippets (`sort_tetrode_snippets*.py`)**:
   - Hardware DSPs store only discrete 56-point waveforms (no continuous $V(t)$). Thus:
     - **Zero-Whitening Guard**: Cross-channel spatial whitening is never estimated from discrete snippets; `whitening_mat.npy` is strictly the identity matrix $I$.
     - **Physical Microvolt Integrity**: `templates.npy`, `amplitudes.npy`, and `raw_waveforms.npy` remain in physical $\mu\text{V}$ without artificial scaling.
     - **Pre-Trigger Baseline Zeroing**: Subtracts per-spike, per-wire pre-trigger baseline median/mean to remove slow DC offsets.
     - **100% Event Retention**: Unassigned or sub-threshold events are routed to per-tetrode `noise` clusters so curators retain full visibility in Phy.
4. **MClust 4.4 → Phy 2.1.0 Migration (`convert_mclust_to_phy.py`)**:
   - Supports mixed folders where some tetrodes were manually curated in MClust GUI (`.t64`/`.t`/`.t32`/`.raw64`/`.raw32`, `._t64`, `-CluQual.mat`) while others remain raw `RunClustBatch` (`FD/*.KKmat.*` + `FD/*.clu.*`) outputs, automatically calibrating $\mu\text{V}$ gains from sibling `.plx` headers in $< 2\,\text{ms}$.

---

## 3. Installation, Environment & Dependency Policy

### Conda Setup (Recommended)

```bash
conda env create -f environment.yml
conda activate neurobiology_workflow
pip install -e .
```

Split environments are also provided in [`env/env-core.yml`](env/env-core.yml) and [`env/env-phy.yml`](env/env-phy.yml).

### NAS Storage & Quick `nf-ephys` Usage

Copy `.env.example` to `.env` and set your 4 root directories (`EPHYS_DATA_ROOT`, `EPHYS_OUTPUT_ROOT`, `EPHYS_SCRATCH_ROOT`, `EPHYS_CATALOG_DB`), then run recipes or query the SQLite catalog:

```bash
nf-ephys run recipes/continuous_tetrode_ms5.yaml --set input.data_path=recording.rhd --set export.output_dir=out/session01
nf-ephys catalog list
nf-ephys catalog sync-phy --run-id <RUN_ID> --phy-dir out/session01/phy_export
nf-ephys catalog rebuild
```

For optional DataJoint + MySQL 8.0 orchestration, start `docker compose -f docker/docker-compose.yml up -d`.

### Pip Setup (Python 3.10–3.11)

```bash
conda create -n neurobiology_workflow python=3.11 -y
conda activate neurobiology_workflow
pip install torch torchvision torchaudio --index-url https://download.pytorch.org/whl/cu121
pip install -r requirements.txt
```

### GPU & Package Self-Check

```bash
python -c "import torch, spikeinterface as si, mountainsort5, phylib; print('CUDA:', torch.cuda.is_available(), '| SI:', si.__version__, '| NumPy:', __import__('numpy').__version__)"
```

### Dependency Pinning & Compatibility Policy

- `numpy>=1.24.0,<2.0.0`: Required because `numba` and `spikeinterface==0.105.x` (`np.argsort(..., stable=True)`) have NumPy 1.x/2.x boundary differences. Both `sort_silicon_probe.py` and `sort_continuous_tetrode.py` include `_si_numpy1_from_samples_compat()` so `tridesclous2` and `NumpySorting` run cleanly on NumPy 1.26.x.
- `zarr>=2.16.0,<3.0.0`: SpikeInterface `0.105` raises `NotImplementedError` when writing `templates.zarr` under `zarr>=3.0`; `tridesclous2` in this suite sets `"save_array": False` to remain compatible even if `zarr 3.x` is installed.

---

## 4. Silicon Probe Continuous Sorting (`sort_silicon_probe.py`)

Pipeline stages: `load_raw_recording` → `create_silicon_probe` → bandpass (300–6000 Hz) + `detect_bad_channels` + Global CMR → **Kilosort 4 / MountainSort 5 / Tridesclous 2** → `SortingAnalyzer` (`binary_folder`) → automated physiological QC → `export_to_phy` + `sorting_metadata.json`.

### Complete Execution Commands

#### Kilosort 4 (GPU, Rigid/Non-Rigid Drift Correction)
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

#### MountainSort 5 (CPU, Schemes 1 / 2 / 3)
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

#### Tridesclous 2 (CPU SVD + Peeler, Optional DREDge Motion Correction)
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

### Complete Parameter Reference (`sort_silicon_probe.py`)

#### Data Input, Runtime & Probe Geometry
| Flag | Default | Choices / Type | Description |
| :--- | :--- | :--- | :--- |
| `--data-path` | Required | `str` | Path to raw continuous recording file or folder. |
| `--output-dir` | `./silicon_sorted_results` | `str` | Output directory for `phy_export/`, `sorting_analyzer/`, `sorting_summary_table.tsv`, and `sorting_metadata.json`. |
| `--data-format` | `auto` | `str` | Format: `auto`, `spikeglx`, `openephys`, `intan_rhd`, `intan_rhs`, `plexon`, `plexon2`, `neuralynx`, `binary`, `binary_folder`. |
| `--n-channels` | `None` | `int` | Channel count (required only when `--data-format binary`). |
| `--sampling-frequency` | `None` | `float` | Sampling rate in Hz (required only when `--data-format binary`). |
| `--stream-id` | `None` | `str` | Stream identifier for multi-stream recordings (e.g., Intan `'0'`, SpikeGLX `'imec0.ap'`). |
| `--binary-dtype` | `int16` | `str` | Sample dtype for raw binary files (`int16`, `uint16`, `float32`, etc.). |
| `--gain-to-uv` | `None` | `float` | Microvolt scaling factor for raw binary files (automatically sets `offset_to_uV=0.0` so `template_metrics` run in $\mu\text{V}$). |
| `--start-sec` / `--end-sec` | `None` | `float` | Optional sub-range time slice (seconds) via `rec.frame_slice(...)`. |
| `--n-jobs` | `1` | `int` | Parallel worker count for `si.set_global_job_kwargs` (`-1` uses all CPU cores). |
| `--chunk-duration` | `1s` | `str` | Chunk size for SpikeInterface parallel execution. |
| `--probe-type` | `linear` | `linear`, `staggered` | Built-in 2D silicon probe contact geometry. |
| `--probe-pitch` | `20.0` | `float` | Vertical inter-contact spacing ($\mu\text{m}$). |
| `--probe-file` | `None` | `str` | Optional custom ProbeInterface `.json` or `.prb` probe file (overrides `--probe-type`). |

#### Preprocessing & Sorter Parameters
| Flag | Default | Choices / Type | Description |
| :--- | :--- | :--- | :--- |
| `--freq-min` / `--freq-max` | `300.0` / `6000.0` | `float` | Bandpass filter cutoffs (Hz) for `si.bandpass_filter`. |
| `--notch-freq` / `--notch-q` | `None` / `30.0` | `float` | Optional line-noise notch filter (e.g., `50` or `60` Hz) via `si.notch_filter`. |
| `--apply-phase-shift` | `False` | flag | Apply `si.phase_shift` ADC inter-sample skew correction when `inter_sample_shift` is present. |
| `--skip-bad-channel-detection` | `False` | flag | Disable automatic `si.detect_bad_channels` screening. |
| `--remove-channels` | `None` | `str` | Comma-separated channel IDs or 0-based indices to drop before referencing. |
| `--car-mode` | `global` | `global`, `local`, `none` | Common referencing mode via `si.common_reference`. |
| `--car-operator` | `median` | `median`, `average` | Common referencing operator. |
| `--cache-preprocessed` | `False` | flag | Save preprocessed recording to `preprocessed_cache/` before sorting (recommended for multi-hour recordings). |
| `--sorter` | `kilosort4` | `kilosort4`, `mountainsort5`, `tridesclous2` | Spike sorting engine. |
| `--nblocks` | `1` | `int` | Kilosort 4 drift blocks (`1` = rigid drift, `5` = non-rigid drift). |
| `--ks4-th-universal` / `--ks4-th-learned` | `9.0` / `8.0` | `float` | Kilosort 4 universal and learned template detection thresholds. |
| `--ks4-batch-size` | `60000` | `int` | Kilosort 4 samples per batch. |
| `--ks4-dmin` / `--ks4-artifact-threshold` | `None` | `float` | Optional Kilosort 4 vertical template spacing ($\mu\text{m}$) and artifact clipping threshold. |
| `--ks4-templates-from-data` | `True` | `--ks4-templates-from-data` / `--no-ks4-templates-from-data` | Estimate Kilosort 4 universal templates from data (`True` on silicon probes). |
| `--ms5-scheme` | `2` | `1`, `2`, `3` | MountainSort 5 scheme (`1` all-events, `2` classifier training, `3` block drift). |
| `--detect-sign` | `-1` | `-1`, `0`, `1` | Spike detection polarity for MS5/TDC2 (`-1` negative troughs, `0` bidirectional negative + positive/inverted, `1` positive peaks). |
| `--detect-threshold` | `None` | `float` | Detection threshold in MAD sigmas (auto-resolves to `5.5` for MS5 and `5.0` for TDC2). |
| `--ms5-detect-time-radius-ms` | `0.5` | `float` | MountainSort 5 temporal deduplication radius (ms). |
| `--ms5-npca-per-channel` / `--ms5-npca-per-subdivision` | `3` / `10` | `int` | MountainSort 5 PCA dimensionality per channel and per IsoSplit subdivision. |
| `--ms5-scheme3-block-duration-sec` | `1800` | `int` | MountainSort 5 Scheme 3 block duration (seconds). |
| `--tdc2-peak-sign` | `None` | `neg`, `pos`, `both` | Explicit Tridesclous 2 peak polarity override (auto-mapped from `--detect-sign` if omitted). |
| `--tdc2-motion-correction` | `False` | flag | Enable Tridesclous 2 built-in DREDge motion correction (uses `rec_clean` + TDC2 internal preprocessing). |
| `--tdc2-motion-preset` | `dredge_fast` | `str` | Motion correction preset when `--tdc2-motion-correction` is enabled. |
| `--tdc2-n-peaks-per-channel` | `5000` | `int` | Tridesclous 2 maximum peaks sampled per channel for SVD/clustering. |
| `--tdc2-min-firing-rate` | `0.1` | `float` | Tridesclous 2 minimum unit firing rate (Hz). |

#### Post-Processing, Quality Curation & Phy Export
| Flag | Default | Choices / Type | Description |
| :--- | :--- | :--- | :--- |
| `--remove-duplicated-spikes` | `False` | flag | Run official `si.remove_duplicated_spikes` (`method="keep_first"`) after sorting. |
| `--duplicate-censored-ms` | `0.3` | `float` | Censored refractory window (ms) for `--remove-duplicated-spikes`. |
| `--max-spikes-per-unit` | `300` | `int` | Max sampled spikes per unit for `random_spikes` / waveforms / PCs. |
| `--qc-max-isi` / `--qc-max-amp-cutoff` | `0.5` / `0.1` | `float` | Auto-QC upper bounds for `good` single units. |
| `--qc-min-presence` / `--qc-min-snr` | `0.8` / `2.0` | `float` | Auto-QC lower bounds for `good` single units. |
| `--no-apply-auto-groups` | `False` | flag | Leave Phy `cluster_group.tsv` initialized as `unsorted` while preserving QC labels in `curation_report.csv` and `sorting_summary_table.tsv`. |
| `--no-copy-binary` | `False` | flag | Skip copying `recording.dat` into `phy_export/` (saves disk space on multi-hour recordings). |
| `--no-waveforms` | `False` | flag | Skip exporting `_phy_spikes_subset.*` raw waveform overlays. |

> **Note on Positive / Inverted Spikes**: Use **MountainSort 5 (`--detect-sign 0`)** or **Kilosort 4** when inverted/positive waveforms are expected. In SpikeInterface `0.105.4`, `tridesclous2`'s `MatchedFilteringPeakDetector` asserts a negative prototype peak (`prototype[nbefore] < 0`) and is best used with `--detect-sign -1`.

---

## 5. Continuous Microwire Tetrode Sorting (`sort_continuous_tetrode.py`)

Groups every 4 channels into an independent `shank_id` (`0..N/4-1`) separated by `--inter-tetrode-spacing` ($300\,\mu\text{m}$), enforces `nblocks=0`, `do_CAR=False`, and `templates_from_data=False` (`wTEMP.npz`) for Kilosort 4, and runs MountainSort 5 / Tridesclous 2 via `si.run_sorter_by_property(..., grouping_property="group")` so distinct tetrodes never cross-contaminate.

### Complete Execution Commands

```powershell
# Kilosort 4 (nblocks=0, wTEMP.npz universal templates)
python sort_continuous_tetrode.py `
  --data-path "E:\data\continuous_tetrode.plx" `
  --output-dir "E:\data\phy_cont_ks4" `
  --data-format plexon `
  --n-channels 64 `
  --probe-pitch 25.0 `
  --inter-tetrode-spacing 300.0 `
  --sorter kilosort4 `
  --sampling-frequency 40000.0

# MountainSort 5 (by tetrode group, bidirectional detection, cached preprocessing)
python sort_continuous_tetrode.py `
  --data-path "E:\data\continuous_tetrode.plx" `
  --output-dir "E:\data\phy_cont_ms5" `
  --data-format plexon `
  --sorter mountainsort5 `
  --ms5-scheme 1 `
  --detect-sign 0 `
  --cache-preprocessed

# Tridesclous 2 (by tetrode group, CPU SVD + Peeler)
python sort_continuous_tetrode.py `
  --data-path "E:\data\continuous_tetrode.plx" `
  --output-dir "E:\data\phy_cont_tdc2" `
  --data-format plexon `
  --sorter tridesclous2
```

### Complete Parameter Reference (`sort_continuous_tetrode.py`)

`sort_continuous_tetrode.py` shares the exact same Data Input/Runtime, Preprocessing (`--freq-min`/`--freq-max`, `--notch-freq`, `--apply-phase-shift`, `--skip-bad-channel-detection`, `--remove-channels`, `--car-mode`/`--car-operator`, `--cache-preprocessed`), Sorter (KS4/MS5/TDC2), and Post-Processing/QC/Phy Export flags listed in Section 4, with the following tetrode-specific geometry and defaults:

| Flag | Default | Choices / Type | Description |
| :--- | :--- | :--- | :--- |
| `--output-dir` | `./continuous_tetrode_results` | `str` | Output directory for `phy_export/`, `sorting_analyzer/`, `sorting_summary_table.tsv`, and `sorting_metadata.json`. |
| `--n-channels` | `None` | `int` | Total channels (must be divisible by 4 unless `--probe-file` is given; required if `--data-format binary`). |
| `--probe-pitch` | `25.0` | `float` | Intra-tetrode contact pitch ($\mu\text{m}$). |
| `--inter-tetrode-spacing` | `300.0` | `float` | Spatial separation between distinct tetrode shanks ($\mu\text{m}$). |
| `--probe-file` | `None` | `str` | Optional custom ProbeInterface `.json` or `.prb` file overriding default 4-wire tetrode layout. |
| `--ms5-scheme` | `1` | `1`, `2`, `3` | MountainSort 5 scheme (`1` exact un-subsampled clustering recommended for tetrodes, `2` classifier, `3` block drift). |
| `--ks4-templates-from-data` | `False` | `--ks4-templates-from-data` / `--no-ks4-templates-from-data` | Estimate Kilosort 4 templates from data (`False` uses built-in `wTEMP.npz` universal templates to avoid 2D convolution crashes across discrete tetrode gaps). |
| `--tdc2-peak-sign` | `None` | `neg`, `pos`, `both` | Explicit Tridesclous 2 peak polarity override (auto-mapped from `--detect-sign` if omitted). |
| `--tdc2-n-peaks-per-channel` | `5000` | `int` | Tridesclous 2 maximum peaks sampled per channel for clustering. |
| `--tdc2-min-firing-rate` | `0.1` | `float` | Tridesclous 2 minimum unit firing rate (Hz). |

> **Phy Shank Column (`sh`) & 0-Based Cluster IDs**: `sort_continuous_tetrode.py` and `sort_silicon_probe.py` align `cluster_group.tsv` strictly to Phy's 0-based `cluster_id` (`0..K-1` via `cluster_si_unit_ids.tsv`), export `channel_shanks.npy`, compute `template_similarity` + `template_metrics` + `correlograms`, set portable relative `dat_path` when `copy_binary=True`, and validate the exported directory with `phylib.io.model.load_model`. Note: Phy sorts `ch` lexicographically as strings (`'60' < '7'`); sort by `depth` for numerical electrode order.

---

## 6. Online Tetrode Snippet Sorting (4 Pipeline Variants)

### 6.1 Core Biophysical Safeguards
1. **Plan A Temporal Window Union (`--tolerance-samples`, default `6` ticks = $150\,\mu\text{s}$ @ 40 kHz)**: Merges asynchronous hardware triggers across the 4 wires of each tetrode without dropping single-wire threshold crossings (100% spike retention).
2. **Pre-Trigger Baseline Zeroing (`--subtract-baseline`, default `True`)**: Removes slow DC drift using the pre-trigger resting window (`0..PreThr`).
3. **Zero-Whitening Guard**: Exports identity `whitening_mat.npy` / `whitening_mat_inv.npy` (no pseudo-whitening across discrete snippets).
4. **Optional Intra-Tetrode CAR/CMR (`--apply-car`, default `False`)**: Disabled by default to avoid attenuating genuine multi-wire spike amplitudes.

---

### 6.2 `sort_tetrode_snippets_ms5_aligned.py` (Recommended Default)

Eliminates hardware trigger-clock trough jitter via 5x `CubicSpline` sub-sample alignment (with `taper` boundary decay), runs official MountainSort 5 Scheme 1 or Scheme 3 block drift tracking (with configurable `--scheme3-memory-blocks` and `--large-cluster-classifier {knn,ms5}`), and exports through official recordingless sparse `SortingAnalyzer` (all 9 extensions) + `export_to_phy`.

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
<summary><strong>All 33 CLI Parameters for <code>sort_tetrode_snippets_ms5_aligned.py</code></strong></summary>

| Flag | Default | Description |
| :--- | :--- | :--- |
| `--data-path` | Required | Path to Plexon `.plx` snippet file. |
| `--output-dir` | `./tetrode_ms5_aligned_results` | Output Phy directory. |
| `--n-channels` | `64` | Total channels (multiple of 4). |
| `--tetrodes` | `None` | Optional 1-indexed tetrode subset (e.g. `'1,2'` or `'1-4'`). |
| `--probe-pitch` | `25.0` | Nominal contact pitch in $\mu\text{m}$ for ProbeInterface/Phy layout. |
| `--npca-per-channel` | `3` | PCA components per wire ($3 \times 4 = 12\text{D}$ features per tetrode). |
| `--npca-per-subdivision` | `10` | PCA components per MountainSort 5 `isosplit6` subdivision. |
| `--detect-threshold-sigma` | `0.0` | MAD noise multiple gating active spikes (`>0` routes sub-threshold to per-tetrode Noise). |
| `--min-amplitude-uv` | `None` | Explicit minimum peak-to-peak $\mu\text{V}$ threshold (overrides `--detect-threshold-sigma`). |
| `--detect-sign` | `-1` | Spike detection polarity (`-1` negative trough, `1` positive peak). |
| `--waveform-samples-per-cluster` | `500` | Waveforms sampled per cluster for `SortingAnalyzer`/Phy (`<=0` exports 100%). |
| `--all-waveforms` | `False` | Export 100% of waveforms into `_phy_spikes_subset` without subsampling. |
| `--align-target-sample` | `None` | Aligned trough sample index (default: auto `PreThr + 1`, i.e. `17` on 56-pt PLX). |
| `--align-search-left` | `4` | Samples left of `PreThr` searched for primary trough. |
| `--align-search-right` | `8` | Samples right of `PreThr` searched for primary trough (avoids late burst spikes). |
| `--align-oversample` | `5` | `CubicSpline` sub-sample oversampling factor (`5` = 0.2 sample resolution). |
| `--edge-pad-mode` | `taper` | Boundary fill mode when shifting endpoints: `taper`, `edge`, `roll`, `zero`. |
| `--max-template-shift` | `6` | Maximum Stage-2 MS5 template/peak shift in samples. |
| `--skip-alignment` | `False` | Disable both Stage-1 spline alignment and Stage-2 MS5 template alignment. |
| `--skip-stage1-alignment` | `False` | Skip Stage-1 spline alignment while keeping Stage-2 MS5 alignment. |
| `--save-full-waveforms` | `False` | Also save 100% waveforms in $\mu\text{V}$ to `raw_waveforms.npy`. |
| `--apply-auto-groups` / `--no-apply-auto-groups` | `True` | Write automated `good`/`mua`/`noise` groups to `cluster_group.tsv`. |
| `--subtract-baseline` / `--no-subtract-baseline` | `True` | Zero per-waveform pre-trigger baseline median (`0..PreThr`). |
| `--recording-duration-sec` | `None` | Explicit recording duration in seconds if absent from file streams. |
| `--tolerance-samples` | `6` | Plan A temporal window in ticks merging 4-wire triggers (100% retention). |
| `--apply-car` / `--no-apply-car` | `False` | Apply optional intra-tetrode 4-wire CAR/CMR via SpikeInterface. |
| `--car-operator` | `median` | CAR/CMR operator when `--apply-car` is enabled (`median`, `average`). |
| `--online-car-groups` | `None` | Declare 1-indexed online CAR channel groups used prior to snippet capture (e.g. `'1-32;33-64'`). |
| `--block-duration-sec` | `1800.0` | MS5 Scheme 3 drift-tracking block length in seconds (`0` -> single-block Scheme 1/2). |
| `--classifier-max-snippets` | `200` | Max prototype snippets per unit fed to official MS5 `SnippetClassifier`. |
| `--scheme3-memory-blocks` | `1` | Blocks to retain last-seen unit prototypes in Scheme 3 (`1` strict official; `>1` bounded persistence; `0` unlimited). |
| `--large-cluster-classifier` | `knn` | Classifier extending `isosplit6` labels above `--max-cluster-samples` (`knn` or `ms5`). |
| `--normalize-wires` / `--no-normalize-wires` | `True` | Divide each wire by its pre-trigger baseline MAD inside clustering feature space only (Phy stays $\mu\text{V}$). |
| `--max-cluster-samples` | `300000` | Max spikes clustered natively by `isosplit6` before large-cluster classifier extension. |
| `--max-threads` | `None` | Maximum BLAS/OpenMP/KNN threads. |
| `--random-seed` | `42` | Random seed for reproducible uniform waveform sampling. |

</details>

---

### 6.3 `sort_tetrode_snippets_ms5_scheme1.py` (Native MS5 Scheme 1)

```powershell
python sort_tetrode_snippets_ms5_scheme1.py `
  --data-path "E:\data\recording.plx" `
  --output-dir "E:\data\phy_ms5_scheme1" `
  --n-channels 64 `
  --tolerance-samples 6 `
  --max-threads 4
```

<details>
<summary><strong>All 21 CLI Parameters for <code>sort_tetrode_snippets_ms5_scheme1.py</code></strong></summary>

| Flag | Default | Description |
| :--- | :--- | :--- |
| `--data-path` | Required | Path to Plexon `.plx` file. |
| `--output-dir` | `./tetrode_sorted_results` | Output directory for sorted Phy results. |
| `--n-channels` | `64` | Number of recording channels (e.g. 64 for 16 tetrodes). |
| `--probe-pitch` | `25.0` | Electrode pitch in $\mu\text{m}$ for Phy 2D visualization layout. |
| `--npca-per-channel` | `3` | PCA components retained per wire ($3 \times 4 = 12$ total features). |
| `--npca-per-subdivision` | `10` | PCA components used in MS5 `isosplit6` subdivisions. |
| `--detect-threshold-sigma` | `0.0` | Baseline noise MAD multiple for amplitude pre-gating (`>0` -> Cluster 0 Noise). |
| `--min-amplitude-uv` | `None` | Explicit peak-to-peak $\mu\text{V}$ threshold (overrides `--detect-threshold-sigma`). |
| `--detect-sign` | `-1` | Spike detection polarity (`-1` negative, `1` positive). |
| `--waveform-samples-per-cluster` | `500` | Waveforms sampled per cluster (`0` or `-1` exports 100%). |
| `--all-waveforms` | `False` | Export 100% of recorded raw waveform snippets into `_phy_spikes_subset.*`. |
| `--skip-alignment` | `False` | Skip official MountainSort 5 template alignment step. |
| `--save-full-waveforms` | `False` | Export all 4-channel waveforms in $\mu\text{V}$ to `raw_waveforms.npy`. |
| `--apply-auto-groups` / `--no-apply-auto-groups` | `True` | Write automated `good`/`mua`/`noise` classifications to `cluster_group.tsv`. |
| `--subtract-baseline` / `--no-subtract-baseline` | `True` | Subtract per-waveform pre-trigger baseline mean (`0..15`). |
| `--recording-duration-sec` | `None` | Explicit total recording duration in seconds. |
| `--tolerance-samples` | `6` | Plan A tolerance window in sample ticks (~150 $\mu\text{s}$ at 40 kHz). |
| `--apply-car` / `--no-apply-car` | `False` | Apply optional 4-wire intra-tetrode SpikeInterface CAR/CMR. |
| `--car-operator` | `median` | SpikeInterface Common Reference operator (`median` or `average`). |
| `--max-cluster-samples` | `300000` | Max uniform spikes sent directly to `isosplit6` before 12D KNN extension. |
| `--max-threads` | `None` | Maximum BLAS/OpenMP threads per process. |
| `--random-seed` | `42` | Random seed for reproducible waveform subsampling. |

</details>

---

### 6.4 `sort_tetrode_snippets_waveclus3.py` (Wave_clus 3.0 + SPC)

Runs official MATLAB Wave_clus 3.0.3 (4-level Haar wavelet decomposition + KS/Lilliefors feature selection + compiled `cluster_64.exe` Superparamagnetic Clustering) per tetrode and exports Phy 2.1 + native `waveclus_native_outputs/`. Requires MATLAB on `PATH` (or `--matlab-exe`).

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
<summary><strong>All 42 CLI Parameters for <code>sort_tetrode_snippets_waveclus3.py</code></strong></summary>

| Flag | Default | Description |
| :--- | :--- | :--- |
| `--data-path` | Required | Path to Plexon `.plx` file. |
| `--output-dir` | `./phy_waveclus3_results` | Output directory for sorted Phy results. |
| `--n-channels` | `64` | Total recording channels (multiple of 4). |
| `--tetrodes` | `None` | Optional 1-indexed subset of tetrodes (e.g. `'1,2'` or `'1-4'`). |
| `--probe-pitch` | `25.0` | Electrode pitch in $\mu\text{m}$ for Phy visualization. |
| `--tolerance-samples` | `6` | Windowed union tolerance in samples (~150 $\mu\text{s}$ at 40 kHz). |
| `--subtract-baseline` / `--no-subtract-baseline` | `True` | Subtract pre-trigger baseline mean (first 16 points). |
| `--apply-car` / `--no-apply-car` | `False` | Apply 4-wire intra-tetrode CMR/CAR. |
| `--car-operator` | `median` | CAR operator when `--apply-car` is enabled (`median`, `average`). |
| `--detect-threshold-sigma` | `0.0` | Amplitude pre-gate in MAD baseline sigmas (`>0` -> Noise). |
| `--min-amplitude-uv` | `None` | Explicit peak-to-peak $\mu\text{V}$ threshold overriding `--detect-threshold-sigma`. |
| `--detect-sign` | `-1` | Spike detection polarity (`-1` negative, `1` positive). |
| `--npca-per-channel` | `3` | Per-wire PCA components for Phy `pc_features.npy`. |
| `--waveform-samples-per-cluster` | `500` | Raw waveforms per cluster sampled into Phy `WaveformView` (`<=0` exports all). |
| `--all-waveforms` | `False` | Export 100% of raw waveforms into `_phy_spikes_subset.*`. |
| `--save-full-waveforms` | `False` | Save 100% raw waveforms in $\mu\text{V}$ to `raw_waveforms.npy`. |
| `--apply-auto-groups` / `--no-apply-auto-groups` | `True` | Write automated `good`/`mua`/`noise` groups to `cluster_group.tsv`. |
| `--recording-duration-sec` | `None` | Explicit session duration in seconds. |
| `--max-threads` | `None` | Cap BLAS/OpenMP thread pool size. |
| `--random-seed` | `42` | Random seed forwarded to SPC and waveform subsampling. |
| `--waveclus-path` | `None` | Path to official `wave_clus` directory (auto-discovered if omitted). |
| `--matlab-exe` | `None` | Path to `matlab.exe` (auto-discovered if omitted). |
| `--matlab-workers` | `1` | Number of parallel isolated MATLAB Wave_clus workers (recommended: 2–4). |
| `--legacy-matlab-cli` | `False` | Use `-nosplash -nodesktop -wait -r` instead of `-batch` for MATLAB < R2019a. |
| `--features` | `wav` | Wave_clus feature representation (`wav` Haar wavelets or `pca`). |
| `--scales` | `4` | Wavelet decomposition levels (`par.scales`). |
| `--min-inputs` | `10` | Minimum selected KS/Lilliefors wavelet features (`par.min_inputs`). |
| `--max-inputs` | `0.75` | Max fraction (`<1`) or count (`>=1`) of candidate wavelet features (`par.max_inputs`). |
| `--mintemp` | `0.0` | Minimum SPC temperature (`par.mintemp`). |
| `--maxtemp` | `0.251` | Maximum SPC temperature (`par.maxtemp`). |
| `--tempstep` | `0.01` | SPC temperature step (`par.tempstep`). |
| `--sw-cycles` | `100` | Swendsen-Wang Monte Carlo cycles per SPC temperature (`par.SWCycles`). |
| `--k-near-neighb` | `11` | K nearest neighbors for SPC interaction graph (`par.KNearNeighb`). |
| `--min-clus` | `20` | Minimum SPC cluster size (`par.min_clus`). |
| `--c-ov` | `0.7` | SPC temperature inclusion overlap coefficient (`par.c_ov`). |
| `--elbow-min` | `0.4` | SPC paramagnetic-to-ferromagnetic elbow threshold (`par.elbow_min`). |
| `--max-spk` | `40000` | Max random spikes fed directly into `cluster_64.exe` before template matching. |
| `--template-sdnum` | `3.0` | Max SD radius for Wave_clus template matching (`par.template_sdnum`). |
| `--template-type` | `center` | Official Wave_clus template matcher (`center`, `nn`, `ml`, `mahal`). |
| `--force-feature` | `spk` | Wave_clus template matching feature space (`spk`, `wav`). |
| `--force-auto` / `--no-force-auto` | `True` | Automatically assign edge/unclustered spikes via template matching (`par.force_auto`). |
| `--max-matlab-spikes` | `500000` | Safety cap on spikes serialized per `.mat` for MATLAB. |
| `--make-waveclus-plots` / `--no-make-waveclus-plots` | `True` | Generate official Wave_clus `fig2print_*.png` temperature/ISI diagnostic figures. |
| `--save-waveclus-outputs` / `--no-save-waveclus-outputs` | `True` | Preserve native `times_*.mat`, `.dg_01`, `spc_log.txt`, and plots. |

</details>

---

### 6.5 `sort_tetrode_snippets.py` (Strict 4-Wire Intersection Baseline)

Original baseline pipeline matching 4-wire events via exact simultaneous timestamp intersection (`np.intersect1d`) + MountainSort 5 core clustering. Accepts the standard 17 flags (`--data-path`, `--output-dir`, `--n-channels`, `--probe-pitch`, `--npca-per-channel`, `--npca-per-subdivision`, `--detect-threshold-sigma`, `--min-amplitude-uv`, `--detect-sign`, `--waveform-samples-per-cluster`, `--all-waveforms`, `--skip-alignment`, `--save-full-waveforms`, `--apply-auto-groups`/`--no-apply-auto-groups`, `--subtract-baseline`/`--no-subtract-baseline`, `--recording-duration-sec`, `--max-threads`, `--random-seed`).

```powershell
python sort_tetrode_snippets.py `
  --data-path "E:\data\recording.plx" `
  --output-dir "E:\data\phy_baseline" `
  --n-channels 64
```

---

## 7. MClust 4.4 → Phy 2.1.0 Converter (`convert_mclust_to_phy.py`)

Converts directories produced by **MClust 4.4** (`RunClustBatch` KlustaKwik and/or MClust GUI manual curation) into a complete Phy 2.1.0 dataset using `probeinterface` + recordingless sparse `SortingAnalyzer` (all 9 extensions) + `export_to_phy`.

- **Mixed Per-Tetrode Auto Mode (`--mode auto`)**: If a tetrode has curated T-files (`.t64`, `.t32`, `.t`, `.raw64`, `.raw32`, or MUA `._t64`), they are loaded as `good`/`mua` with `L_Ratio` and `IsolationDistance` extracted from `*-CluQual.mat` into `cluster_l_ratio.tsv` and `cluster_isolation_distance.tsv`. Uncurated tetrodes automatically fall back to `FD/<stem>.KKmat.<k>` + `FD/<stem>.clu.<k>` (`unsorted`).
- **Headered & Headerless `.ntt` + `<2 ms` Sibling `.plx` Calibration**: Supports both standard 16,384-byte Neuralynx `.ntt` headers and headerless `Mat2NlxTT` (`FieldSelection=[1 1 0 0 1 0]`) files, automatically recovering exact per-channel $\mu\text{V}$ gains, sampling rate, and session duration from sibling `.plx` headers without scanning data blocks.

```powershell
python convert_mclust_to_phy.py `
  --input-dir "E:\1_56 test" `
  --output-dir "E:\1_56 test\phy_mclust_converted" `
  --mode auto `
  --overlap-policy duplicate
```

### Complete Parameter Reference (`convert_mclust_to_phy.py`)

| Flag | Default | Choices / Type | Description |
| :--- | :--- | :--- | :--- |
| `--input-dir` | Required | `str` | MClust 4.4 directory containing `.ntt`, `FD/*.clu`, and/or `.t64`/`.t` files. |
| `--output-dir` | Required | `str` | Destination Phy 2.1.0 output directory. |
| `--mode` | `auto` | `auto`, `curated`, `kkwik` | Per-tetrode ingestion mode (`auto` = curated T-files if present else `FD/*.clu`). |
| `--overlap-policy` | `duplicate` | `duplicate`, `smallest-wins`, `last-wins`, `first-wins` | Policy for spikes shared across multiple curated MClust T-files. |
| `--curated-only` | `False` | flag | Omit unassigned `.ntt` triggers on curated tetrodes instead of routing them to `noise`. |
| `--n-channels` | `None` | `int` | Total channel count (auto-inferred from `.ntt`/`.plx` if omitted). |
| `--tetrodes` | `None` | `str` | Optional 1-based tetrode subset, e.g. `'1,2'` or `'1-4'`. |
| `--ntt-stems` | `None` | `str` | Optional comma-separated `.ntt` stems, e.g. `'TETSPK01U,TETSPK05U'`. |
| `--plx-path` | `None` | `str` | Optional explicit sibling `.plx` path for header gain/fs/duration calibration. |
| `--no-plx-calibration` | `False` | flag | Disable sibling `.plx` header lookup (pure `.ntt` mode). |
| `--uv-per-bit` | `None` | `float` | Manual ADC-to-$\mu\text{V}$ multiplier overriding `.ntt`/`.plx` headers. |
| `--sampling-rate` | `None` | `float` | Sampling rate in Hz (auto from `.plx`/`.ntt` else `40000.0`). |
| `--recording-duration-sec` | `None` | `float` | Recording duration in seconds (auto from `.plx`/max `.ntt` timestamp). |
| `--no-subtract-baseline` | `False` | flag | Disable 5-sample pre-trigger baseline median subtraction on 32-pt waveforms. |
| `--t-match-tolerance-us` | `150.0` | `float` | Timestamp matching tolerance ($\mu\text{s}$) between `0.1 ms`-quantized T-files and `.ntt`. |
| `--npca-per-channel` | `3` | `int` | Number of PC components per tetrode wire. |
| `--waveform-samples-per-cluster` | `500` | `int` | Max waveforms per cluster for `SortingAnalyzer`. |
| `--all-waveforms` | `False` | flag | Export 100% of waveforms to Phy `_phy_spikes_subset.*`. |
| `--save-full-waveforms` | `False` | flag | Also save `raw_waveforms.npy` for Wave_clus `Alt+W` Haar wavelet plugin. |
| `--probe-pitch` | `25.0` | `float` | Intra-tetrode wire pitch ($\mu\text{m}$). |
| `--max-threads` | `None` | `int` | Cap BLAS/OpenMP/Numba worker threads. |
| `--random-seed` | `42` | `int` | Deterministic random seed. |

---

## 8. Utility & Diagnostic Tools

| Script | Command | Parameters & Purpose |
| :--- | :--- | :--- |
| **`install_phy_plugins.py`** | `python install_phy_plugins.py` | Deploys `invivo_tetrode_plugins.py` → `~/.phy/plugins/`, `bin/klustakwik.exe` → `~/.phy/klustakwik.exe`, and `wave_clus/SPC/cluster_64.exe` → `~/.phy/bin/cluster_64.exe`; runs subprocess smoke checks on both C++ binaries and writes `~/.phy/phy_config.py`. |
| **`launch_phy.py`** | `python launch_phy.py "path/to/params.py" --n-spikes-waveforms 5000` | Bypasses Windows WDAC/Device Guard `.exe` blocks, applies Traitlets 5.x `LazyConfigValue` hotfix, and sets `--n-spikes-waveforms` (default `5000`). Supports Phy CLI passthrough (`--clear-state`, `--clear-cache`). |
| **`cache_phy_waveforms.py`** | `python cache_phy_waveforms.py --result-dir "path/to/output"` | Pre-computes `_phy_spikes_subset.*.npy` from an existing `sorting_analyzer/` + `phy_export/` directory (`--result-dir`, required) to eliminate Phy disk-seek lag. |
| **`check_plx_duration.py`** | `python check_plx_duration.py "path/to/file.plx"` | Positional `plx_path`: inspects Plexon `.plx` clock rate, total spikes, hardware Stop event, and continuous LFP stream duration. |

---

## 9. Phy 2.1 Interactive Curation & 9 Full-Parameter Plugin Engines (`invivo_tetrode_plugins.py`)

All 9 re-clustering shortcuts support **single-cluster** and **multi-cluster joint** re-clustering across both tetrodes and sparse silicon probes. Triggering any shortcut opens a scrollable native **PyQt5 parameter dialog** featuring a master **`Use All Defaults`** checkbox and **`Reset Defaults`** button (checked by default—press `Enter` to run official defaults immediately, or uncheck individual **`[Default]`** boxes to customize any subset of parameters with per-session memory).

| Shortcut | Engine | All Customizable Parameters (with Defaults) |
| :--- | :--- | :--- |
| **`Alt + K`** | **KlustaKwik Auto BIC** (`MaskedKlustaKwik` C++) | `min_clusters=2`, `max_clusters=12`, `max_possible_clusters=20`, `n_starts=1`, `penalty_k=0.0`, `penalty_k_log_n=1.0`, `split_first=20`, `split_every=40`, `full_step_every=20`, `max_iter=10000`, `changed_thresh=0.05`, `subset=1`, `random_seed=42`, `timeout_sec=300` |
| **`Alt + T`** | **KlustaKwik Custom K** (*Nat Neurosci* 2026) | Same 14 parameters as `Alt+K` with `min_clusters=20`, `max_clusters=20`, `max_possible_clusters=20` |
| **`Alt + W`** | **Wave_clus 3.0 SPC** (`cluster_64.exe` + `find_temp` + `force_membership_wc`) | 21 parameters: `features='auto'` (`auto`/`pca`/`wav`), `mintemp=0.0`, `maxtemp=0.251`, `tempstep=0.01`, `SWCycles=100`, `KNearNeighb=11`, `min_clus=20`, `c_ov=0.7`, `elbow_min=0.4`, `max_spk=15000`, `permut='y'`, `randomseed=0`, `force_auto=True`, `template_type='center'` (`center`/`nn`/`mahal`/`ml`), `template_sdnum=3.0`, `template_k=10`, `template_k_min=10`, `scales=4`, `min_inputs=10`, `max_inputs=0.75`, `timeout_sec=300` |
| **`Alt + Q`** | **Standardized K-Means** | `n_clusters=2`, `init='k-means++'`, `n_init=10`, `max_iter=300`, `tol=0.0001`, `standardize=True`, `random_state=42` |
| **`U`** | **UMAP + HDBSCAN** | `n_neighbors=15`, `min_dist=0.1`, `n_components=2`, `umap_metric='euclidean'`, `min_cluster_size=0`, `min_samples=0`, `cluster_selection_epsilon=0.0`, `cluster_selection_method='eom'`, `max_output_clusters=3`, `max_umap_samples=50000`, `random_state=42` |
| **`I`** | **Refractory Peeler** | `refr_ms=1.5`, `distance_metric='euclidean'` (`euclidean`/`mahalanobis`), `centroid_method='median'` (`median`/`mean`) |
| **`X`** | **Mahalanobis Outlier Stripper** | `percentile_threshold=99.0`, `estimator='auto'` (`auto`/`mcd`/`ledoit_wolf`/`empirical`), `support_fraction=0.0`, `use_chi2_floor=True`, `random_state=42` |
| **`B`** | **Bayesian BIC-GMM** | `max_components=2` (`2..12`), `delta_bic_threshold=-10.0`, `covariance_type='full'`, `reg_covar=0.001`, `n_init=1`, `max_iter=100`, `min_cluster_fraction=0.05`, `min_cluster_spikes=5`, `random_state=42` |
| **`Y`** | **MS5 ISO-SPLIT 6** | `mode='subdivision'` (`subdivision`/`direct`), `npca_per_subdivision=3`, `max_output_clusters=3`, `max_isosplit_samples=300000` |
| **`Ctrl + Z`** | **Atomic Undo** | Instant atomic rollback of any split/merge via `controller.supervisor.actions`. |

**Dynamic `ClusterView` Columns (`InVivoTetrodeMetricsPlugin`)**: `isi_viol` ($< 1.5\,\text{ms}$), `fr` (Hz), `t2p_ms` (trough-to-peak ms), `burst_idx` ($\text{mean}(\text{ACG}_{3\text{–}5\,\text{ms}}) / \text{mean}(\text{ACG}_{200\text{–}300\,\text{ms}})$), `cell_type` (`Pyr` / `Int` / `SUA` / `MUA`).

---

## 10. Output Directory Structure & File Specifications

```text
output_phy_dir/
├── spike_times.npy                   # (N,) Integer spike sample indices
├── spike_clusters.npy                # (N,) Cluster IDs (0..K-1)
├── spike_templates.npy               # (N,) Template IDs
├── templates.npy                     # (K, T, C) Mean waveform templates (uV)
├── amplitudes.npy                    # (N, 1) Physical peak-to-peak uV (aligned/mclust) or template scale
├── whitening_mat.npy                 # (C, C) Identity matrix for discrete snippets
├── pc_features.npy                   # (N, n_pca, 4) Per-wire PCA features
├── pc_feature_ind.npy                # (K, 4) Channel indices per template
├── channel_map.npy / channel_positions.npy / channel_shanks.npy
├── params.py                         # Phy entry configuration
├── cluster_group.tsv                 # good / mua / noise / unsorted
├── cluster_l_ratio.tsv               # [convert_mclust_to_phy] MClust CluSep L_Ratio
├── cluster_isolation_distance.tsv    # [convert_mclust_to_phy] MClust IsolationDistance
├── _phy_spikes_subset.*.npy          # Pre-cached waveform clouds for WaveformView
├── spikeinterface_analyzer/          # Persistent SortingAnalyzer (all 9 extensions)
├── spikeinterface_sorting/           # Native SpikeInterface NumpySorting
└── sorting_metadata.json / conversion_metadata.json
```

---

## 11. Quality Control Metrics & Curation Thresholds

- **ISI Violation Rate** ($\text{ISI} < 1.5\,\text{ms}$): $< 1.5\%$ (`< 0.5` in SpikeInterface `isi_violation` ratio for continuous pipelines)
- **Signal-to-Noise Ratio (SNR)**: $> 2.5$ (snippets) / $> 2.0$ (continuous)
- **Amplitude Cutoff** (continuous): $< 0.1$
- **Presence Ratio** (continuous): $> 0.8$

---

## 12. Citation, Contributing (GitHub PRs) & Troubleshooting

### BibTeX Citations
- **SpikeInterface**: Buccino et al., *eLife* 9:e61834 (2020)
- **MountainSort 5**: Chung, Magland et al., *Neuron* 95(6):1381–1394 (2017)
- **Kilosort 4**: Pachitariu et al., *Nature Methods* (2024)
- **Wave_clus 3**: Chaure, Rey & Quian Quiroga, *J. Neurophysiol.* 120(4):1859–1871 (2018)
- **Phy**: Rossant et al., *Nature Neuroscience* 19(4):634–641 (2016)

### Contributing & Dependency Updates
See [`CONTRIBUTING.md`](CONTRIBUTING.md) and [`.github/PULL_REQUEST_TEMPLATE.md`](.github/PULL_REQUEST_TEMPLATE.md) for the GitHub Pull Request workflow when upgrading `spikeinterface`, `numpy`, `zarr`, `kilosort`, or `phylib`.

### Common Troubleshooting
1. **Phy `PermissionError: [WinError 32]` on Windows**: Close any lingering Python/Phy process locking `.npy` memmaps and launch via `python launch_phy.py "path/to/params.py"`.
2. **Shortcuts (`G`/`M`/`N`/`W`) not working in Phy**: Switch Windows IME to English (`ENG`), turn off `Caps Lock`, and click inside `ClusterView`.
3. **`tridesclous2` on NumPy 1.x / Zarr 3.x**: Handled automatically by `_si_numpy1_from_samples_compat()` and `save_array=False` in `sort_silicon_probe.py` and `sort_continuous_tetrode.py`.
