# Changelog

All notable changes to the **In-Vivo Electrophysiology Suite (`neuroflow_ephys`)** are documented in this file.
For detailed engineering notes, mathematical proofs, and real-data benchmark logs, see [`docs/SCRIPT_ITERATION_HISTORY.md`](docs/SCRIPT_ITERATION_HISTORY.md).

## [2.0.0] - 2026-12-06

### Added
- **`neuroflow_ephys` Modular Package & `nf-ephys` CLI**: Refactored the suite into a `src/neuroflow_ephys/` PEP 621 package (`core/`, `config/`, `io/`, `probes/`, `preprocess/`, `sort/`, `postprocess/`, `export/`, `pipeline/`, `catalog/`, `engines/`) with `nf-ephys` subcommands (`run`, `schema`, `catalog`, `sort-continuous`, `sort-snippets`, `convert-mclust`, `install-plugins`) and standard `recipes/*.yaml` configurations (`PipelineConfig`).
- **4-Layer NAS-Portable Storage & Relational Catalog**:
  - Added `.env.example` and `core/paths.py` supporting `EPHYS_DATA_ROOT`, `EPHYS_OUTPUT_ROOT`, `EPHYS_SCRATCH_ROOT`, and `EPHYS_CATALOG_DB` with portable relative-path recording in `run_manifest.json`.
  - Added 10-table SQLModel SQLite `CatalogStore` (`Lab`, `Subject`, `Session`, `ProbeInsertion`, `Recording`, `ParamSet`, `PreprocessingRun`, `SortingRun`, `Curation`, `UnitMetric`) with `sync_phy_curation()` and `rebuild_from_root()`.
  - Added optional DataJoint + Elements (`element-lab`, `element-animal`, `element-session`, plus `ProbeInsertion`, `Recording`, `ParamSet`, `SortingRun` via `activate_pipeline()`) MySQL 8.0 integration (`catalog/dj_pipeline.py` and `docker/docker-compose.yml`).
- **Continuous Preprocessing, Sorter & Post-Processing Upgrades**:
  - Added `highpass`/`bandpass` selection, `destripe` (IBL spatial destriping), `detect_and_remove_artifacts` (`saturation`/`envelope` + `artifact_method_kwargs`), and `max_bad_channel_fraction` circuit breaker (`allow_high_bad_fraction`).
  - Added official `spykingcircus2` and `lupin` continuous sorters, `amplitude_scalings`, `l1` template similarity, and `remove_redundant_units` post-processing.
- **Agent-Agnostic Documentation & Split Envs**: Added `AGENTS.md`, `CLAUDE.md`, `docs/adr/0001..0004.md`, `env/env-core.yml`, `env/env-phy.yml`, and `tests/` (`pytest`).

### Changed
- Preserved all 5 legacy snippet/MClust engines (`src/neuroflow_ephys/engines/*.py`) and Phy plugin (`plugins/invivo_tetrode_plugins.py`) bit-for-bit via Strangler-Fig adapters and thin `scripts/` CLI wrappers.
- Retired manual `invivo_ephys_preprocessing.zip` bundling in favor of `pip install -e .` and GitHub Releases (`v1.0.0` and `v1.1.0` tags preserved).

## [1.1.0] - 2026-12-02

### Added
- **Official Continuous Pipeline CLI Expansion (`sort_continuous_tetrode.py` & `sort_silicon_probe.py`)**:
  - **Data Input & Runtime**: Added `--stream-id`, `--binary-dtype`, `--gain-to-uv` (with `offset_to_uV=0.0`), `--start-sec`, `--end-sec`, `--n-jobs`, `--chunk-duration` (`si.set_global_job_kwargs`), and `--probe-file` on `sort_continuous_tetrode.py`.
  - **Preprocessing**: Added `--freq-min`, `--freq-max`, `--notch-freq`, `--notch-q`, `--apply-phase-shift`, `--skip-bad-channel-detection`, `--remove-channels`, `--car-mode`, `--car-operator`, and `--cache-preprocessed`.
  - **Sorter Controls**: Exposed KS4 (`--ks4-th-universal`, `--ks4-th-learned`, `--ks4-batch-size`, `--ks4-dmin`, `--ks4-artifact-threshold`, `--ks4-templates-from-data`), MS5 (`--ms5-detect-time-radius-ms`, `--ms5-npca-per-channel`, `--ms5-npca-per-subdivision`, `--ms5-scheme3-block-duration-sec`), and unified TDC2 (`--tdc2-peak-sign` auto-mapped from `--detect-sign`, `--tdc2-n-peaks-per-channel`, `--tdc2-min-firing-rate`).
  - **Post-Processing, QC & Phy Export**: Added `template_similarity`, `template_metrics`, `correlograms`, `sorting_summary_table.tsv`, `--remove-duplicated-spikes`, `--duplicate-censored-ms`, `--max-spikes-per-unit`, `--qc-max-isi`, `--qc-max-amp-cutoff`, `--qc-min-presence`, `--qc-min-snr`, `--no-apply-auto-groups`, `--no-copy-binary`, `--no-waveforms`, portable `use_relative_path` in `params.py`, and automatic `phylib.io.model.load_model` verification.

### Fixed
- **0-Based Phy `cluster_group.tsv` Alignment**: Both continuous scripts now resolve `cluster_si_unit_ids.tsv` written by `export_to_phy` so `cluster_group.tsv` uses exact 0-based Phy `cluster_id`s (`0..K-1`) even when sorters emit 1-based or non-contiguous unit IDs.
- **Double-CAR & NumPy 1.x Guard for Kilosort 4**: Added `"do_CAR": False` to `sort_continuous_tetrode.py` KS4 parameters (preventing double common referencing after Stage 3) and wrapped `si.run_sorter("kilosort4", ...)` in `_si_numpy1_from_samples_compat()`.
- **Spike Bounds & Zero-Unit Safety**: Added `si.remove_excess_spikes(sorting, rec_pre)` and clean early return with `sorting_metadata.json` when 0 units are detected.

## [1.0.1] - 2026-12-02

### Added
- **Bidirectional Polarity (`--detect-sign`) & Threshold Controls**: Added `--detect-sign` (`-1`, `0` bidirectional including inverted waveforms, `1`), `--detect-threshold`, and `--tdc2-peak-sign` to `sort_continuous_tetrode.py`, and `--detect-sign` to `sort_silicon_probe.py`.
- **Official Phy `channel_shanks.npy` Export**: Both `sort_continuous_tetrode.py` and `sort_silicon_probe.py` now explicitly write `phy_export/channel_shanks.npy` after `export_to_phy` so Phy `ClusterView` displays `sh = 0..N-1` instead of `0`.

### Fixed
- Extended `_si_numpy1_from_samples_compat()` in both continuous pipelines to also guard `NpzSortingExtractor.write_sorting` (`np.argsort(..., stable=True)`) when running MountainSort 5 under SpikeInterface `0.105+` on NumPy `1.26.x`.

## [1.0.0] - 2026-12-02

### Added
- **GitHub Repository Standardization**: Added `pyproject.toml`, `LICENSE` (MIT + third-party GPL notices), `.gitignore`, `CONTRIBUTING.md`, `CHANGELOG.md`, `.github/PULL_REQUEST_TEMPLATE.md`, and `.github/workflows/ci.yml`.
- **Pure Bilingual Documentation**: Consolidated documentation into pure English [`README.md`](README.md) and pure Chinese [`README_CN.md`](README_CN.md) with 100% parameter-complete CLI references for all 12 scripts and all 9 Phy plugin engines.
- **Tridesclous 2 (`tridesclous2`) in `sort_silicon_probe.py`**: Added full CLI controls (`--ms5-scheme`, `--detect-threshold`, `--tdc2-peak-sign`, `--tdc2-motion-correction`, `--tdc2-motion-preset`, `--tdc2-n-peaks-per-channel`, `--tdc2-min-firing-rate`), `sorting_metadata.json` export, and NumPy 1.x / Zarr 3.x compatibility guards.
- **MClust 4.4 → Phy 2.1.0 Converter (`convert_mclust_to_phy.py`)**: Added official `probeinterface` + recordingless sparse `SortingAnalyzer` + `export_to_phy` pipeline supporting mixed per-tetrode `auto` ingestion (curated `.t64`/`.t` + `L_Ratio`/`IsolationDistance` and uncurated `FD/*.KKmat.*` + `FD/*.clu.*`), headered/headerless `.ntt`, and `<2 ms` sibling `.plx` gain calibration.
- **Pure Official Wave_clus 3.0 SPC Plugin (`Alt+W`) & Full-Parameter Qt5 Dialogs**: Added native `cluster_64.exe` integration and scrollable Qt5 parameter dialogs with master/per-row default checkboxes across all 9 Phy re-clustering engines in `invivo_tetrode_plugins.py`.

### Fixed
- Fixed missing `import shutil` in `sort_continuous_tetrode.py` (`wTEMP.npz` auto-cache fallback) and added `tridesclous2` NumPy 1.x / Zarr 3.x compatibility guards + `sorting_metadata.json` export.
- Cleaned unused imports and variables across `sort_silicon_probe.py`, `sort_continuous_tetrode.py`, `check_plx_duration.py`, `cache_phy_waveforms.py`, `sort_tetrode_snippets_ms5_scheme1.py`, and `sort_tetrode_snippets_waveclus3.py`.
- Added `--help` CLI handling to `check_plx_duration.py`, `install_phy_plugins.py`, and `launch_phy.py`.
