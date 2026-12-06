# Repository Engineering Guide (`AGENTS.md`)

This file is the **single canonical source of truth** for human contributors and AI coding agents (Codex, Claude Code, Antigravity, Gemini CLI, etc.).

## 1. Architecture Overview (`neuroflow_ephys` v2.0.0)

`neuroflow_ephys` implements a 4-layer decoupled architecture designed for long-term computational neuroscience / BCI portability and zero-ops lab adoption:

1. **Storage & Standard Formats (Disk / NAS / S3)**:
   - Raw data (`EPHYS_DATA_ROOT`, read-only) and canonical outputs (`EPHYS_OUTPUT_ROOT`) are referenced exclusively via **relative paths** resolved by `neuroflow_ephys.core.paths.PathResolver`.
   - Heavy intermediates (`preprocessed_cache/`, `sorter_*_work/`) are routed to `EPHYS_SCRATCH_ROOT` (local NVMe SSD) when configured so SMB NAS shares are never hammered by random memmap I/O.
2. **Core Python Package (`src/neuroflow_ephys/`)**:
   - `config/`: Strict Pydantic v2 models (`extra="forbid"`) + deterministic `param_hash()` + YAML loader + JSON Schema export.
   - `io/`, `probes/`, `preprocess/`: Official SpikeInterface & ProbeInterface wrappers (`phase_shift`, `detect_and_remove_artifacts`, `highpass`/`bandpass`, `notch_filter`, `detect_bad_channels` with `max_bad_channel_fraction` circuit breaker, `cmr`/`car`/`destripe`).
   - `sort/`: Official continuous engines (`kilosort4`, `mountainsort5`, `tridesclous2`, `spykingcircus2`, `lupin`) + Strangler-Fig thin adapters (`adapters.py`) wrapping the **protected legacy engines** under `src/neuroflow_ephys/engines/`.
   - `postprocess/` & `export/`: Official `SortingAnalyzer` (`l1` default similarity, `amplitude_scalings`, `template_metrics`, `correlograms`, `quality_metrics`), optional `remove_redundant_units`, Phy 2.1 export with 0-based `cluster_group.tsv` alignment, `channel_shanks.npy`, and `phylib.io.model.load_model` verification.
3. **Relational Metadata & Lineage (`catalog/`)**:
   - Default zero-ops **SQLModel** SQLite catalog (`EPHYS_CATALOG_DB`, 10 tables modeled on DataJoint Elements) with `sync_phy_curation()` and `rebuild_from_root()` (rebuilds the entire DB from `run_manifest.json` files on disk).
   - Optional **DataJoint + Elements** (`catalog/dj_pipeline.py`) targeting `docker/docker-compose.yml` (`datajoint/mysql:8.0`).
4. **Thin Wrappers & Plugins**:
   - `scripts/`: Backward-compatible CLI entrypoints (`sort_continuous_tetrode.py`, `sort_silicon_probe.py`, snippet & MClust wrappers, Phy helpers).
   - `plugins/invivo_tetrode_plugins.py`: Single-file Phy 2.1 plugin suite deployed to `~/.phy/plugins/`.

## 2. Non-Negotiable Invariants

- **Official-Native APIs First**: Always use official `spikeinterface`, `probeinterface`, `phylib`, `pydantic`, `sqlmodel`, and `datajoint` APIs. Inspect installed signatures before editing.
- **Biophysical Integrity**:
  - Keep Phy exports in physical $\mu\text{V}$ (`read_binary` MUST pass `offset_to_uV=0.0` alongside `gain_to_uV`).
  - Never apply pseudo-whitening across discrete snippet segments.
  - Enforce `nblocks=0` and `do_CAR=False` for Kilosort 4 on microwire tetrodes when preprocessing already ran CMR.
  - Align `cluster_group.tsv` to Phy's 0-based `cluster_id` via `cluster_si_unit_ids.tsv`.
  - Always close `phylib.io.model.load_model` handles in `finally:` (`model.close()`) to prevent Windows memmap locks.
- **Protected Legacy Kernels**: Do **NOT** modify `src/neuroflow_ephys/engines/*.py` or `plugins/invivo_tetrode_plugins.py` unless explicitly requested for those files; they are regression-protected by SHA-256 baselines.
- **Portable Paths & Secrets**: Never commit `.env`, `*.sqlite`, `*.db`, or raw recordings. Never store SQLite DBs on SMB network shares.

## 3. Verification Commands

```bash
# Editable install (inside target Python env)
python -m pip install -e . --no-deps --no-build-isolation

# CLI smoke check
nf-ephys --help

# Fast unit + catalog tests (runs in CI)
pytest -m "not slow"

# Full test suite including SpikeInterface E2E + phylib verification
pytest
```

## 4. Documentation Sync

When modifying CLI flags, recipes, or core behavior:
- Keep `README.md` (pure English) and `README_CN.md` (pure Chinese) synchronized.
- Update `CHANGELOG.md` and `docs/SCRIPT_ITERATION_HISTORY.md`.
- Record significant architectural decisions as concise ADRs in `docs/adr/`.
