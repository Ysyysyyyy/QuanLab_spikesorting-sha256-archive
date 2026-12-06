# ADR 0001: Four-Layer Decoupled Architecture

- **Status**: Accepted (2026-12-06)
- **Context**: A single-script layout cannot serve both zero-ops lab adoption and long-term computational neuroscience / BCI database workflows.
- **Decision**: Separate (1) Disk/NAS standard files + `run_manifest.json`, (2) pure Python `src/neuroflow_ephys/` package with Pydantic v2 configs, (3) optional SQLModel SQLite / DataJoint MySQL 8.0 metadata catalog, and (4) downstream NWB / Pynapple / BCI modeling repos.
- **Consequences**: Core sorting runs without Docker or a DB server; `catalog rebuild` can reconstruct the SQLite index from disk manifests at any time.
