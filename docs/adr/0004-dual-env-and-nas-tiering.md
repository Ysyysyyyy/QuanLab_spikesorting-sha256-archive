# ADR 0004: Dual Isolated Environments & NAS Cold/Hot Tiering

- **Status**: Accepted (2026-12-06)
- **Context**: `spikeinterface>=0.105` targets `numpy>=2.0` and `zarr<3`, while `phy 2.1` / `PyQt5` is safest on `numpy<2`. Also, running `memmap` / `sorter_*_work` directly over SMB NAS shares causes severe latency and lock issues.
- **Decision**: Provide `env/env-core.yml` (NumPy 2 + SI 0.106 + `faiss-cpu`) and `env/env-phy.yml` (NumPy < 2 + Phy 2.1) for fresh workstations, and separate `EPHYS_DATA_ROOT` (NAS read-only), `EPHYS_OUTPUT_ROOT` (NAS archive), `EPHYS_SCRATCH_ROOT` (local NVMe SSD), and `EPHYS_CATALOG_DB` (local SSD only).
- **Consequences**: Clean cross-machine migration by editing `.env` only.
