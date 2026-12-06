# ADR 0002: Strangler-Fig Adapters for Protected Legacy Engines

- **Status**: Accepted (2026-12-06)
- **Context**: The 4 Plexon snippet scripts (9,701 lines) and `convert_mclust_to_phy.py` (1,965 lines) are battle-tested on multi-million-spike 3h+ recordings and have minimal future algorithmic churn compared to continuous wideband / BCI pipelines.
- **Decision**: Move them untouched into `src/neuroflow_ephys/engines/` and wrap them via `neuroflow_ephys.sort.adapters` + thin `scripts/` forwarders, emitting standard `run_manifest.json` files so they participate equally in YAML recipes and the catalog.
- **Consequences**: Zero numerical regression risk while gaining unified provenance and catalog registration.
