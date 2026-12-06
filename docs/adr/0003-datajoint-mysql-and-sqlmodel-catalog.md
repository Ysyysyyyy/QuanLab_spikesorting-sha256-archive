# ADR 0003: SQLModel Local Catalog + DataJoint Elements on MySQL 8.0

- **Status**: Accepted (2026-12-06)
- **Context**: DataJoint `element-array-ephys` pins `spikeinterface @ git+main` in `setup.py` (breaking pinned releases), and DataJoint Elements are most mature on `datajoint/mysql:8.0`.
- **Decision**: Use official `sqlmodel` (SQLAlchemy 2 + Pydantic v2) for a zero-ops 10-table local SQLite catalog, and use official `element-lab`, `element-animal`, `element-session` + declarative `dj_pipeline.py` tables on `datajoint/mysql:8.0` via `docker/docker-compose.yml` (avoiding `pip install element-array-ephys`).
- **Consequences**: Lab members need zero Docker setup; multi-user/long-term DataJoint deployments remain 100% Elements-compatible.
