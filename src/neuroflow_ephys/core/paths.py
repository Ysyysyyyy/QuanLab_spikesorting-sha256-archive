"""Portable path resolution supporting NAS cold/hot tiering and `.env` overrides."""

from __future__ import annotations

import logging
import os
from dataclasses import dataclass
from pathlib import Path

_LOGGER = logging.getLogger("neuroflow_ephys.paths")


def _parse_dotenv(env_path: Path) -> dict[str, str]:
    """Parse key=value lines from a `.env` file without external dependencies."""
    parsed: dict[str, str] = {}
    if not env_path.is_file():
        return parsed
    for raw_line in env_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, val = line.split("=", 1)
        key = key.strip()
        val = val.strip().strip('"').strip("'")
        if key:
            parsed[key] = val
    return parsed


def _is_network_path(path: Path) -> bool:
    """Detect Windows UNC paths (`\\\\server\\share`) that are unsafe for SQLite locking."""
    raw = str(path)
    return raw.startswith("\\\\") or raw.startswith("//")


@dataclass(frozen=True)
class PathResolver:
    """Resolve portable relative paths against configured data, output, scratch, and catalog roots."""

    data_root: Path | None = None
    output_root: Path | None = None
    scratch_root: Path | None = None
    catalog_db: Path | None = None
    repo_root: Path | None = None

    @classmethod
    def find_repo_root(cls, start: Path | None = None) -> Path | None:
        """Walk upwards to find the repository root containing `pyproject.toml`."""
        cur = (start or Path(__file__)).resolve()
        if cur.is_file():
            cur = cur.parent
        for cand in (cur, *cur.parents):
            if (cand / "pyproject.toml").is_file():
                return cand
        return None

    @classmethod
    def from_env(cls, env_file: str | Path | None = None, cwd: Path | None = None) -> "PathResolver":
        """Build a PathResolver from OS environment variables with `.env` fallback."""
        repo = cls.find_repo_root()
        search_base = cwd or Path.cwd()
        dotenv_vals: dict[str, str] = {}
        for cand in [
            Path(env_file) if env_file else None,
            search_base / ".env",
            (repo / ".env") if repo else None,
        ]:
            if cand is not None and cand.is_file():
                dotenv_vals.update(_parse_dotenv(cand))
                break

        def _get(name: str) -> Path | None:
            raw = os.environ.get(name) or dotenv_vals.get(name)
            return Path(raw).expanduser().resolve() if raw else None

        catalog_db = _get("EPHYS_CATALOG_DB")
        if catalog_db is None:
            out_root = _get("EPHYS_OUTPUT_ROOT")
            if out_root is not None:
                catalog_db = out_root / "catalog.sqlite"
        if catalog_db is not None and _is_network_path(catalog_db):
            _LOGGER.warning(
                "EPHYS_CATALOG_DB points to a network/UNC path (%s). "
                "SQLite file locking over SMB is unreliable; store catalog.sqlite on local SSD.",
                catalog_db,
            )

        return cls(
            data_root=_get("EPHYS_DATA_ROOT"),
            output_root=_get("EPHYS_OUTPUT_ROOT"),
            scratch_root=_get("EPHYS_SCRATCH_ROOT"),
            catalog_db=catalog_db,
            repo_root=repo,
        )

    def resolve_data(self, raw_path: str | Path) -> Path:
        """Resolve a raw input path against `data_root` if relative."""
        p = Path(raw_path).expanduser()
        if not p.is_absolute() and self.data_root is not None:
            return (self.data_root / p).resolve()
        return p.resolve()

    def resolve_output(self, out_path: str | Path) -> Path:
        """Resolve an output directory against `output_root` if relative."""
        p = Path(out_path).expanduser()
        if not p.is_absolute() and self.output_root is not None:
            return (self.output_root / p).resolve()
        return p.resolve()

    def resolve_scratch(self, run_key: str, fallback_output_dir: Path) -> Path:
        """Return a fast local scratch directory for heavy intermediates when `EPHYS_SCRATCH_ROOT` is set."""
        if self.scratch_root is not None:
            return (self.scratch_root / run_key).resolve()
        return (fallback_output_dir / "_scratch").resolve()

    def to_relative_data(self, abs_path: Path) -> str:
        """Convert an input path to a POSIX relative path under `data_root` when possible."""
        resolved = abs_path.resolve()
        if self.data_root is not None:
            try:
                return resolved.relative_to(self.data_root.resolve()).as_posix()
            except ValueError:
                pass
        return resolved.as_posix()

    def to_relative_output(self, abs_path: Path) -> str:
        """Convert an output path to a POSIX relative path under `output_root` when possible."""
        resolved = abs_path.resolve()
        if self.output_root is not None:
            try:
                return resolved.relative_to(self.output_root.resolve()).as_posix()
            except ValueError:
                pass
        return resolved.as_posix()

    def find_third_party(self, rel_name: str) -> Path | None:
        """Locate bundled third-party asset (`wTEMP.npz`, `wave_clus`, `bin/klustakwik.exe`)."""
        repo = self.repo_root or self.find_repo_root()
        if repo is None:
            return None
        cand = repo / "third_party" / rel_name
        return cand if cand.exists() else None
