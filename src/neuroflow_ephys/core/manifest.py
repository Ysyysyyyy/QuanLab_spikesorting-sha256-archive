"""Self-contained RunManifest & SortingResult contracts for catalog sync and rebuilds."""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import Any

from pydantic import BaseModel, Field

from ..version import __version__


class RunManifest(BaseModel):
    """Canonical disk manifest (`run_manifest.json`) enabling full catalog rebuilds without data loss."""

    schema_version: str = "2.0"
    package_version: str = __version__
    git_commit: str | None = None
    run_id: str
    timestamp: str = Field(default_factory=lambda: datetime.now().isoformat())
    status: str = "completed"
    modality: str = "ephys"
    pipeline_kind: str = "continuous"

    # Experimental lineage metadata
    lab_name: str = "default_lab"
    experimenter: str = "default_user"
    project: str = "default_project"
    subject_id: str = "unknown_subject"
    species: str = "Mus musculus"
    session_id: str = "unknown_session"
    session_datetime: str | None = None
    insertion_label: str = "probe_0"
    brain_region: str = "unknown"

    # Portable paths (relative to EPHYS_DATA_ROOT / EPHYS_OUTPUT_ROOT when configured)
    raw_rel_path: str
    output_rel_path: str
    phy_rel_path: str | None = None
    analyzer_rel_path: str | None = None
    summary_rel_path: str | None = None
    cache_rel_path: str | None = None

    # Sorter & parameter provenance
    sorter: str
    sorter_version: str = "unknown"
    param_hash: str
    params: dict[str, Any] = Field(default_factory=dict)

    # Recording & output summary metrics
    data_format: str = "auto"
    sampling_frequency_hz: float = 0.0
    num_channels_raw: int = 0
    num_channels: int = 0
    bad_channels: list[str] = Field(default_factory=list)
    duration_sec: float = 0.0
    n_units: int = 0
    good_units: int = 0
    mua_units: int = 0
    noise_units: int = 0
    n_spikes: int = 0
    elapsed_sec: float = 0.0
    extra: dict[str, Any] = Field(default_factory=dict)

    def save(self, path: Path) -> Path:
        """Persist manifest JSON to disk."""
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(self.model_dump_json(indent=2), encoding="utf-8")
        return path

    @classmethod
    def load(cls, path: Path) -> "RunManifest":
        """Load and validate a `run_manifest.json` file."""
        return cls.model_validate_json(path.read_text(encoding="utf-8"))


class SortingResult(BaseModel):
    """In-memory return value from `run_recipe`."""

    run_id: str
    param_hash: str
    output_dir: Path
    phy_dir: Path | None = None
    analyzer_dir: Path | None = None
    manifest_path: Path
    cached_hit: bool = False
    manifest: RunManifest
