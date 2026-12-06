"""Extension protocols for future NWB, Pynapple, and BCI feature exporters (v2.1+)."""

from __future__ import annotations

from pathlib import Path
from typing import Protocol

from ..core.manifest import RunManifest


class DownstreamExporter(Protocol):
    """Protocol implemented by downstream exporters (NWB, Pynapple, BCI feature tensors)."""

    def export(self, manifest: RunManifest, output_path: Path) -> Path: ...


def export_nwb_placeholder(manifest: RunManifest, output_path: Path) -> Path:
    """Placeholder hook marking the NWB/Pynapple integration boundary for v2.1."""
    raise NotImplementedError(
        f"NWB export for run '{manifest.run_id}' -> '{output_path}' is reserved for the v2.1 [nwb] module."
    )
