"""Build and attach ProbeInterface geometries for silicon probes and microwire tetrodes."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import spikeinterface.full as si
from probeinterface import Probe, generate_linear_probe, read_prb, read_probeinterface

from ..config.models import ProbeConfig


def _load_custom_probe(probe_file: str, kind: str, n_channels: int) -> Probe:
    p_obj = Path(probe_file)
    if not p_obj.exists():
        raise FileNotFoundError(f"Custom probe file not found: {probe_file}")
    p_str = str(p_obj)
    pg = read_prb(p_str) if p_str.lower().endswith(".prb") else read_probeinterface(p_str)
    probe = pg.probes[0]
    if kind == "tetrode" and probe.shank_ids is None and n_channels % 4 == 0:
        probe.set_shank_ids(np.arange(probe.get_contact_count(), dtype=np.int32) // 4)
    return probe


def build_probe(cfg: ProbeConfig, num_channels: int) -> Probe:
    """Build or load a ProbeInterface Probe matching `ProbeConfig`."""
    if cfg.probe_file:
        return _load_custom_probe(cfg.probe_file, cfg.kind, num_channels)

    if cfg.kind == "tetrode":
        if num_channels % 4 != 0:
            raise ValueError(f"Tetrode channel count must be divisible by 4, got {num_channels}.")
        n_tetrodes = num_channels // 4
        positions = []
        shank_ids = []
        pitch = float(cfg.probe_pitch)
        spacing = float(cfg.inter_tetrode_spacing)
        for t in range(n_tetrodes):
            y_base = t * spacing
            positions.extend([
                [0.0, y_base],
                [pitch, y_base],
                [0.0, y_base + pitch],
                [pitch, y_base + pitch],
            ])
            shank_ids.extend([t, t, t, t])
        probe = Probe(ndim=2)
        probe.set_contacts(
            positions=np.array(positions, dtype=np.float32),
            shapes="circle",
            shape_params={"radius": 5.0},
            shank_ids=np.array(shank_ids, dtype=np.int32),
        )
        probe.create_auto_shape(probe_type="rect")
        probe.set_device_channel_indices(np.arange(num_channels))
        return probe

    if cfg.probe_type == "linear":
        probe = generate_linear_probe(num_elec=num_channels, ypitch=float(cfg.probe_pitch))
    elif cfg.probe_type == "staggered":
        positions = []
        pitch = float(cfg.probe_pitch)
        for i in range(num_channels):
            col = i % 2
            row = i // 2
            positions.append([col * 32.0, row * pitch + (col * (pitch / 2.0))])
        probe = Probe(ndim=2)
        probe.set_contacts(positions=np.array(positions), shapes="circle", shape_params={"radius": 6.0})
    else:
        raise ValueError(f"Unknown silicon probe type: {cfg.probe_type}")

    probe.create_auto_shape(probe_type="rect")
    probe.set_device_channel_indices(np.arange(num_channels))
    return probe


def attach_probe(rec: si.BaseRecording, probe: Probe) -> si.BaseRecording:
    """Attach ProbeInterface geometry and synchronize `group` / `shank_id` channel properties."""
    res = rec.set_probe(probe)
    if res is not None:
        rec = res
    if probe.shank_ids is not None:
        rec.set_property("group", probe.shank_ids)
        rec.set_property("shank_id", probe.shank_ids)
    return rec
