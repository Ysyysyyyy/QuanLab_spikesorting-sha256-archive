"""General-Purpose Plexon Tetrode Snippet Sorting Pipeline with Sub-Sample Alignment & Official SpikeInterface/MountainSort5 Architecture.

Author: Laboratory Computational Neuroscience & In-Vivo Electrophysiology Pipeline
Architecture:
1. Official Multi-Tetrode Geometry & Provenance (`probeinterface`):
   - Hard-partitioned 4-wire discrete tetrode bundle geometry (`Probe` + `ProbeGroup`, 25 um intra-tetrode pitch, 300 um inter-tetrode spacing).
   - No hardcoded brain-region or CAR-group assumptions: completely general-purpose for discrete tetrode snippet `.plx` recordings.
2. Exact Event Reconstruction & Physics Preservation:
   - Binary Plexon PLX header parsing + Neo `PlexonRawIO` snippet extraction (Version 100..108, exact Gain -> uV scaling).
   - Plan A Temporal Window Union (`--tolerance-samples`, default 6 ticks = 0.15 ms @ 40 kHz) preserving 100% of recorded events across all 4 wires.
   - Pre-trigger baseline zeroing (`--subtract-baseline`, default True) removing slow per-waveform DC drift prior to thresholding, spline alignment, and PCA.
   - Strict Zero-Whitening Guard & optional 4-wire CAR/CMR (`--apply-car`, default False): never constructs synthetic cross-wire covariance matrices from snippet-only data.
3. Two-Stage Physiological Alignment (Solving Unaligned Trough Drift):
   - Stage 1 (`align_tetrode_snippets_spline`): Vectorized 5x `scipy.interpolate.CubicSpline` sub-sample alignment on supra-threshold events within a causal physiological trough window around `PreThr`, shifting all 4 wires rigidly onto `--align-target-sample` (default auto `PreThr + 1`, clamped cleanly) and adjusting event timestamps to the physical trough sample while smoothly handling missing boundary points via `--edge-pad-mode` (`taper` default / `edge` / `roll` / `zero`).
   - Stage 2 (Official `mountainsort5.schemes.sorting_scheme1` / `sorting_scheme3` Block Drift Tracking): Official `compute_pca_features`, `isosplit6_subdivision_method`, `compute_templates`, clamped `align_templates`, boundary-safe snippet shifting (`shift_snippets_boundary_safe`, leaving Cluster 0 noise untouched), `determine_offsets_to_peak`, `offset_times`, official `SnippetClassifier` + `subsample_snippets` + `get_labels_to_reference_labels_mapping` (with configurable `--scheme3-memory-blocks`, default 1 = strict official previous-block-only), plus aligning final waveforms onto `target_sample` so sorted templates, waveforms, and spike timestamps remain locked together.
4. Multi-Hour (3h+, Multi-Million Spike) Bounded-RAM Scalability:
   - Disk-backed `np.lib.format.open_memmap` waveform and feature buffers (`_temp_tetrode_buffers/`).
   - Strided official PCA + selectable large-sample extension (`--large-cluster-classifier`: density-proportional 12D BLAS-KNN default or official MS5 `SnippetClassifier`) when block spikes exceed `--max-cluster-samples`.
5. Official `spikeinterface.core.SortingAnalyzer` & `export_to_phy` Output (Zero Scaling Distortion):
   - Recordingless sparse `SortingAnalyzer` (`ChannelSparsity` per tetrode) computing all 9 official extensions (`random_spikes`, `waveforms`, `templates`, `template_similarity`, `template_metrics`, `unit_locations`, `correlograms`, `isi_histograms`, `quality_metrics`), persisted via `binary_folder`.
   - `spikeinterface.exporters.export_to_phy` augmented with full 12D `pc_features.npy` + `pc_feature_ind.npy`, true physical uV `amplitudes.npy` (no artificial denominator scaling), identity `whitening_mat*.npy`, `channel_shanks.npy`, automated `cluster_group.tsv`, QC TSV/JSON reports, `alignment_diagnostics.tsv`, and isolated `phylib.io.model.load_model` verification prior to atomic publishing.
"""

from __future__ import annotations

import os
import sys

# Optional user-requested thread capping prior to BLAS/NumPy/Numba initialization
def _parse_early_max_threads(argv: list[str]) -> str | None:
    for idx, arg in enumerate(argv):
        if arg == "--max-threads" and idx + 1 < len(argv):
            return argv[idx + 1]
        if arg.startswith("--max-threads="):
            return arg.split("=", 1)[1]
    return None


_early_threads = _parse_early_max_threads(sys.argv[1:])
if _early_threads is not None:
    for _env_key in (
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "BLIS_NUM_THREADS",
    ):
        os.environ[_env_key] = _early_threads

import argparse
import csv
import gc
import json
import logging
import shutil
import struct
import subprocess
import tempfile
import time
from datetime import datetime
from pathlib import Path
from typing import Any

import neo
import numpy as np
import probeinterface as pi
from scipy.interpolate import CubicSpline
from sklearn import decomposition
from sklearn.neighbors import KNeighborsClassifier

try:
    from numba import njit

    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

from mountainsort5.core.SnippetClassifier import SnippetClassifier
from mountainsort5.core.pca_solver import deterministic_pca_solver
from mountainsort5.schemes.sorting_scheme1 import (
    align_templates,
    compute_pca_features,
    compute_templates,
    determine_offsets_to_peak,
    isosplit6_subdivision_method,
    offset_times,
)
from mountainsort5.schemes.sorting_scheme2 import (
    get_labels_to_reference_labels_mapping,
    subsample_snippets,
)

import spikeinterface.core as sc
import spikeinterface.exporters as se
import spikeinterface.metrics  # noqa: F401 - registers quality_metrics extension
import spikeinterface.postprocessing  # noqa: F401 - registers postprocessing extensions
from spikeinterface.core.sortinganalyzer import get_extension_class


logger = logging.getLogger("AlignedTetrodeSorter")


# =============================================================================
# Logging, Memory, & Windows Mmap Helpers
# =============================================================================
def setup_pipeline_logging(log_file: Path | None = None) -> None:
    """Configure console + optional UTF-8 file logging."""
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    stream_handler = logging.StreamHandler(sys.stdout)
    stream_handler.setFormatter(formatter)
    logger.addHandler(stream_handler)
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)


if sys.platform == "win32":
    try:
        import ctypes
        from ctypes import wintypes

        _kernel32 = ctypes.windll.kernel32
        _psapi = ctypes.windll.psapi
        _kernel32.GetCurrentProcess.restype = wintypes.HANDLE
        _psapi.EmptyWorkingSet.argtypes = [wintypes.HANDLE]
        _psapi.EmptyWorkingSet.restype = wintypes.BOOL
    except Exception:
        _kernel32 = None
        _psapi = None
else:
    _kernel32 = None
    _psapi = None


def trim_process_memory() -> None:
    """Release unreferenced objects and reclaim OS working set on Windows."""
    gc.collect()
    if _psapi is not None and _kernel32 is not None:
        try:
            _psapi.EmptyWorkingSet(_kernel32.GetCurrentProcess())
        except Exception:
            pass


def close_mmap_safely(arr: Any) -> None:
    """Flush and detach a NumPy memmap handle safely so Windows files can be moved or deleted."""
    if arr is None:
        return
    try:
        if hasattr(arr, "flush"):
            arr.flush()
    except Exception:
        pass
    mm = getattr(arr, "_mmap", None)
    if mm is not None:
        try:
            mm.close()
        except Exception:
            pass


def ensure_reader_memmap(reader: Any) -> None:
    """Ensure Neo PlexonRawIO internal file memmap is open."""
    if not hasattr(reader, "_memmap") or reader._memmap is None:
        reader._memmap = np.memmap(reader.filename, dtype="u1", offset=0, mode="r")


def release_reader_memmap(reader: Any) -> None:
    """Close Neo PlexonRawIO internal memmap to avoid retaining OS page cache across 3h files."""
    if hasattr(reader, "_memmap") and reader._memmap is not None:
        try:
            reader._memmap._mmap.close()
        except Exception:
            pass
        reader._memmap = None


# =============================================================================
# Geometry, PLX Parsing, & Plan A Multi-Wire Union Matching
# =============================================================================
def parse_tetrode_selection(spec: str | None, n_tetrodes: int) -> set[int]:
    """Parse optional 1-indexed tetrode selection string such as '1,2' or '1-4,8'."""
    if spec is None or not spec.strip():
        return set(range(1, n_tetrodes + 1))

    selected: set[int] = set()
    for token in spec.split(","):
        tok = token.strip()
        if not tok:
            continue
        if "-" in tok:
            start_s, end_s = tok.split("-", 1)
            start, end = int(start_s.strip()), int(end_s.strip())
            if start > end:
                raise ValueError(f"Invalid tetrode range '{tok}': start > end.")
            for idx in range(start, end + 1):
                if idx < 1 or idx > n_tetrodes:
                    raise ValueError(f"Tetrode index {idx} out of valid range [1, {n_tetrodes}].")
                selected.add(idx)
        else:
            idx = int(tok)
            if idx < 1 or idx > n_tetrodes:
                raise ValueError(f"Tetrode index {idx} out of valid range [1, {n_tetrodes}].")
            selected.add(idx)

    if not selected:
        raise ValueError(f"Tetrode selection '{spec}' matched 0 tetrodes.")
    return selected


def parse_online_car_groups(spec: str | None, n_channels: int) -> tuple[list[list[int]], dict[int, int]]:
    """Parse semicolon-separated 1-indexed online CAR channel groups (e.g. '1-32;33-64').

    Returns `(groups_list, chan_to_group_id)` using strictly generic 1-indexed group IDs.
    """
    if spec is None or not spec.strip():
        return [], {}
    groups: list[list[int]] = []
    chan_to_group: dict[int, int] = {}
    for raw_grp in spec.split(";"):
        raw_grp = raw_grp.strip()
        if not raw_grp:
            continue
        grp_chans: list[int] = []
        for token in raw_grp.split(","):
            token = token.strip()
            if not token:
                continue
            if "-" in token:
                s_a, s_b = token.split("-", 1)
                a, b = int(s_a.strip()), int(s_b.strip())
                lo, hi = min(a, b), max(a, b)
                for ch in range(lo, hi + 1):
                    if not (1 <= ch <= n_channels):
                        raise ValueError(f"CAR channel {ch} out of range [1, {n_channels}]")
                    if ch in chan_to_group:
                        raise ValueError(f"Channel {ch} assigned to multiple online CAR groups in {spec!r}")
                    grp_chans.append(ch)
            else:
                ch = int(token)
                if not (1 <= ch <= n_channels):
                    raise ValueError(f"CAR channel {ch} out of range [1, {n_channels}]")
                if ch in chan_to_group:
                    raise ValueError(f"Channel {ch} assigned to multiple online CAR groups in {spec!r}")
                grp_chans.append(ch)
        if grp_chans:
            grp_id = len(groups) + 1
            groups.append(sorted(set(grp_chans)))
            for ch in groups[-1]:
                chan_to_group[ch] = grp_id
    return groups, chan_to_group


def generate_tetrode_positions(
    n_channels: int = 64,
    pitch: float = 25.0,
    inter_tetrode_spacing: float = 300.0,
) -> np.ndarray:
    """Generate 2D contact positions for discrete 4-wire microwire tetrodes."""
    eff_spacing = max(pitch * 10.0, inter_tetrode_spacing)
    positions = []
    for ch in range(n_channels):
        t_idx = ch // 4
        wire_idx = ch % 4
        y_base = t_idx * eff_spacing
        x = pitch if (wire_idx % 2 == 1) else 0.0
        y = y_base + (pitch if wire_idx >= 2 else 0.0)
        positions.append([x, y])
    return np.array(positions, dtype=np.float32)


def create_tetrode_probegroup(
    n_channels: int = 64,
    pitch: float = 25.0,
    inter_tetrode_spacing: float = 300.0,
) -> tuple[pi.Probe, pi.ProbeGroup]:
    """Create official ProbeInterface Probe & ProbeGroup for discrete multi-tetrode arrays."""
    pos_arr = generate_tetrode_positions(
        n_channels=n_channels,
        pitch=pitch,
        inter_tetrode_spacing=inter_tetrode_spacing,
    )
    shanks = np.array([ch // 4 for ch in range(n_channels)], dtype=np.int32)
    probe = pi.Probe(ndim=2, si_units="um")
    probe.set_contacts(
        positions=pos_arr,
        shapes="circle",
        shape_params={"radius": 5.0},
        shank_ids=shanks,
    )
    probe.set_device_channel_indices(np.arange(n_channels))
    pg = pi.ProbeGroup()
    pg.add_probe(probe)
    return probe, pg


def read_plx_binary_header_info(plx_path: str | Path) -> dict[str, int]:
    """Read hardware metadata directly from Plexon `.plx` binary header."""
    with open(plx_path, "rb") as f:
        magic = f.read(4)
        if magic != b"PLEX":
            raise ValueError(f"Invalid PLX magic header: {magic!r}, expected b'PLEX'.")
        version = struct.unpack("<I", f.read(4))[0]
        if not (100 <= version <= 108):
            raise ValueError(f"Unsupported PLX version {version} (supported: 100..108).")
        f.seek(136)
        ad_freq = struct.unpack("<I", f.read(4))[0]
        if ad_freq <= 0:
            raise ValueError(f"Invalid ADFrequency in PLX header: {ad_freq} Hz.")
        f.seek(152)
        n_pts_wave, n_pre_thr = struct.unpack("<II", f.read(8))
        if n_pts_wave <= 0 or n_pre_thr < 0 or n_pre_thr > n_pts_wave:
            raise ValueError(
                f"Invalid snippet dimensions in PLX header: NumPointsWave={n_pts_wave}, NumPointsPreThr={n_pre_thr}."
            )

    return {
        "version": int(version),
        "ad_freq": int(ad_freq),
        "n_pts_wave": int(n_pts_wave),
        "n_pre_thr": int(n_pre_thr),
    }


def determine_recording_duration(
    reader: Any,
    user_duration_sec: float | None = None,
) -> tuple[float | None, str]:
    """Determine recording session duration hierarchically from metadata or continuous streams."""
    if user_duration_sec is not None and user_duration_sec > 0:
        return float(user_duration_sec), "user_specified (--recording-duration-sec)"

    try:
        n_streams = reader.signal_streams_count()
        for s_idx in range(n_streams):
            size = reader.get_signal_size(0, 0, s_idx)
            stream_id = reader.header["signal_streams"][s_idx]["id"]
            stream_channels = [ch for ch in reader.header["signal_channels"] if ch["stream_id"] == stream_id]
            if len(stream_channels) > 0 and size > 0:
                sr = float(stream_channels[0]["sampling_rate"])
                if sr > 0:
                    stream_name = str(reader.header["signal_streams"][s_idx]["name"])
                    return float(size) / sr, f"continuous_stream ({stream_name})"
    except Exception as exc:
        logger.debug(f"Could not extract continuous stream duration: {exc}")

    try:
        for e_idx in range(reader.event_channels_count()):
            chan_name = str(reader.header["event_channels"][e_idx]["name"]).strip().lower()
            if "stop" in chan_name:
                ts = reader.get_event_timestamps(0, 0, e_idx)
                if len(ts) > 0:
                    fs = float(reader._global_ssampling_rate)
                    return float(ts[-1]) / fs, f"hardware_stop_event ({chan_name})"
    except Exception as exc:
        logger.debug(f"Could not extract hardware Stop event: {exc}")

    try:
        t_stop = reader.segment_t_stop(0, 0)
        t_start = reader.segment_t_start(0, 0)
        if t_stop is not None and t_start is not None and t_stop > t_start:
            return float(t_stop - t_start), "neo_segment_bounds"
    except Exception as exc:
        logger.debug(f"Could not extract Neo segment bounds: {exc}")

    return None, "unavailable"


def get_channel_gain_to_uv(reader: Any, spike_channel_idx: int, plx_version: int) -> float:
    """Compute exact ADC count -> microvolt (uV) scaling factor from PLX channel header."""
    header = reader.header["spike_channels"][spike_channel_idx]
    wf_gain = float(header["wf_gain"])
    if not np.isfinite(wf_gain) or wf_gain <= 0:
        raise ValueError(f"Invalid wf_gain ({wf_gain}) for spike channel {spike_channel_idx}")

    wf_units = str(header["wf_units"]).strip().lower()
    if wf_units in ("uv", "μv"):
        return wf_gain
    if wf_units == "mv":
        return wf_gain * 1000.0
    if wf_units == "v":
        return wf_gain * 1e6
    return wf_gain * 1000.0 if plx_version >= 105 else wf_gain * 1e6


def compute_mad_noise_sigma(baseline_samples: np.ndarray) -> float:
    """Estimate robust noise standard deviation via MAD: median(|x - median(x)|) / 0.6745."""
    x = baseline_samples.ravel()
    if len(x) == 0:
        return 1.0
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    sigma = float(mad / 0.6745)
    if sigma < 1e-4:
        sigma = float(np.std(x)) + 1e-6
    return sigma


def _merge_sorted_events_python(
    all_ts: np.ndarray,
    all_wires: np.ndarray,
    all_indices: np.ndarray,
    tolerance_samples: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Greedy chronological 4-wire trigger merger within `tolerance_samples` (shared JIT/Python kernel)."""
    total_ev = len(all_ts)
    out_timestamps = np.empty(total_ev, dtype=np.int64)
    out_wire_idx = np.full((total_ev, 4), -1, dtype=np.int32)

    cluster_count = 0
    i = 0
    while i < total_ev:
        t_anchor = all_ts[i]
        out_timestamps[cluster_count] = t_anchor
        out_wire_idx[cluster_count, all_wires[i]] = all_indices[i]

        j = i + 1
        while j < total_ev and (all_ts[j] - t_anchor) <= tolerance_samples:
            w_j = all_wires[j]
            if out_wire_idx[cluster_count, w_j] == -1:
                out_wire_idx[cluster_count, w_j] = all_indices[j]
                j += 1
            else:
                break
        cluster_count += 1
        i = j

    return out_timestamps[:cluster_count], out_wire_idx[:cluster_count]


_merge_sorted_events_kernel = njit(cache=True)(_merge_sorted_events_python) if HAS_NUMBA else _merge_sorted_events_python


def match_and_merge_tetrode_spikes_windowed(
    raw_timestamps: list[np.ndarray],
    tolerance_samples: int = 6,
) -> tuple[np.ndarray, np.ndarray]:
    """Plan A: Multi-channel temporal window union for asynchronous 4-wire tetrode triggers.

    Preserves 100% of triggers across all 4 wires. Non-triggering wires receive index -1
    (baseline-filled in the 4-wire waveform tensor) rather than dropping partially triggered spikes.
    """
    events_list = []
    total_ev = 0
    for w in range(4):
        ts = raw_timestamps[w]
        n_w = len(ts)
        total_ev += n_w
        if n_w > 0:
            events_list.append((ts, np.full(n_w, w, dtype=np.int8), np.arange(n_w, dtype=np.int32)))

    if total_ev == 0:
        return np.zeros(0, dtype=np.int64), np.zeros((0, 4), dtype=np.int32)

    all_ts = np.concatenate([x[0] for x in events_list])
    all_wires = np.concatenate([x[1] for x in events_list])
    all_indices = np.concatenate([x[2] for x in events_list])

    sort_order = np.argsort(all_ts, kind="mergesort")
    all_ts = all_ts[sort_order]
    all_wires = all_wires[sort_order]
    all_indices = all_indices[sort_order]

    return _merge_sorted_events_kernel(all_ts, all_wires, all_indices, int(tolerance_samples))


def apply_spikeinterface_car_to_snippets(
    snippets: np.ndarray,
    sampling_rate: float = 40000.0,
    operator: str = "median",
) -> None:
    """Optionally apply official SpikeInterface CAR/CMR across the 4 wires within one tetrode in chunks."""
    import spikeinterface.preprocessing as spre

    n_spk, n_pts, n_wires = snippets.shape
    if n_spk == 0 or n_wires < 2:
        return

    chunk_spks = 50000
    for c_start in range(0, n_spk, chunk_spks):
        c_end = min(c_start + chunk_spks, n_spk)
        chunk = np.asarray(snippets[c_start:c_end], dtype=np.float32)
        flat_traces = chunk.reshape(-1, n_wires)
        rec = sc.NumpyRecording(traces_list=flat_traces, sampling_frequency=sampling_rate)
        rec_car = spre.common_reference(rec, reference="global", operator=operator)
        car_traces = rec_car.get_traces().astype(np.float32)
        snippets[c_start:c_end] = car_traces.reshape(c_end - c_start, n_pts, n_wires)


# =============================================================================
# Stage 1 & Stage 2 Sub-Sample Cubic Spline & Boundary-Safe Waveform Alignment
# =============================================================================
def evaluate_cubic_spline_shifted(
    wf_chunk: np.ndarray,
    shifts: np.ndarray,
    edge_pad_mode: str = "taper",
    max_taper_span: float = 8.0,
    cs: CubicSpline | None = None,
) -> np.ndarray:
    """Shift a chunk of 4-wire waveforms `(N, T, M)` rigidly by per-spike continuous `shifts`.

    Positive `shifts[i] > 0` moves the waveform right (`out[:, j, :]` samples from `j - shifts[i]`),
    matching `np.roll(x, shift=+s, axis=1)` for interior points. Accepts optional precomputed
    `cs` to eliminate redundant tridiagonal spline solves across search and shift passes.

    Edge policies (`edge_pad_mode`):
    - `taper` (default): clamped `CubicSpline` boundary value multiplied by a C^1 half-cosine
      decay toward resting baseline (`0.0 uV`) across missing edge points, preventing secondary-burst
      wrap-around while avoiding hard step discontinuities.
    - `edge`: nearest-endpoint clamp (`CubicSpline` evaluated at `clip(t, 0, T-1)`).
    - `roll`: periodic cyclic extension generalizing `np.roll` to sub-sample shifts.
    - `zero`: strictly zero out-of-bounds indices while spline-interpolating interior samples.
    """
    n_spk, n_pts, n_wires = wf_chunk.shape
    if n_spk == 0 or n_pts < 2:
        return wf_chunk.astype(np.float32, copy=True)

    shifts_f = np.asarray(shifts, dtype=np.float64)
    if np.all(np.abs(shifts_f) < 1e-6):
        return np.asarray(wf_chunk, dtype=np.float32)

    x_grid = np.arange(n_pts, dtype=np.float64)
    t_eval = x_grid[None, :] - shifts_f[:, None]  # (N, T)

    if cs is None:
        cs = CubicSpline(x_grid, np.asarray(wf_chunk, dtype=np.float64), axis=1, bc_type="not-a-knot")
    coeffs = cs.c  # shape (4, T-1, N, M)
    i_idx = np.arange(n_spk)[:, None]

    if edge_pad_mode == "roll":
        t_mod = np.mod(t_eval, float(n_pts))
        in_spline = t_mod <= float(n_pts - 1)
        t_sp = np.clip(t_mod, 0.0, float(n_pts - 1))
        k = np.clip(np.floor(t_sp).astype(np.int32), 0, n_pts - 2)
        dt = (t_sp - k)[..., None]
        out = (
            ((coeffs[0, k, i_idx, :] * dt + coeffs[1, k, i_idx, :]) * dt + coeffs[2, k, i_idx, :]) * dt
            + coeffs[3, k, i_idx, :]
        )
        wrap_mask = ~in_spline
        if np.any(wrap_mask):
            frac = (t_mod - float(n_pts - 1))[..., None]
            seam = (1.0 - frac) * wf_chunk[:, -1:, :] + frac * wf_chunk[:, :1, :]
            out = np.where(wrap_mask[..., None], seam, out)
        return out.astype(np.float32)

    t_clamped = np.clip(t_eval, 0.0, float(n_pts - 1))
    k = np.clip(np.floor(t_clamped).astype(np.int32), 0, n_pts - 2)
    dt = (t_clamped - k)[..., None]
    out = (
        ((coeffs[0, k, i_idx, :] * dt + coeffs[1, k, i_idx, :]) * dt + coeffs[2, k, i_idx, :]) * dt
        + coeffs[3, k, i_idx, :]
    )

    if edge_pad_mode == "edge":
        return out.astype(np.float32)

    if edge_pad_mode == "zero":
        in_bounds = (t_eval >= -1e-9) & (t_eval <= float(n_pts - 1) + 1e-9)
        return np.where(in_bounds[..., None], out, 0.0).astype(np.float32)

    if edge_pad_mode == "taper":
        d_out = np.maximum(-t_eval, 0.0) + np.maximum(t_eval - float(n_pts - 1), 0.0)
        span = max(float(max_taper_span), 4.0)
        w_keep = 0.5 * (1.0 + np.cos(np.pi * np.clip(d_out / span, 0.0, 1.0)))
        return (out * w_keep[..., None]).astype(np.float32)

    raise ValueError(f"Unsupported edge_pad_mode: {edge_pad_mode!r}")


def _find_windowed_troughs_cubic(
    wf_chunk: np.ndarray,
    win_start: int,
    win_end: int,
    detect_sign: int,
    oversample: int,
    cs: CubicSpline | None = None,
) -> np.ndarray:
    """Locate continuous sub-sample extreme index per spike across all 4 wires inside `[win_start, win_end]`."""
    n_spk, n_pts, _ = wf_chunk.shape
    x_grid = np.arange(n_pts, dtype=np.float64)
    n_fine = int((win_end - win_start) * oversample) + 1
    fine_grid = np.linspace(float(win_start), float(win_end), max(n_fine, 2))

    if cs is None:
        cs = CubicSpline(x_grid, np.asarray(wf_chunk, dtype=np.float64), axis=1, bc_type="not-a-knot")
    fine_vals = cs(fine_grid)  # (N_chunk, n_fine, 4)

    if detect_sign < 0:
        flat_best = np.argmin(fine_vals.reshape(n_spk, -1), axis=1)
    elif detect_sign > 0:
        flat_best = np.argmax(fine_vals.reshape(n_spk, -1), axis=1)
    else:
        flat_best = np.argmax(np.abs(fine_vals).reshape(n_spk, -1), axis=1)

    fine_time_idx = flat_best // wf_chunk.shape[2]
    return fine_grid[fine_time_idx]


def align_tetrode_snippets_spline(
    t_waveforms_4ch: np.ndarray,
    t_timestamps: np.ndarray,
    active_inds: np.ndarray | None,
    pre_thr: int,
    target_sample: int,
    search_left: int = 4,
    search_right: int = 8,
    oversample: int = 5,
    detect_sign: int = -1,
    edge_pad_mode: str = "taper",
    clock_ratio: float = 1.0,
    chunk_size: int = 25000,
) -> dict[str, float | int]:
    """Stage 1 alignment: rigid 4-wire 5x CubicSpline sub-sample trough alignment before clustering.

    Uses single-solve CubicSpline reuse per chunk so trough search and sub-sample waveform shifting
    stay bit-exact while eliminating redundant tridiagonal solves (~3x faster). Post-alignment
    summary diagnostics are sampled uniformly up to 10,000 spikes without altering exported data.
    """
    n_spk, n_pts, _ = t_waveforms_4ch.shape
    win_start = max(0, min(n_pts - 2, int(pre_thr) - int(search_left)))
    win_end = max(win_start + 1, min(n_pts - 1, int(pre_thr) + int(search_right)))
    max_shift = max(abs(target_sample - win_start), abs(target_sample - win_end), 4)

    if active_inds is None:
        target_indices = np.arange(n_spk, dtype=np.int64)
    else:
        target_indices = np.asarray(active_inds, dtype=np.int64)

    n_target = len(target_indices)
    if n_target == 0:
        return {
            "n_aligned": 0,
            "before_trough_median": float(target_sample),
            "before_trough_iqr": 0.0,
            "before_trough_p05": float(target_sample),
            "before_trough_p95": float(target_sample),
            "after_trough_median": float(target_sample),
            "after_trough_iqr": 0.0,
        }

    x_grid = np.arange(n_pts, dtype=np.float64)
    before_troughs = np.empty(n_target, dtype=np.float32)
    after_diag_parts: list[np.ndarray] = []
    after_win_start = max(0, target_sample - max(2, search_left))
    after_win_end = min(n_pts - 1, target_sample + max(2, search_right))
    diag_stride = max(1, n_target // 10000)

    for c_s in range(0, n_target, chunk_size):
        c_e = min(c_s + chunk_size, n_target)
        idx_chunk = target_indices[c_s:c_e]
        wf_chunk = np.asarray(t_waveforms_4ch[idx_chunk], dtype=np.float32)

        cs = CubicSpline(x_grid, np.asarray(wf_chunk, dtype=np.float64), axis=1, bc_type="not-a-knot")
        trough_sub = _find_windowed_troughs_cubic(
            wf_chunk=wf_chunk,
            win_start=win_start,
            win_end=win_end,
            detect_sign=detect_sign,
            oversample=oversample,
            cs=cs,
        )
        before_troughs[c_s:c_e] = trough_sub.astype(np.float32)

        deltas = float(target_sample) - trough_sub
        wf_aligned = evaluate_cubic_spline_shifted(
            wf_chunk=wf_chunk,
            shifts=deltas,
            edge_pad_mode=edge_pad_mode,
            max_taper_span=float(max_shift),
            cs=cs,
        )
        del cs
        t_waveforms_4ch[idx_chunk] = wf_aligned

        if clock_ratio != 1.0:
            ts_delta = np.round((trough_sub - float(pre_thr)) * clock_ratio).astype(np.int64)
        else:
            ts_delta = np.round(trough_sub - float(pre_thr)).astype(np.int64)
        t_timestamps[idx_chunk] = t_timestamps[idx_chunk] + ts_delta

        wf_diag = wf_aligned[::diag_stride] if diag_stride > 1 else wf_aligned
        after_diag_parts.append(
            _find_windowed_troughs_cubic(
                wf_chunk=wf_diag,
                win_start=after_win_start,
                win_end=after_win_end,
                detect_sign=detect_sign,
                oversample=oversample,
            ).astype(np.float32)
        )

    if hasattr(t_waveforms_4ch, "flush"):
        t_waveforms_4ch.flush()
    np.maximum(t_timestamps, 0, out=t_timestamps)

    after_troughs = np.concatenate(after_diag_parts)
    b_p05, b_q25, b_med, b_q75, b_p95 = np.percentile(before_troughs, [5, 25, 50, 75, 95])
    a_q25, a_med, a_q75 = np.percentile(after_troughs, [25, 50, 75])
    return {
        "n_aligned": int(n_target),
        "before_trough_median": float(b_med),
        "before_trough_iqr": float(b_q75 - b_q25),
        "before_trough_p05": float(b_p05),
        "before_trough_p95": float(b_p95),
        "after_trough_median": float(a_med),
        "after_trough_iqr": float(a_q75 - a_q25),
    }


def shift_snippets_boundary_safe(
    snippets: np.ndarray,
    offsets: np.ndarray,
    labels: np.ndarray,
    edge_pad_mode: str = "taper",
    max_taper_span: float = 6.0,
) -> np.ndarray:
    """Shift snippets per cluster `k >= 1` using boundary-safe filling instead of wrap-around `np.roll`.

    Cluster `0` (sub-threshold noise) is preserved bit-for-bit untouched.
    Positive `offsets[k - 1] > 0` shifts waveforms right (`new[j] = old[j - offset]`).
    """
    if len(labels) == 0:
        return snippets
    out = np.array(snippets, dtype=np.float32, copy=True)
    n_pts = out.shape[1]
    k_max = min(int(np.max(labels)), len(offsets))

    for k in range(1, k_max + 1):
        shift_k = int(offsets[k - 1])
        if shift_k == 0:
            continue
        inds = np.flatnonzero(labels == k)
        if len(inds) == 0:
            continue

        wf_k = out[inds]
        if edge_pad_mode == "roll":
            out[inds] = np.roll(wf_k, shift=shift_k, axis=1)
            continue

        shifted = np.empty_like(wf_k)
        abs_s = abs(shift_k)
        if abs_s >= n_pts:
            if edge_pad_mode == "zero" or edge_pad_mode == "taper":
                shifted.fill(0.0)
            else:
                fill_val = wf_k[:, :1, :] if shift_k > 0 else wf_k[:, -1:, :]
                shifted[:] = fill_val
            out[inds] = shifted
            continue

        if shift_k > 0:
            shifted[:, shift_k:, :] = wf_k[:, : n_pts - shift_k, :]
            edge_src = wf_k[:, :1, :]
            d_out = np.arange(shift_k, 0, -1, dtype=np.float32)[None, :, None]
            if edge_pad_mode == "zero":
                shifted[:, :shift_k, :] = 0.0
            elif edge_pad_mode == "edge":
                shifted[:, :shift_k, :] = edge_src
            else:  # taper
                span = max(float(max_taper_span), float(abs_s), 4.0)
                w_keep = 0.5 * (1.0 + np.cos(np.pi * np.clip(d_out / span, 0.0, 1.0)))
                shifted[:, :shift_k, :] = edge_src * w_keep
        else:
            # shift_k < 0: move samples left (`new[:n_pts - abs_s] = old[abs_s:]`)
            shifted[:, : n_pts - abs_s, :] = wf_k[:, abs_s:, :]
            edge_src = wf_k[:, -1:, :]
            d_out = np.arange(1, abs_s + 1, dtype=np.float32)[None, :, None]
            if edge_pad_mode == "zero":
                shifted[:, n_pts - abs_s :, :] = 0.0
            elif edge_pad_mode == "edge":
                shifted[:, n_pts - abs_s :, :] = edge_src
            else:  # taper
                span = max(float(max_taper_span), float(abs_s), 4.0)
                w_keep = 0.5 * (1.0 + np.cos(np.pi * np.clip(d_out / span, 0.0, 1.0)))
                shifted[:, n_pts - abs_s :, :] = edge_src * w_keep

        out[inds] = shifted
    return out


def clamp_offsets(offsets: np.ndarray, max_shift: int) -> np.ndarray:
    """Clamp integer cluster offsets strictly into `[-max_shift, +max_shift]` and guard non-finite values."""
    arr = np.asarray(offsets)
    safe = np.where(np.isfinite(arr), arr, 0)
    return np.clip(np.round(safe).astype(np.int32), -int(max_shift), int(max_shift))


# =============================================================================
# Official MountainSort 5 Feature Extraction & Memory-Safe Scaling (3h+ safe)
# =============================================================================
def _extract_strided_pca_model(
    X_full: np.ndarray,
    npca: int,
    active_inds: np.ndarray | None,
    max_fit_samples: int = 200000,
) -> tuple[Any, int]:
    """Fit official MountainSort5 deterministic PCA on uniform strided subset when >200k spikes."""
    n_total = len(active_inds) if active_inds is not None else X_full.shape[0]
    D = X_full.shape[1]
    npca_eff = min(int(npca), int(n_total), int(D))
    if npca_eff < 1:
        raise ValueError("Cannot fit PCA on zero samples/features.")

    step = max(1, n_total // max_fit_samples)
    if active_inds is not None:
        fit_indices = active_inds[::step][:max_fit_samples]
    else:
        fit_indices = np.arange(0, n_total, step, dtype=np.int64)[:max_fit_samples]

    X_fit = np.concatenate(
        [np.asarray(X_full[fit_indices[i : i + 25000]], dtype=np.float32) for i in range(0, len(fit_indices), 25000)],
        axis=0,
    )
    solver = deterministic_pca_solver(int(X_fit.shape[0]), int(D))
    pca = decomposition.PCA(n_components=npca_eff, svd_solver=solver, random_state=0)
    pca.fit(X_fit)
    del X_fit
    return pca, npca_eff


def estimate_per_wire_baseline_sigma(
    t_waveforms_4ch: np.ndarray,
    pre_pts: int,
    max_samples: int = 50000,
) -> np.ndarray:
    """Estimate robust per-wire baseline MAD sigma `(4,)` from pre-trigger samples for diagonal normalization."""
    n_spk, n_pts, n_wires = t_waveforms_4ch.shape
    pre_end = max(1, min(int(pre_pts), n_pts))
    if n_spk == 0:
        return np.ones(n_wires, dtype=np.float32)

    n_est = min(n_spk, max_samples)
    est_inds = (np.arange(0, n_est, dtype=np.int64) * n_spk) // n_est
    est_base = np.concatenate(
        [
            np.asarray(t_waveforms_4ch[est_inds[s : s + 10000], :pre_end, :], dtype=np.float32)
            for s in range(0, n_est, 10000)
        ],
        axis=0,
    )
    scales = np.ones(n_wires, dtype=np.float32)
    for w in range(n_wires):
        sig = compute_mad_noise_sigma(est_base[:, :, w])
        scales[w] = float(sig) if np.isfinite(sig) and sig >= 1.0 else 1.0
    return scales


def compute_pca_features_normalized(
    t_waveforms_4ch: np.ndarray,
    wire_scales: np.ndarray | None,
    npca: int,
    active_inds: np.ndarray | None = None,
    max_exact_samples: int = 200000,
) -> np.ndarray:
    """Compute official MS5 PCA features with optional transient per-wire MAD diagonal normalization.

    Never mutates `t_waveforms_4ch`; physical uV waveforms stay untouched.
    """
    n_spk, n_pts, n_wires = t_waveforms_4ch.shape
    D = n_pts * n_wires
    n_target = len(active_inds) if active_inds is not None else n_spk
    npca_eff = min(int(npca), int(n_target), int(D))
    if n_target == 0 or D == 0 or npca_eff == 0:
        return np.zeros((0, max(1, npca_eff)), dtype=np.float32)

    inv_scale = (1.0 / wire_scales.astype(np.float32))[None, None, :] if wire_scales is not None else None

    if n_target <= max_exact_samples:
        wf_sub = np.asarray(t_waveforms_4ch if active_inds is None else t_waveforms_4ch[active_inds], dtype=np.float32)
        if inv_scale is not None:
            wf_sub = wf_sub * inv_scale
        return compute_pca_features(wf_sub.reshape(n_target, D), npca=npca_eff).astype(np.float32, copy=False)

    step = max(1, n_target // max_exact_samples)
    fit_inds = active_inds[::step][:max_exact_samples] if active_inds is not None else np.arange(0, n_target, step, dtype=np.int64)[:max_exact_samples]
    fit_chunks = []
    for i in range(0, len(fit_inds), 25000):
        c_wf = np.asarray(t_waveforms_4ch[fit_inds[i : i + 25000]], dtype=np.float32)
        if inv_scale is not None:
            c_wf = c_wf * inv_scale
        fit_chunks.append(c_wf.reshape(len(c_wf), D))
    X_fit = np.concatenate(fit_chunks, axis=0)
    solver = deterministic_pca_solver(int(X_fit.shape[0]), int(D))
    pca = decomposition.PCA(n_components=npca_eff, svd_solver=solver, random_state=0)
    pca.fit(X_fit)
    del X_fit, fit_chunks

    out = np.empty((n_target, npca_eff), dtype=np.float32)
    for c_s in range(0, n_target, 50000):
        c_e = min(c_s + 50000, n_target)
        idx_chunk = slice(c_s, c_e) if active_inds is None else active_inds[c_s:c_e]
        c_wf = np.asarray(t_waveforms_4ch[idx_chunk], dtype=np.float32)
        if inv_scale is not None:
            c_wf = c_wf * inv_scale
        out[c_s:c_e] = pca.transform(c_wf.reshape(len(c_wf), D)).astype(np.float32)
    return out


def compute_pca_features_official(
    X_full: np.ndarray,
    npca: int,
    active_inds: np.ndarray | None = None,
    max_exact_samples: int = 200000,
) -> np.ndarray:
    """Compute official MountainSort5 Scheme 1 PCA features with bounded-RAM striding above 200k spikes."""
    n_target = len(active_inds) if active_inds is not None else X_full.shape[0]
    D = X_full.shape[1]
    npca_eff = min(int(npca), int(n_target), int(D))
    if n_target == 0 or D == 0 or npca_eff == 0:
        return np.zeros((0, max(1, npca_eff)), dtype=np.float32)

    if n_target <= max_exact_samples:
        X_mat = np.asarray(X_full if active_inds is None else X_full[active_inds], dtype=np.float32)
        return compute_pca_features(X_mat, npca=npca_eff).astype(np.float32, copy=False)

    pca, npca_eff = _extract_strided_pca_model(X_full, npca_eff, active_inds, max_fit_samples=max_exact_samples)
    out = np.empty((n_target, npca_eff), dtype=np.float32)
    for c_s in range(0, n_target, 50000):
        c_e = min(c_s + 50000, n_target)
        idx_chunk = slice(c_s, c_e) if active_inds is None else active_inds[c_s:c_e]
        out[c_s:c_e] = pca.transform(np.asarray(X_full[idx_chunk], dtype=np.float32)).astype(np.float32)
    return out


def stream_per_wire_pca_memmap(
    t_waveforms_4ch: np.ndarray,
    feat_path: Path,
    npca_per_channel: int,
) -> None:
    """Compute 3-component PCA per wire directly into disk memmap `(N_spk, npca_per_channel, 4)` without OOM."""
    n_spk, n_pts, n_wires = t_waveforms_4ch.shape
    t_feat_3d = np.lib.format.open_memmap(
        feat_path,
        mode="w+",
        dtype=np.float32,
        shape=(n_spk, npca_per_channel, n_wires),
    )
    try:
        for w in range(n_wires):
            if n_spk <= 200000:
                wf_w = np.asarray(t_waveforms_4ch[:, :, w], dtype=np.float32)
                w_feat = compute_pca_features(wf_w, npca=npca_per_channel)
                n_keep = min(w_feat.shape[1], npca_per_channel)
                t_feat_3d[:, :n_keep, w] = w_feat[:, :n_keep]
                if n_keep < npca_per_channel:
                    t_feat_3d[:, n_keep:, w] = 0.0
                del wf_w, w_feat
            else:
                pca_w, npca_eff = _extract_strided_pca_model(
                    t_waveforms_4ch[:, :, w],
                    npca=npca_per_channel,
                    active_inds=None,
                    max_fit_samples=200000,
                )
                for c_s in range(0, n_spk, 50000):
                    c_e = min(c_s + 50000, n_spk)
                    chunk_w = np.asarray(t_waveforms_4ch[c_s:c_e, :, w], dtype=np.float32)
                    proj = pca_w.transform(chunk_w).astype(np.float32)
                    t_feat_3d[c_s:c_e, :npca_eff, w] = proj
                    if npca_eff < npca_per_channel:
                        t_feat_3d[c_s:c_e, npca_eff:, w] = 0.0
        t_feat_3d.flush()
    finally:
        close_mmap_safely(t_feat_3d)
        del t_feat_3d


def _extract_unit_prototypes(
    t_waveforms_4ch: np.ndarray,
    unit_inds: np.ndarray,
    inv_scale: np.ndarray | None,
    max_snippets: int,
) -> np.ndarray:
    """Extract up to `max_snippets` uniformly strided, normalized `(L, T, M)` prototypes via official MS5 `subsample_snippets`."""
    if len(unit_inds) == 0:
        return np.zeros((0, t_waveforms_4ch.shape[1], t_waveforms_4ch.shape[2]), dtype=np.float32)
    cap = max(1, int(max_snippets))
    sub_inds = (
        unit_inds[(np.arange(0, cap, dtype=np.int64) * len(unit_inds)) // cap]
        if len(unit_inds) > cap
        else unit_inds
    )
    wf_k = np.asarray(t_waveforms_4ch[sub_inds], dtype=np.float32)
    if inv_scale is not None:
        wf_k = wf_k * inv_scale
    return subsample_snippets(wf_k, max_num=cap)


def _build_official_ms5_snippet_classifier(
    unit_prototypes: dict[int, np.ndarray],
    npca: int,
) -> SnippetClassifier | None:
    """Build and fit an official MountainSort5 `SnippetClassifier` from per-unit prototype waveforms."""
    if not unit_prototypes:
        return None
    clf = SnippetClassifier(npca=int(npca))
    total_train = 0
    for k in sorted(unit_prototypes.keys()):
        wf_k = unit_prototypes[k]
        if wf_k is None or wf_k.shape[0] == 0:
            continue
        clf.add_training_snippets(snippets=wf_k, label=int(k), offset=0)
        total_train += int(wf_k.shape[0])
    if total_train < 2:
        return None
    clf.fit()
    return clf


def run_official_ms5_clustering(
    feat_active: np.ndarray,
    npca_per_subdivision: int,
    max_isosplit_samples: int = 300000,
    max_classifier_samples: int = 5000,
    max_threads: int | None = None,
    large_cluster_classifier: str = "knn",
    t_waveforms_4ch: np.ndarray | None = None,
    block_active_inds: np.ndarray | None = None,
    wire_scales: np.ndarray | None = None,
    npca_joint: int = 12,
    classifier_max_snippets: int = 200,
) -> np.ndarray:
    """Run official `isosplit6_subdivision_method`, with selectable large-sample extension (`knn` or official `ms5`)."""
    n_spk = feat_active.shape[0]
    if n_spk == 0:
        return np.zeros(0, dtype=np.int32)
    if n_spk < 2:
        return np.ones(n_spk, dtype=np.int32)

    feat_f32 = np.ascontiguousarray(feat_active, dtype=np.float32)
    if n_spk <= max_isosplit_samples:
        return isosplit6_subdivision_method(X=feat_f32, npca_per_subdivision=npca_per_subdivision).astype(
            np.int32, copy=False
        )

    if large_cluster_classifier not in ("knn", "ms5"):
        raise ValueError(f"Unsupported large_cluster_classifier: {large_cluster_classifier!r} (expected 'knn' or 'ms5').")

    train_inds = (np.arange(0, max_isosplit_samples, dtype=np.int64) * n_spk) // max_isosplit_samples
    train_labels = isosplit6_subdivision_method(
        X=np.ascontiguousarray(feat_f32[train_inds], dtype=np.float32),
        npca_per_subdivision=npca_per_subdivision,
    ).astype(np.int32, copy=False)

    k_ids = [int(k) for k in np.unique(train_labels) if k > 0]
    if len(k_ids) == 0:
        return np.zeros(n_spk, dtype=np.int32)
    if len(k_ids) == 1:
        return np.full(n_spk, k_ids[0], dtype=np.int32)

    if large_cluster_classifier == "ms5":
        if t_waveforms_4ch is None or block_active_inds is None:
            raise ValueError("large_cluster_classifier='ms5' requires `t_waveforms_4ch` and `block_active_inds`.")
        logger.info(
            f"      Large-scale block ({n_spk:,} > {max_isosplit_samples:,}): uniform striding + "
            f"official MS5 SnippetClassifier (max {classifier_max_snippets} proto/unit)..."
        )
        inv_scale = (1.0 / wire_scales.astype(np.float32))[None, None, :] if wire_scales is not None else None
        prototypes: dict[int, np.ndarray] = {}
        for k in k_ids:
            k_global_inds = block_active_inds[train_inds[train_labels == k]]
            prototypes[k] = _extract_unit_prototypes(
                t_waveforms_4ch=t_waveforms_4ch,
                unit_inds=k_global_inds,
                inv_scale=inv_scale,
                max_snippets=classifier_max_snippets,
            )
        clf = _build_official_ms5_snippet_classifier(prototypes, npca=npca_joint)
        if clf is None:
            return np.full(n_spk, k_ids[0], dtype=np.int32)

        full_labels = np.zeros(n_spk, dtype=np.int32)
        for c_s in range(0, n_spk, 50000):
            c_e = min(c_s + 50000, n_spk)
            wf_c = np.asarray(t_waveforms_4ch[block_active_inds[c_s:c_e]], dtype=np.float32)
            if inv_scale is not None:
                wf_c = wf_c * inv_scale
            pred_c, _ = clf.classify_snippets(wf_c)
            if pred_c is not None:
                full_labels[c_s:c_e] = pred_c.astype(np.int32)
        full_labels[train_inds] = train_labels
        return full_labels

    logger.info(
        f"      Large-scale block ({n_spk:,} > {max_isosplit_samples:,}): uniform striding + "
        f"{max_classifier_samples:,}-prototype 12D BLAS-brute KNN extension..."
    )
    # Density-proportional prototype subset matching MS5 Scheme 2 & sort_tetrode_snippets_ms5_scheme1.py,
    # guaranteeing at least 50 prototypes per discovered cluster so rare units remain faithfully represented.
    n_train = len(train_inds)
    n_base = min(max_classifier_samples, n_train)
    proto_pos_base = (np.arange(0, n_base, dtype=np.int64) * n_train) // n_base
    extra_parts = [proto_pos_base]
    proto_labels_base = train_labels[proto_pos_base]
    for k in k_ids:
        k_positions = np.nonzero(train_labels == k)[0]
        min_keep = min(len(k_positions), 50)
        if int(np.sum(proto_labels_base == k)) < min_keep:
            pick = (np.arange(0, min_keep, dtype=np.int64) * len(k_positions)) // min_keep
            extra_parts.append(k_positions[pick])
    proto_pos = np.unique(np.concatenate(extra_parts))

    X_proto = np.ascontiguousarray(feat_f32[train_inds[proto_pos]], dtype=np.float32)
    y_proto = train_labels[proto_pos]

    knn = KNeighborsClassifier(
        n_neighbors=min(15, len(y_proto)),
        weights="distance",
        algorithm="brute",
        n_jobs=1,  # Uses active BLAS SGEMM thread pool directly; avoids loky spawn overhead
    )
    knn.fit(X_proto, y_proto)
    del X_proto, y_proto, proto_pos

    full_labels = np.empty(n_spk, dtype=np.int32)
    for c_s in range(0, n_spk, 100000):
        c_e = min(c_s + 100000, n_spk)
        full_labels[c_s:c_e] = knn.predict(feat_f32[c_s:c_e]).astype(np.int32)
    full_labels[train_inds] = train_labels
    return full_labels


def partition_time_blocks(
    timestamps: np.ndarray,
    block_samples: int,
) -> list[tuple[int, int]]:
    """Partition chronological recording span into MS5 Scheme-3 time blocks (merging trailing short block)."""
    if len(timestamps) == 0 or block_samples <= 0:
        return [(0, int(np.max(timestamps)) + 1)] if len(timestamps) > 0 else []
    t_min = int(np.min(timestamps))
    t_max = int(np.max(timestamps)) + 1
    span = t_max - t_min
    if span < int(1.5 * block_samples):
        return [(t_min, t_max)]

    blocks: list[tuple[int, int]] = []
    start = t_min
    while start < t_max:
        end = min(start + block_samples, t_max)
        # Official MS5 Scheme 2/3 rule: merge trailing < 0.5*block into current block
        if end < t_max and (t_max - end) < (block_samples // 2):
            end = t_max
        blocks.append((start, end))
        start = end
    return blocks


def _cluster_snippet_block_scheme1(
    t_waveforms_4ch: np.ndarray,
    t_timestamps: np.ndarray,
    block_active_inds: np.ndarray,
    wire_scales: np.ndarray | None,
    npca_joint: int,
    npca_per_subdivision: int,
    max_cluster_samples: int,
    max_threads: int | None,
    run_stage2: bool,
    max_template_shift: int,
    edge_pad_mode: str,
    detect_sign: int,
    target_sample: int,
    clock_ratio: float,
    large_cluster_classifier: str = "knn",
    classifier_max_snippets: int = 200,
) -> np.ndarray:
    """Run official MS5 Scheme 1 Pass 1 -> Template Alignment -> Pass 2 -> Peak Offset on `block_active_inds`."""
    n_blk = len(block_active_inds)
    if n_blk == 0:
        return np.zeros(0, dtype=np.int32)
    if n_blk < 2:
        return np.ones(n_blk, dtype=np.int32)

    feat_p1 = compute_pca_features_normalized(
        t_waveforms_4ch=t_waveforms_4ch,
        wire_scales=wire_scales,
        npca=npca_joint,
        active_inds=block_active_inds,
    )
    lbl_p1 = run_official_ms5_clustering(
        feat_active=feat_p1,
        npca_per_subdivision=npca_per_subdivision,
        max_isosplit_samples=max_cluster_samples,
        max_threads=max_threads,
        large_cluster_classifier=large_cluster_classifier,
        t_waveforms_4ch=t_waveforms_4ch,
        block_active_inds=block_active_inds,
        wire_scales=wire_scales,
        npca_joint=npca_joint,
        classifier_max_snippets=classifier_max_snippets,
    )
    del feat_p1
    k_pass1 = int(np.max(lbl_p1)) if len(lbl_p1) > 0 else 0
    lbl_final = lbl_p1
    k_pass2 = k_pass1

    if k_pass1 >= 1 and run_stage2:
        wf_blk = np.asarray(t_waveforms_4ch[block_active_inds], dtype=np.float32)
        templates_p1 = compute_templates_memory_safe(wf_blk, lbl_p1)
        try:
            offsets_p1 = clamp_offsets(align_templates(templates_p1), max_shift=max_template_shift)
        except (OverflowError, FloatingPointError, ValueError):
            offsets_p1 = np.zeros(len(templates_p1), dtype=np.int32)
        del templates_p1

        if np.any(offsets_p1 != 0):
            wf_blk = shift_snippets_boundary_safe(
                wf_blk,
                offsets=offsets_p1,
                labels=lbl_p1,
                edge_pad_mode=edge_pad_mode,
                max_taper_span=float(max_template_shift),
            )
            t_waveforms_4ch[block_active_inds] = wf_blk
            if hasattr(t_waveforms_4ch, "flush"):
                t_waveforms_4ch.flush()

            off_clk = np.round(offsets_p1 * clock_ratio).astype(np.int64) if clock_ratio != 1.0 else offsets_p1
            pos_blk = lbl_p1 > 0
            if np.any(pos_blk):
                t_timestamps[block_active_inds[pos_blk]] = offset_times(
                    t_timestamps[block_active_inds[pos_blk]], -off_clk, lbl_p1[pos_blk]
                )

            feat_p2 = compute_pca_features_normalized(
                t_waveforms_4ch=t_waveforms_4ch,
                wire_scales=wire_scales,
                npca=npca_joint,
                active_inds=block_active_inds,
            )
            lbl_final = run_official_ms5_clustering(
                feat_active=feat_p2,
                npca_per_subdivision=npca_per_subdivision,
                max_isosplit_samples=max_cluster_samples,
                max_threads=max_threads,
                large_cluster_classifier=large_cluster_classifier,
                t_waveforms_4ch=t_waveforms_4ch,
                block_active_inds=block_active_inds,
                wire_scales=wire_scales,
                npca_joint=npca_joint,
                classifier_max_snippets=classifier_max_snippets,
            )
            del feat_p2
            k_pass2 = int(np.max(lbl_final)) if len(lbl_final) > 0 else 0
        del wf_blk

        if k_pass2 >= 1:
            wf_blk2 = np.asarray(t_waveforms_4ch[block_active_inds], dtype=np.float32)
            templates_p2 = compute_templates_memory_safe(wf_blk2, lbl_final)
            offsets_to_peak = clamp_offsets(
                determine_offsets_to_peak(templates_p2, detect_sign=detect_sign, T1=target_sample),
                max_shift=max_template_shift,
            )
            del templates_p2
            if np.any(offsets_to_peak != 0):
                wf_blk2 = shift_snippets_boundary_safe(
                    wf_blk2,
                    offsets=-offsets_to_peak,
                    labels=lbl_final,
                    edge_pad_mode=edge_pad_mode,
                    max_taper_span=float(max_template_shift),
                )
                t_waveforms_4ch[block_active_inds] = wf_blk2
                if hasattr(t_waveforms_4ch, "flush"):
                    t_waveforms_4ch.flush()

                otp_clk = (
                    np.round(offsets_to_peak * clock_ratio).astype(np.int64)
                    if clock_ratio != 1.0
                    else offsets_to_peak
                )
                pos_blk2 = lbl_final > 0
                if np.any(pos_blk2):
                    t_timestamps[block_active_inds[pos_blk2]] = offset_times(
                        t_timestamps[block_active_inds[pos_blk2]], otp_clk, lbl_final[pos_blk2]
                    )
            del wf_blk2

    return lbl_final


def run_official_ms5_scheme3_blocks(
    t_waveforms_4ch: np.ndarray,
    t_timestamps: np.ndarray,
    active_inds: np.ndarray | None,
    wire_scales: np.ndarray | None,
    npca_joint: int,
    npca_per_subdivision: int,
    max_cluster_samples: int,
    max_threads: int | None,
    run_stage2: bool,
    max_template_shift: int,
    edge_pad_mode: str,
    detect_sign: int,
    target_sample: int,
    clock_ratio: float,
    block_duration_sec: float,
    eff_fs: float,
    classifier_max_snippets: int = 200,
    large_cluster_classifier: str = "knn",
    scheme3_memory_blocks: int = 1,
) -> np.ndarray:
    """Cluster snippets across time blocks using official MS5 Scheme 3 (`SnippetClassifier` + mutual >50% tracking).

    `scheme3_memory_blocks` controls how many blocks a unit's most recent active prototypes persist
    in the official `SnippetClassifier`:
    - `1` (default): exact official MountainSort5 Scheme 3 (immediately preceding active block only).
    - `M > 1`: bounded last-seen prototype persistence across up to `M - 1` silent/unsplit blocks.
    - `0`: unbounded full-session last-seen prototype persistence.
    """
    if scheme3_memory_blocks < 0:
        raise ValueError(f"--scheme3-memory-blocks must be >= 0, got {scheme3_memory_blocks}.")
    n_spk = t_waveforms_4ch.shape[0]
    all_active = np.arange(n_spk, dtype=np.int64) if active_inds is None else np.asarray(active_inds, dtype=np.int64)
    if len(all_active) == 0:
        return np.zeros(n_spk, dtype=np.int32)

    block_samples = int(round(block_duration_sec * eff_fs)) if (block_duration_sec and block_duration_sec > 0) else 0
    blocks = partition_time_blocks(t_timestamps[all_active], block_samples=block_samples)

    if len(blocks) <= 1:
        lbl_active = _cluster_snippet_block_scheme1(
            t_waveforms_4ch=t_waveforms_4ch,
            t_timestamps=t_timestamps,
            block_active_inds=all_active,
            wire_scales=wire_scales,
            npca_joint=npca_joint,
            npca_per_subdivision=npca_per_subdivision,
            max_cluster_samples=max_cluster_samples,
            max_threads=max_threads,
            run_stage2=run_stage2,
            max_template_shift=max_template_shift,
            edge_pad_mode=edge_pad_mode,
            detect_sign=detect_sign,
            target_sample=target_sample,
            clock_ratio=clock_ratio,
            large_cluster_classifier=large_cluster_classifier,
            classifier_max_snippets=classifier_max_snippets,
        )
        out_labels = np.zeros(n_spk, dtype=np.int32)
        out_labels[all_active] = lbl_active
        return out_labels

    mem_desc = "unlimited" if scheme3_memory_blocks == 0 else f"{scheme3_memory_blocks} block(s)"
    logger.info(
        f"    MS5 Scheme 3 Drift Tracking: {len(blocks)} blocks (~{block_duration_sec / 60:.0f} min/block, "
        f"max {classifier_max_snippets} proto/unit, memory={mem_desc}, large_clf={large_cluster_classifier})..."
    )
    out_labels = np.zeros(n_spk, dtype=np.int32)
    inv_scale = (1.0 / wire_scales.astype(np.float32))[None, None, :] if wire_scales is not None else None
    ts_active = t_timestamps[all_active]
    last_label_used = 0
    unit_prototypes: dict[int, np.ndarray] = {}
    unit_last_seen_step: dict[int, int] = {}
    active_block_step = 0

    for b_idx, (t_s, t_e) in enumerate(blocks):
        in_blk = (ts_active >= t_s) & (ts_active < t_e)
        blk_active_inds = all_active[in_blk]
        if len(blk_active_inds) == 0:
            continue

        lbl_blk = _cluster_snippet_block_scheme1(
            t_waveforms_4ch=t_waveforms_4ch,
            t_timestamps=t_timestamps,
            block_active_inds=blk_active_inds,
            wire_scales=wire_scales,
            npca_joint=npca_joint,
            npca_per_subdivision=npca_per_subdivision,
            max_cluster_samples=max_cluster_samples,
            max_threads=max_threads,
            run_stage2=run_stage2,
            max_template_shift=max_template_shift,
            edge_pad_mode=edge_pad_mode,
            detect_sign=detect_sign,
            target_sample=target_sample,
            clock_ratio=clock_ratio,
            large_cluster_classifier=large_cluster_classifier,
            classifier_max_snippets=classifier_max_snippets,
        )

        # Prune expired units outside memory horizon before building official reference SnippetClassifier
        if scheme3_memory_blocks > 0:
            expired_ids = [
                k for k, last_step in unit_last_seen_step.items()
                if (active_block_step - last_step) > scheme3_memory_blocks
            ]
            for k in expired_ids:
                unit_prototypes.pop(k, None)
                unit_last_seen_step.pop(k, None)

        ref_classifier = _build_official_ms5_snippet_classifier(unit_prototypes, npca=npca_joint)
        k_blk_ids = sorted([int(k) for k in np.unique(lbl_blk) if k > 0])
        if ref_classifier is not None and len(k_blk_ids) >= 1:
            labels_ref = np.zeros(len(blk_active_inds), dtype=np.int32)
            for c_s in range(0, len(blk_active_inds), 50000):
                c_e = min(c_s + 50000, len(blk_active_inds))
                wf_c = np.asarray(t_waveforms_4ch[blk_active_inds[c_s:c_e]], dtype=np.float32)
                if inv_scale is not None:
                    wf_c = wf_c * inv_scale
                ref_c, _ = ref_classifier.classify_snippets(wf_c)
                if ref_c is not None:
                    labels_ref[c_s:c_e] = ref_c.astype(np.int32)

            mapping = get_labels_to_reference_labels_mapping(
                lbl_blk, labels_ref, label_offset=last_label_used
            )
            mapped_blk = np.zeros_like(lbl_blk)
            for k1, k2 in mapping.items():
                mapped_blk[lbl_blk == k1] = k2
            if mapping:
                last_label_used = max(last_label_used, max(int(v) for v in mapping.values()))
            lbl_blk = mapped_blk
        else:
            mapped_blk = np.where(lbl_blk > 0, lbl_blk + last_label_used, 0).astype(np.int32)
            if len(k_blk_ids) > 0:
                last_label_used += max(k_blk_ids)
            lbl_blk = mapped_blk

        # Refresh prototypes AFTER label mapping (avoids MS5 apply_label_mapping swap-overwrite bug)
        k_mapped_ids = sorted([int(k) for k in np.unique(lbl_blk) if k > 0])
        for k in k_mapped_ids:
            k_inds = blk_active_inds[lbl_blk == k]
            if len(k_inds) == 0:
                continue
            wf_k = _extract_unit_prototypes(
                t_waveforms_4ch=t_waveforms_4ch,
                unit_inds=k_inds,
                inv_scale=inv_scale,
                max_snippets=classifier_max_snippets,
            )
            if wf_k.shape[0] > 0:
                unit_prototypes[k] = wf_k
                unit_last_seen_step[k] = active_block_step

        out_labels[blk_active_inds] = lbl_blk
        active_block_step += 1
        logger.info(
            f"      Block {b_idx + 1}/{len(blocks)}: {len(blk_active_inds):,} spikes -> {len(k_blk_ids)} unit(s) "
            f"(running global IDs: 1..{last_label_used}, tracked memory: {len(unit_prototypes)})."
        )

    # Compact surviving positive labels to contiguous 1..K
    pos_vals = sorted([int(v) for v in np.unique(out_labels) if v > 0])
    if pos_vals:
        compact_lut = np.zeros(int(np.max(out_labels)) + 1, dtype=np.int32)
        for idx, val in enumerate(pos_vals, start=1):
            compact_lut[val] = idx
        pos_mask = out_labels > 0
        out_labels[pos_mask] = compact_lut[out_labels[pos_mask]]
    return out_labels


def compute_templates_memory_safe(
    snippets: np.ndarray,
    labels: np.ndarray,
    max_per_cluster: int = 10000,
) -> np.ndarray:
    """Compute per-cluster median templates via official `mountainsort5.schemes.sorting_scheme1.compute_templates`."""
    n_spk, n_pts, n_wires = snippets.shape
    if n_spk == 0 or len(labels) == 0:
        return np.zeros((0, n_pts, n_wires), dtype=np.float32)

    k_max = int(np.max(labels))
    if k_max <= 0:
        return np.zeros((0, n_pts, n_wires), dtype=np.float32)

    pos_mask = labels > 0
    if int(np.sum(pos_mask)) <= 100000:
        pos_labels = labels[pos_mask]
        pos_wf = np.asarray(snippets[np.flatnonzero(pos_mask)], dtype=np.float32)
        return compute_templates(snippets=pos_wf, labels=pos_labels)

    templates = np.zeros((k_max, n_pts, n_wires), dtype=np.float32)
    for k in range(1, k_max + 1):
        inds_k = np.flatnonzero(labels == k)
        if len(inds_k) == 0:
            continue
        if len(inds_k) > max_per_cluster:
            step = max(1, len(inds_k) // max_per_cluster)
            inds_k = inds_k[::step][:max_per_cluster]
        wf_k = np.asarray(snippets[inds_k], dtype=np.float32)
        templates[k - 1] = compute_templates(snippets=wf_k, labels=np.ones(len(wf_k), dtype=np.int32))[0]
    return templates


# =============================================================================
# Official SpikeInterface SortingAnalyzer & Phy Export / Verification
# =============================================================================
def _read_sorted_tetrode_subset_waveforms(
    rs_tetrode_ids: np.ndarray,
    rs_local_indices: np.ndarray,
    temp_buffer_dir: Path,
    n_pts: int,
    n_wires: int,
) -> np.ndarray:
    """Gather sparse 4-wire aligned waveforms for `SortingAnalyzer.extensions['waveforms']` in low RAM."""
    n_rs = len(rs_tetrode_ids)
    wf_out = np.empty((n_rs, n_pts, n_wires), dtype=np.float32)
    for t_idx in np.unique(rs_tetrode_ids):
        wf_path = temp_buffer_dir / f"tetrode_{int(t_idx):02d}_wf.npy"
        if not wf_path.exists():
            continue
        wf_mem = np.load(wf_path, mmap_mode="r")
        try:
            pos_mask = rs_tetrode_ids == t_idx
            rs_positions = np.flatnonzero(pos_mask)
            local_rows = rs_local_indices[pos_mask]
            for c_s in range(0, len(rs_positions), 50000):
                c_e = min(c_s + 50000, len(rs_positions))
                wf_out[rs_positions[c_s:c_e]] = wf_mem[local_rows[c_s:c_e]]
        finally:
            close_mmap_safely(wf_mem)
            del wf_mem
    return wf_out


def build_official_sorting_analyzer(
    spike_times: np.ndarray,
    phy_spike_clusters: np.ndarray,
    sorted_tetrode_ids: np.ndarray,
    sorted_local_indices: np.ndarray,
    unit_records: list[dict[str, Any]],
    temp_buffer_dir: Path,
    n_channels: int,
    n_pts: int,
    effective_pre_thr: int,
    sampling_rate: float,
    n_total_samples: int,
    probegroup: pi.ProbeGroup,
    channel_shanks: np.ndarray,
    sa_max_waveforms_per_unit: int,
    random_seed: int,
    staging_dir: Path,
) -> sc.SortingAnalyzer:
    """Build official recordingless sparse SortingAnalyzer and compute all 9 official extensions."""
    n_units = len(unit_records)
    try:
        sorting = sc.NumpySorting.from_samples_and_labels(
            [spike_times],
            [phy_spike_clusters],
            sampling_frequency=float(sampling_rate),
        )
    except TypeError:
        # Compatibility guard for spikeinterface>=0.105 with numpy<2.0 (np.argsort stable=True)
        from spikeinterface.core.base import minimum_spike_dtype

        unit_ids_arr = np.unique(phy_spike_clusters)
        unit_index = np.searchsorted(unit_ids_arr, phy_spike_clusters).astype(np.int64)
        spikes_vec = np.zeros(len(spike_times), dtype=minimum_spike_dtype)
        spikes_vec["sample_index"] = spike_times
        spikes_vec["unit_index"] = unit_index
        spikes_vec["segment_index"] = 0
        spikes_vec = spikes_vec[np.argsort(spike_times, kind="mergesort")]
        sorting = sc.NumpySorting(spikes_vec, float(sampling_rate), unit_ids_arr)
    sorting.set_property("tetrode", np.array([r["tetrode"] for r in unit_records], dtype=np.int32))
    sorting.set_property("snr", np.array([r["snr"] for r in unit_records], dtype=np.float32))
    sorting.set_property("p2p_uv", np.array([r["p2p_uv"] for r in unit_records], dtype=np.float32))
    sorting.set_property("auto_qc", np.array([r["auto_qc"] for r in unit_records], dtype=object))

    sparsity_mask = np.zeros((n_units, n_channels), dtype=bool)
    for r in unit_records:
        u_idx = int(r["phy_cid"])
        t_idx = int(r["tetrode"]) - 1
        sparsity_mask[u_idx, 4 * t_idx : 4 * t_idx + 4] = True
    sparsity = sc.ChannelSparsity(
        mask=sparsity_mask,
        unit_ids=sorting.unit_ids,
        channel_ids=np.arange(n_channels, dtype=np.int32),
    )

    sa = sc.SortingAnalyzer(
        sorting=sorting,
        recording=None,
        format="memory",
        sparsity=sparsity,
        rec_attributes={
            "sampling_frequency": float(sampling_rate),
            "channel_ids": np.arange(n_channels, dtype=np.int32),
            "num_channels": int(n_channels),
            "num_samples": [int(n_total_samples)],
            "dtype": "float32",
            "is_filtered": True,
            "probegroup": probegroup,
            "properties": {"group": channel_shanks},
        },
    )

    logger.info(
        f"  Computing official SortingAnalyzer extensions across {n_units} units "
        f"(up to {sa_max_waveforms_per_unit:,} waveforms/unit)..."
    )
    sa.compute("random_spikes", method="uniform", max_spikes_per_unit=sa_max_waveforms_per_unit, seed=random_seed)
    rs_inds = sa.get_extension("random_spikes").get_data()

    wf_sub_sparse = _read_sorted_tetrode_subset_waveforms(
        rs_tetrode_ids=sorted_tetrode_ids[rs_inds],
        rs_local_indices=sorted_local_indices[rs_inds],
        temp_buffer_dir=temp_buffer_dir,
        n_pts=n_pts,
        n_wires=4,
    )
    wf_ext = get_extension_class("waveforms")(sa)
    wf_ext.params = {
        "ms_before": float(effective_pre_thr) / float(sampling_rate) * 1000.0,
        "ms_after": float(n_pts - effective_pre_thr) / float(sampling_rate) * 1000.0,
        "dtype": "float32",
    }
    wf_ext.run_info = {"run_completed": True, "runtime_s": 0.0}
    wf_ext.data["waveforms"] = wf_sub_sparse
    sa.extensions["waveforms"] = wf_ext

    sa.compute("templates", operators=["average", "std", "median"])
    sa.compute("template_similarity")
    sim_ext = sa.get_extension("template_similarity")
    if sim_ext is not None and "template_similarity" in sim_ext.data:
        sim_mat = np.nan_to_num(sim_ext.data["template_similarity"], nan=0.0, posinf=1.0, neginf=0.0)
        np.fill_diagonal(sim_mat, 1.0)
        sim_ext.data["template_similarity"] = sim_mat

    sa.compute("template_metrics", include_multi_channel_metrics=False)
    sa.compute("unit_locations")
    sa.compute("correlograms")
    sa.compute("isi_histograms")
    sa.compute("quality_metrics", metric_names=["firing_rate", "isi_violation", "presence_ratio"])

    sa.save_as(format="binary_folder", folder=staging_dir / "spikeinterface_analyzer")
    sorting.save(folder=staging_dir / "spikeinterface_sorting")

    qm_df = sa.get_extension("quality_metrics").get_data()
    qm_df.to_csv(staging_dir / "spikeinterface_quality_metrics.csv")
    tm_df = sa.get_extension("template_metrics").get_data()
    tm_df.to_csv(staging_dir / "spikeinterface_template_metrics.csv")
    return sa


def _stream_100pct_phy_waveforms(
    phy_dir: Path,
    sorted_tetrode_ids: np.ndarray,
    sorted_local_indices: np.ndarray,
    active_tetrodes: list[int],
    temp_buffer_dir: Path,
    tetrode_global_starts: dict[int, int],
    tetrode_event_counts: dict[int, int],
    orig_to_new_order: np.ndarray,
    n_total: int,
    n_pts: int,
    save_raw_copy: bool,
) -> None:
    """Stream 100% of aligned waveforms into `_phy_spikes_subset.waveforms.npy` via memmap."""
    sub_wf_path = phy_dir / "_phy_spikes_subset.waveforms.npy"
    sub_wf_mmap = np.lib.format.open_memmap(
        sub_wf_path,
        mode="w+",
        dtype=np.float32,
        shape=(n_total, n_pts, 4),
    )
    try:
        for t_idx in active_tetrodes:
            wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
            if not wf_path.exists():
                continue
            wf_k = np.load(wf_path, mmap_mode="r")
            try:
                n_k = tetrode_event_counts[t_idx]
                start_g = tetrode_global_starts[t_idx]
                dest_idx = orig_to_new_order[start_g : start_g + n_k]
                for c_s in range(0, n_k, 50000):
                    c_e = min(c_s + 50000, n_k)
                    sub_wf_mmap[dest_idx[c_s:c_e]] = wf_k[c_s:c_e]
            finally:
                close_mmap_safely(wf_k)
                del wf_k
            trim_process_memory()
    finally:
        close_mmap_safely(sub_wf_mmap)
        del sub_wf_mmap
        trim_process_memory()

    np.save(phy_dir / "_phy_spikes_subset.spikes.npy", np.arange(n_total, dtype=np.int64))

    sub_ch_mmap = np.lib.format.open_memmap(
        phy_dir / "_phy_spikes_subset.channels.npy",
        mode="w+",
        dtype=np.int32,
        shape=(n_total, 4),
    )
    try:
        for c_s in range(0, n_total, 100000):
            c_e = min(c_s + 100000, n_total)
            t_vec = sorted_tetrode_ids[c_s:c_e].astype(np.int32)
            sub_ch_mmap[c_s:c_e] = (4 * t_vec[:, None] + np.arange(4, dtype=np.int32)[None, :]).astype(np.int32)
    finally:
        close_mmap_safely(sub_ch_mmap)
        del sub_ch_mmap
        trim_process_memory()

    if save_raw_copy:
        shutil.copyfile(sub_wf_path, phy_dir / "raw_waveforms.npy")


def verify_phy_in_subprocess(phy_dir: Path, expected_spikes: int, expected_units: int, has_pc: bool) -> None:
    """Validate Phy folder via `phylib.io.model.load_model` inside an isolated subprocess to prevent mmap file locks."""
    params_str = str((phy_dir / "params.py").resolve()).replace("\\", "/")
    verify_code = (
        f"import numpy as np, phylib.io.model; "
        f"m = phylib.io.model.load_model(r'{params_str}'); "
        f"assert m.n_spikes == {expected_spikes}, f'spike mismatch: {{m.n_spikes}} != {expected_spikes}'; "
        f"assert m.n_templates == {expected_units}, f'template mismatch: {{m.n_templates}} != {expected_units}'; "
        f"assert len(m.cluster_ids) == {expected_units}, f'cluster count mismatch: {{len(m.cluster_ids)}} != {expected_units}'; "
        f"assert np.array_equal(m.cluster_ids, np.arange({expected_units})), 'cluster IDs not contiguous 0..K-1'; "
        f"assert m.amplitudes is not None and len(m.amplitudes) == {expected_spikes}, 'amplitudes missing or wrong length'; "
        f"assert np.isfinite(m.amplitudes).all(), 'non-finite amplitudes'; "
        f"assert m.channel_shanks is not None and int(np.max(m.channel_shanks)) >= 0, 'channel_shanks missing'; "
        + ("assert m.features is not None, 'pc_features missing'; " if has_pc else "")
        + "m.close(); "
        + f"print(f'Phylib validation passed: {{m.n_spikes:,}} spikes, {{m.n_templates}} templates, {{len(m.cluster_ids)}} clusters.')"
    )
    res = subprocess.run([sys.executable, "-c", verify_code], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Phylib staging verification failed:\n{res.stderr}\n{res.stdout}")
    logger.info(f"    {res.stdout.strip()}")


# =============================================================================
# Main Tetrode Snippet Sorting Pipeline
# =============================================================================
def sort_tetrode_spikes_ms5_aligned(
    plx_path: str | Path,
    output_dir: str | Path,
    n_channels: int = 64,
    tetrodes_spec: str | None = None,
    probe_pitch: float = 25.0,
    npca_per_channel: int = 3,
    npca_per_subdivision: int = 10,
    detect_threshold_sigma: float = 0.0,
    min_amplitude_uv: float | None = None,
    detect_sign: int = -1,
    waveform_samples_per_cluster: int = 500,
    all_waveforms: bool = False,
    skip_alignment: bool = False,
    skip_stage1_alignment: bool = False,
    align_target_sample: int | None = None,
    align_search_left: int = 4,
    align_search_right: int = 8,
    align_oversample: int = 5,
    edge_pad_mode: str = "taper",
    max_template_shift: int = 6,
    save_full_waveforms: bool = False,
    apply_auto_groups: bool = True,
    subtract_baseline: bool = True,
    recording_duration_sec: float | None = None,
    tolerance_samples: int = 6,
    apply_car: bool = False,
    car_operator: str = "median",
    online_car_groups: str | None = None,
    block_duration_sec: float = 1800.0,
    classifier_max_snippets: int = 200,
    scheme3_memory_blocks: int = 1,
    large_cluster_classifier: str = "knn",
    normalize_wires: bool = True,
    max_cluster_samples: int = 300000,
    max_threads: int | None = None,
    random_seed: int = 42,
) -> Path:
    """Run alignment-enhanced official MountainSort5 + SpikeInterface tetrode snippet sorting pipeline."""
    plx_path = Path(plx_path).resolve()
    target_output_dir = Path(output_dir).resolve()
    if not plx_path.exists():
        raise FileNotFoundError(f"Input PLX file not found: {plx_path}")
    if n_channels <= 0 or n_channels % 4 != 0:
        raise ValueError(f"--n-channels must be a positive multiple of 4, got {n_channels}.")
    if scheme3_memory_blocks < 0:
        raise ValueError(f"--scheme3-memory-blocks must be >= 0, got {scheme3_memory_blocks}.")
    if large_cluster_classifier not in ("knn", "ms5"):
        raise ValueError(
            f"--large-cluster-classifier must be 'knn' or 'ms5', got {large_cluster_classifier!r}."
        )

    car_groups_list, chan_to_car_group = parse_online_car_groups(online_car_groups, n_channels=n_channels)

    target_output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging_parent = target_output_dir.parent
    staging_dir = Path(tempfile.mkdtemp(prefix=f".staging_{target_output_dir.name}_", dir=str(staging_parent)))
    log_path = staging_dir / "sorting_pipeline.log"
    setup_pipeline_logging(log_file=log_path)

    t_start = time.time()
    n_tetrodes = n_channels // 4
    selected_tetrodes = parse_tetrode_selection(tetrodes_spec, n_tetrodes=n_tetrodes)
    export_all_waveforms = bool(all_waveforms or waveform_samples_per_cluster <= 0)

    logger.info("=" * 70)
    logger.info("  Aligned Tetrode Snippet Sorting Pipeline (Official SI + MS5 Scheme 1/3)")
    logger.info("=" * 70)
    logger.info(f"  Input PLX        : {plx_path}")
    logger.info(f"  Output directory : {target_output_dir}")
    logger.info(f"  Selected tetrodes: {sorted(selected_tetrodes)} ({len(selected_tetrodes)}/{n_tetrodes})")
    logger.info(f"  Edge pad mode    : {edge_pad_mode} | Spline oversample: {align_oversample}x")
    logger.info(f"  Baseline zeroing : {'Enabled' if subtract_baseline else 'Disabled'}")
    logger.info(f"  Wire MAD norm    : {'Enabled (feature-space only)' if normalize_wires else 'Disabled'}")
    if block_duration_sec > 0:
        mem_tag = "unlimited" if scheme3_memory_blocks == 0 else f"{scheme3_memory_blocks} block(s)"
        logger.info(
            f"  MS5 Scheme 3     : Enabled ({block_duration_sec:.0f}s/block, max {classifier_max_snippets} proto/unit, "
            f"memory={mem_tag})"
        )
    else:
        logger.info("  MS5 Scheme 3     : Disabled (single-block Scheme 1/2)")
    logger.info(
        f"  Large-sample clf : {large_cluster_classifier} (> {max_cluster_samples:,} spikes/block)"
    )
    if car_groups_list:
        grp_summary = "; ".join(f"G{i+1}: ch {g[0]}..{g[-1]} ({len(g)}ch)" for i, g in enumerate(car_groups_list))
        logger.info(f"  Online CAR groups: {grp_summary}")
        if apply_car:
            logger.warning(
                "  [Guard] Both --online-car-groups and --apply-car are active; online grouped CAR was already applied prior to snippet capture."
            )
    logger.info(f"  Intra-tetrode CAR: {'Enabled (' + car_operator + ')' if apply_car else 'Disabled (zero-whitening)'}")

    try:
        return _execute_aligned_pipeline(
            plx_path=plx_path,
            target_output_dir=target_output_dir,
            staging_dir=staging_dir,
            t_start=t_start,
            n_channels=n_channels,
            n_tetrodes=n_tetrodes,
            selected_tetrodes=selected_tetrodes,
            probe_pitch=probe_pitch,
            npca_per_channel=npca_per_channel,
            npca_per_subdivision=npca_per_subdivision,
            detect_threshold_sigma=detect_threshold_sigma,
            min_amplitude_uv=min_amplitude_uv,
            detect_sign=detect_sign,
            waveform_samples_per_cluster=waveform_samples_per_cluster,
            export_all_waveforms=export_all_waveforms,
            skip_alignment=skip_alignment,
            skip_stage1_alignment=skip_stage1_alignment,
            align_target_sample=align_target_sample,
            align_search_left=align_search_left,
            align_search_right=align_search_right,
            align_oversample=align_oversample,
            edge_pad_mode=edge_pad_mode,
            max_template_shift=max_template_shift,
            save_full_waveforms=save_full_waveforms,
            apply_auto_groups=apply_auto_groups,
            subtract_baseline=subtract_baseline,
            recording_duration_sec=recording_duration_sec,
            tolerance_samples=tolerance_samples,
            apply_car=apply_car,
            car_operator=car_operator,
            online_car_groups=online_car_groups,
            car_groups_list=car_groups_list,
            chan_to_car_group=chan_to_car_group,
            block_duration_sec=block_duration_sec,
            classifier_max_snippets=classifier_max_snippets,
            scheme3_memory_blocks=scheme3_memory_blocks,
            large_cluster_classifier=large_cluster_classifier,
            normalize_wires=normalize_wires,
            max_cluster_samples=max_cluster_samples,
            max_threads=max_threads,
            random_seed=random_seed,
        )
    except Exception:
        for h in list(logger.handlers):
            if isinstance(h, logging.FileHandler):
                h.close()
                logger.removeHandler(h)
        shutil.rmtree(staging_dir, ignore_errors=True)
        raise


def _execute_aligned_pipeline(
    *,
    plx_path: Path,
    target_output_dir: Path,
    staging_dir: Path,
    t_start: float,
    n_channels: int,
    n_tetrodes: int,
    selected_tetrodes: set[int],
    probe_pitch: float,
    npca_per_channel: int,
    npca_per_subdivision: int,
    detect_threshold_sigma: float,
    min_amplitude_uv: float | None,
    detect_sign: int,
    waveform_samples_per_cluster: int,
    export_all_waveforms: bool,
    skip_alignment: bool,
    skip_stage1_alignment: bool,
    align_target_sample: int | None,
    align_search_left: int,
    align_search_right: int,
    align_oversample: int,
    edge_pad_mode: str,
    max_template_shift: int,
    save_full_waveforms: bool,
    apply_auto_groups: bool,
    subtract_baseline: bool,
    recording_duration_sec: float | None,
    tolerance_samples: int,
    apply_car: bool,
    car_operator: str,
    online_car_groups: str | None,
    car_groups_list: list[list[int]],
    chan_to_car_group: dict[int, int],
    block_duration_sec: float,
    classifier_max_snippets: int,
    scheme3_memory_blocks: int,
    large_cluster_classifier: str,
    normalize_wires: bool,
    max_cluster_samples: int,
    max_threads: int | None,
    random_seed: int,
) -> Path:
    # Step 1: Parse PLX headers & determine clock/frame geometry
    plx_hdr = read_plx_binary_header_info(plx_path)
    plx_version = plx_hdr["version"]
    num_points_wave = plx_hdr["n_pts_wave"]
    num_points_pre_thr = plx_hdr["n_pre_thr"]
    ad_freq_hz = float(plx_hdr["ad_freq"])

    reader = neo.rawio.PlexonRawIO(filename=str(plx_path))
    reader.parse_header()

    sampling_rate = float(ad_freq_hz)
    try:
        ss_fs = float(reader._global_ssampling_rate)
        if ss_fs > 0:
            clock_ratio = ss_fs / ad_freq_hz
        else:
            clock_ratio = 1.0
    except Exception:
        clock_ratio = 1.0

    target_sample = (
        int(align_target_sample)
        if align_target_sample is not None
        else max(1, min(num_points_wave - 2, num_points_pre_thr + 1))
    )
    if target_sample < 0 or target_sample >= num_points_wave:
        raise ValueError(f"--align-target-sample {target_sample} out of range [0, {num_points_wave - 1}].")

    run_stage1 = (not skip_alignment) and (not skip_stage1_alignment)
    run_stage2 = not skip_alignment
    effective_pre_thr = target_sample if run_stage1 else num_points_pre_thr

    rec_duration_sec, dur_source = determine_recording_duration(reader, user_duration_sec=recording_duration_sec)
    logger.info(
        f"  PLX v{plx_version} | fs={sampling_rate:.0f} Hz (clock_ratio={clock_ratio:.3f}) | "
        f"Wave={num_points_wave} pts | PreThr={num_points_pre_thr} -> align target={target_sample}"
    )
    if rec_duration_sec is not None:
        logger.info(f"  Recording duration: {rec_duration_sec:.2f} s ({rec_duration_sec / 60:.1f} min) [{dur_source}]")
    else:
        logger.info("  Recording duration: unavailable from metadata; firing rates reported as NaN.")

    # Step 2: Map physical channels 1..N_channels (unit_id == 0 unclassified triggers)
    chan_to_spike_idx: dict[int, int] = {}
    online_sorted_count = 0
    for spike_idx, (ch_id, u_id) in enumerate(reader.internal_unit_ids):
        if u_id == 0 and ch_id not in chan_to_spike_idx:
            chan_to_spike_idx[ch_id] = spike_idx
        elif u_id > 0:
            c = reader.spike_count(0, 0, spike_idx)
            if c > 0:
                online_sorted_count += c
    if online_sorted_count > 0:
        logger.warning(
            f"  PLX contains {online_sorted_count:,} online-sorted tags; sorting unclassified (unit_id == 0) waveforms."
        )

    temp_buffer_dir = staging_dir / "_temp_tetrode_buffers"
    temp_buffer_dir.mkdir(parents=True, exist_ok=True)

    active_tetrodes: list[int] = []
    tetrode_event_counts: dict[int, int] = {}
    tetrode_global_starts: dict[int, int] = {}
    all_spike_times_list: list[np.ndarray] = []
    all_spike_clusters_list: list[np.ndarray] = []
    all_spike_amplitudes_uv_list: list[np.ndarray] = []
    all_tetrode_ids_list: list[np.ndarray] = []
    all_local_indices_list: list[np.ndarray] = []

    unit_records: list[dict[str, Any]] = []
    alignment_diag_rows: list[dict[str, Any]] = []
    phy_unit_counter = 0
    global_event_counter = 0
    refractory_samples = int(0.0015 * sampling_rate * clock_ratio)

    # Step 3: Per-tetrode disk streaming + Stage 1/Stage 2 Alignment + Official MS5 Clustering
    for t_idx in range(n_tetrodes):
        tetrode_num = t_idx + 1
        if tetrode_num not in selected_tetrodes:
            continue

        phys_chans = [4 * t_idx + 1 + w for w in range(4)]
        phy_chans = [4 * t_idx + w for w in range(4)]
        if any(ch not in chan_to_spike_idx for ch in phys_chans):
            logger.info(f"  Tetrode {tetrode_num:2d}/{n_tetrodes}: Missing channel stream. Skipping.")
            continue

        wire_spike_indices = [chan_to_spike_idx[ch] for ch in phys_chans]
        wire_counts = [reader.spike_count(0, 0, idx) for idx in wire_spike_indices]
        if max(wire_counts) == 0:
            logger.info(f"  Tetrode {tetrode_num:2d}/{n_tetrodes}: Silent (0 events).")
            continue

        raw_timestamps = [
            np.asarray(reader.get_spike_timestamps(0, 0, idx), dtype=np.int64) for idx in wire_spike_indices
        ]
        is_synced = len(set(wire_counts)) == 1 and all(
            np.array_equal(raw_timestamps[0], raw_timestamps[w]) for w in range(1, 4)
        )
        if is_synced:
            t_timestamps = raw_timestamps[0].copy()
            idx_wire_matrix = None
            n_spk = len(t_timestamps)
            logger.info(f"  Tetrode {tetrode_num:2d}/{n_tetrodes}: Synchronized 4-wire stream ({n_spk:,} events).")
        else:
            t_timestamps, idx_wire_matrix = match_and_merge_tetrode_spikes_windowed(
                raw_timestamps,
                tolerance_samples=tolerance_samples,
            )
            n_spk = len(t_timestamps)
            logger.info(
                f"  Tetrode {tetrode_num:2d}/{n_tetrodes}: Plan A union (tol={tolerance_samples}) -> "
                f"{n_spk:,} unified events from {sum(wire_counts):,} triggers (100% preserved)."
            )

        if n_spk == 0:
            continue

        wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
        t_waveforms_4ch = np.lib.format.open_memmap(
            wf_path,
            mode="w+",
            dtype=np.float32,
            shape=(n_spk, num_points_wave, 4),
        )
        pre_pts = min(num_points_pre_thr, 16)

        try:
            wire_gains_uv = [get_channel_gain_to_uv(reader, idx, plx_version) for idx in wire_spike_indices]
            ensure_reader_memmap(reader)
            for w in range(4):
                wire_raw = reader.get_spike_raw_waveforms(0, 0, wire_spike_indices[w]).squeeze(axis=1)
                if wire_raw.shape[1] != num_points_wave:
                    raise ValueError(
                        f"Tetrode {tetrode_num} wire {w}: waveform len {wire_raw.shape[1]} != header {num_points_wave}"
                    )
                gain_w = wire_gains_uv[w]
                if is_synced or idx_wire_matrix is None:
                    for c_s in range(0, n_spk, 50000):
                        c_e = min(c_s + 50000, n_spk)
                        chunk_uv = wire_raw[c_s:c_e].astype(np.float32) * gain_w
                        if subtract_baseline and pre_pts > 0:
                            chunk_uv -= np.median(chunk_uv[:, :pre_pts], axis=1, keepdims=True)
                        t_waveforms_4ch[c_s:c_e, :, w] = chunk_uv
                else:
                    w_active = idx_wire_matrix[:, w] != -1
                    dest_indices = np.flatnonzero(w_active)
                    src_indices = idx_wire_matrix[w_active, w]
                    for c_s in range(0, len(dest_indices), 50000):
                        c_e = min(c_s + 50000, len(dest_indices))
                        chunk_uv = wire_raw[src_indices[c_s:c_e]].astype(np.float32) * gain_w
                        if subtract_baseline and pre_pts > 0:
                            chunk_uv -= np.median(chunk_uv[:, :pre_pts], axis=1, keepdims=True)
                        t_waveforms_4ch[dest_indices[c_s:c_e], :, w] = chunk_uv
                del wire_raw

            t_waveforms_4ch.flush()
            release_reader_memmap(reader)
            del raw_timestamps
            if idx_wire_matrix is not None:
                del idx_wire_matrix

            if apply_car:
                apply_spikeinterface_car_to_snippets(
                    t_waveforms_4ch, sampling_rate=sampling_rate, operator=car_operator
                )
                t_waveforms_4ch.flush()

            # Amplitude / MAD gating prior to alignment (Cluster 0 stays isolated per tetrode)
            active_inds: np.ndarray | None = None
            if (min_amplitude_uv is not None and min_amplitude_uv > 0) or (detect_threshold_sigma > 0):
                use_p2p = min_amplitude_uv is not None and min_amplitude_uv > 0
                if use_p2p:
                    thr_uv = float(min_amplitude_uv)
                    gate_mode = "p2p"
                else:
                    pre_end = max(1, min(num_points_pre_thr, 16))
                    n_est = min(n_spk, 50000)
                    est_inds = (np.arange(0, n_est, dtype=np.int64) * n_spk) // n_est
                    est_base = np.concatenate(
                        [
                            np.asarray(t_waveforms_4ch[est_inds[s : s + 10000], :pre_end, :], dtype=np.float32)
                            for s in range(0, n_est, 10000)
                        ],
                        axis=0,
                    )
                    mad_sigma = compute_mad_noise_sigma(est_base)
                    del est_base
                    thr_uv = float(detect_threshold_sigma * mad_sigma)
                    gate_mode = f"{detect_threshold_sigma:.1f}xMAD"

                amp_vec = np.empty(n_spk, dtype=np.float32)
                for c_s in range(0, n_spk, 50000):
                    c_e = min(c_s + 50000, n_spk)
                    c_wf = t_waveforms_4ch[c_s:c_e]
                    if use_p2p:
                        amp_vec[c_s:c_e] = np.max(np.ptp(c_wf, axis=1), axis=1)
                    elif detect_sign < 0:
                        amp_vec[c_s:c_e] = -np.min(c_wf, axis=(1, 2))
                    else:
                        amp_vec[c_s:c_e] = np.max(c_wf, axis=(1, 2))

                active_mask = amp_vec >= thr_uv
                del amp_vec
                n_active = int(np.sum(active_mask))
                if n_active < n_spk:
                    active_inds = np.flatnonzero(active_mask)
                logger.info(
                    f"    Gate ({gate_mode} >= {thr_uv:.1f} uV): {n_active:,}/{n_spk:,} active "
                    f"({n_spk - n_active:,} -> per-tetrode Noise)."
                )
                del active_mask

            n_active_spks = len(active_inds) if active_inds is not None else n_spk

            # Stage 1: Sub-sample CubicSpline rigid 4-wire trough alignment on active spikes
            stage1_diag = {
                "n_aligned": 0,
                "before_trough_median": float("nan"),
                "before_trough_iqr": float("nan"),
                "before_trough_p05": float("nan"),
                "before_trough_p95": float("nan"),
                "after_trough_median": float("nan"),
                "after_trough_iqr": float("nan"),
            }
            if run_stage1 and n_active_spks >= 1:
                t_aln0 = time.time()
                stage1_diag = align_tetrode_snippets_spline(
                    t_waveforms_4ch=t_waveforms_4ch,
                    t_timestamps=t_timestamps,
                    active_inds=active_inds,
                    pre_thr=num_points_pre_thr,
                    target_sample=target_sample,
                    search_left=align_search_left,
                    search_right=align_search_right,
                    oversample=align_oversample,
                    detect_sign=detect_sign,
                    edge_pad_mode=edge_pad_mode,
                    clock_ratio=clock_ratio,
                )
                logger.info(
                    f"    Stage 1 CubicSpline aligned {n_active_spks:,} spikes in {time.time() - t_aln0:.1f}s "
                    f"(trough median {stage1_diag['before_trough_median']:.2f} -> {stage1_diag['after_trough_median']:.2f}, "
                    f"IQR {stage1_diag['before_trough_iqr']:.2f} -> {stage1_diag['after_trough_iqr']:.2f})."
                )

            # Estimate per-wire baseline MAD sigma (used for feature-space diagonal normalization & diagnostics)
            wire_mad_scales = estimate_per_wire_baseline_sigma(t_waveforms_4ch, pre_pts=pre_pts)
            wire_scales = wire_mad_scales if normalize_wires else None
            car_grp_ids = sorted({chan_to_car_group[ch] for ch in phys_chans if ch in chan_to_car_group})
            car_grp_label = ",".join(f"G{g}" for g in car_grp_ids) if car_grp_ids else "undeclared"
            logger.info(
                f"    Online CAR={car_grp_label} | Wire MAD (uV)=[{', '.join(f'{v:.1f}' for v in wire_mad_scales)}]"
            )

            # Stage 2: Official MountainSort 5 Scheme 1 / Scheme 3 Drift-Tracking Block Clustering
            npca_joint = max(2, min(npca_per_channel * 4, n_active_spks, num_points_wave * 4))
            if n_active_spks < 2:
                sub_labels = np.zeros(n_spk, dtype=np.int32)
            else:
                sub_labels = run_official_ms5_scheme3_blocks(
                    t_waveforms_4ch=t_waveforms_4ch,
                    t_timestamps=t_timestamps,
                    active_inds=active_inds,
                    wire_scales=wire_scales,
                    npca_joint=npca_joint,
                    npca_per_subdivision=npca_per_subdivision,
                    max_cluster_samples=max_cluster_samples,
                    max_threads=max_threads,
                    run_stage2=run_stage2,
                    max_template_shift=max_template_shift,
                    edge_pad_mode=edge_pad_mode,
                    detect_sign=detect_sign,
                    target_sample=target_sample,
                    clock_ratio=clock_ratio,
                    block_duration_sec=block_duration_sec,
                    eff_fs=sampling_rate * clock_ratio,
                    classifier_max_snippets=classifier_max_snippets,
                    large_cluster_classifier=large_cluster_classifier,
                    scheme3_memory_blocks=scheme3_memory_blocks,
                )
                logger.info(f"    Stage 2 Final MS5: {int(np.max(sub_labels))} active unit(s).")

            np.maximum(t_timestamps, 0, out=t_timestamps)

            # Export final aligned 12D per-wire PC features for Phy FeatureView directly into disk memmap
            feat_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_feat.npy"
            stream_per_wire_pca_memmap(t_waveforms_4ch, feat_path=feat_path, npca_per_channel=npca_per_channel)

            # Map local labels (1..K followed by 0 per-tetrode noise if present) to contiguous global 0..K_total-1
            unique_local = sorted([int(x) for x in np.unique(sub_labels)], key=lambda v: (v == 0, v))
            t_global_clusters = np.empty(n_spk, dtype=np.int32)
            t_amplitudes_uv = np.zeros(n_spk, dtype=np.float32)
            unit_trough_positions: list[int] = []

            for l_lbl in unique_local:
                u_indices = np.flatnonzero(sub_labels == l_lbl)
                n_u = len(u_indices)
                if n_u == 0:
                    continue

                phy_cid = phy_unit_counter
                phy_unit_counter += 1
                t_global_clusters[u_indices] = phy_cid

                # Exact mean aligned 4-wire template in physical uV (chunked over 100% of unit spikes)
                mean_sum = np.zeros((num_points_wave, 4), dtype=np.float64)
                for c_s in range(0, n_u, 50000):
                    c_inds = u_indices[c_s : c_s + 50000]
                    mean_sum += np.sum(t_waveforms_4ch[c_inds], axis=0, dtype=np.float64)
                mean_tmpl = (mean_sum / float(n_u)).astype(np.float32)

                p2p_wires = np.ptp(mean_tmpl, axis=0)
                best_wire = int(np.argmax(p2p_wires))
                primary_ch = phy_chans[best_wire]
                p2p_val = float(p2p_wires[best_wire])

                sum_sq = 0.0
                mean_w64 = mean_tmpl[:, best_wire].astype(np.float64)
                for c_s in range(0, n_u, 50000):
                    c_inds = u_indices[c_s : c_s + 50000]
                    diff = t_waveforms_4ch[c_inds, :, best_wire].astype(np.float64) - mean_w64
                    sum_sq += float(np.sum(diff * diff))
                noise_std_w = float(np.sqrt(sum_sq / (n_u * num_points_wave)) + 1e-6)
                snr = float(p2p_val / noise_std_w)

                # Directional physical amplitude (positive uV magnitude on primary wire; zero artificial scaling)
                for c_s in range(0, n_u, 50000):
                    c_inds = u_indices[c_s : c_s + 50000]
                    wfs_w = t_waveforms_4ch[c_inds, :, best_wire]
                    if detect_sign < 0:
                        amps_uv = np.maximum(0.0, -np.min(wfs_w, axis=1))
                    else:
                        amps_uv = np.maximum(0.0, np.max(wfs_w, axis=1))
                    t_amplitudes_uv[c_inds] = amps_uv.astype(np.float32)

                u_times = t_timestamps[u_indices]
                if len(u_times) > 1:
                    isis = np.diff(np.sort(u_times))
                    viol_ratio = float(np.sum(isis < refractory_samples) / (len(u_times) - 1))
                else:
                    viol_ratio = 0.0

                if l_lbl == 0:
                    auto_qc = "threshold_rejected"
                    group_lbl = "noise"
                else:
                    unit_trough_positions.append(
                        int(
                            np.argmin(mean_tmpl[:, best_wire])
                            if detect_sign < 0
                            else np.argmax(mean_tmpl[:, best_wire])
                        )
                    )
                    if viol_ratio < 0.015 and snr > 2.5 and n_u >= 50:
                        auto_qc = "good"
                    elif n_u >= 20:
                        auto_qc = "mua"
                    else:
                        auto_qc = "insufficient_spikes" if n_u < 20 else "noise"
                    group_lbl = ("good" if auto_qc == "good" else ("mua" if auto_qc == "mua" else "noise"))
                    if not apply_auto_groups:
                        group_lbl = "unsorted"

                unit_records.append(
                    {
                        "phy_cid": phy_cid,
                        "tetrode": tetrode_num,
                        "local_label": l_lbl,
                        "phy_chans": list(phy_chans),
                        "primary_ch": primary_ch,
                        "n_spikes": n_u,
                        "p2p_uv": p2p_val,
                        "snr": snr,
                        "isi_violation_rate": viol_ratio,
                        "auto_qc": auto_qc,
                        "group": group_lbl,
                    }
                )

            alignment_diag_rows.append(
                {
                    "tetrode": tetrode_num,
                    "online_car_group": car_grp_label,
                    "wire_mad_uv": ";".join(f"{v:.2f}" for v in wire_mad_scales),
                    "n_events": n_spk,
                    "n_active": n_active_spks,
                    "n_noise": n_spk - n_active_spks,
                    "before_trough_median": stage1_diag["before_trough_median"],
                    "before_trough_iqr": stage1_diag["before_trough_iqr"],
                    "before_trough_p05": stage1_diag["before_trough_p05"],
                    "before_trough_p95": stage1_diag["before_trough_p95"],
                    "after_stage1_trough_median": stage1_diag["after_trough_median"],
                    "after_stage1_trough_iqr": stage1_diag["after_trough_iqr"],
                    "final_unit_template_trough_min": min(unit_trough_positions) if unit_trough_positions else -1,
                    "final_unit_template_trough_max": max(unit_trough_positions) if unit_trough_positions else -1,
                }
            )

            active_tetrodes.append(t_idx)
            tetrode_event_counts[t_idx] = n_spk
            tetrode_global_starts[t_idx] = global_event_counter
            global_event_counter += n_spk

            all_spike_times_list.append(t_timestamps)
            all_spike_clusters_list.append(t_global_clusters)
            all_spike_amplitudes_uv_list.append(t_amplitudes_uv)
            all_tetrode_ids_list.append(np.full(n_spk, t_idx, dtype=np.int16))
            all_local_indices_list.append(np.arange(n_spk, dtype=np.int32))
        finally:
            close_mmap_safely(t_waveforms_4ch)
            del t_waveforms_4ch
            release_reader_memmap(reader)
            trim_process_memory()

    if not all_spike_times_list or len(unit_records) == 0:
        raise RuntimeError(f"No valid spikes found on selected tetrodes {sorted(selected_tetrodes)} in {plx_path}")

    # Step 4: Global chronological merge (timestamps in native ss_fs / spike_times frame)
    logger.info("  Assembling chronological global spike stream...")
    raw_spike_times = np.concatenate(all_spike_times_list).astype(np.int64)
    raw_phy_clusters = np.concatenate(all_spike_clusters_list).astype(np.int32)
    raw_amps_uv = np.concatenate(all_spike_amplitudes_uv_list).astype(np.float32)
    raw_tetrode_ids = np.concatenate(all_tetrode_ids_list).astype(np.int16)
    raw_local_indices = np.concatenate(all_local_indices_list).astype(np.int32)
    del (
        all_spike_times_list,
        all_spike_clusters_list,
        all_spike_amplitudes_uv_list,
        all_tetrode_ids_list,
        all_local_indices_list,
    )

    n_total = len(raw_spike_times)
    n_units = len(unit_records)
    sort_order = np.argsort(raw_spike_times, kind="mergesort")
    orig_to_new_order = np.empty(n_total, dtype=np.int64)
    orig_to_new_order[sort_order] = np.arange(n_total, dtype=np.int64)

    spike_times = raw_spike_times[sort_order]
    phy_spike_clusters = raw_phy_clusters[sort_order]
    spike_amplitudes_uv = raw_amps_uv[sort_order]
    sorted_tetrode_ids = raw_tetrode_ids[sort_order]
    sorted_local_indices = raw_local_indices[sort_order]
    del raw_spike_times, raw_phy_clusters, raw_amps_uv, raw_tetrode_ids, raw_local_indices, sort_order

    eff_fs = float(sampling_rate * clock_ratio)
    n_total_samples = int(spike_times[-1]) + num_points_wave + 1
    if rec_duration_sec is not None and rec_duration_sec > 0:
        n_total_samples = max(n_total_samples, int(round(rec_duration_sec * eff_fs)))
    np.clip(spike_times, 0, n_total_samples - 1, out=spike_times)

    probe, probegroup = create_tetrode_probegroup(n_channels=n_channels, pitch=probe_pitch)
    channel_shanks = probe.shank_ids.astype(np.int32)

    if export_all_waveforms:
        sa_wf_max = max(r["n_spikes"] for r in unit_records) if n_total <= 250000 else 2000
        use_si_phy_waveforms = n_total <= 250000
    else:
        sa_wf_max = max(1, int(waveform_samples_per_cluster))
        use_si_phy_waveforms = True

    # Step 5: Official SpikeInterface SortingAnalyzer & Official `export_to_phy`
    build_official_sorting_analyzer(
        spike_times=spike_times,
        phy_spike_clusters=phy_spike_clusters,
        sorted_tetrode_ids=sorted_tetrode_ids,
        sorted_local_indices=sorted_local_indices,
        unit_records=unit_records,
        temp_buffer_dir=temp_buffer_dir,
        n_channels=n_channels,
        n_pts=num_points_wave,
        effective_pre_thr=effective_pre_thr,
        sampling_rate=eff_fs,
        n_total_samples=n_total_samples,
        probegroup=probegroup,
        channel_shanks=channel_shanks,
        sa_max_waveforms_per_unit=sa_wf_max,
        random_seed=random_seed,
        staging_dir=staging_dir,
    )

    sa_reloaded = sc.load_sorting_analyzer(staging_dir / "spikeinterface_analyzer")
    phy_publish_dir = staging_dir / "phy_publish"
    logger.info("  Exporting Phy dataset via official `spikeinterface.exporters.export_to_phy`...")
    se.export_to_phy(
        sa_reloaded,
        output_folder=phy_publish_dir,
        compute_pc_features=False,
        compute_amplitudes=False,
        add_waveforms=use_si_phy_waveforms,
        copy_binary=False,
        use_relative_path=True,
        remove_if_exists=True,
        additional_properties=["tetrode", "snr", "p2p_uv", "auto_qc"],
    )
    del sa_reloaded
    trim_process_memory()

    # Step 6: Augment official Phy folder with zero-scaled physical uV amplitudes, 12D PC features & reports
    if not use_si_phy_waveforms:
        logger.info(f"  Streaming 100% waveforms ({n_total:,} spikes) to Phy subset...")
        _stream_100pct_phy_waveforms(
            phy_dir=phy_publish_dir,
            sorted_tetrode_ids=sorted_tetrode_ids,
            sorted_local_indices=sorted_local_indices,
            active_tetrodes=active_tetrodes,
            temp_buffer_dir=temp_buffer_dir,
            tetrode_global_starts=tetrode_global_starts,
            tetrode_event_counts=tetrode_event_counts,
            orig_to_new_order=orig_to_new_order,
            n_total=n_total,
            n_pts=num_points_wave,
            save_raw_copy=save_full_waveforms,
        )
    elif save_full_waveforms:
        raw_mmap = np.lib.format.open_memmap(
            phy_publish_dir / "raw_waveforms.npy",
            mode="w+",
            dtype=np.float32,
            shape=(n_total, num_points_wave, 4),
        )
        try:
            for t_idx in active_tetrodes:
                wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
                if not wf_path.exists():
                    continue
                wf_k = np.load(wf_path, mmap_mode="r")
                try:
                    n_k = tetrode_event_counts[t_idx]
                    start_g = tetrode_global_starts[t_idx]
                    dest_idx = orig_to_new_order[start_g : start_g + n_k]
                    for c_s in range(0, n_k, 50000):
                        c_e = min(c_s + 50000, n_k)
                        raw_mmap[dest_idx[c_s:c_e]] = wf_k[c_s:c_e]
                finally:
                    close_mmap_safely(wf_k)
                    del wf_k
        finally:
            close_mmap_safely(raw_mmap)
            del raw_mmap

    # Unlink waveform temp memmaps now that SA & Phy subsets are materialized
    for t_idx in active_tetrodes:
        wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
        if wf_path.exists():
            wf_path.unlink()

    # Stream 12D PC features (N_total, npca_per_channel, 4)
    logger.info("  Streaming pc_features.npy and pc_feature_ind.npy to Phy bundle...")
    pc_mmap = np.lib.format.open_memmap(
        phy_publish_dir / "pc_features.npy",
        mode="w+",
        dtype=np.float32,
        shape=(n_total, npca_per_channel, 4),
    )
    try:
        for t_idx in active_tetrodes:
            feat_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_feat.npy"
            if not feat_path.exists():
                continue
            feat_k = np.load(feat_path, mmap_mode="r")
            try:
                n_k = tetrode_event_counts[t_idx]
                start_g = tetrode_global_starts[t_idx]
                dest_idx = orig_to_new_order[start_g : start_g + n_k]
                for c_s in range(0, n_k, 50000):
                    c_e = min(c_s + 50000, n_k)
                    pc_mmap[dest_idx[c_s:c_e]] = feat_k[c_s:c_e]
            finally:
                close_mmap_safely(feat_k)
                del feat_k
            feat_path.unlink()
            trim_process_memory()
    finally:
        close_mmap_safely(pc_mmap)
        del pc_mmap
        trim_process_memory()

    pc_feature_ind = np.zeros((n_units, 4), dtype=np.int32)
    for r in unit_records:
        pc_feature_ind[r["phy_cid"], :] = r["phy_chans"]
    np.save(phy_publish_dir / "pc_feature_ind.npy", pc_feature_ind)

    # Zero-scaled physical uV amplitudes + identity whitening + shank map + ProbeInterface JSON
    np.save(phy_publish_dir / "amplitudes.npy", spike_amplitudes_uv[:, np.newaxis])
    np.save(phy_publish_dir / "spike_amplitude_uv.npy", spike_amplitudes_uv)
    whitening_eye = np.eye(n_channels, dtype=np.float32)
    np.save(phy_publish_dir / "whitening_mat.npy", whitening_eye)
    np.save(phy_publish_dir / "whitening_mat_inv.npy", whitening_eye)
    np.save(phy_publish_dir / "channel_shanks.npy", channel_shanks)
    pi.write_probeinterface(phy_publish_dir / "probeinterface_probe.json", probegroup)

    if apply_auto_groups:
        with open(phy_publish_dir / "cluster_group.tsv", "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["cluster_id", "group"])
            for r in unit_records:
                writer.writerow([r["phy_cid"], r["group"]])

    # Suite reports & SpikeInterface analyzer folders moved into published Phy root
    for item_name in (
        "spikeinterface_analyzer",
        "spikeinterface_sorting",
        "spikeinterface_quality_metrics.csv",
        "spikeinterface_template_metrics.csv",
    ):
        src_p = staging_dir / item_name
        dst_p = phy_publish_dir / item_name
        if dst_p.exists():
            shutil.rmtree(dst_p) if dst_p.is_dir() else dst_p.unlink()
        shutil.move(str(src_p), str(dst_p))

    with open(phy_publish_dir / "sorting_summary_table.tsv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["cluster_id", "group", "auto_qc", "n_spikes", "ch", "tetrode", "p2p_uv", "snr", "isi_violation_rate", "firing_rate"])
        for r in unit_records:
            fr_str = (
                f"{r['n_spikes'] / rec_duration_sec:.2f}"
                if (rec_duration_sec is not None and rec_duration_sec > 0)
                else "nan"
            )
            writer.writerow(
                [
                    r["phy_cid"],
                    r["group"],
                    r["auto_qc"],
                    r["n_spikes"],
                    r["primary_ch"],
                    r["tetrode"],
                    f"{r['p2p_uv']:.1f}",
                    f"{r['snr']:.2f}",
                    f"{r['isi_violation_rate']:.4f}",
                    fr_str,
                ]
            )

    with open(phy_publish_dir / "alignment_diagnostics.tsv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(
            [
                "tetrode",
                "online_car_group",
                "wire_mad_uv",
                "n_events",
                "n_active",
                "n_noise",
                "before_trough_median",
                "before_trough_iqr",
                "before_trough_p05",
                "before_trough_p95",
                "after_stage1_trough_median",
                "after_stage1_trough_iqr",
                "final_unit_template_trough_min",
                "final_unit_template_trough_max",
            ]
        )
        for d in alignment_diag_rows:
            writer.writerow([d[col] for col in [
                "tetrode", "online_car_group", "wire_mad_uv", "n_events", "n_active", "n_noise",
                "before_trough_median", "before_trough_iqr", "before_trough_p05", "before_trough_p95",
                "after_stage1_trough_median", "after_stage1_trough_iqr",
                "final_unit_template_trough_min", "final_unit_template_trough_max",
            ]])

    session_metadata = {
        "pipeline_script": "sort_tetrode_snippets_ms5_aligned.py",
        "timestamp": datetime.now().isoformat(),
        "input_plx": str(plx_path),
        "plx_version": plx_version,
        "sampling_frequency_hz": sampling_rate,
        "spike_timestamp_rate_hz": eff_fs,
        "clock_ratio": clock_ratio,
        "recording_duration_sec": rec_duration_sec,
        "recording_duration_source": dur_source,
        "num_points_wave": num_points_wave,
        "num_points_pre_thr": num_points_pre_thr,
        "align_target_sample": target_sample,
        "effective_pre_thr": effective_pre_thr,
        "parameters": {
            "n_channels": n_channels,
            "tetrodes": sorted(selected_tetrodes),
            "probe_pitch_um": probe_pitch,
            "npca_per_channel": npca_per_channel,
            "npca_per_subdivision": npca_per_subdivision,
            "detect_threshold_sigma": detect_threshold_sigma,
            "min_amplitude_uv": min_amplitude_uv,
            "detect_sign": detect_sign,
            "subtract_baseline": subtract_baseline,
            "tolerance_samples": tolerance_samples,
            "apply_car": apply_car,
            "car_operator": car_operator,
            "online_car_groups": online_car_groups,
            "online_car_groups_resolved": car_groups_list,
            "block_duration_sec": block_duration_sec,
            "classifier_max_snippets": classifier_max_snippets,
            "scheme3_memory_blocks": scheme3_memory_blocks,
            "large_cluster_classifier": large_cluster_classifier,
            "normalize_wires": normalize_wires,
            "run_stage1_spline_alignment": run_stage1,
            "run_stage2_ms5_alignment": run_stage2,
            "align_search_left": align_search_left,
            "align_search_right": align_search_right,
            "align_oversample": align_oversample,
            "edge_pad_mode": edge_pad_mode,
            "max_template_shift": max_template_shift,
            "waveform_samples_per_cluster": "all" if export_all_waveforms else waveform_samples_per_cluster,
            "all_waveforms": export_all_waveforms,
            "apply_auto_groups": apply_auto_groups,
            "max_cluster_samples": max_cluster_samples,
            "random_seed": random_seed,
        },
        "sorting_summary": {
            "total_events": n_total,
            "n_units_detected": n_units,
            "auto_qc_counts": {
                lbl: sum(1 for r in unit_records if r["auto_qc"] == lbl)
                for lbl in ("good", "mua", "insufficient_spikes", "threshold_rejected")
            },
            "initial_groups_assigned": {
                grp: sum(1 for r in unit_records if r["group"] == grp)
                for grp in ("good", "mua", "unsorted", "noise")
            },
        },
    }
    with open(phy_publish_dir / "sorting_metadata.json", "w", encoding="utf-8") as f:
        json.dump(session_metadata, f, indent=2)

    shutil.rmtree(temp_buffer_dir, ignore_errors=True)

    # Flush logger and copy log before atomic verify + publish
    log_path = staging_dir / "sorting_pipeline.log"
    for h in list(logger.handlers):
        h.flush()
    if log_path.exists():
        shutil.copy2(log_path, phy_publish_dir / "sorting_pipeline.log")

    logger.info("  Step 7: Verifying Phy bundle via `phylib.io.model.load_model` in isolated subprocess...")
    verify_phy_in_subprocess(
        phy_dir=phy_publish_dir,
        expected_spikes=n_total,
        expected_units=n_units,
        has_pc=True,
    )

    for h in list(logger.handlers):
        h.close()
    logger.handlers.clear()

    if target_output_dir.exists():
        shutil.rmtree(target_output_dir)
    shutil.move(str(phy_publish_dir), str(target_output_dir))
    shutil.rmtree(staging_dir, ignore_errors=True)

    elapsed = time.time() - t_start
    print(
        f"[Aligned MS5] Complete in {elapsed:.1f}s ({elapsed / 60:.1f} min) | "
        f"{n_total:,} events across {n_units} clusters -> {target_output_dir}"
    )
    return target_output_dir


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Aligned General-Purpose Tetrode Snippet Sorting (CubicSpline + Official MS5 Scheme 1 + SpikeInterface).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--data-path", type=str, required=True, help="Path to Plexon .plx snippet file.")
    parser.add_argument("--output-dir", type=str, default="./tetrode_ms5_aligned_results", help="Output Phy directory.")
    parser.add_argument("--n-channels", type=int, default=64, help="Total channels (multiple of 4).")
    parser.add_argument("--tetrodes", type=str, default=None, help="Optional 1-indexed tetrode subset (e.g. '1,2' or '1-4').")
    parser.add_argument("--probe-pitch", type=float, default=25.0, help="Nominal contact pitch in um for ProbeInterface/Phy layout.")
    parser.add_argument("--npca-per-channel", type=int, default=3, help="PCA components per wire (3*4 = 12D features per tetrode).")
    parser.add_argument("--npca-per-subdivision", type=int, default=10, help="PCA components per MountainSort5 Isosplit6 subdivision.")
    parser.add_argument("--detect-threshold-sigma", type=float, default=0.0, help="MAD noise multiple gating active spikes (>0 routes sub-threshold to per-tetrode Cluster 0 Noise).")
    parser.add_argument("--min-amplitude-uv", type=float, default=None, help="Explicit minimum peak-to-peak uV threshold (overrides --detect-threshold-sigma).")
    parser.add_argument("--detect-sign", type=int, default=-1, choices=[-1, 1], help="Spike detection polarity (-1 negative trough, 1 positive peak).")
    parser.add_argument("--waveform-samples-per-cluster", type=int, default=500, help="Waveforms sampled per cluster for SortingAnalyzer/Phy (<=0 exports 100%%).")
    parser.add_argument("--all-waveforms", action="store_true", default=False, help="Export 100%% of waveforms into _phy_spikes_subset without subsampling.")
    parser.add_argument("--align-target-sample", type=int, default=None, help="Aligned trough sample index (default: auto PreThr + 1, i.e., 17 on 56-pt PLX).")
    parser.add_argument("--align-search-left", type=int, default=4, help="Samples left of PreThr searched for primary trough.")
    parser.add_argument("--align-search-right", type=int, default=8, help="Samples right of PreThr searched for primary trough (avoids late burst spikes).")
    parser.add_argument("--align-oversample", type=int, default=5, help="CubicSpline sub-sample oversampling factor (5 -> 0.2 sample resolution).")
    parser.add_argument("--edge-pad-mode", type=str, default="taper", choices=["taper", "edge", "roll", "zero"], help="Boundary fill mode when alignment shifts waveform endpoints.")
    parser.add_argument("--max-template-shift", type=int, default=6, help="Maximum Stage-2 MS5 template/peak shift in samples.")
    parser.add_argument("--skip-alignment", action="store_true", default=False, help="Disable both Stage-1 spline alignment and Stage-2 MS5 template alignment.")
    parser.add_argument("--skip-stage1-alignment", action="store_true", default=False, help="Skip Stage-1 spline alignment while keeping Stage-2 MS5 alignment.")
    parser.add_argument("--save-full-waveforms", action="store_true", default=False, help="Also save 100%% waveforms in microvolts to raw_waveforms.npy.")
    parser.add_argument("--apply-auto-groups", action=argparse.BooleanOptionalAction, default=True, help="Write automated good/mua/noise groups to cluster_group.tsv.")
    parser.add_argument("--subtract-baseline", action=argparse.BooleanOptionalAction, default=True, help="Zero per-waveform pre-trigger baseline median (0..PreThr).")
    parser.add_argument("--recording-duration-sec", type=float, default=None, help="Explicit recording duration in seconds if absent from file streams.")
    parser.add_argument("--tolerance-samples", type=int, default=6, help="Plan A temporal window in ticks merging 4-wire triggers (100%% retention).")
    parser.add_argument("--apply-car", action=argparse.BooleanOptionalAction, default=False, help="Apply optional intra-tetrode 4-wire CAR/CMR via SpikeInterface (default False).")
    parser.add_argument("--car-operator", type=str, default="median", choices=["median", "average"], help="CAR/CMR operator when --apply-car is enabled.")
    parser.add_argument("--online-car-groups", type=str, default=None, help="Declare 1-indexed online CAR channel groups used prior to snippet capture (e.g. '1-32;33-64').")
    parser.add_argument("--block-duration-sec", type=float, default=1800.0, help="MS5 Scheme 3 drift-tracking block length in seconds (0 disables chunking -> single-block Scheme 1/2).")
    parser.add_argument("--classifier-max-snippets", type=int, default=200, help="Max prototype snippets per unit fed to official MS5 SnippetClassifier (Scheme 3 tracking & --large-cluster-classifier ms5).")
    parser.add_argument("--scheme3-memory-blocks", type=int, default=1, help="Blocks to retain last-seen unit prototypes in Scheme 3 SnippetClassifier (1 = exact official MS5 previous-block-only; >1 = bounded persistence across silent/unsplit blocks; 0 = unlimited).")
    parser.add_argument("--large-cluster-classifier", type=str, default="knn", choices=["knn", "ms5"], help="Classifier extending isosplit6 labels when block spikes exceed --max-cluster-samples ('knn': density-proportional 5000-proto 12D BLAS-KNN; 'ms5': official MS5 SnippetClassifier).")
    parser.add_argument("--normalize-wires", action=argparse.BooleanOptionalAction, default=True, help="Divide each wire by its pre-trigger baseline MAD inside clustering feature space only (Phy stays uV).")
    parser.add_argument("--max-cluster-samples", type=int, default=300000, help="Max spikes clustered natively by isosplit6 before large-cluster classifier extension.")
    parser.add_argument("--max-threads", type=int, default=None, help="Maximum BLAS/OpenMP/KNN threads.")
    parser.add_argument("--random-seed", type=int, default=42, help="Random seed for reproducible uniform waveform sampling.")

    args = parser.parse_args()
    try:
        sort_tetrode_spikes_ms5_aligned(
            plx_path=args.data_path,
            output_dir=args.output_dir,
            n_channels=args.n_channels,
            tetrodes_spec=args.tetrodes,
            probe_pitch=args.probe_pitch,
            npca_per_channel=args.npca_per_channel,
            npca_per_subdivision=args.npca_per_subdivision,
            detect_threshold_sigma=args.detect_threshold_sigma,
            min_amplitude_uv=args.min_amplitude_uv,
            detect_sign=args.detect_sign,
            waveform_samples_per_cluster=args.waveform_samples_per_cluster,
            all_waveforms=args.all_waveforms,
            skip_alignment=args.skip_alignment,
            skip_stage1_alignment=args.skip_stage1_alignment,
            align_target_sample=args.align_target_sample,
            align_search_left=args.align_search_left,
            align_search_right=args.align_search_right,
            align_oversample=args.align_oversample,
            edge_pad_mode=args.edge_pad_mode,
            max_template_shift=args.max_template_shift,
            save_full_waveforms=args.save_full_waveforms,
            apply_auto_groups=args.apply_auto_groups,
            subtract_baseline=args.subtract_baseline,
            recording_duration_sec=args.recording_duration_sec,
            tolerance_samples=args.tolerance_samples,
            apply_car=args.apply_car,
            car_operator=args.car_operator,
            online_car_groups=args.online_car_groups,
            block_duration_sec=args.block_duration_sec,
            classifier_max_snippets=args.classifier_max_snippets,
            scheme3_memory_blocks=args.scheme3_memory_blocks,
            large_cluster_classifier=args.large_cluster_classifier,
            normalize_wires=args.normalize_wires,
            max_cluster_samples=args.max_cluster_samples,
            max_threads=args.max_threads,
            random_seed=args.random_seed,
        )
    except Exception as exc:
        logger.error(f"Fatal unhandled pipeline error: {exc}", exc_info=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
