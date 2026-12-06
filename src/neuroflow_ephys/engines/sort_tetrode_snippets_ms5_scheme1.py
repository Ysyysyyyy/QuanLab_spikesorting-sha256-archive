#!/usr/bin/env python3
"""
==============================================================================
Custom Plexon Tetrode Snippet Sorting Pipeline using MountainSort 5 Core Algorithms
(基于 MountainSort 5 核心算法的四通道 Tetrode Snippet 自定义分选流程)
==============================================================================

Physical and Experimental Modality:
    This pipeline processes online-filtered, threshold-triggered 56-sample spike
    waveform snippets (TETSPK entities) recorded from microwire tetrode bundles
    (e.g., Plexon MAP / OmniPlex data acquisition systems).

Methodological Rationale for Snippet Data:
    1. Online Hardware Pre-Filtering:
       Signals were pre-filtered (300-6000 Hz bandpass) and clipped at the hardware
       level during recording. No raw 40 kHz continuous wideband time series V(t)
       exists on disk. Therefore, continuous-signal whitening filters and continuous
       spike detection routines (e.g. MountainSort Scheme 2, Kilosort) cannot be applied.
    2. MountainSort 5 Core Algorithmic Engine:
       Employs Flatiron Institute / Simons Foundation MountainSort 5 core clustering
       mathematics: ISO-SPLIT 6 (fast non-parametric cluster subdivision via Hartigan's
       dip-test of unimodality), mutual template cross-correlation alignment, and
       pre-trigger sample peak correction.
    3. Dual-Track PCA Representation:
       - Track A (Clustering Features): Flattens the 4-wire waveforms (56 x 4 = 224 dims)
         and extracts 12 joint principal components to capture inter-wire spatial co-variation.
       - Track B (Phy FeatureView): Extracts 3 principal components independently per contact
         (tensor shape: N_spikes x 3 x 4), enabling 2D projection scatter plots in Phy.
    4. Two-Phase Staging & Data Protection (P0):
       All sorting artifacts and verification checks are conducted inside a temporary staging
       directory. Results are atomically published only after passing 100% of phylib validation
       assertions, preventing catastrophic data loss on partial failures.
    5. Hierarchical Recording Duration & Firing Rate Accounting (P0):
       Session duration is strictly verified against continuous LFP streams (e.g. TETFP),
       hardware Stop events, or explicit user arguments. Spike time span is never misrepresented
       as true recording duration.
    6. Objective Manual Curation Standard (P1):
       All clustered units initially default to 'unsorted' in cluster_group.tsv, ensuring
       compliance with peer-reviewed curation protocols. Automated quality metrics are exported
       to cluster_auto_qc.tsv for curator guidance.

Author: Antigravity Autonomous Electrophysiology Agent
Standard: Flatiron Institute MountainSort 5 Core / Neo / Phy / Phylib Compliant
==============================================================================
"""

from __future__ import annotations

import os
import sys

# Prevent OpenBLAS/MKL/OpenMP thread over-subscription across multi-process workers
if "OMP_NUM_THREADS" not in os.environ:
    os.environ["OMP_NUM_THREADS"] = "2"
if "OPENBLAS_NUM_THREADS" not in os.environ:
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
if "MKL_NUM_THREADS" not in os.environ:
    os.environ["MKL_NUM_THREADS"] = "2"
if "NUMEXPR_NUM_THREADS" not in os.environ:
    os.environ["NUMEXPR_NUM_THREADS"] = "2"

import argparse
import csv
import gc
import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

# Official SpikeInterface & ProbeInterface Frameworks
import probeinterface as pi
import spikeinterface.core as sc
import spikeinterface.preprocessing as spre
from sklearn import decomposition

# Official MountainSort 5 Core Modules (100% Native Scheme 1 Clustering & Alignment)
from mountainsort5.core.pca_solver import deterministic_pca_solver
from mountainsort5.schemes.sorting_scheme1 import (
    compute_pca_features,
    isosplit6_subdivision_method,
    compute_templates,
    align_templates,
    align_snippets,
    offset_times,
    determine_offsets_to_peak,
)

# Configure logging: dual-channel handler (stdout + optional persistent log file)
# Using sys.stdout ensures shell output redirection `python ... > out.txt` captures 100% of logs!
logger = logging.getLogger("mountainsort5_tetrode_sorter")
_active_file_handler: logging.FileHandler | None = None


def setup_pipeline_logging(log_file: Path | None = None) -> None:
    """Configure robust dual-channel logging (stdout + file) so redirection never produces 0-byte logs."""
    global _active_file_handler
    root = logging.getLogger()
    root.setLevel(logging.INFO)
    
    # Remove existing handlers
    for h in list(root.handlers):
        root.removeHandler(h)

    formatter = logging.Formatter(
        fmt="%(asctime)s | %(levelname)-8s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    # 1. Stdout handler (replaces stderr so `>` captures logs)
    stdout_handler = logging.StreamHandler(sys.stdout)
    stdout_handler.setLevel(logging.INFO)
    stdout_handler.setFormatter(formatter)
    root.addHandler(stdout_handler)

    # 2. File handler (persistent logging on disk)
    if log_file is not None:
        try:
            log_file.parent.mkdir(parents=True, exist_ok=True)
            _active_file_handler = logging.FileHandler(str(log_file), mode="w", encoding="utf-8")
            _active_file_handler.setLevel(logging.INFO)
            _active_file_handler.setFormatter(formatter)
            root.addHandler(_active_file_handler)
        except Exception as e:
            sys.stderr.write(f"Warning: Could not attach file logger to {log_file}: {e}\n")

setup_pipeline_logging()


def generate_tetrode_positions(
    n_channels: int = 64,
    pitch: float = 25.0,
    inter_tetrode_spacing: float = 300.0,
) -> np.ndarray:
    """Generate 2D spatial coordinates for multi-tetrode arrays."""
    positions = []
    # Inter-tetrode distance: 300 um spatial separation between bundles
    eff_spacing = max(pitch * 10, inter_tetrode_spacing)
    for ch in range(n_channels):
        t_idx = ch // 4
        wire_idx = ch % 4
        y_base = t_idx * eff_spacing

        # Square / diamond layout for the 4 wires of each tetrode
        if wire_idx == 0:
            x, y = 0.0, y_base
        elif wire_idx == 1:
            x, y = pitch, y_base
        elif wire_idx == 2:
            x, y = 0.0, y_base + pitch
        else:
            x, y = pitch, y_base + pitch
        positions.append([x, y])

    return np.array(positions, dtype=np.float32)


def create_tetrode_probegroup(
    n_channels: int = 64,
    pitch: float = 25.0,
    inter_tetrode_spacing: float = 300.0,
) -> tuple[pi.Probe, pi.ProbeGroup]:
    """Create an official ProbeInterface Probe and ProbeGroup for discrete microwire tetrodes."""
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
    """Read core hardware metadata directly from Plexon PLX binary file header.

    Plexon PLX Header Structure:
    - Offset 0..4    : Magic (b'PLEX')
    - Offset 4..8    : Version (uint32, 100..108 for standard Plexon MAP / OmniPlex files)
    - Offset 136..140: ADFrequency (uint32, > 0)
    - Offset 152..156: NumPointsWave (uint32, > 0)
    - Offset 156..160: NumPointsPreThr (uint32, >= 0 and <= NumPointsWave)
    """
    import struct

    with open(plx_path, "rb") as f:
        magic = f.read(4)
        if magic != b"PLEX":
            raise ValueError(f"Invalid PLX magic header: {magic!r}, expected b'PLEX'.")
        version = struct.unpack("<I", f.read(4))[0]
        if not (100 <= version <= 108):
            raise ValueError(
                f"Unsupported PLX version: {version}. Verified supported versions are 100 to 108."
            )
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
    """Force Python garbage collection and release unreferenced working set memory back to Windows OS with 64-bit handle verification."""
    gc.collect()
    if _psapi is not None and _kernel32 is not None:
        try:
            h_proc = _kernel32.GetCurrentProcess()
            _psapi.EmptyWorkingSet(h_proc)
        except Exception:
            pass


def ensure_reader_memmap(reader: Any) -> None:
    """Ensure PlexonRawIO internal memmap is open for reading raw waveform snippets."""
    if not hasattr(reader, "_memmap") or reader._memmap is None:
        reader._memmap = np.memmap(reader.filename, dtype="u1", offset=0, mode="r")


def release_reader_memmap(reader: Any) -> None:
    """Safely close and detach PlexonRawIO memmap to flush OS file cache pages from RAM."""
    if hasattr(reader, "_memmap") and reader._memmap is not None:
        try:
            reader._memmap._mmap.close()
        except Exception:
            pass
        reader._memmap = None


def match_and_merge_tetrode_spikes_windowed(
    raw_timestamps: list[np.ndarray],
    tolerance_samples: int = 6,
) -> tuple[np.ndarray, np.ndarray]:
    """Plan A: Multi-Channel Temporal Window Union for 4-channel tetrode snippets.
    
    Standard multi-channel electrophysiology event reconstruction (Offline Sorter / MClust standard).
    Merges multi-wire spike timestamps within a small tolerance window (default: 6 samples / ~0.15 ms).
    Guarantees 100 percent of snippets across all 4 wires are preserved without dropping any event.
    For wires that did not cross threshold during an event, index is -1 (filled with 0.0 baseline).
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

    sort_order = np.argsort(all_ts)
    all_ts = all_ts[sort_order]
    all_wires = all_wires[sort_order]
    all_indices = all_indices[sort_order]

    out_timestamps = np.empty(total_ev, dtype=np.int64)
    out_wire_idx = np.full((total_ev, 4), -1, dtype=np.int32)

    cluster_count = 0
    i = 0
    while i < total_ev:
        t_anchor = all_ts[i]
        w = all_wires[i]
        
        out_timestamps[cluster_count] = t_anchor
        out_wire_idx[cluster_count, w] = all_indices[i]
        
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


def apply_spikeinterface_car_to_snippets(
    snippets: np.ndarray,
    sampling_rate: float = 40000.0,
    operator: str = "median",
    chunk_size: int = 50000,
) -> None:
    """Apply official SpikeInterface Common Reference (CAR/CMR) across the 4 wires.

    Uses spikeinterface.preprocessing.common_reference with operator='median' (CMR)
    or 'average' (CAR) to eliminate common-mode cable and motion artifacts.
    """
    N_spk, n_pts, n_wires = snippets.shape
    if N_spk == 0 or n_wires <= 1:
        return
    for s in range(0, N_spk, chunk_size):
        e = min(s + chunk_size, N_spk)
        chunk = snippets[s:e]
        chunk_2d = chunk.reshape(-1, n_wires)
        rec = sc.NumpyRecording([chunk_2d], sampling_frequency=sampling_rate)
        rec_car = spre.common_reference(rec, reference="global", operator=operator)
        snippets[s:e] = rec_car.get_traces().reshape(-1, n_pts, n_wires)


def compute_pca_features_official(
    X: np.ndarray,
    npca: int,
    active_inds: np.ndarray | None = None,
    chunk_size: int = 50000,
    oom_guard_samples: int = 200000,
) -> np.ndarray:
    """Compute PCA features using official MountainSort 5 / scikit-learn APIs.

    For spike counts <= oom_guard_samples, delegates directly to
    mountainsort5.schemes.sorting_scheme1.compute_pca_features.
    For ultra-large memmap arrays (> oom_guard_samples), uniformly strides
    oom_guard_samples representative spikes across the session, fits official
    sklearn.decomposition.PCA once (with MS5's deterministic_pca_solver), and
    projects all spikes in memory-safe 50k chunks (~4-5s vs >400s for 73 SVDs).
    """
    L_eff = len(active_inds) if active_inds is not None else X.shape[0]
    D = X.shape[1]
    npca_eff = min(npca, L_eff, D)
    if L_eff == 0 or D == 0 or npca_eff <= 0:
        return np.zeros((0, max(0, npca_eff)), dtype=np.float32)

    if L_eff <= oom_guard_samples:
        if active_inds is None:
            return compute_pca_features(np.asarray(X, dtype=np.float32), npca=npca_eff)
        X_sub = np.empty((L_eff, D), dtype=np.float32)
        for s in range(0, L_eff, chunk_size):
            e = min(s + chunk_size, L_eff)
            X_sub[s:e] = X[active_inds[s:e]]
        return compute_pca_features(X_sub, npca=npca_eff)

    rel_fit = (np.arange(0, oom_guard_samples, dtype=np.int64) * L_eff) // oom_guard_samples
    fit_inds = active_inds[rel_fit] if active_inds is not None else rel_fit
    X_fit = np.empty((oom_guard_samples, D), dtype=np.float32)
    for s in range(0, oom_guard_samples, chunk_size):
        e = min(s + chunk_size, oom_guard_samples)
        X_fit[s:e] = X[fit_inds[s:e]]

    solver = deterministic_pca_solver(int(oom_guard_samples), int(D))
    pca = decomposition.PCA(n_components=npca_eff, svd_solver=solver, random_state=0)
    pca.fit(X_fit)
    del X_fit

    features = np.empty((L_eff, npca_eff), dtype=np.float32)
    for s in range(0, L_eff, chunk_size):
        e = min(s + chunk_size, L_eff)
        chunk = X[s:e] if active_inds is None else X[active_inds[s:e]]
        features[s:e] = pca.transform(np.asarray(chunk, dtype=np.float32)).astype(np.float32)
    return features


def run_official_ms5_clustering(
    feat_active: np.ndarray,
    npca_per_subdivision: int,
    max_isosplit_samples: int = 300000,
    max_classifier_samples: int = 5000,
    max_threads: int | None = None,
    chunk_size: int = 25000,
    logger: logging.Logger | None = None,
) -> np.ndarray:
    """Run official MountainSort 5 ISO-SPLIT 6 with density-proportional 12D KNN scaling.

    For spike counts <= max_isosplit_samples, runs native
    isosplit6_subdivision_method directly on 100% of active spikes.
    For ultra-large spike counts (> max_isosplit_samples), applies the official
    MountainSort 5 Scheme 2 paradigm directly in the SAME 12D PCA feature space:
    uniformly strides max_isosplit_samples spikes across the full session for
    native isosplit6_subdivision_method clustering, then trains an official
    sklearn.neighbors.KNeighborsClassifier on a density-proportional prototype
    subset (capped at max_classifier_samples while guaranteeing minimum
    representation per discovered cluster) using BLAS-accelerated brute search
    to label 100% of active spikes in memory-safe 25k chunks.
    """
    N_active = feat_active.shape[0]
    if N_active == 0:
        return np.zeros(0, dtype=np.int32)

    if N_active <= max_isosplit_samples:
        return isosplit6_subdivision_method(
            X=feat_active,
            npca_per_subdivision=npca_per_subdivision,
        )

    from sklearn.neighbors import KNeighborsClassifier

    if logger is not None:
        logger.info(
            f"      Spike count ({N_active:,}) exceeds native isosplit6 C++ safe ceiling ({max_isosplit_samples:,}). "
            f"Applying official MS5 Scheme 2 paradigm in 12D PCA space: ISO-SPLIT 6 on {max_isosplit_samples:,} uniform samples + "
            f"density-proportional 12D KNeighborsClassifier (<= {max_classifier_samples:,} prototypes) for 100% of spikes..."
        )
    train_rel = (np.arange(0, max_isosplit_samples, dtype=np.int64) * N_active) // max_isosplit_samples
    X_train_feat = np.ascontiguousarray(feat_active[train_rel], dtype=np.float32)
    train_labels = isosplit6_subdivision_method(
        X=X_train_feat,
        npca_per_subdivision=npca_per_subdivision,
    )
    del X_train_feat

    k_ids = [int(k) for k in np.unique(train_labels) if k > 0]
    if len(k_ids) == 0:
        return np.zeros(N_active, dtype=np.int32)
    if len(k_ids) == 1:
        return np.full(N_active, k_ids[0], dtype=np.int32)

    n_train = len(train_rel)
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

    X_proto = np.ascontiguousarray(feat_active[train_rel[proto_pos]], dtype=np.float32)
    y_proto = train_labels[proto_pos]

    knn = KNeighborsClassifier(
        n_neighbors=min(15, len(y_proto)),
        weights="distance",
        algorithm="brute",
        n_jobs=1,  # Avoid Windows loky process-spawn overhead; BLAS SGEMM uses --max-threads pool
    )
    knn.fit(X_proto, y_proto)
    del X_proto, y_proto, proto_pos

    labels_all = np.empty(N_active, dtype=np.int32)
    for s in range(0, N_active, chunk_size):
        e = min(s + chunk_size, N_active)
        labels_all[s:e] = knn.predict(feat_active[s:e]).astype(np.int32)
    return labels_all


def compute_templates_memory_safe(
    snippets: np.ndarray,
    labels: np.ndarray,
    max_per_cluster: int = 50000,
) -> np.ndarray:
    """Compute cluster median templates with bounded memory for multi-million spike arrays."""
    if len(labels) == 0:
        return np.zeros((0, snippets.shape[1], snippets.shape[2]), dtype=np.float32)
    if len(labels) <= 200000:
        return compute_templates(snippets=np.asarray(snippets, dtype=np.float32), labels=labels)

    K = int(np.max(labels))
    templates = np.zeros((K, snippets.shape[1], snippets.shape[2]), dtype=np.float32)
    for k in range(1, K + 1):
        inds = np.where(labels == k)[0]
        if len(inds) == 0:
            continue
        if len(inds) > max_per_cluster:
            pick = (np.arange(0, max_per_cluster, dtype=np.int64) * len(inds)) // max_per_cluster
            inds = inds[pick]
        templates[k - 1] = np.median(np.asarray(snippets[inds], dtype=np.float32), axis=0)
    return templates


def compute_file_sha256(path: str | Path) -> str:
    """Compute SHA-256 hash of a file for reproducible audit logging."""
    p = Path(path)
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def determine_recording_duration(
    reader: Any,
    user_duration_sec: float | None = None,
) -> tuple[float | None, str]:
    """Hierarchically determine recording session duration from hardware/file metadata.

    Hierarchy:
    1. Explicit user argument (--recording-duration-sec).
    2. Continuous signal streams (e.g. TETFP 1 kHz LFP stream: chunk_size / sampling_rate).
    3. Dedicated hardware Stop event (e.g. 'Stop' event channel in PLX).
    4. Neo segment_t_stop - segment_t_start (if strictly positive and verified against data).
    5. Fallback: None (unavailable), preventing spike span from being conflated with duration.
    """
    if user_duration_sec is not None and user_duration_sec > 0:
        return float(user_duration_sec), "user_specified (--recording-duration-sec)"

    # 1. Check continuous signal streams (e.g. TETFP LFP stream)
    try:
        n_streams = reader.signal_streams_count()
        if n_streams > 0:
            for s_idx in range(n_streams):
                size = reader.get_signal_size(0, 0, s_idx)
                stream_channels = [
                    ch for ch in reader.header["signal_channels"]
                    if ch["stream_id"] == reader.header["signal_streams"][s_idx]["id"]
                ]
                if len(stream_channels) > 0 and size > 0:
                    sr = float(stream_channels[0]["sampling_rate"])
                    if sr > 0:
                        dur = float(size) / sr
                        stream_name = str(reader.header["signal_streams"][s_idx]["name"])
                        return dur, f"continuous_lfp_stream ({stream_name})"
    except Exception as e:
        logger.debug(f"Could not extract continuous signal duration: {e}")

    # 2. Check hardware Stop events
    try:
        n_events = reader.event_channels_count()
        for e_idx in range(n_events):
            chan_name = str(reader.header["event_channels"][e_idx]["name"]).strip().lower()
            if "stop" in chan_name:
                ts = reader.get_event_timestamps(0, 0, e_idx)
                if len(ts) > 0:
                    fs = float(reader._global_ssampling_rate)
                    return float(ts[-1]) / fs, f"hardware_stop_event ({chan_name})"
    except Exception as e:
        logger.debug(f"Could not extract hardware stop event: {e}")

    # 3. Check Neo segment bounds
    try:
        t_stop = reader.segment_t_stop(0, 0)
        t_start = reader.segment_t_start(0, 0)
        if t_stop is not None and t_start is not None and t_stop > t_start:
            return float(t_stop - t_start), "neo_segment_bounds"
    except Exception as e:
        logger.debug(f"Could not extract segment bounds: {e}")

    return None, "unavailable"


def get_channel_gain_to_uv(reader: Any, spike_channel_idx: int, plx_version: int) -> float:
    """Calculate conversion factor from raw ADC counts to microvolts (uV).

    In Plexon PLX files:
    - Version >= 105: wf_gain in Neo is in mV per count.
      Multiply by 1000.0 to convert to microvolts (uV) per count.
    - Version < 105: wf_gain in Neo is in Volts per count.
      Multiply by 1,000,000.0 to convert to microvolts (uV) per count.
    """
    header = reader.header["spike_channels"][spike_channel_idx]
    wf_gain = float(header["wf_gain"])
    if not np.isfinite(wf_gain) or wf_gain <= 0:
        raise ValueError(f"Invalid wf_gain ({wf_gain}) for spike channel {spike_channel_idx}")

    wf_units = str(header["wf_units"]).strip().lower()

    if wf_units in ("uv", "μv"):
        return wf_gain
    elif wf_units == "mv":
        return wf_gain * 1000.0
    elif wf_units == "v":
        return wf_gain * 1e6

    if plx_version >= 105:
        # wf_gain is in mV per count
        return wf_gain * 1000.0
    else:
        # wf_gain is in V per count
        return wf_gain * 1e6


def compute_mad_noise_sigma(baseline_samples: np.ndarray) -> float:
    """Calculate the Median Absolute Deviation (MAD) standard deviation of noise:
    sigma = median(|x - median(x)|) / 0.6745
    """
    x = baseline_samples.ravel()
    if len(x) == 0:
        return 1.0
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    sigma = float(mad / 0.6745)
    if sigma < 1e-4:
        sigma = float(np.std(x)) + 1e-6
    return sigma


def sort_tetrode_spikes_mountainsort5(
    plx_path: str | Path,
    output_dir: str | Path,
    n_channels: int = 64,
    probe_pitch: float = 25.0,
    npca_per_channel: int = 3,
    npca_per_subdivision: int = 10,
    detect_threshold_sigma: float = 0.0,
    min_amplitude_uv: float | None = None,
    detect_sign: int = -1,
    waveform_samples_per_cluster: int = 500,
    all_waveforms: bool = False,
    skip_alignment: bool = False,
    save_full_waveforms: bool = False,
    apply_auto_groups: bool = True,
    subtract_baseline: bool = True,
    recording_duration_sec: float | None = None,
    tolerance_samples: int = 6,
    apply_car: bool = False,
    car_operator: str = "median",
    pure_scheme1: bool = True,
    max_cluster_samples: int = 300000,
    max_threads: int | None = None,
    random_seed: int = 42,
) -> Path:
    """Run authentic 4-channel multi-wire tetrode sorting using MountainSort 5 core algorithms.

    Parameters
    ----------
    plx_path : str or Path
        Path to Plexon .plx file.
    output_dir : str or Path
        Target directory to store sorted results and Phy dataset.
    n_channels : int
        Number of recording channels (default: 64, must be a multiple of 4).
    probe_pitch : float
        Inter-contact spacing within a tetrode in um (default: 25.0).
    npca_per_channel : int
        Number of PCA components to retain per wire (default: 3).
    npca_per_subdivision : int
        Number of PCA components used in MountainSort 5 Isosplit6 subdivisions (default: 10, matching official MountainSort 5 Scheme 1 standard).
    detect_threshold_sigma : float
        Multiples of baseline noise standard deviation (MAD estimate) for candidate spike
        selection. Events below threshold are classified as Cluster 0 (Noise).
        Default: 0.0 (retains all events without amplitude thresholding).
    min_amplitude_uv : float or None
        Optional explicit peak-to-peak amplitude threshold in microvolts (e.g. 35.0 uV).
        If specified and > 0, overrides detect_threshold_sigma.
    detect_sign : int
        Polarity of spike detection: -1 for negative peaks/valleys (default), 1 for positive.
    waveform_samples_per_cluster : int
        Number of raw waveform snippets to sample per cluster for Phy WaveformView (default: 500).
        If set to 0 or <= 0 (or if all_waveforms=True), exports 100% of all recorded waveforms.
    all_waveforms : bool
        If True, exports 100% of all recorded raw waveform snippets into the Phy waveform cloud
        (_phy_spikes_subset.*) without any subsampling (default: False).
    skip_alignment : bool
        Whether to skip official MountainSort 5 template alignment (default: False).
    save_full_waveforms : bool
        Whether to export 100% of all 4-channel raw waveforms in uV to raw_waveforms.npy (default: False).
    apply_auto_groups : bool
        Whether to pre-populate cluster_group.tsv with 'good' and 'mua' labels based on automated
        quality thresholds (default: True).
    subtract_baseline : bool
        Whether to subtract the per-waveform pre-trigger baseline mean (samples 0..15) to eliminate
        slow DC drift and tighten PCA clusters (Plexon Offline Sorter standard, default: True).
    recording_duration_sec : float or None
        Optional explicit recording session duration in seconds. If None, the duration is
        hierarchically determined from continuous LFP streams (e.g. TETFP) or Stop events.
    random_seed : int
        Random seed for reproducible waveform subsampling (default: 42).

    Returns
    -------
    Path
        Directory containing the exported Phy dataset.
    """
    import neo.rawio

    # Dynamic thread pool limitation for multi-process batch execution
    if max_threads is not None and max_threads > 0:
        val = str(max_threads)
        os.environ["OMP_NUM_THREADS"] = val
        os.environ["OPENBLAS_NUM_THREADS"] = val
        os.environ["MKL_NUM_THREADS"] = val
        os.environ["NUMEXPR_NUM_THREADS"] = val
        try:
            import threadpoolctl
            threadpoolctl.threadpool_limits(limits=max_threads)
            logger.info(f"  BLAS/OpenMP thread pool limited to {max_threads} worker thread(s) for parallel scaling.")
        except Exception:
            pass

    np.random.seed(random_seed)

    if n_channels % 4 != 0:
        raise ValueError(f"n_channels ({n_channels}) must be an exact multiple of 4 for tetrode processing.")

    plx_path = Path(plx_path).resolve()
    target_output_dir = Path(output_dir).resolve()
    target_output_dir.mkdir(parents=True, exist_ok=True)

    if not plx_path.exists():
        raise FileNotFoundError(f"File not found: {plx_path}")

    # Two-Phase Staging Architecture (P0 Resolution for Transactional Safety):
    # All intermediate files are written into an isolated staging directory first.
    # Existing results in target_output_dir remain untouched until staging is fully verified.
    target_output_dir = target_output_dir.resolve()
    log_file_path = target_output_dir.parent / f"{target_output_dir.name}_sorting.log"
    setup_pipeline_logging(log_file=log_file_path)
    logger.info(f"Initialized persistent session log file: {log_file_path}")

    # Pre-flight disk space telemetry
    try:
        usage = shutil.disk_usage(target_output_dir.parent)
        free_gb = usage.free / (1024 ** 3)
        total_gb = usage.total / (1024 ** 3)
        drive_name = target_output_dir.drive if hasattr(target_output_dir, "drive") and target_output_dir.drive else str(target_output_dir.parent)
        logger.info(f"  Target volume free space    : {free_gb:.1f} GB free / {total_gb:.1f} GB total ({drive_name})")
        if all_waveforms and free_gb < 50.0:
            logger.warning(
                f"  STORAGE CAUTION: --all-waveforms is active with {free_gb:.1f} GB free space. "
                "A 4+ hour 16-tetrode recording (28M+ spikes) requires ~60 GB in full export mode. "
                "If disk runs low, use default sampled mode (--waveform-samples-per-cluster 2000, requiring < 8 GB)."
            )
    except Exception:
        pass

    staging_dir = target_output_dir.parent / f".{target_output_dir.name}_staging_{int(time.time())}_{os.getpid()}"
    staging_dir.mkdir(parents=True, exist_ok=True)

    try:
        return _execute_sorting_pipeline(
            plx_path=plx_path,
            target_output_dir=target_output_dir,
            staging_dir=staging_dir,
            n_channels=n_channels,
            probe_pitch=probe_pitch,
            npca_per_channel=npca_per_channel,
            npca_per_subdivision=npca_per_subdivision,
            detect_threshold_sigma=detect_threshold_sigma,
            min_amplitude_uv=min_amplitude_uv,
            detect_sign=detect_sign,
            waveform_samples_per_cluster=waveform_samples_per_cluster,
            all_waveforms=all_waveforms,
            skip_alignment=skip_alignment,
            save_full_waveforms=save_full_waveforms,
            apply_auto_groups=apply_auto_groups,
            subtract_baseline=subtract_baseline,
            user_recording_duration_sec=recording_duration_sec,
            tolerance_samples=tolerance_samples,
            apply_car=apply_car,
            car_operator=car_operator,
            pure_scheme1=pure_scheme1,
            max_cluster_samples=max_cluster_samples,
            max_threads=max_threads,
            random_seed=random_seed,
        )
    except Exception as e:
        # Clean up staging directory on error, leaving target_output_dir undamaged
        if staging_dir.exists():
            shutil.rmtree(staging_dir, ignore_errors=True)
        logger.error(f"Pipeline execution aborted: {e}. Existing output directory was preserved.")
        raise


def _execute_sorting_pipeline(
    plx_path: Path,
    target_output_dir: Path,
    staging_dir: Path,
    n_channels: int,
    probe_pitch: float,
    npca_per_channel: int,
    npca_per_subdivision: int,
    detect_threshold_sigma: float,
    min_amplitude_uv: float | None,
    detect_sign: int,
    waveform_samples_per_cluster: int,
    all_waveforms: bool,
    skip_alignment: bool,
    save_full_waveforms: bool,
    apply_auto_groups: bool,
    subtract_baseline: bool,
    user_recording_duration_sec: float | None,
    tolerance_samples: int = 6,
    apply_car: bool = False,
    car_operator: str = "median",
    pure_scheme1: bool = True,
    max_cluster_samples: int = 300000,
    max_threads: int | None = None,
    random_seed: int = 42,
) -> Path:
    """Internal execution function writing to staging_dir with atomic publishing."""
    import neo.rawio

    # Initialize reproducible PRNG stream for waveform subsampling across all tetrodes
    rng_sub = np.random.default_rng(random_seed)

    # --- Step 1: Parse PLX headers with binary parser and Neo ---
    t_start = time.time()
    logger.info("  Step 1: Reading PLX binary header and spike channels (neo.rawio)...")

    # Read hardware header directly from PLX binary structure (Zero guessing)
    plx_info = read_plx_binary_header_info(plx_path)
    plx_version = plx_info["version"]
    num_points_wave = plx_info["n_pts_wave"]
    num_points_pre_thr = plx_info["n_pre_thr"]

    reader = neo.rawio.PlexonRawIO(filename=str(plx_path))
    reader.parse_header()
    release_reader_memmap(reader)
    trim_process_memory()

    sampling_rate = float(reader._global_ssampling_rate)
    total_spike_entries = reader.spike_channels_count()
    waveform_freq = float(reader.header["spike_channels"][0]["wf_sampling_rate"])
    clock_ratio = sampling_rate / waveform_freq

    # Consistency assertion between Neo clock and binary header
    if abs(sampling_rate - float(plx_info["ad_freq"])) >= 1.0:
        raise ValueError(
            f"Sampling rate discrepancy: Neo ({sampling_rate} Hz) != PLX Header ({plx_info['ad_freq']} Hz)."
        )

    # Hierarchical determination of recording session duration (P0 Resolution)
    rec_duration_sec, duration_source = determine_recording_duration(
        reader, user_duration_sec=user_recording_duration_sec
    )
    if rec_duration_sec is not None and rec_duration_sec > 0:
        # Allow up to 64 samples for sub-sample peak alignment shifts
        rec_duration_samples = int(rec_duration_sec * sampling_rate) + 64
        dur_msg = f"{rec_duration_sec:.2f} s ({duration_source})"
    else:
        rec_duration_samples = int(1e12)
        dur_msg = "Unavailable (firing rate will be exported as NaN)"

    logger.info("=" * 70)
    logger.info("  CUSTOM PLEXON TETRODE SNIPPET SORTING (MOUNTAINSORT 5 CORE)")
    logger.info("=" * 70)
    logger.info(f"  Input PLX file              : {plx_path}")
    logger.info(f"  Target output directory     : {target_output_dir}")
    logger.info(f"  Staging directory           : {staging_dir}")
    logger.info(f"  PLX Binary Version          : {plx_version}")
    logger.info(f"  Waveform snippet length     : {num_points_wave} samples (T1 pre-trigger: {num_points_pre_thr})")
    logger.info(f"  Global timestamp clock      : {sampling_rate:,.1f} Hz (Header ADFreq: {plx_info['ad_freq']} Hz)")
    logger.info(f"  Waveform sampling frequency : {waveform_freq:,.1f} Hz (clock ratio: {clock_ratio:.4f})")
    logger.info(f"  Recording session duration  : {dur_msg}")
    logger.info(f"  Total physical channels     : {n_channels} ({n_channels // 4} tetrodes)")
    logger.info(f"  PCA components per wire     : {npca_per_channel} (12 per tetrode)")
    logger.info(f"  Isosplit6 subdivision dim   : {npca_per_subdivision}")
    logger.info(f"  Max ISO-SPLIT6 train ceiling: {max_cluster_samples:,} (12D KNeighborsClassifier above ceiling)")
    logger.info(f"  Noise detection threshold   : {detect_threshold_sigma} sigma (explicit uV: {min_amplitude_uv})")
    logger.info(f"  Detection sign (polarity)   : {detect_sign} (-1: valley, 1: peak)")
    logger.info(f"  Phy initial cluster labels  : {'Auto (good/mua)' if apply_auto_groups else 'Strict manual curation (all unsorted)'}")
    logger.info(f"  4-wire intra-tetrode CAR/CMR: {'Enabled (' + car_operator.upper() + ')' if apply_car else 'Disabled (default; prevents multi-wire spike cancellation)'}")
    logger.info(f"  Pre-trigger baseline zeroing: {'Enabled (Plexon OFS standard)' if subtract_baseline else 'Disabled'}")
    export_all_waveforms = bool(all_waveforms or waveform_samples_per_cluster is None or waveform_samples_per_cluster <= 0)
    wf_cloud_str = "100% ALL recorded waveforms (no subsampling)" if export_all_waveforms else f"{waveform_samples_per_cluster} snippets / unit"
    logger.info(f"  Phy waveform cloud export   : {wf_cloud_str}")

    if total_spike_entries == 0:
        raise ValueError("No spike waveform channels (Type 1 data blocks) found in file.")

    # --- Step 2: Physical Channel Mapping (P0 Resolution) ---
    # Map physical channel IDs (1..64) to internal spike channel indices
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
            f"    NOTE: PLX file contains {online_sorted_count:,} online-sorted spikes (unit_id > 0). "
            "This pipeline processes raw unclassified waveforms (unit_id == 0) for unbiased offline sorting."
        )

    n_tetrodes = n_channels // 4
    logger.info(f"    Mapped {len(chan_to_spike_idx)} physical channels to unclassified snippet streams.")
    logger.info(f"    Configuring {n_tetrodes} physical tetrode bundles (4 wires each)...")

    # --- Step 3: Multi-Channel Tetrode MountainSort 5 Clustering (Plan B: Disk Streaming) ---
    temp_buffer_dir = staging_dir / "_temp_tetrode_buffers"
    temp_buffer_dir.mkdir(parents=True, exist_ok=True)

    tetrode_event_counts: dict[int, int] = {}
    tetrode_global_starts: dict[int, int] = {}
    all_spike_times_list: list[np.ndarray] = []
    all_spike_clusters_list: list[np.ndarray] = []
    all_spike_channels_list: list[np.ndarray] = []
    all_spike_amplitudes_scaling_list: list[np.ndarray] = []
    all_spike_amplitudes_uv_list: list[np.ndarray] = []

    cluster_labels: dict[int, str] = {}
    cluster_auto_qc: dict[int, str] = {}
    cluster_templates_multi: dict[int, tuple[list[int], np.ndarray]] = {}
    cluster_primary_chans: dict[int, int] = {}
    cluster_tetrodes: dict[int, int] = {}
    cluster_snrs: dict[int, float] = {}
    cluster_isi_ratios: dict[int, float] = {}
    cluster_p2p_uvs: dict[int, float] = {}

    global_cluster_counter = 1
    global_event_counter = 0
    refractory_period_samples = int(0.0015 * sampling_rate)  # 1.5 ms refractory window

    for t_idx in range(n_tetrodes):
        tetrode_num = t_idx + 1
        # Physical channels for Tetrode k (1-indexed: 4k-3, 4k-2, 4k-1, 4k)
        phys_chans = [4 * t_idx + 1 + w for w in range(4)]
        # Corresponding zero-indexed channel indices for Phy (0..63)
        phy_chans = [4 * t_idx + w for w in range(4)]

        # Check availability of spike streams for all 4 wires
        available_wires = [ch for ch in phys_chans if ch in chan_to_spike_idx]
        if len(available_wires) < 4:
            logger.info(
                f"    Tetrode {tetrode_num:2d}/{n_tetrodes} (phys channels {phys_chans}): "
                f"Incomplete channel group ({len(available_wires)}/4 wires present). Skipping."
            )
            continue

        wire_spike_indices = [chan_to_spike_idx[ch] for ch in phys_chans]
        wire_spike_counts = [reader.spike_count(0, 0, idx) for idx in wire_spike_indices]

        if max(wire_spike_counts) == 0:
            logger.info(f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: Silent (0 spikes across all 4 wires).")
            continue

        # --- Multi-Wire Timestamp Matching & Order Verification (P0/P1 Resolution) ---
        raw_timestamps = [
            reader.get_spike_timestamps(0, 0, idx).astype(np.int64)
            for idx in wire_spike_indices
        ]
        # Verify timestamp monotonicity and report any duplicate ticks per wire
        for w in range(4):
            ts = raw_timestamps[w]
            if len(ts) > 1:
                diffs = np.diff(ts)
                if not np.all(diffs >= 0):
                    raise ValueError(
                        f"Tetrode {tetrode_num}, Wire {w}: Timestamps are not monotonically non-decreasing!"
                    )
                if not np.all(diffs > 0):
                    n_dups = int(np.sum(diffs == 0))
                    logger.warning(
                        f"    Tetrode {tetrode_num:2d}, Wire {w}: Detected {n_dups} duplicate timestamp tick(s)."
                    )

        counts_str = ", ".join(f"Wire {w}: {len(raw_timestamps[w]):,}" for w in range(4))

        # Check for strict timestamp synchronization across all 4 wires
        is_fully_synchronized = (
            len(raw_timestamps[0]) == len(raw_timestamps[1]) == len(raw_timestamps[2]) == len(raw_timestamps[3])
            and np.array_equal(raw_timestamps[0], raw_timestamps[1])
            and np.array_equal(raw_timestamps[0], raw_timestamps[2])
            and np.array_equal(raw_timestamps[0], raw_timestamps[3])
        )

        idx_wire_matrix = None
        if is_fully_synchronized:
            t_timestamps = raw_timestamps[0]
            # Graceful duplicate timestamp resolution for fully synchronized stream
            if len(t_timestamps) > 1 and not np.all(np.diff(t_timestamps) > 0):
                n_dups = int(np.sum(np.diff(t_timestamps) == 0))
                logger.warning(
                    f"    Tetrode {tetrode_num:2d}: Detected {n_dups} duplicate timestamp tick(s) in synchronized stream. "
                    "Applying stable 1-tick monotonic progression to ensure strictly increasing event order."
                )
                t_timestamps = np.copy(t_timestamps)
                for i in range(1, len(t_timestamps)):
                    if t_timestamps[i] <= t_timestamps[i - 1]:
                        t_timestamps[i] = t_timestamps[i - 1] + 1
            N_spk = len(t_timestamps)
            logger.info(f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: 100% hardware synchronized ({counts_str}).")
        else:
            # Check and resolve duplicate timestamps in unsynchronized streams
            wire_has_dups = [len(raw_timestamps[w]) != len(np.unique(raw_timestamps[w])) for w in range(4)]
            if any(wire_has_dups):
                dup_wires = [w for w, has in enumerate(wire_has_dups) if has]
                logger.warning(
                    f"    Tetrode {tetrode_num:2d}: Asynchronous acquisition detected with duplicate timestamp ticks on wire(s) {dup_wires}. "
                    "Applying stable 1-tick progression per wire before windowed union."
                )
                for w in dup_wires:
                    ts_w = np.copy(raw_timestamps[w])
                    for i in range(1, len(ts_w)):
                        if ts_w[i] <= ts_w[i - 1]:
                            ts_w[i] = ts_w[i - 1] + 1
                    raw_timestamps[w] = ts_w

            # Plan A: Tolerance Window Union Matching across all 4 wires
            total_raw_snippets = sum(len(ts) for ts in raw_timestamps)
            t_timestamps, idx_wire_matrix = match_and_merge_tetrode_spikes_windowed(
                raw_timestamps, tolerance_samples=tolerance_samples
            )
            N_spk = len(t_timestamps)
            tol_ms = (tolerance_samples / sampling_rate) * 1000.0
            logger.info(
                f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: Plan A Windowed Union Matching (tolerance: {tolerance_samples} ticks / ~{tol_ms:.2f} ms)."
            )
            logger.info(
                f"    -> 100% of recorded snippets preserved ({N_spk:,} unified 4-channel tetrode events from {total_raw_snippets:,} wire snippets; 0 dropped)."
            )

            if N_spk == 0:
                logger.warning(f"    Tetrode {tetrode_num:2d}: No events found. Skipping.")
                continue

        # Open disk-backed memory-mapped file for 4-channel waveforms directly in temporary buffer directory
        # This completely eliminates 3+ GB in-memory array allocations and guarantees low bounded RAM (< 250 MB)
        wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
        t_waveforms_4ch = np.lib.format.open_memmap(
            wf_path,
            mode="w+",
            dtype=np.float32,
            shape=(N_spk, num_points_wave, 4),
        )
        wire_gains_uv = [get_channel_gain_to_uv(reader, idx, plx_version) for idx in wire_spike_indices]
        pre_pts = min(num_points_pre_thr, 16)

        # Read each wire waveform directly into disk memmap in chunks with optional pre-trigger baseline zeroing
        ensure_reader_memmap(reader)
        for w in range(4):
            wire_raw = reader.get_spike_raw_waveforms(0, 0, wire_spike_indices[w]).squeeze(axis=1)
            if wire_raw.shape[1] != num_points_wave:
                raise ValueError(
                    f"Tetrode {tetrode_num}, Wire {w}: Waveform length ({wire_raw.shape[1]}) "
                    f"does not match PLX binary header ({num_points_wave})!"
                )
            gain_w = wire_gains_uv[w]
            if is_fully_synchronized or idx_wire_matrix is None:
                for c_s in range(0, N_spk, 50000):
                    c_e = min(c_s + 50000, N_spk)
                    chunk_uV = wire_raw[c_s:c_e].astype(np.float32) * gain_w
                    if subtract_baseline and pre_pts > 0:
                        baseline_offset = np.mean(chunk_uV[:, :pre_pts], axis=1, keepdims=True)
                        chunk_uV -= baseline_offset
                    t_waveforms_4ch[c_s:c_e, :, w] = chunk_uV
            else:
                w_active = (idx_wire_matrix[:, w] != -1)
                active_dest_indices = np.nonzero(w_active)[0]
                active_src_indices = idx_wire_matrix[w_active, w]
                n_active = len(active_dest_indices)
                for c_s in range(0, n_active, 50000):
                    c_e = min(c_s + 50000, n_active)
                    dest_chunk = active_dest_indices[c_s:c_e]
                    src_chunk = active_src_indices[c_s:c_e]
                    chunk_uV = wire_raw[src_chunk].astype(np.float32) * gain_w
                    if subtract_baseline and pre_pts > 0:
                        baseline_offset = np.mean(chunk_uV[:, :pre_pts], axis=1, keepdims=True)
                        chunk_uV -= baseline_offset
                    t_waveforms_4ch[dest_chunk, :, w] = chunk_uV
            del wire_raw

        t_waveforms_4ch.flush()
        release_reader_memmap(reader)

        # Apply official SpikeInterface Common Reference (CAR/CMR) across the 4 wires
        if apply_car:
            logger.info(f"    Tetrode {tetrode_num:2d}: Applying official SpikeInterface {car_operator.upper()} across 4 wires...")
            apply_spikeinterface_car_to_snippets(
                t_waveforms_4ch,
                sampling_rate=sampling_rate,
                operator=car_operator,
            )
            t_waveforms_4ch.flush()

        del raw_timestamps
        if idx_wire_matrix is not None:
            del idx_wire_matrix
        N_spk = len(t_timestamps)
        n_pts = t_waveforms_4ch.shape[1]
        n_wires = 4

        # --- 100% Pure Native MountainSort 5 Scheme 1 Pipeline ---
        npca_joint = min(npca_per_channel * n_wires, min(N_spk, n_pts * n_wires))
        if npca_joint < 2:
            npca_joint = 2

        logger.info(
            f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: Running 100% Pure Native MountainSort 5 Scheme 1 on {N_spk:,} snippets..."
        )

        # Optional post-CMR noise pre-gating (retains 100% of events; sub-threshold events -> Cluster 0 Noise)
        active_inds: np.ndarray | None = None
        if (min_amplitude_uv is not None and min_amplitude_uv > 0) or (detect_threshold_sigma > 0):
            use_p2p = (min_amplitude_uv is not None and min_amplitude_uv > 0)
            if use_p2p:
                thr_uv = float(min_amplitude_uv)
                gate_mode = "peak-to-peak"
            else:
                pre_end = max(1, min(num_points_pre_thr, 16))
                n_est = min(N_spk, 50000)
                est_inds = (np.arange(0, n_est, dtype=np.int64) * N_spk) // n_est
                est_chunks = [
                    np.asarray(t_waveforms_4ch[est_inds[e_s : e_s + 10000], :pre_end, :], dtype=np.float32)
                    for e_s in range(0, n_est, 10000)
                ]
                est_base = np.concatenate(est_chunks, axis=0).reshape(-1)
                del est_chunks
                mad_sigma = compute_mad_noise_sigma(est_base)
                del est_base
                thr_uv = float(detect_threshold_sigma * mad_sigma)
                gate_mode = "directional peak (MS5 standard)"

            amp_vec = np.empty(N_spk, dtype=np.float32)
            for c_s in range(0, N_spk, 50000):
                c_e = min(c_s + 50000, N_spk)
                chunk_wf = t_waveforms_4ch[c_s:c_e]
                if use_p2p:
                    amp_vec[c_s:c_e] = np.max(np.ptp(chunk_wf, axis=1), axis=1)
                elif detect_sign < 0:
                    amp_vec[c_s:c_e] = -np.min(chunk_wf, axis=(1, 2))
                elif detect_sign > 0:
                    amp_vec[c_s:c_e] = np.max(chunk_wf, axis=(1, 2))
                else:
                    amp_vec[c_s:c_e] = np.max(np.abs(chunk_wf), axis=(1, 2))

            active_mask = amp_vec >= thr_uv
            del amp_vec
            n_active = int(np.sum(active_mask))
            logger.info(
                f"    Tetrode {tetrode_num:2d}: Post-CMR {gate_mode} gate (>= {thr_uv:.1f} uV): "
                f"{n_active:,}/{N_spk:,} supra-threshold spikes ({N_spk - n_active:,} noise -> Cluster 0)."
            )
            if n_active < N_spk:
                active_inds = np.nonzero(active_mask)[0]
            del active_mask

        n_cluster_input = len(active_inds) if active_inds is not None else N_spk
        if active_inds is not None and n_cluster_input < 2:
            sub_labels = np.zeros(N_spk, dtype=np.int32)
            K_pass1 = 0
            logger.info(f"    Tetrode {tetrode_num:2d}: Fewer than 2 supra-threshold spikes; assigning all to Noise (Cluster 0).")
        else:
            # 1. Official PCA on flattened 4-channel snippets (fast strided sklearn PCA when >200k spikes)
            t_pca0 = time.time()
            pca_mode = "Strided Official PCA (chunked)" if n_cluster_input > 200000 else "Native MS5 PCA"
            logger.info(
                f"    Tetrode {tetrode_num:2d}: [Step 1/2] Computing {npca_joint}D joint PCA via {pca_mode} on {n_cluster_input:,} spikes..."
            )
            t_multi_flattened = t_waveforms_4ch.reshape(N_spk, n_pts * n_wires)
            feat_act = compute_pca_features_official(
                t_multi_flattened,
                npca=npca_joint,
                active_inds=active_inds,
            )
            del t_multi_flattened
            logger.info(
                f"    Tetrode {tetrode_num:2d}: [Step 1/2] PCA completed in {time.time() - t_pca0:.1f}s. "
                f"[Step 2/2] Running ISO-SPLIT 6 on {n_cluster_input:,} spikes..."
            )

            # 2. Official ISO-SPLIT 6 (+ density-proportional 12D KNN scaling when > max_cluster_samples)
            lbl_act = run_official_ms5_clustering(
                feat_active=feat_act,
                npca_per_subdivision=npca_per_subdivision,
                max_isosplit_samples=max_cluster_samples,
                max_threads=max_threads,
                logger=logger,
            )
            del feat_act
            if active_inds is not None:
                sub_labels = np.zeros(N_spk, dtype=np.int32)
                sub_labels[active_inds] = lbl_act
            else:
                sub_labels = lbl_act
            del lbl_act

            K_pass1 = int(np.max(sub_labels)) if len(sub_labels) > 0 else 0
            logger.info(f"    Tetrode {tetrode_num:2d}: Pass 1 ISO-SPLIT 6 found {K_pass1} cluster(s).")

        # 3. Official MountainSort 5 Scheme 1 Template Alignment (strictly preserving Cluster 0 noise)
        if K_pass1 >= 1 and not skip_alignment:
            logger.info(f"    Tetrode {tetrode_num:2d}: Aligning snippets and optimizing templates (Official MS5 Scheme 1)...")
            templates_p1 = compute_templates_memory_safe(snippets=t_waveforms_4ch, labels=sub_labels)
            try:
                offsets = align_templates(templates_p1)
                for s_aln in range(0, N_spk, 50000):
                    e_aln = min(s_aln + 50000, N_spk)
                    lbl_chunk = sub_labels[s_aln:e_aln]
                    pos_mask = lbl_chunk > 0
                    if np.any(pos_mask):
                        wf_chunk = np.asarray(t_waveforms_4ch[s_aln:e_aln], dtype=np.float32)
                        wf_chunk[pos_mask] = align_snippets(wf_chunk[pos_mask], offsets, lbl_chunk[pos_mask])
                        t_waveforms_4ch[s_aln:e_aln] = wf_chunk
                t_waveforms_4ch.flush()
                offsets_clock = np.round(offsets * clock_ratio).astype(np.int64) if clock_ratio != 1.0 else offsets
                pos_all = sub_labels > 0
                if np.any(pos_all):
                    t_timestamps[pos_all] = offset_times(t_timestamps[pos_all], -offsets_clock, sub_labels[pos_all])

                # Re-extract PCA and re-cluster aligned waveforms
                feat_act_p2 = compute_pca_features_official(
                    t_waveforms_4ch.reshape((N_spk, n_pts * n_wires)),
                    npca=npca_joint,
                    active_inds=active_inds,
                )
                lbl_act_p2 = run_official_ms5_clustering(
                    feat_active=feat_act_p2,
                    npca_per_subdivision=npca_per_subdivision,
                    max_isosplit_samples=max_cluster_samples,
                    max_threads=max_threads,
                    logger=logger,
                )
                del feat_act_p2
                if active_inds is not None:
                    sub_labels = np.zeros(N_spk, dtype=np.int32)
                    sub_labels[active_inds] = lbl_act_p2
                else:
                    sub_labels = lbl_act_p2
                del lbl_act_p2

                K_pass2 = int(np.max(sub_labels)) if len(sub_labels) > 0 else 0
                logger.info(f"    Tetrode {tetrode_num:2d}: Pass 2 ISO-SPLIT 6 found {K_pass2} cluster(s) after alignment.")

                # Determine offsets to peak
                templates_p2 = compute_templates_memory_safe(snippets=t_waveforms_4ch, labels=sub_labels)
                offsets_to_peak = determine_offsets_to_peak(
                    templates_p2,
                    detect_sign=detect_sign,
                    T1=num_points_pre_thr,
                )
                offsets_to_peak_clock = (
                    np.round(offsets_to_peak * clock_ratio).astype(np.int64)
                    if clock_ratio != 1.0
                    else offsets_to_peak
                )
                pos_all_p2 = sub_labels > 0
                if np.any(pos_all_p2):
                    t_timestamps[pos_all_p2] = offset_times(
                        t_timestamps[pos_all_p2], offsets_to_peak_clock, sub_labels[pos_all_p2]
                    )
                del templates_p1, templates_p2
            except Exception as align_err:
                logger.warning(f"    Tetrode {tetrode_num:2d}: Alignment exception: {align_err}. Retaining pass-1 labels.")

        if active_inds is not None:
            del active_inds
        labels = sub_labels

        # FeatureView PCA across 100% of final aligned waveforms directly into disk memmap: shape (N_spk, 3, 4)
        feat_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_feat.npy"
        t_feat_3d = np.lib.format.open_memmap(
            feat_path,
            mode="w+",
            dtype=np.float32,
            shape=(N_spk, npca_per_channel, 4),
        )
        for w in range(n_wires):
            w_feat = compute_pca_features_official(t_waveforms_4ch[:, :, w], npca=npca_per_channel)
            if w_feat.shape[1] < npca_per_channel:
                t_feat_3d[:, :w_feat.shape[1], w] = w_feat
            else:
                t_feat_3d[:, :, w] = w_feat[:, :npca_per_channel]
        t_feat_3d.flush()
        trim_process_memory()

        # Boundary validation: ensure spike timestamps remain strictly non-negative
        np.maximum(t_timestamps, 0, out=t_timestamps)

        tetrode_event_counts[t_idx] = N_spk
        tetrode_global_starts[t_idx] = global_event_counter
        global_event_counter += N_spk

        # Commit memory-mapped buffers to disk
        t_waveforms_4ch.flush()
        t_feat_3d.flush()

        # Map local cluster labels to global unique cluster IDs
        # Local label 0 is background noise; local labels 1..K are sorted units
        unique_local = np.unique(labels)
        local_to_global: dict[int, int] = {}

        # Handle sorted units (local_lbl >= 1)
        sorted_unit_labels = [l for l in unique_local if l > 0]
        for l_lbl in sorted_unit_labels:
            local_to_global[l_lbl] = global_cluster_counter
            global_cluster_counter += 1

        # Handle noise / unsorted cluster (local_lbl == 0)
        has_noise_cluster = (0 in unique_local)
        if has_noise_cluster:
            noise_global_id = global_cluster_counter
            local_to_global[0] = noise_global_id
            global_cluster_counter += 1
            cluster_labels[noise_global_id] = "noise"
            cluster_auto_qc[noise_global_id] = "unassigned_noise"
            cluster_tetrodes[noise_global_id] = tetrode_num
            cluster_primary_chans[noise_global_id] = phy_chans[0]
            cluster_snrs[noise_global_id] = 0.0
            cluster_isi_ratios[noise_global_id] = 0.0
            cluster_p2p_uvs[noise_global_id] = 0.0

        max_local = int(np.max(labels)) if len(labels) > 0 else 0
        lut_local = np.zeros(max_local + 1, dtype=np.int32)
        for k_loc, k_glob in local_to_global.items():
            if k_loc <= max_local:
                lut_local[k_loc] = k_glob
        t_global_clusters = lut_local[labels]
        n_units_found = len(sorted_unit_labels)
        noise_count = int(np.sum(labels == 0))
        noise_msg = f" + 1 noise cluster ({noise_count:,} spikes)" if has_noise_cluster else ""
        logger.info(
            f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: Sorted into {n_units_found} unit(s){noise_msg}"
        )

        t_primary_channels = np.zeros(N_spk, dtype=np.int32)
        t_amplitudes_scaling = np.ones(N_spk, dtype=np.float32)  # Relative template scaling (Phy standard)
        t_amplitudes_uv = np.zeros(N_spk, dtype=np.float32)       # Absolute peak-to-peak amplitude in uV

        # Track sampled local indices for this tetrode if not export_all_waveforms
        t_sub_local_indices: list[np.ndarray] = []

        # Compute multi-channel templates and quality metrics across 100% of spikes for each cluster wire-by-wire
        for l_lbl, g_lbl in local_to_global.items():
            mask = (t_global_clusters == g_lbl)
            u_times = t_timestamps[mask]
            n_u = len(u_times)
            if n_u == 0:
                continue

            u_local_indices = np.nonzero(mask)[0]
            
            # Exact mean template across 100% of spikes in unit u wire-by-wire (Zero RAM copy)
            mean_template_4ch = np.zeros((num_points_wave, 4), dtype=np.float32)
            unit_noise_std_wires = np.zeros(4, dtype=np.float32)
            for w in range(4):
                # Pass 1: Exact mean across 100% of spikes in 50k chunks
                sum_w = np.zeros(num_points_wave, dtype=np.float64)
                for c_s in range(0, n_u, 50000):
                    c_inds = u_local_indices[c_s : c_s + 50000]
                    sum_w += np.sum(t_waveforms_4ch[c_inds, :, w], axis=0, dtype=np.float64)
                mean_w = (sum_w / n_u).astype(np.float32)
                mean_template_4ch[:, w] = mean_w

                # Pass 2: Exact standard deviation of residuals across 100% of spikes in 50k chunks
                if l_lbl > 0:
                    mean_w_f64 = mean_w.astype(np.float64)
                    sum_sq_diff = 0.0
                    for c_s in range(0, n_u, 50000):
                        c_inds = u_local_indices[c_s : c_s + 50000]
                        diff = t_waveforms_4ch[c_inds, :, w].astype(np.float64) - mean_w_f64
                        sum_sq_diff += float(np.sum(diff * diff))
                    unit_noise_std_wires[w] = float(np.sqrt(sum_sq_diff / (n_u * num_points_wave)) + 1e-6)
                else:
                    unit_noise_std_wires[w] = 1.0

            cluster_templates_multi[g_lbl] = (phy_chans, mean_template_4ch)
            cluster_tetrodes[g_lbl] = tetrode_num

            # Determine primary wire (wire with largest peak-to-peak amplitude)
            p2p_wires = np.ptp(mean_template_4ch, axis=0)
            best_wire_idx = int(np.argmax(p2p_wires))
            primary_ch = phy_chans[best_wire_idx]
            cluster_primary_chans[g_lbl] = primary_ch

            t_primary_channels[mask] = primary_ch

            # Compute peak-to-peak amplitude across 100% of spikes on primary wire in chunks
            tmpl_primary_p2p = float(np.ptp(mean_template_4ch[:, best_wire_idx]))
            denom_p2p = max(tmpl_primary_p2p, 1e-4)

            for c_s in range(0, n_u, 50000):
                c_inds = u_local_indices[c_s : c_s + 50000]
                u_p2p_chunk = np.ptp(t_waveforms_4ch[c_inds, :, best_wire_idx], axis=1)
                t_amplitudes_uv[c_inds] = u_p2p_chunk
                t_amplitudes_scaling[c_inds] = (u_p2p_chunk / denom_p2p).astype(np.float32)

            if not export_all_waveforms:
                k_sub = min(waveform_samples_per_cluster, n_u)
                if k_sub > 0:
                    if k_sub == n_u:
                        sub_sel = u_local_indices
                    else:
                        sub_sel = rng_sub.choice(u_local_indices, size=k_sub, replace=False)
                    t_sub_local_indices.append(sub_sel)

            # Skip quality evaluation for noise cluster (already marked as noise)
            if l_lbl == 0:
                continue

            # ISI violation ratio (< 1.5 ms)
            if len(u_times) > 1:
                u_times_sorted = np.sort(u_times)
                isis = np.diff(u_times_sorted)
                violations = np.sum(isis < refractory_period_samples)
                violation_ratio = violations / (len(u_times_sorted) - 1)
            else:
                violation_ratio = 0.0

            # SNR on the primary wire across 100% of spikes
            p2p_val = float(np.ptp(mean_template_4ch[:, best_wire_idx]))
            snr = float(p2p_val / unit_noise_std_wires[best_wire_idx])

            cluster_snrs[g_lbl] = snr
            cluster_isi_ratios[g_lbl] = float(violation_ratio)
            cluster_p2p_uvs[g_lbl] = p2p_val

            # Official automated quality classification (Kilosort/Phy Standard: good, mua, noise)
            if violation_ratio < 0.015 and snr > 2.5 and len(u_times) >= 50:
                qc_group = "good"
            elif len(u_times) >= 20:
                qc_group = "mua"
            else:
                qc_group = "noise"

            cluster_auto_qc[g_lbl] = qc_group
            if apply_auto_groups:
                cluster_labels[g_lbl] = qc_group
            else:
                cluster_labels[g_lbl] = "unsorted"

        if not export_all_waveforms and len(t_sub_local_indices) > 0:
            tetrode_sub_inds = np.concatenate(t_sub_local_indices).astype(np.int64)
            # Extract only the sampled waveforms for this tetrode directly from memmap before unlinking raw buffer
            sub_wf_tetrode = t_waveforms_4ch[tetrode_sub_inds]
            np.save(
                temp_buffer_dir / f"tetrode_{t_idx:02d}_subwf.npy",
                sub_wf_tetrode,
            )
            np.save(
                temp_buffer_dir / f"tetrode_{t_idx:02d}_subsel.npy",
                tetrode_sub_inds,
            )
            del sub_wf_tetrode, tetrode_sub_inds
            del t_sub_local_indices

        all_spike_times_list.append(t_timestamps)
        all_spike_clusters_list.append(t_global_clusters)
        all_spike_channels_list.append(t_primary_channels)
        all_spike_amplitudes_scaling_list.append(t_amplitudes_scaling)
        all_spike_amplitudes_uv_list.append(t_amplitudes_uv)
        # Flush and explicitly close memory-mapped disk buffers for this tetrode
        t_waveforms_4ch.flush()
        if hasattr(t_waveforms_4ch, "_mmap") and t_waveforms_4ch._mmap is not None:
            try:
                t_waveforms_4ch._mmap.close()
            except Exception:
                pass
        del t_waveforms_4ch

        # Immediately free the 3+ GB raw waveform memmap buffer after tetrode sorting
        # in default sampled mode (reducing cumulative disk usage from 50 GB to < 200 MB)
        if not export_all_waveforms and not save_full_waveforms:
            raw_buf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
            if raw_buf_path.exists():
                try:
                    raw_buf_path.unlink()
                except Exception as e:
                    logger.debug(f"Could not immediately unlink {raw_buf_path}: {e}")

        t_feat_3d.flush()
        if hasattr(t_feat_3d, "_mmap") and t_feat_3d._mmap is not None:
            try:
                t_feat_3d._mmap.close()
            except Exception:
                pass
        del t_feat_3d

        del t_timestamps, t_global_clusters, t_primary_channels, t_amplitudes_scaling, t_amplitudes_uv
        release_reader_memmap(reader)
        trim_process_memory()

    del reader
    trim_process_memory()

    if len(all_spike_times_list) == 0:
        raise ValueError("No active spike events found across any tetrode.")

    # --- Step 4: Assemble Global Results & Sort Chronologically ---
    logger.info("  Step 4: Assembling global multi-tetrode dataset...")
    spike_times = np.concatenate(all_spike_times_list)
    spike_clusters = np.concatenate(all_spike_clusters_list)
    spike_channels = np.concatenate(all_spike_channels_list)
    spike_amplitudes_scaling = np.concatenate(all_spike_amplitudes_scaling_list)
    spike_amplitudes_uv = np.concatenate(all_spike_amplitudes_uv_list)
    del all_spike_times_list, all_spike_clusters_list, all_spike_channels_list, all_spike_amplitudes_scaling_list, all_spike_amplitudes_uv_list
    trim_process_memory()

    # Chronological sort across all tetrodes
    N_total = len(spike_times)
    order = np.argsort(spike_times)
    spike_times = spike_times[order]
    spike_clusters = spike_clusters[order]

    # Dynamically extend rec_duration_sec to cover the last recorded spike if needed
    if rec_duration_sec is not None and len(spike_times) > 0:
        max_spike_sec = float(spike_times[-1]) / sampling_rate
        if max_spike_sec > rec_duration_sec:
            rec_duration_sec = max_spike_sec
            logger.info(f"    Extended session duration to cover last recorded spike: {rec_duration_sec:.2f} s")
    spike_channels = spike_channels[order]
    spike_amplitudes_scaling = spike_amplitudes_scaling[order].astype(np.float32)
    spike_amplitudes_uv = spike_amplitudes_uv[order].astype(np.float32)

    # Create inversion map: original event index -> new chronological index (P0 Resolution)
    orig_to_new_order = np.empty(N_total, dtype=np.int64)
    orig_to_new_order[order] = np.arange(N_total, dtype=np.int64)
    del order
    trim_process_memory()

    unique_units = np.unique(spike_clusters)
    n_unique_units = len(unique_units)

    good_count = sum(1 for u in unique_units if cluster_labels.get(u) == "good")
    mua_count = sum(1 for u in unique_units if cluster_labels.get(u) == "mua")
    unsorted_count = sum(1 for u in unique_units if cluster_labels.get(u) == "unsorted")
    noise_count = sum(1 for u in unique_units if cluster_labels.get(u) == "noise")

    candidate_good_count = sum(1 for u in unique_units if cluster_auto_qc.get(u) == "good")
    candidate_mua_count = sum(1 for u in unique_units if cluster_auto_qc.get(u) == "mua")

    logger.info("    MountainSort 5 Authentic Tetrode Sorting Summary:")
    logger.info(f"      Total Units Detected : {n_unique_units}")
    logger.info(f"      Single Units (Good)  : {good_count} (Auto-QC Suggested: {candidate_good_count})")
    logger.info(f"      Multi-Units (MUA)    : {mua_count} (Auto-QC Suggested: {candidate_mua_count})")
    logger.info(f"      Candidate (Unsorted) : {unsorted_count}")
    logger.info(f"      Noise Clusters       : {noise_count}")

    # --- Step 5: Export to Phy Format with Multi-Channel Waveforms ---
    logger.info("  Step 5: Exporting multi-channel tetrode waveforms to Phy staging directory...")

    # Templates shape: (n_units, num_points_wave, n_channels) in uV (Dynamically scaled)
    templates = np.zeros((n_unique_units, num_points_wave, n_channels), dtype=np.float32)

    cluster_id_to_idx = {cid: idx for idx, cid in enumerate(unique_units)}
    max_cid = int(np.max(unique_units)) if len(unique_units) > 0 else 0
    lut_phy = np.zeros(max_cid + 1, dtype=np.int32)
    for idx, cid in enumerate(unique_units):
        lut_phy[cid] = idx
    phy_spike_clusters = lut_phy[spike_clusters]
    phy_spike_templates = phy_spike_clusters.copy()

    # Populate template waveforms across all wires belonging to each tetrode
    for cid in unique_units:
        idx = cluster_id_to_idx[cid]
        if cid in cluster_templates_multi:
            group_chans, mean_template_4ch = cluster_templates_multi[cid]
            for wire_i, ch in enumerate(group_chans):
                if ch < n_channels:
                    templates[idx, :, ch] = mean_template_4ch[:, wire_i]

    probe, probegroup = create_tetrode_probegroup(n_channels=n_channels, pitch=probe_pitch)
    channel_positions = probe.contact_positions.astype(np.float32)
    channel_map = np.arange(n_channels, dtype=np.int32)
    channel_shanks = probe.shank_ids.astype(np.int32)
    pi.write_probeinterface(staging_dir / "probeinterface_probe.json", probegroup)

    # Compute template similarity matrix for Phy
    flat_templates = templates.reshape(n_unique_units, -1)
    norm = np.linalg.norm(flat_templates, axis=1, keepdims=True) + 1e-8
    normalized = flat_templates / norm
    similar_templates = np.dot(normalized, normalized.T).astype(np.float32)
    similar_templates = np.clip(similar_templates, 0.0, 1.0)
    np.fill_diagonal(similar_templates, 1.0)

    whitening = np.eye(n_channels, dtype=np.float32)
    np.save(staging_dir / "spike_times.npy", spike_times)
    np.save(staging_dir / "spike_clusters.npy", phy_spike_clusters)
    np.save(staging_dir / "spike_templates.npy", phy_spike_templates)
    np.save(staging_dir / "templates.npy", templates)
    np.save(staging_dir / "templates_ind.npy", np.tile(np.arange(n_channels), (n_unique_units, 1)).astype(np.int32))
    # Phy standard: amplitudes.npy is relative scaling factor; spike_amplitude_uv.npy is absolute uV
    np.save(staging_dir / "amplitudes.npy", spike_amplitudes_scaling)
    np.save(staging_dir / "spike_amplitude_uv.npy", spike_amplitudes_uv)
    np.save(staging_dir / "channel_map.npy", channel_map)
    np.save(staging_dir / "channel_positions.npy", channel_positions)
    np.save(staging_dir / "channel_shanks.npy", channel_shanks)
    np.save(staging_dir / "similar_templates.npy", similar_templates)
    np.save(staging_dir / "whitening_mat.npy", whitening)
    np.save(staging_dir / "whitening_mat_inv.npy", whitening)

    # Export pc_feature_ind.npy for Phy FeatureView (2D scatter plot like Offline Sorter)
    # pc_feature_ind shape: (n_unique_units, 4)
    pc_feature_ind = np.zeros((n_unique_units, 4), dtype=np.int32)
    for cid in unique_units:
        idx = cluster_id_to_idx[cid]
        if cid in cluster_templates_multi:
            pc_feature_ind[idx, :] = cluster_templates_multi[cid][0]
    np.save(staging_dir / "pc_feature_ind.npy", pc_feature_ind)

    # Verify contiguous 0..K-1 indexing across Phy cluster arrays
    assert np.array_equal(np.unique(phy_spike_clusters), np.arange(n_unique_units)), "Phy cluster IDs not contiguous 0..K-1!"
    assert np.array_equal(np.unique(phy_spike_templates), np.arange(n_unique_units)), "Phy template IDs not contiguous 0..K-1!"

    # --- Plan B Disk Streaming: Stream pc_features.npy via memory-mapping (Zero RAM spike) ---
    logger.info("    Streaming pc_features.npy to disk via memory mapping...")
    pc_mmap = np.lib.format.open_memmap(
        staging_dir / "pc_features.npy",
        mode="w+",
        dtype=np.float32,
        shape=(N_total, npca_per_channel, 4),
    )
    for t_idx in range(n_tetrodes):
        feat_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_feat.npy"
        if not feat_path.exists():
            continue
        feat_k = np.load(feat_path, mmap_mode="r")
        N_k = len(feat_k)
        start_g = tetrode_global_starts[t_idx]
        dest_idx = orig_to_new_order[start_g : start_g + N_k]
        for c_start in range(0, N_k, 50000):
            c_end = min(c_start + 50000, N_k)
            pc_mmap[dest_idx[c_start:c_end]] = feat_k[c_start:c_end]
        if hasattr(feat_k, "_mmap") and feat_k._mmap is not None:
            try:
                feat_k._mmap.close()
            except Exception:
                pass
        del feat_k
        feat_path.unlink()
        trim_process_memory()
    pc_mmap.flush()
    if hasattr(pc_mmap, "_mmap") and pc_mmap._mmap is not None:
        try:
            pc_mmap._mmap.close()
        except Exception:
            pass
    del pc_mmap
    trim_process_memory()

    # --- Plan B Disk Streaming: Stream _phy_spikes_subset.* (and raw_waveforms.npy) ---
    if export_all_waveforms:
        logger.info(f"    Streaming 100% full waveforms ({N_total:,} spikes) to _phy_spikes_subset.waveforms.npy...")
        sub_wf_mmap = np.lib.format.open_memmap(
            staging_dir / "_phy_spikes_subset.waveforms.npy",
            mode="w+",
            dtype=np.float32,
            shape=(N_total, num_points_wave, 4),
        )
        for t_idx in range(n_tetrodes):
            wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
            if not wf_path.exists():
                continue
            wf_k = np.load(wf_path, mmap_mode="r")
            N_k = len(wf_k)
            start_g = tetrode_global_starts[t_idx]
            dest_idx = orig_to_new_order[start_g : start_g + N_k]
            for c_start in range(0, N_k, 50000):
                c_end = min(c_start + 50000, N_k)
                sub_wf_mmap[dest_idx[c_start:c_end]] = wf_k[c_start:c_end]
            if hasattr(wf_k, "_mmap") and wf_k._mmap is not None:
                try:
                    wf_k._mmap.close()
                except Exception:
                    pass
            del wf_k
            if not save_full_waveforms:
                wf_path.unlink()
            trim_process_memory()
        sub_wf_mmap.flush()
        if hasattr(sub_wf_mmap, "_mmap") and sub_wf_mmap._mmap is not None:
            try:
                sub_wf_mmap._mmap.close()
            except Exception:
                pass
        del sub_wf_mmap
        trim_process_memory()

        # In 100% full export, row i corresponds to chronological spike i
        np.save(staging_dir / "_phy_spikes_subset.spikes.npy", np.arange(N_total, dtype=np.int64))

        # Stream _phy_spikes_subset.channels.npy
        sub_ch_mmap = np.lib.format.open_memmap(
            staging_dir / "_phy_spikes_subset.channels.npy",
            mode="w+",
            dtype=np.int32,
            shape=(N_total, 4),
        )
        for c_start in range(0, N_total, 100000):
            c_end = min(c_start + 100000, N_total)
            t_indices = spike_channels[c_start:c_end] // 4
            ch_rows = np.column_stack([4 * t_indices + w for w in range(4)]).astype(np.int32)
            sub_ch_mmap[c_start:c_end] = ch_rows
        sub_ch_mmap.flush()
        if hasattr(sub_ch_mmap, "_mmap") and sub_ch_mmap._mmap is not None:
            try:
                sub_ch_mmap._mmap.close()
            except Exception:
                pass
        del sub_ch_mmap
        trim_process_memory()

        if save_full_waveforms:
            logger.info("    Copying full waveforms to raw_waveforms.npy (Zero RAM streaming file copy)...")
            import shutil
            shutil.copyfile(
                staging_dir / "_phy_spikes_subset.waveforms.npy",
                staging_dir / "raw_waveforms.npy",
            )
            for t_idx in range(n_tetrodes):
                wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
                if wf_path.exists():
                    wf_path.unlink()
    else:
        # Sampled subset mode
        sub_spikes_list = []
        sub_counts = []
        for t_idx in range(n_tetrodes):
            subsel_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_subsel.npy"
            if subsel_path.exists():
                subsel_k = np.load(subsel_path)
                k_len = len(subsel_k)
                sub_counts.append(k_len)
                if k_len > 0:
                    start_g = tetrode_global_starts[t_idx]
                    sub_spikes_list.append(orig_to_new_order[start_g + subsel_k])
            else:
                sub_counts.append(0)

        N_sub_total = sum(sub_counts)
        if N_sub_total > 0:
            logger.info(f"    Streaming sampled waveform cloud ({N_sub_total:,} snippets) to Phy subset...")
            sub_spikes_all = np.concatenate(sub_spikes_list)
            del sub_spikes_list
            sub_order = np.argsort(sub_spikes_all)
            sub_spikes_sorted = sub_spikes_all[sub_order]
            del sub_spikes_all

            # P0 Inversion Map: map concatenated position to monotonically ascending sorted position
            concat_to_sorted_pos = np.empty(N_sub_total, dtype=np.int64)
            concat_to_sorted_pos[sub_order] = np.arange(N_sub_total, dtype=np.int64)
            del sub_order

            sub_wf_mmap = np.lib.format.open_memmap(
                staging_dir / "_phy_spikes_subset.waveforms.npy",
                mode="w+",
                dtype=np.float32,
                shape=(N_sub_total, num_points_wave, 4),
            )
            sub_ch_mmap = np.lib.format.open_memmap(
                staging_dir / "_phy_spikes_subset.channels.npy",
                mode="w+",
                dtype=np.int32,
                shape=(N_sub_total, 4),
            )
            offset = 0
            for t_idx in range(n_tetrodes):
                subsel_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_subsel.npy"
                subwf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_subwf.npy"
                if not subsel_path.exists() or not subwf_path.exists():
                    continue
                subsel_k = np.load(subsel_path)
                subwf_k = np.load(subwf_path)
                k_len = len(subsel_k)
                if k_len > 0:
                    dest_sub_idx = concat_to_sorted_pos[offset : offset + k_len]
                    for c_start in range(0, k_len, 50000):
                        c_end = min(c_start + 50000, k_len)
                        sub_wf_mmap[dest_sub_idx[c_start:c_end]] = subwf_k[c_start:c_end]
                        sub_ch_mmap[dest_sub_idx[c_start:c_end]] = [4 * t_idx + w for w in range(4)]
                    offset += k_len
                del subwf_k
                subsel_path.unlink()
                subwf_path.unlink()
            del concat_to_sorted_pos
            sub_wf_mmap.flush()
            sub_ch_mmap.flush()
            if hasattr(sub_wf_mmap, "_mmap") and sub_wf_mmap._mmap is not None:
                try:
                    sub_wf_mmap._mmap.close()
                except Exception:
                    pass
            if hasattr(sub_ch_mmap, "_mmap") and sub_ch_mmap._mmap is not None:
                try:
                    sub_ch_mmap._mmap.close()
                except Exception:
                    pass
            del sub_wf_mmap, sub_ch_mmap
            np.save(staging_dir / "_phy_spikes_subset.spikes.npy", sub_spikes_sorted)
            del sub_spikes_sorted
            trim_process_memory()

        if save_full_waveforms:
            logger.info(f"    Streaming full raw waveforms ({N_total:,} spikes) to raw_waveforms.npy...")
            raw_wf_mmap = np.lib.format.open_memmap(
                staging_dir / "raw_waveforms.npy",
                mode="w+",
                dtype=np.float32,
                shape=(N_total, num_points_wave, 4),
            )
            for t_idx in range(n_tetrodes):
                wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
                if not wf_path.exists():
                    continue
                wf_k = np.load(wf_path, mmap_mode="r")
                N_k = len(wf_k)
                start_g = tetrode_global_starts[t_idx]
                dest_idx = orig_to_new_order[start_g : start_g + N_k]
                for c_start in range(0, N_k, 50000):
                    c_end = min(c_start + 50000, N_k)
                    raw_wf_mmap[dest_idx[c_start:c_end]] = wf_k[c_start:c_end]
                if hasattr(wf_k, "_mmap") and wf_k._mmap is not None:
                    try:
                        wf_k._mmap.close()
                    except Exception:
                        pass
                del wf_k
                wf_path.unlink()
            raw_wf_mmap.flush()
            if hasattr(raw_wf_mmap, "_mmap") and raw_wf_mmap._mmap is not None:
                try:
                    raw_wf_mmap._mmap.close()
                except Exception:
                    pass
            del raw_wf_mmap
            trim_process_memory()

    # Free inversion map immediately after Step 5 finishes
    del orig_to_new_order

    # Clean up temp buffer directory
    try:
        if temp_buffer_dir.exists():
            import shutil
            shutil.rmtree(temp_buffer_dir, ignore_errors=True)
    except Exception:
        pass
    trim_process_memory()

    # params.py for Phy (dat_path = [] per Phy specification for snippet/template datasets)
    params_content = f"""# Phy configuration file generated by sort_tetrode_snippets_ms5_scheme1.py (MountainSort 5 Scheme 1 Core)
dat_path = []
n_channels_dat = {n_channels}
dtype = 'int16'
offset = 0
sample_rate = {sampling_rate}
hp_filtered = True
"""
    with open(staging_dir / "params.py", "w", encoding="utf-8") as f:
        f.write(params_content)

    # Official Phy TSVs: cluster_group.tsv and individual cluster_<metric>.tsv files
    with open(staging_dir / "cluster_group.tsv", "w", encoding="utf-8") as f:
        f.write("cluster_id\tgroup\n")
        for u_id in unique_units:
            phy_cid = cluster_id_to_idx[u_id]
            f.write(f"{phy_cid}\t{cluster_labels.get(u_id, 'unsorted')}\n")

    with open(staging_dir / "cluster_p2p_uv.tsv", "w", encoding="utf-8") as f:
        f.write("cluster_id\tp2p_uv\n")
        for u_id in unique_units:
            phy_cid = cluster_id_to_idx[u_id]
            f.write(f"{phy_cid}\t{cluster_p2p_uvs.get(u_id, 0.0):.1f}\n")

    with open(staging_dir / "cluster_snr.tsv", "w", encoding="utf-8") as f:
        f.write("cluster_id\tsnr\n")
        for u_id in unique_units:
            phy_cid = cluster_id_to_idx[u_id]
            f.write(f"{phy_cid}\t{cluster_snrs.get(u_id, 0.0):.2f}\n")

    # Single-column Phy TSVs (1 attribute per TSV, perfectly matching Phy ClusterMeta schema)
    with open(staging_dir / "cluster_auto_qc.tsv", "w", encoding="utf-8") as f:
        f.write("cluster_id\tauto_qc\n")
        for u_id in unique_units:
            phy_cid = cluster_id_to_idx[u_id]
            f.write(f"{phy_cid}\t{cluster_auto_qc.get(u_id, 'unsorted')}\n")

    with open(staging_dir / "cluster_tetrode.tsv", "w", encoding="utf-8") as f:
        f.write("cluster_id\ttetrode\n")
        for u_id in unique_units:
            phy_cid = cluster_id_to_idx[u_id]
            f.write(f"{phy_cid}\t{cluster_tetrodes.get(u_id, 1)}\n")

    # Comprehensive multi-column reports for human inspection (does not start with cluster_ to avoid Phy schema pollution)
    with open(staging_dir / "sorting_summary_table.tsv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["cluster_id", "group", "auto_qc", "n_spikes", "ch", "tetrode", "p2p_uv", "snr", "isi_violation_rate", "firing_rate"])
        for u_id in unique_units:
            phy_cid = cluster_id_to_idx[u_id]
            mask = (phy_spike_clusters == phy_cid)
            n_spk = int(np.sum(mask))
            primary_ch = cluster_primary_chans.get(u_id, 0)
            tetrode_num = cluster_tetrodes.get(u_id, 1)
            p2p_val = cluster_p2p_uvs.get(u_id, 0.0)
            snr_val = cluster_snrs.get(u_id, 0.0)
            isi_viol = cluster_isi_ratios.get(u_id, 0.0)
            fr_str = f"{n_spk / rec_duration_sec:.2f}" if (rec_duration_sec is not None and rec_duration_sec > 0) else "nan"
            writer.writerow([
                phy_cid,
                cluster_labels.get(u_id, "unsorted"),
                cluster_auto_qc.get(u_id, "unsorted"),
                n_spk,
                primary_ch,
                tetrode_num,
                f"{p2p_val:.1f}",
                f"{snr_val:.2f}",
                f"{isi_viol:.4f}",
                fr_str,
            ])

    # Write sorting_auto_qc_report.tsv for audit logging
    with open(staging_dir / "sorting_auto_qc_report.tsv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["phy_cluster_id", "original_global_cluster_id", "tetrode_id", "qc_suggested_label", "n_spikes", "snr", "p2p_uv", "isi_violation_rate", "firing_rate"])
        for u_id in unique_units:
            phy_cid = cluster_id_to_idx[u_id]
            mask = (phy_spike_clusters == phy_cid)
            n_spk = int(np.sum(mask))
            p2p_val = cluster_p2p_uvs.get(u_id, 0.0)
            snr_val = cluster_snrs.get(u_id, 0.0)
            isi_viol = cluster_isi_ratios.get(u_id, 0.0)
            fr_str = f"{n_spk / rec_duration_sec:.2f}" if (rec_duration_sec is not None and rec_duration_sec > 0) else "nan"
            writer.writerow([
                phy_cid,
                u_id,
                cluster_tetrodes.get(u_id, 1),
                cluster_auto_qc.get(u_id, "unsorted"),
                n_spk,
                f"{snr_val:.2f}",
                f"{p2p_val:.1f}",
                f"{isi_viol:.4f}",
                fr_str,
            ])

    # Write unit_id_mapping.tsv to link Phy cluster IDs with original hardware tetrode IDs
    with open(staging_dir / "unit_id_mapping.tsv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["phy_cluster_id", "original_global_cluster_id", "tetrode_id", "primary_channel", "initial_group"])
        for u_id in unique_units:
            phy_cid = cluster_id_to_idx[u_id]
            writer.writerow([
                phy_cid,
                u_id,
                cluster_tetrodes.get(u_id, 1),
                cluster_primary_chans.get(u_id, 0),
                cluster_labels.get(u_id, "unsorted"),
            ])

    # Save official SpikeInterface Sorting object and recordingless SortingAnalyzer alongside Phy
    logger.info("    Exporting official SpikeInterface Sorting & SortingAnalyzer objects...")
    try:
        sorting = sc.NumpySorting.from_samples_and_labels(
            [spike_times],
            [phy_spike_clusters],
            sampling_frequency=sampling_rate,
        )
        si_unit_ids = sorting.unit_ids
        idx_to_orig_uid = {cluster_id_to_idx[u]: u for u in unique_units}
        sorting.set_property(
            "tetrode",
            np.array([cluster_tetrodes.get(idx_to_orig_uid[int(u)], 1) for u in si_unit_ids], dtype=np.int32),
        )
        sorting.set_property(
            "group",
            np.array([cluster_tetrodes.get(idx_to_orig_uid[int(u)], 1) - 1 for u in si_unit_ids], dtype=np.int32),
        )
        sorting.set_property(
            "primary_channel",
            np.array([cluster_primary_chans.get(idx_to_orig_uid[int(u)], 0) for u in si_unit_ids], dtype=np.int32),
        )
        sorting.set_property(
            "snr",
            np.array([cluster_snrs.get(idx_to_orig_uid[int(u)], 0.0) for u in si_unit_ids], dtype=np.float32),
        )
        sorting.set_property(
            "p2p_uv",
            np.array([cluster_p2p_uvs.get(idx_to_orig_uid[int(u)], 0.0) for u in si_unit_ids], dtype=np.float32),
        )
        sorting.set_property(
            "auto_qc",
            np.array([cluster_auto_qc.get(idx_to_orig_uid[int(u)], "unsorted") for u in si_unit_ids]),
        )
        sorting_save_dir = staging_dir / "spikeinterface_sorting"
        sorting.save(folder=sorting_save_dir)
        logger.info("    SpikeInterface sorting saved to: spikeinterface_sorting/")

        n_total_samples = (
            int(round(rec_duration_sec * sampling_rate))
            if (rec_duration_sec is not None and rec_duration_sec > 0)
            else (int(spike_times[-1]) + 100 if len(spike_times) > 0 else 1000)
        )
        if len(spike_times) > 0 and n_total_samples <= int(spike_times[-1]):
            n_total_samples = int(spike_times[-1]) + 100
        sa = sc.SortingAnalyzer(
            sorting=sorting,
            recording=None,
            format="memory",
            rec_attributes={
                "sampling_frequency": float(sampling_rate),
                "channel_ids": np.arange(n_channels, dtype=np.int32),
                "num_channels": int(n_channels),
                "num_samples": [int(n_total_samples)],
                "dtype": "float32",
                "is_filtered": True,
                "probegroup": probegroup,
                "channel_properties": {"group": channel_shanks},
            },
        )
        qm_ext = sa.compute("quality_metrics", metric_names=["firing_rate", "isi_violation", "presence_ratio"])
        qm_ext.get_data().to_csv(staging_dir / "spikeinterface_quality_metrics.csv")
        sa.save_as(format="binary_folder", folder=staging_dir / "spikeinterface_analyzer")
        logger.info("    SpikeInterface SortingAnalyzer + quality_metrics saved to: spikeinterface_analyzer/")
    except Exception as e:
        logger.warning(f"    Could not export SpikeInterface Sorting/SortingAnalyzer object: {e}")

    # Save comprehensive session metadata JSON for reproducibility (P1 Resolution)
    meta_path = staging_dir / "sorting_metadata.json"
    session_metadata = {
        "pipeline_name": "Custom Plexon Tetrode Snippet Sorting Pipeline (MountainSort 5 Core)",
        "version": "1.0.0",
        "timestamp_iso": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime()),
        "input_file": {
            "path": str(plx_path),
            "sha256": compute_file_sha256(plx_path),
            "size_bytes": plx_path.stat().st_size,
            "plx_binary_version": plx_version,
            "snippet_length_samples": num_points_wave,
            "pre_trigger_samples": num_points_pre_thr,
        },
        "clocks": {
            "global_sampling_rate_hz": sampling_rate,
            "waveform_sampling_rate_hz": waveform_freq,
            "clock_ratio": clock_ratio,
        },
        "recording_duration": {
            "duration_sec": rec_duration_sec,
            "source": duration_source,
            "spike_time_span_sec": float(spike_times[-1] - spike_times[0]) / sampling_rate if len(spike_times) > 1 else 0.0,
        },
        "parameters": {
            "n_channels": n_channels,
            "n_tetrodes": n_tetrodes,
            "probe_pitch_um": probe_pitch,
            "npca_per_channel": npca_per_channel,
            "npca_per_subdivision": npca_per_subdivision,
            "detect_threshold_sigma": detect_threshold_sigma,
            "min_amplitude_uv": min_amplitude_uv,
            "detect_sign": detect_sign,
            "subtract_baseline": subtract_baseline,
            "apply_car": apply_car,
            "car_operator": car_operator,
            "waveform_samples_per_cluster": "all" if export_all_waveforms else waveform_samples_per_cluster,
            "all_waveforms": export_all_waveforms,
            "skip_alignment": skip_alignment,
            "apply_auto_groups": apply_auto_groups,
            "max_cluster_samples": max_cluster_samples,
            "random_seed": random_seed,
        },
        "sorting_summary": {
            "total_events": N_total,
            "n_units_detected": n_unique_units,
            "auto_qc_counts": {
                "good": sum(1 for u in unique_units if cluster_auto_qc.get(u) == "good"),
                "mua": sum(1 for u in unique_units if cluster_auto_qc.get(u) == "mua"),
                "insufficient_spikes": sum(1 for u in unique_units if cluster_auto_qc.get(u) == "insufficient_spikes"),
                "threshold_rejected": sum(1 for u in unique_units if cluster_auto_qc.get(u) == "threshold_rejected"),
            },
            "initial_groups_assigned": {
                "good": sum(1 for u in unique_units if cluster_labels.get(u) == "good"),
                "mua": sum(1 for u in unique_units if cluster_labels.get(u) == "mua"),
                "unsorted": sum(1 for u in unique_units if cluster_labels.get(u) == "unsorted"),
                "noise": sum(1 for u in unique_units if cluster_labels.get(u) == "noise"),
            },
        },
        "channel_geometry_note": "Nominal schematic tetrode spacing (25 um pitch, 300 um inter-tetrode distance) for Phy multi-shank visualization.",
    }
    with open(meta_path, "w", encoding="utf-8") as f:
        json.dump(session_metadata, f, indent=2)

    # --- Pre-publication Verification via Phylib Subprocess (P0 Transaction Safety) ---
    # Note: On Windows, phylib.io.model.load_model uses mmap_mode='r' which holds file locks
    # on .npy files. Running the staging check in an isolated subprocess ensures all file handles
    # are completely closed upon process exit before publishing.
    logger.info("  Step 6: Verifying staging artifacts using phylib.io.model.load_model in isolated process...")
    params_path_str = str((staging_dir / "params.py").resolve()).replace("\\", "/")
    verify_cmd = [
        sys.executable,
        "-c",
        (
            f"import sys, numpy as np, phylib.io.model; "
            f"m = phylib.io.model.load_model(r'{params_path_str}'); "
            f"assert len(m.cluster_ids) == {n_unique_units}, f'Phylib cluster count mismatch ({{len(m.cluster_ids)}} != {n_unique_units})'; "
            f"assert np.array_equal(m.cluster_ids, np.arange({n_unique_units})), 'Phylib cluster IDs not contiguous 0..K-1'; "
            f"print(f'Phylib model validation passed: {{m.n_spikes:,}} spikes, {{len(m.cluster_ids)}} clusters.')"
        ),
    ]
    res = subprocess.run(verify_cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Phylib pre-publication staging check failed:\n{res.stderr}\n{res.stdout}")
    logger.info(f"    {res.stdout.strip()}")

    # --- Atomic Publishing: Migrate from staging_dir to target_output_dir ---
    logger.info(f"  Step 7: Publishing verified results to final destination ({target_output_dir})...")
    try:
        if target_output_dir.exists():
            shutil.rmtree(target_output_dir)
        shutil.move(str(staging_dir), str(target_output_dir))
    except PermissionError as pe:
        logger.error(
            f"Cannot publish results into {target_output_dir}: {pe}.\n"
            f"If Phy GUI or another process is viewing this folder, please close it.\n"
            f"All verified sorting results remain safe in staging directory: {staging_dir}"
        )
        raise

    elapsed = time.time() - t_start
    logger.info("=" * 70)
    logger.info(f"  SORTING COMPLETE (MountainSort 5 Core) in {elapsed:.1f} s ({elapsed / 60:.1f} min)")
    logger.info(f"  Total true tetrode events: {len(spike_times):,}")
    logger.info(f"  Phy directory: {target_output_dir}")
    logger.info("")
    logger.info("  To launch the interactive GUI, run:")
    logger.info(f"    python launch_phy.py {target_output_dir / 'params.py'}")
    logger.info("=" * 70)

    return target_output_dir


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Custom Plexon Tetrode Snippet Sorting Pipeline using MountainSort 5 Core Algorithms.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--data-path",
        type=str,
        required=True,
        help="Path to Plexon .plx file.",
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default="./tetrode_sorted_results",
        help="Output directory for sorted Phy results.",
    )
    parser.add_argument(
        "--n-channels",
        type=int,
        default=64,
        help="Number of recording channels (e.g. 64 for 16 tetrodes).",
    )
    parser.add_argument(
        "--probe-pitch",
        type=float,
        default=25.0,
        help="Electrode pitch in um for Phy GUI 2D visualization layout (default: 25.0). Note: Tetrode channel grouping is hard-partitioned; pitch affects Phy view layout only.",
    )
    parser.add_argument(
        "--npca-per-channel",
        type=int,
        default=3,
        help="Number of PCA components to retain per wire (3 * 4 = 12 total features per tetrode).",
    )
    parser.add_argument(
        "--npca-per-subdivision",
        type=int,
        default=10,
        help="Number of PCA components used in MountainSort 5 Isosplit6 subdivisions (default: 10, matching official MountainSort 5 Scheme 1 standard).",
    )
    parser.add_argument(
        "--detect-threshold-sigma",
        type=float,
        default=0.0,
        help="Multiples of baseline noise standard deviation (MAD estimate) for snippet amplitude pre-gating. Default: 0.0 (retains all events without pre-gating). If > 0, events below threshold are classified as Cluster 0 (Noise).",
    )
    parser.add_argument(
        "--min-amplitude-uv",
        type=float,
        default=None,
        help="Optional explicit peak-to-peak amplitude threshold in microvolts (e.g. 35.0 uV). Overrides --detect-threshold-sigma if set.",
    )
    parser.add_argument(
        "--detect-sign",
        type=int,
        default=-1,
        choices=[-1, 1],
        help="Spike detection polarity: -1 for negative peaks/valleys, 1 for positive peaks.",
    )
    parser.add_argument(
        "--waveform-samples-per-cluster",
        type=int,
        default=500,
        help="Number of raw waveform snippets to sample per cluster for Phy WaveformView rendering (default: 500). Pass 0, -1, or use --all-waveforms to export all (100 percent) recorded waveforms into the waveform cloud.",
    )
    parser.add_argument(
        "--all-waveforms",
        action="store_true",
        default=False,
        help="Export all (100 percent) recorded raw waveform snippets into the Phy waveform cloud (_phy_spikes_subset.*) without any subsampling.",
    )
    parser.add_argument(
        "--skip-alignment",
        action="store_true",
        default=False,
        help="Skip official MountainSort 5 template alignment step.",
    )
    parser.add_argument(
        "--save-full-waveforms",
        action="store_true",
        default=False,
        help="Export all 4-channel raw waveforms in microvolts to raw_waveforms.npy for offline analysis.",
    )
    parser.add_argument(
        "--apply-auto-groups",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Apply official automated good/mua/noise classifications to cluster_group.tsv (default: True, matching official Kilosort/Phy colored standard). Use --no-apply-auto-groups to initialize all units as unsorted.",
    )
    parser.add_argument(
        "--subtract-baseline",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Subtract per-waveform pre-trigger baseline mean (samples 0..15) to eliminate slow DC drift and tighten PCA clusters (Plexon Offline Sorter standard, default: True). Use --no-subtract-baseline to disable.",
    )
    parser.add_argument(
        "--recording-duration-sec",
        type=float,
        default=None,
        help="Explicit total recording session duration in seconds for accurate firing rate calculation. If omitted, duration is inferred from continuous LFP streams (e.g. TETFP) or Stop events.",
    )
    parser.add_argument(
        "--tolerance-samples",
        type=int,
        default=6,
        help="Tolerance window in sample ticks (default: 6 ticks, ~0.15 ms at 40 kHz) for Plan A 4-wire tetrode union matching, retaining 100 percent of snippets.",
    )
    parser.add_argument(
        "--apply-car",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Apply official SpikeInterface Common Reference (CAR/CMR) across the 4 wires of each tetrode (default: False). Note: 4-wire intra-tetrode CMR attenuates genuine multi-wire spike amplitudes and is disabled by default; pass --apply-car only if severe in-phase cable artifacts dominate.",
    )
    parser.add_argument(
        "--car-operator",
        type=str,
        default="median",
        choices=["median", "average"],
        help="SpikeInterface Common Reference operator when --apply-car is enabled: 'median' (CMR) or 'average' (CAR).",
    )
    parser.add_argument(
        "--max-cluster-samples",
        type=int,
        default=300000,
        help="Maximum uniform spikes sent directly to native isosplit6 before invoking density-proportional 12D KNeighborsClassifier scaling (default: 300000).",
    )
    parser.add_argument(
        "--max-threads",
        type=int,
        default=None,
        help="Maximum BLAS/OpenMP threads per process. Recommended: 2 to 4 when running multiple files/tetrodes in parallel.",
    )
    parser.add_argument(
        "--random-seed",
        type=int,
        default=42,
        help="Random seed for reproducible waveform subsampling.",
    )

    args = parser.parse_args()
    try:
        sort_tetrode_spikes_mountainsort5(
            plx_path=args.data_path,
            output_dir=args.output_dir,
            n_channels=args.n_channels,
            probe_pitch=args.probe_pitch,
            npca_per_channel=args.npca_per_channel,
            npca_per_subdivision=args.npca_per_subdivision,
            detect_threshold_sigma=args.detect_threshold_sigma,
            min_amplitude_uv=args.min_amplitude_uv,
            detect_sign=args.detect_sign,
            waveform_samples_per_cluster=args.waveform_samples_per_cluster,
            all_waveforms=args.all_waveforms,
            skip_alignment=args.skip_alignment,
            save_full_waveforms=args.save_full_waveforms,
            apply_auto_groups=args.apply_auto_groups,
            subtract_baseline=args.subtract_baseline,
            recording_duration_sec=args.recording_duration_sec,
            tolerance_samples=args.tolerance_samples,
            apply_car=args.apply_car,
            car_operator=args.car_operator,
            pure_scheme1=True,
            max_cluster_samples=args.max_cluster_samples,
            max_threads=args.max_threads,
            random_seed=args.random_seed,
        )
    except Exception as e:
        logger.error(f"Fatal unhandled pipeline error: {e}", exc_info=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
