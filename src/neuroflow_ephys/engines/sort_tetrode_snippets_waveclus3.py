#!/usr/bin/env python3
"""
==============================================================================
Official Wave_clus 3.0 + Superparamagnetic Clustering (SPC) Pipeline for
64-Channel Plexon Tetrode Snippets
(基于官方 Wave_clus 3.0 与超顺磁聚类 SPC 的四通道 Tetrode Snippet 分选流程)
==============================================================================

Reference Methodology:
    Chaure, F. J., Rey, H. G., & Quian Quiroga, R. (2018).
    "A novel and fully automatic spike sorting implementation with variable
    number of features." Journal of Neurophysiology, 120(4), 1859-1871.
    DOI: 10.1152/jn.00339.2018
    Official Source Repository: https://github.com/csn-le/wave_clus (v3.0.3)

Architecture Rationale:
    1. Official Unmodified Core:
       Dispatches 4-wire concatenated tetrode waveforms directly to the official
       unmodified MATLAB `Do_clustering.m` + `wave_features.m` (Haar wavelet
       decomposition + KS/Lilliefors variable feature selection) + compiled
       C++ `SPC/cluster_64.exe` (Superparamagnetic Clustering) + template
       matching (`force_membership_wc.m`).
    2. Avoids Known Wrapper Pitfalls:
       Direct invocation of `Do_clustering.m` avoids a verified timestamp-scaling
       bug in `spikeinterface==0.105.4`'s `WaveClusSnippetsExtractor.write_snippets`
       (which multiplies frames by `fs/1000` instead of dividing, corrupting
       timestamps upon roundtrip) while preserving 100% official MS/timestamps,
       2-GB v5 `.mat` memory guards, parallel multi-tetrode MATLAB workers, and
       full CLI control over official SPC parameters.
    3. Biophysical Safety for Online-CAR Tetrode Snippets:
       Defaults `--apply-car` to `False` (matching PlexControl `DRef SPKC` online
       32-ch CAR/CAR2 configurations and protecting against 75-85% intra-tetrode
       multi-wire spike cancellation), while applying pre-trigger baseline
       zeroing (`--subtract-baseline`) and optional Plan A windowed tolerance
       union matching (`--tolerance-samples 6`).
    4. Standardized Outputs & Transactional Publishing:
       Exports complete Phy 2.1 datasets (`spike_times.npy`, `spike_clusters.npy`,
       `templates.npy`, `pc_features.npy`, `_phy_spikes_subset.*`, `params.py`),
       ProbeInterface geometry (`probeinterface_probe.json`), official
       SpikeInterface objects (`spikeinterface_sorting/`, recordingless
       `spikeinterface_analyzer/`), and native Wave_clus/SPC outputs
       (`waveclus_native_outputs/`) inside an isolated staging directory verified
       by `phylib.io.model.load_model` before atomic publishing.

Author: Antigravity Autonomous Electrophysiology Agent
Standard: Official Wave_clus 3.0.3 / SPC v2.1 / Neo / SpikeInterface / Phy 2.1
==============================================================================
"""

from __future__ import annotations

import os
import sys

# Prevent OpenBLAS/MKL/OpenMP thread over-subscription across parallel workers
if "OMP_NUM_THREADS" not in os.environ:
    os.environ["OMP_NUM_THREADS"] = "2"
if "OPENBLAS_NUM_THREADS" not in os.environ:
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
if "MKL_NUM_THREADS" not in os.environ:
    os.environ["MKL_NUM_THREADS"] = "2"
if "NUMEXPR_NUM_THREADS" not in os.environ:
    os.environ["NUMEXPR_NUM_THREADS"] = "2"

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gc
import hashlib
import json
import logging
from pathlib import Path
import platform
import shutil
import struct
import subprocess
import time
from typing import Any

import numpy as np
import scipy.io as sio

# Official SpikeInterface, ProbeInterface, and scikit-learn Frameworks
import probeinterface as pi
import spikeinterface.core as sc
import spikeinterface.preprocessing as spre
from sklearn import decomposition

logger = logging.getLogger("waveclus3_tetrode_sorter")
_active_file_handler: logging.FileHandler | None = None


def setup_pipeline_logging(log_file: Path | None = None) -> None:
    """Configure dual-channel logging (stdout + optional persistent log file)."""
    global _active_file_handler
    root = logging.getLogger()
    root.setLevel(logging.INFO)

    for h in list(root.handlers):
        root.removeHandler(h)

    formatter = logging.Formatter(
        fmt="%(asctime)s | %(levelname)-8s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    stdout_handler = logging.StreamHandler(sys.stdout)
    stdout_handler.setLevel(logging.INFO)
    stdout_handler.setFormatter(formatter)
    root.addHandler(stdout_handler)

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


# ---------------------------------------------------------------------------
# Step 0 Pre-Flight Resolvers (Wave_clus 3.0.3 + MATLAB + Safe Subprocess I/O)
# ---------------------------------------------------------------------------

def _expected_spc_binary_name() -> str:
    """Return the official compiled SPC executable filename for the host OS."""
    sys_name = sys.platform.lower()
    is_64 = sys.maxsize > 2**32 or "64" in platform.machine()
    if sys_name.startswith("win"):
        return "cluster_64.exe" if is_64 else "cluster.exe"
    if sys_name == "darwin":
        return "cluster_maci.exe" if ("x86" in platform.machine().lower() or "arm" in platform.machine().lower() or is_64) else "cluster_mac.exe"
    return "cluster_linux64.exe" if is_64 else "cluster_linux.exe"


def resolve_waveclus_path(cli_path: str | Path | None = None) -> tuple[Path, str]:
    """Locate and validate the official unmodified `wave_clus` 3.x installation.

    Search priority:
    1. Explicit CLI `--waveclus-path`
    2. Environment variable `WAVECLUS_PATH`
    3. Bundled sibling folder `<script_dir>/wave_clus`
    4. Workspace parent folder `<script_dir>/../wave_clus`
    """
    candidates: list[tuple[str, Path]] = []
    if cli_path:
        candidates.append(("--waveclus-path", Path(cli_path)))
    env_wc = os.environ.get("WAVECLUS_PATH")
    if env_wc:
        candidates.append(("WAVECLUS_PATH env", Path(env_wc)))
    script_dir = Path(__file__).resolve().parent
    candidates.append(("bundled script sibling", script_dir / "wave_clus"))
    candidates.append(("workspace root sibling", script_dir.parent / "wave_clus"))

    spc_bin_name = _expected_spc_binary_name()
    tried: list[str] = []

    for source_label, cand in candidates:
        cand_res = cand.resolve()
        tried.append(f"{source_label}: {cand_res}")
        do_clus = cand_res / "Batch_files" / "Do_clustering.m"
        set_params = cand_res / "set_parameters.m"
        spc_bin = cand_res / "SPC" / spc_bin_name
        if do_clus.is_file() and set_params.is_file() and spc_bin.is_file():
            ver_file = cand_res / "version.txt"
            version = ver_file.read_text(encoding="utf-8", errors="ignore").strip() if ver_file.is_file() else "3.x (unknown)"
            return cand_res, version

    raise FileNotFoundError(
        "Official `wave_clus` 3.x repository (containing Batch_files/Do_clustering.m, set_parameters.m, "
        f"and SPC/{spc_bin_name}) could not be found.\n"
        f"Checked locations:\n  - " + "\n  - ".join(tried) + "\n"
        "Fix: Place the official `wave_clus` folder next to this script, set WAVECLUS_PATH, "
        "or pass `--waveclus-path \"D:\\path\\to\\wave_clus\"`."
    )


def resolve_matlab_executable(cli_matlab_exe: str | Path | None = None) -> Path:
    """Locate MATLAB executable via CLI arg, PATH, or standard Windows install roots."""
    if cli_matlab_exe:
        p = Path(cli_matlab_exe).resolve()
        if p.is_file():
            return p
        raise FileNotFoundError(
            f"Specified `--matlab-exe` does not exist: {p}. "
            "Please pass the full path to `matlab.exe` (e.g. `C:\\Program Files\\MATLAB\\R2023b\\bin\\matlab.exe`)."
        )

    which_matlab = shutil.which("matlab")
    if which_matlab:
        return Path(which_matlab).resolve()

    if sys.platform.startswith("win"):
        roots = [
            Path(r"C:\Program Files\MATLAB"),
            Path(r"D:\Program Files\MATLAB"),
            Path(r"C:\MATLAB"),
            Path(r"D:\MATLAB"),
            Path(r"E:\MATLAB"),
        ]
        found_bins: list[Path] = []
        for r in roots:
            if not r.is_dir():
                continue
            for sub in sorted(r.iterdir(), reverse=True):
                if not sub.is_dir():
                    continue
                exe = sub / "bin" / "matlab.exe"
                if exe.is_file():
                    found_bins.append(exe)
        if found_bins:
            return found_bins[0].resolve()

    raise FileNotFoundError(
        "MATLAB executable was not found in system PATH or standard installation directories.\n"
        "Official Wave_clus 3.0 requires MATLAB (R2009b+ without requiring extra toolboxes).\n"
        "Fix / 解决方法:\n"
        "  1) Add MATLAB's `bin` folder to your system PATH, OR\n"
        "  2) Explicitly specify `--matlab-exe \"C:\\Program Files\\MATLAB\\R2023b\\bin\\matlab.exe\"`."
    )


def decode_subprocess_bytes(raw: bytes | None) -> str:
    """Safely decode subprocess stdout/stderr on Chinese Windows GBK consoles without crashing."""
    if not raw:
        return ""
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("gbk", errors="replace")


# ---------------------------------------------------------------------------
# Probe Geometry, PLX Header, Memory Management & Preprocessing Helpers
# ---------------------------------------------------------------------------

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
            parts = tok.split("-", 1)
            start, end = int(parts[0].strip()), int(parts[1].strip())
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


def generate_tetrode_positions(
    n_channels: int = 64,
    pitch: float = 25.0,
    inter_tetrode_spacing: float = 300.0,
) -> np.ndarray:
    """Generate 2D spatial coordinates for multi-tetrode arrays."""
    positions = []
    eff_spacing = max(pitch * 10, inter_tetrode_spacing)
    for ch in range(n_channels):
        t_idx = ch // 4
        wire_idx = ch % 4
        y_base = t_idx * eff_spacing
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
    """Read core hardware metadata directly from Plexon PLX binary file header."""
    with open(plx_path, "rb") as f:
        magic = f.read(4)
        if magic != b"PLEX":
            raise ValueError(f"Invalid PLX magic header: {magic!r}, expected b'PLEX'.")
        version = struct.unpack("<I", f.read(4))[0]
        if not (100 <= version <= 108):
            raise ValueError(f"Unsupported PLX version: {version}. Verified supported versions are 100 to 108.")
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
    """Force Python GC and release unreferenced working set memory on Windows."""
    gc.collect()
    if _psapi is not None and _kernel32 is not None:
        try:
            _psapi.EmptyWorkingSet(_kernel32.GetCurrentProcess())
        except Exception:
            pass


def ensure_reader_memmap(reader: Any) -> None:
    """Ensure PlexonRawIO internal memmap is open."""
    if not hasattr(reader, "_memmap") or reader._memmap is None:
        reader._memmap = np.memmap(reader.filename, dtype="u1", offset=0, mode="r")


def release_reader_memmap(reader: Any) -> None:
    """Safely close and detach PlexonRawIO memmap."""
    if hasattr(reader, "_memmap") and reader._memmap is not None:
        try:
            reader._memmap._mmap.close()
        except Exception:
            pass
        reader._memmap = None


def close_memmap_array(arr: Any) -> None:
    """Flush and close an open numpy memmap handle if present."""
    if arr is None:
        return
    try:
        arr.flush()
    except Exception:
        pass
    if hasattr(arr, "_mmap") and arr._mmap is not None:
        try:
            arr._mmap.close()
        except Exception:
            pass


def match_and_merge_tetrode_spikes_windowed(
    raw_timestamps: list[np.ndarray],
    tolerance_samples: int = 6,
) -> tuple[np.ndarray, np.ndarray]:
    """Plan A: Multi-Channel Temporal Window Union for 4-channel tetrode snippets."""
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
    """Apply official SpikeInterface Common Reference (CAR/CMR) across the 4 wires in chunks."""
    N_spk, n_pts, n_wires = snippets.shape
    if N_spk == 0 or n_wires <= 1:
        return
    for s in range(0, N_spk, chunk_size):
        e = min(s + chunk_size, N_spk)
        chunk_2d = snippets[s:e].reshape(-1, n_wires)
        rec = sc.NumpyRecording([chunk_2d], sampling_frequency=sampling_rate)
        rec_car = spre.common_reference(rec, reference="global", operator=operator)
        snippets[s:e] = rec_car.get_traces().reshape(-1, n_pts, n_wires)


def compute_per_wire_pca_official(
    X: np.ndarray,
    npca: int = 3,
    chunk_size: int = 50000,
    oom_guard_samples: int = 200000,
) -> np.ndarray:
    """Compute fixed-rank per-wire PCA features for Phy FeatureView using official sklearn.decomposition.PCA."""
    N, D = X.shape
    npca_eff = min(npca, N, D)
    if N == 0 or D == 0 or npca_eff <= 0:
        return np.zeros((N, max(0, npca_eff)), dtype=np.float32)

    if N <= oom_guard_samples:
        pca = decomposition.PCA(n_components=npca_eff, svd_solver="auto", random_state=0)
        return pca.fit_transform(np.asarray(X, dtype=np.float32)).astype(np.float32)

    fit_inds = (np.arange(0, oom_guard_samples, dtype=np.int64) * N) // oom_guard_samples
    X_fit = np.empty((oom_guard_samples, D), dtype=np.float32)
    for s in range(0, oom_guard_samples, chunk_size):
        e = min(s + chunk_size, oom_guard_samples)
        X_fit[s:e] = X[fit_inds[s:e]]

    pca = decomposition.PCA(n_components=npca_eff, svd_solver="auto", random_state=0)
    pca.fit(X_fit)
    del X_fit

    features = np.empty((N, npca_eff), dtype=np.float32)
    for s in range(0, N, chunk_size):
        e = min(s + chunk_size, N)
        features[s:e] = pca.transform(np.asarray(X[s:e], dtype=np.float32)).astype(np.float32)
    return features


def compute_file_sha256(path: str | Path) -> str:
    """Compute SHA-256 checksum of a file for reproducible audit metadata."""
    h = hashlib.sha256()
    with open(Path(path), "rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def determine_recording_duration(
    reader: Any,
    user_duration_sec: float | None = None,
) -> tuple[float | None, str]:
    """Hierarchically determine recording session duration from LFP streams, Stop events, or Neo bounds."""
    if user_duration_sec is not None and user_duration_sec > 0:
        return float(user_duration_sec), "user_specified (--recording-duration-sec)"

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

    try:
        t_stop = reader.segment_t_stop(0, 0)
        t_start = reader.segment_t_start(0, 0)
        if t_stop is not None and t_start is not None and t_stop > t_start:
            return float(t_stop - t_start), "neo_segment_bounds"
    except Exception as e:
        logger.debug(f"Could not extract segment bounds: {e}")

    return None, "unavailable"


def get_channel_gain_to_uv(reader: Any, spike_channel_idx: int, plx_version: int) -> float:
    """Calculate conversion factor from raw ADC counts to microvolts (uV)."""
    header = reader.header["spike_channels"][spike_channel_idx]
    wf_gain = float(header["wf_gain"])
    if not np.isfinite(wf_gain) or wf_gain <= 0:
        raise ValueError(f"Invalid wf_gain ({wf_gain}) for spike channel {spike_channel_idx}")

    wf_units = str(header["wf_units"]).strip().lower()
    if wf_units in ("uv", "\u03bcv"):
        return wf_gain
    if wf_units == "mv":
        return wf_gain * 1000.0
    if wf_units == "v":
        return wf_gain * 1e6
    return wf_gain * 1000.0 if plx_version >= 105 else wf_gain * 1e6


def compute_mad_noise_sigma(baseline_samples: np.ndarray) -> float:
    """Calculate the Median Absolute Deviation (MAD) noise standard deviation."""
    x = baseline_samples.ravel()
    if len(x) == 0:
        return 1.0
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    sigma = float(mad / 0.6745)
    if sigma < 1e-4:
        sigma = float(np.std(x)) + 1e-6
    return sigma


# ---------------------------------------------------------------------------
# Official Wave_clus 3.0 + Superparamagnetic Clustering (SPC) Integration
# ---------------------------------------------------------------------------

def flatten_tetrode_wire_major(wf_chunk: np.ndarray) -> np.ndarray:
    """Flatten `(M, n_pts, 4)` tetrode snippets into official Wave_clus wire-major `(M, 4*n_pts)` layout.

    Matches `wave_clus/Batch_files/Get_spikes_pol.m` line 143 (`amp_detect_pol.m` line 40):
    `[wire0(0..L-1), wire1(0..L-1), wire2(0..L-1), wire3(0..L-1)]`.
    """
    m, n_pts, n_w = wf_chunk.shape
    return np.ascontiguousarray(wf_chunk.transpose(0, 2, 1).reshape(m, n_pts * n_w), dtype=np.float32)


def write_waveclus_spikes_mat(
    mat_path: Path,
    wf_4ch: np.ndarray,
    timestamps: np.ndarray,
    sampling_rate: float,
    n_pre_thr: int,
    n_pts_wave: int,
    selected_inds: np.ndarray | None = None,
    detect_sign: int = -1,
    chunk_size: int = 50000,
) -> int:
    """Write an official `*_spikes.mat` file readable by `wave_clus/Batch_files/Do_clustering.m`.

    - `spikes`: float32 array of shape `(M, n_pts_wave * 4)` in wire-major order
    - `index`: float64 timestamps in milliseconds shaped `(1, M)`
    - `par`: detection metadata dict (`sr`, `w_pre`, `w_post`, `channels`, `detection`)
    """
    if selected_inds is None:
        m = len(timestamps)
        sel = None
        ts_sel = timestamps
    else:
        sel = np.asarray(selected_inds, dtype=np.int64)
        m = len(sel)
        ts_sel = timestamps[sel]

    total_cols = n_pts_wave * 4
    # MATLAB v5 .mat max variable size limit is 2 GB (2**31 - 1 bytes)
    est_bytes = m * total_cols * 4
    if est_bytes >= (2**31 - 16 * 1024 * 1024):
        raise ValueError(
            f"Selected spike count ({m:,}) would produce a {est_bytes / 1e9:.2f} GB MATLAB v5 array (>= 2 GB limit). "
            "Reduce `--max-matlab-spikes` (default: 500000)."
        )

    spikes_flat = np.empty((m, total_cols), dtype=np.float32)
    for s in range(0, m, chunk_size):
        e = min(s + chunk_size, m)
        chunk = wf_4ch[s:e] if sel is None else wf_4ch[sel[s:e]]
        spikes_flat[s:e] = flatten_tetrode_wire_major(chunk)

    index_ms = ((ts_sel.astype(np.float64) / float(sampling_rate)) * 1000.0).reshape(1, m)
    par_dict = {
        "sr": float(sampling_rate),
        "w_pre": float(n_pre_thr),
        "w_post": float(n_pts_wave - n_pre_thr),
        "channels": 4.0,
        "detection": "neg" if detect_sign < 0 else "pos",
    }

    mat_path.parent.mkdir(parents=True, exist_ok=True)
    sio.savemat(
        str(mat_path),
        {"spikes": spikes_flat, "index": index_ms, "par": par_dict},
        do_compression=False,
    )
    del spikes_flat
    return m


def _run_single_matlab_worker(
    worker_id: int,
    worker_dir: Path,
    mat_filenames: list[str],
    waveclus_path: Path,
    matlab_exe: Path,
    wc_params: dict[str, Any],
    make_plots: bool,
    legacy_matlab_cli: bool,
) -> tuple[int, str, str, int, float]:
    """Execute official `Do_clustering` inside an isolated MATLAB worker directory."""
    t0 = time.time()
    worker_dir.mkdir(parents=True, exist_ok=True)

    # Pass Unicode Windows paths, cell array of filenames, and structs cleanly via MATLAB .mat
    # while keeping `run_wc_worker.m` 100% pure ASCII so GBK vs UTF-8 codepages never break paths.
    cfg_mat = worker_dir / "worker_config.mat"
    files_obj = np.empty((1, len(mat_filenames)), dtype=object)
    for idx, fname in enumerate(mat_filenames):
        files_obj[0, idx] = fname

    par_struct: dict[str, Any] = {}
    for k, v in wc_params.items():
        if isinstance(v, bool):
            par_struct[k] = bool(v)
        elif isinstance(v, (int, float)):
            par_struct[k] = float(v)
        else:
            par_struct[k] = str(v)

    sio.savemat(
        str(cfg_mat),
        {
            "waveclus_path": str(waveclus_path),
            "worker_dir": str(worker_dir),
            "mat_files": files_obj,
            "wc_par": par_struct,
            "make_plots_flag": bool(make_plots),
        },
        do_compression=False,
    )

    m_script = worker_dir / "run_wc_worker.m"
    m_script.write_text(
        "load('worker_config.mat');\n"
        "addpath(genpath(char(waveclus_path)));\n"
        "cd(char(worker_dir));\n"
        "file_list = cell(1, numel(mat_files));\n"
        "for k = 1:numel(mat_files)\n"
        "    if iscell(mat_files)\n"
        "        file_list{k} = char(strtrim(mat_files{k}));\n"
        "    else\n"
        "        file_list{k} = char(strtrim(mat_files(k, :)));\n"
        "    end\n"
        "end\n"
        "if isfield(wc_par, 'force_auto')\n"
        "    wc_par.force_auto = logical(wc_par.force_auto);\n"
        "end\n"
        "if isfield(wc_par, 'print2file')\n"
        "    wc_par.print2file = logical(wc_par.print2file);\n"
        "end\n"
        "if isfield(wc_par, 'plot_feature_stats')\n"
        "    wc_par.plot_feature_stats = logical(wc_par.plot_feature_stats);\n"
        "end\n"
        "Do_clustering(file_list, 'make_plots', logical(make_plots_flag), 'save_spikes', false, 'par', wc_par);\n",
        encoding="ascii",
    )

    worker_dir_fwd = str(worker_dir.resolve()).replace("\\", "/")
    if legacy_matlab_cli:
        r_cmd = (
            f"try, cd('{worker_dir_fwd}'); run_wc_worker; "
            "catch ME, disp(getReport(ME)); exit(1); end; exit(0);"
        )
        cmd = [str(matlab_exe), "-nosplash", "-nodesktop", "-wait", "-r", r_cmd]
    else:
        cmd = [str(matlab_exe), "-batch", f"cd('{worker_dir_fwd}'); run_wc_worker;"]

    res = subprocess.run(cmd, cwd=str(worker_dir), capture_output=True, text=False)
    elapsed = time.time() - t0
    stdout_txt = decode_subprocess_bytes(res.stdout)
    stderr_txt = decode_subprocess_bytes(res.stderr)
    return worker_id, stdout_txt, stderr_txt, res.returncode, elapsed


def run_waveclus3_matlab_workers(
    worker_batches: list[tuple[Path, list[str]]],
    waveclus_path: Path,
    matlab_exe: Path,
    wc_params: dict[str, Any],
    make_plots: bool,
    legacy_matlab_cli: bool,
    log: logging.Logger,
) -> None:
    """Run one or more isolated MATLAB Wave_clus 3.0 + SPC workers concurrently."""
    if not worker_batches:
        return

    log.info(
        f"  Step 3: Launching {len(worker_batches)} parallel MATLAB Wave_clus 3.0 + SPC worker(s)..."
    )
    with ThreadPoolExecutor(max_workers=len(worker_batches)) as pool:
        futures = [
            pool.submit(
                _run_single_matlab_worker,
                w_idx + 1,
                w_dir,
                fnames,
                waveclus_path,
                matlab_exe,
                wc_params,
                make_plots,
                legacy_matlab_cli,
            )
            for w_idx, (w_dir, fnames) in enumerate(worker_batches)
        ]

        for fut in futures:
            w_id, out_s, err_s, rc, dt = fut.result()
            log.info(f"    MATLAB Worker {w_id:2d} finished in {dt:.1f}s (exit code {rc}).")
            for line in out_s.splitlines():
                s = line.strip()
                if s:
                    log.info(f"      [MATLAB-{w_id}] {s}")
            if rc != 0:
                raise RuntimeError(
                    f"Wave_clus 3.0 MATLAB Worker {w_id} failed with exit code {rc}.\n"
                    f"STDOUT:\n{out_s}\nSTDERR:\n{err_s}"
                )
            if err_s.strip():
                log.warning(f"      [MATLAB-{w_id} STDERR] {err_s.strip()}")


def _read_hdf5_var(h5file: Any, key: str) -> np.ndarray | None:
    """Read an HDF5 dataset from MATLAB `-v7.3` files transposed back to MATLAB shape."""
    if key not in h5file:
        return None
    arr = np.array(h5file[key])
    if arr.ndim == 2:
        return arr.T
    return arr


def load_waveclus_times_mat(times_path: Path) -> dict[str, Any]:
    """Load official Wave_clus `times_*.mat` output (supports MATLAB v5 and `-v7.3` HDF5)."""
    try:
        mat = sio.loadmat(str(times_path))
        cluster_class = np.asarray(mat["cluster_class"])
        forced = np.asarray(mat["forced"]).ravel() if "forced" in mat else np.zeros(len(cluster_class), dtype=np.int32)
        inspk = np.asarray(mat["inspk"]) if "inspk" in mat else None
        temp_arr = np.asarray(mat["Temp"]).ravel() if "Temp" in mat else np.zeros(0, dtype=np.float64)
        par_obj = mat.get("par", None)
    except NotImplementedError:
        import h5py

        with h5py.File(str(times_path), "r") as hf:
            cc = _read_hdf5_var(hf, "cluster_class")
            if cc is None:
                raise KeyError(f"Missing 'cluster_class' dataset in {times_path}")
            cluster_class = cc
            f_arr = _read_hdf5_var(hf, "forced")
            forced = f_arr.ravel() if f_arr is not None else np.zeros(len(cluster_class), dtype=np.int32)
            inspk = _read_hdf5_var(hf, "inspk")
            t_arr = _read_hdf5_var(hf, "Temp")
            temp_arr = t_arr.ravel() if t_arr is not None else np.zeros(0, dtype=np.float64)
            par_obj = None

    classes = np.rint(cluster_class[:, 0]).astype(np.int32) if len(cluster_class) > 0 else np.zeros(0, dtype=np.int32)
    times_ms = np.asarray(cluster_class[:, 1], dtype=np.float64) if len(cluster_class) > 0 else np.zeros(0, dtype=np.float64)
    n_forced = int(np.sum(forced != 0))
    n_wavelet_inputs = int(inspk.shape[1]) if (inspk is not None and inspk.ndim == 2) else 0

    mintemp_val = 0.0
    tempstep_val = 0.01
    if par_obj is not None and getattr(par_obj, "dtype", None) is not None and par_obj.dtype.names:
        try:
            if "mintemp" in par_obj.dtype.names:
                mintemp_val = float(np.asarray(par_obj["mintemp"][0, 0]).item())
            if "tempstep" in par_obj.dtype.names:
                tempstep_val = float(np.asarray(par_obj["tempstep"][0, 0]).item())
        except Exception:
            pass

    temperatures = [round(mintemp_val + float(t_idx) * tempstep_val, 4) for t_idx in temp_arr]

    return {
        "classes": classes,
        "times_ms": times_ms,
        "n_forced": n_forced,
        "n_wavelet_inputs": n_wavelet_inputs,
        "spc_temperatures": temperatures,
    }


def assign_remaining_waveclus_center_templates(
    wf_4ch: np.ndarray,
    active_inds: np.ndarray | None,
    sampled_rel_inds: np.ndarray,
    sampled_classes: np.ndarray,
    template_sdnum: float = 3.0,
    chunk_size: int = 50000,
) -> np.ndarray:
    """Assign unsampled spikes when `N_active > max_matlab_spikes` using the exact official
    `wave_clus/Batch_files/Force_files/build_templates.m` + `nearest_neighbor.m` (`template_type='center'`) rule.

    1) Keeps exact official MATLAB `Do_clustering` labels on all `sampled_rel_inds`.
    2) Builds `center[k] = mean(f_in_k)` and `sd[k] = sqrt(sum(var(f_in_k, ddof=0)))`
       in concatenated wire-major waveform space (`n_pts * 4`).
    3) Assigns unsampled spikes to the nearest center with Euclidean distance `< template_sdnum * sd[k]`,
       otherwise `0` (noise / unassigned).
    """
    n_active = len(active_inds) if active_inds is not None else wf_4ch.shape[0]
    labels_active = np.zeros(n_active, dtype=np.int32)
    labels_active[sampled_rel_inds] = sampled_classes

    unique_k = sorted(int(k) for k in np.unique(sampled_classes) if k > 0)
    if not unique_k:
        return labels_active

    n_pts, n_w = wf_4ch.shape[1], wf_4ch.shape[2]
    dim = n_pts * n_w
    num_k = len(unique_k)
    centers = np.zeros((num_k, dim), dtype=np.float64)
    sd_vals = np.zeros(num_k, dtype=np.float64)

    for k_i, k_id in enumerate(unique_k):
        mask_k = sampled_classes == k_id
        rel_k = sampled_rel_inds[mask_k]
        abs_k = rel_k if active_inds is None else active_inds[rel_k]
        n_k = len(abs_k)
        # Pass 1: exact mean across sampled waveforms of cluster k
        sum_vec = np.zeros(dim, dtype=np.float64)
        for s in range(0, n_k, chunk_size):
            e = min(s + chunk_size, n_k)
            flat = flatten_tetrode_wire_major(wf_4ch[abs_k[s:e]]).astype(np.float64)
            sum_vec += np.sum(flat, axis=0)
        mean_k = sum_vec / max(1, n_k)
        centers[k_i] = mean_k

        # Pass 2: sum of population variances (ddof=0 matches `var(fi, 1)` in build_templates.m)
        sq_sum = 0.0
        for s in range(0, n_k, chunk_size):
            e = min(s + chunk_size, n_k)
            flat = flatten_tetrode_wire_major(wf_4ch[abs_k[s:e]]).astype(np.float64)
            diff = flat - mean_k[None, :]
            sq_sum += float(np.sum(diff * diff))
        sd_vals[k_i] = float(np.sqrt(sq_sum / max(1, n_k)))

    centers_f32 = centers.astype(np.float32)
    max_dists_f32 = (float(template_sdnum) * sd_vals).astype(np.float32)
    k_ids_arr = np.array(unique_k, dtype=np.int32)

    unsampled_mask = np.ones(n_active, dtype=bool)
    unsampled_mask[sampled_rel_inds] = False
    unsampled_rel = np.nonzero(unsampled_mask)[0]
    n_rem = len(unsampled_rel)

    for s in range(0, n_rem, chunk_size):
        e = min(s + chunk_size, n_rem)
        rel_chunk = unsampled_rel[s:e]
        abs_chunk = rel_chunk if active_inds is None else active_inds[rel_chunk]
        X_chunk = flatten_tetrode_wire_major(wf_4ch[abs_chunk])
        c_len = len(X_chunk)

        dists = np.empty((c_len, num_k), dtype=np.float32)
        for k_i in range(num_k):
            diff = X_chunk - centers_f32[k_i]
            dists[:, k_i] = np.sqrt(np.sum(diff * diff, axis=1))

        valid = dists < max_dists_f32[None, :]
        has_valid = np.any(valid, axis=1)
        dists_masked = np.where(valid, dists, np.float32(np.inf))
        best_idx = np.argmin(dists_masked, axis=1)
        assigned = np.zeros(c_len, dtype=np.int32)
        assigned[has_valid] = k_ids_arr[best_idx[has_valid]]
        labels_active[rel_chunk] = assigned

    return labels_active


# ---------------------------------------------------------------------------
# Main 3-Stage Pipeline Execution & Transaction Staging
# ---------------------------------------------------------------------------

def sort_tetrode_spikes_waveclus3(
    plx_path: str | Path,
    output_dir: str | Path,
    n_channels: int = 64,
    tetrodes_spec: str | None = None,
    probe_pitch: float = 25.0,
    tolerance_samples: int = 6,
    subtract_baseline: bool = True,
    apply_car: bool = False,
    car_operator: str = "median",
    detect_threshold_sigma: float = 0.0,
    min_amplitude_uv: float | None = None,
    detect_sign: int = -1,
    npca_per_channel: int = 3,
    waveform_samples_per_cluster: int = 500,
    all_waveforms: bool = False,
    save_full_waveforms: bool = False,
    apply_auto_groups: bool = True,
    recording_duration_sec: float | None = None,
    max_threads: int | None = None,
    random_seed: int = 42,
    waveclus_path: str | Path | None = None,
    matlab_exe: str | Path | None = None,
    matlab_workers: int = 1,
    legacy_matlab_cli: bool = False,
    features: str = "wav",
    scales: int = 4,
    min_inputs: int = 10,
    max_inputs: float = 0.75,
    mintemp: float = 0.00,
    maxtemp: float = 0.251,
    tempstep: float = 0.01,
    sw_cycles: int = 100,
    k_near_neighb: int = 11,
    min_clus: int = 20,
    c_ov: float = 0.7,
    elbow_min: float = 0.4,
    max_spk: int = 40000,
    template_sdnum: float = 3.0,
    template_type: str = "center",
    force_feature: str = "spk",
    force_auto: bool = True,
    max_matlab_spikes: int = 500000,
    make_waveclus_plots: bool = True,
    save_waveclus_outputs: bool = True,
) -> Path:
    """Run official Wave_clus 3.0 + Superparamagnetic Clustering (SPC) on Plexon tetrode snippets."""
    if max_threads is not None and max_threads > 0:
        val = str(max_threads)
        os.environ["OMP_NUM_THREADS"] = val
        os.environ["OPENBLAS_NUM_THREADS"] = val
        os.environ["MKL_NUM_THREADS"] = val
        os.environ["NUMEXPR_NUM_THREADS"] = val
        try:
            import threadpoolctl
            threadpoolctl.threadpool_limits(limits=max_threads)
        except Exception:
            pass

    if n_channels % 4 != 0:
        raise ValueError(f"n_channels ({n_channels}) must be an exact multiple of 4 for tetrode processing.")
    n_tetrodes = n_channels // 4
    selected_tetrodes = parse_tetrode_selection(tetrodes_spec, n_tetrodes)

    plx_path = Path(plx_path).resolve()
    target_output_dir = Path(output_dir).resolve()
    if not plx_path.exists():
        raise FileNotFoundError(f"PLX file not found: {plx_path}")

    # Step 0 Pre-flight BEFORE slow PLX parse!
    resolved_wc_path, wc_version = resolve_waveclus_path(waveclus_path)
    resolved_matlab_exe = resolve_matlab_executable(matlab_exe)
    plx_info = read_plx_binary_header_info(plx_path)

    target_output_dir.mkdir(parents=True, exist_ok=True)
    log_file_path = target_output_dir.parent / f"{target_output_dir.name}_waveclus3_sorting.log"
    setup_pipeline_logging(log_file=log_file_path)
    logger.info(f"Initialized persistent session log file: {log_file_path}")

    try:
        usage = shutil.disk_usage(target_output_dir.parent)
        free_gb = usage.free / (1024**3)
        total_gb = usage.total / (1024**3)
        drive_name = target_output_dir.drive if hasattr(target_output_dir, "drive") and target_output_dir.drive else str(target_output_dir.parent)
        logger.info(f"  Target volume free space    : {free_gb:.1f} GB free / {total_gb:.1f} GB total ({drive_name})")
        if free_gb < 10.0:
            logger.warning(f"  LOW DISK SPACE WARNING: Only {free_gb:.1f} GB free on target drive.")
    except Exception:
        pass

    staging_dir = target_output_dir.parent / f".{target_output_dir.name}_wc3_staging_{int(time.time())}_{os.getpid()}"
    staging_dir.mkdir(parents=True, exist_ok=True)

    wc_params = {
        "features": features,
        "scales": int(scales),
        "min_inputs": int(min_inputs),
        "max_inputs": float(max_inputs),
        "mintemp": float(mintemp),
        "maxtemp": float(maxtemp),
        "tempstep": float(tempstep),
        "SWCycles": int(sw_cycles),
        "KNearNeighb": int(k_near_neighb),
        "min_clus": int(min_clus),
        "max_clus": 200,
        "c_ov": float(c_ov),
        "elbow_min": float(elbow_min),
        "max_spk": int(max_spk),
        "permut": "y",
        "match": "y",
        "template_sdnum": float(template_sdnum),
        "template_type": template_type,
        "force_feature": force_feature,
        "force_auto": bool(force_auto),
        "randomseed": int(random_seed),
        "print2file": True,
        "plot_feature_stats": False,
        "max_spikes_plot": 1000,
        "temp_plot": "log",
    }

    try:
        return _execute_waveclus3_pipeline(
            plx_path=plx_path,
            target_output_dir=target_output_dir,
            staging_dir=staging_dir,
            plx_info=plx_info,
            waveclus_path=resolved_wc_path,
            wc_version=wc_version,
            matlab_exe=resolved_matlab_exe,
            matlab_workers=max(1, int(matlab_workers)),
            legacy_matlab_cli=legacy_matlab_cli,
            wc_params=wc_params,
            make_waveclus_plots=make_waveclus_plots,
            save_waveclus_outputs=save_waveclus_outputs,
            n_channels=n_channels,
            selected_tetrodes=selected_tetrodes,
            probe_pitch=probe_pitch,
            tolerance_samples=tolerance_samples,
            subtract_baseline=subtract_baseline,
            apply_car=apply_car,
            car_operator=car_operator,
            detect_threshold_sigma=detect_threshold_sigma,
            min_amplitude_uv=min_amplitude_uv,
            detect_sign=detect_sign,
            npca_per_channel=npca_per_channel,
            waveform_samples_per_cluster=waveform_samples_per_cluster,
            all_waveforms=all_waveforms,
            save_full_waveforms=save_full_waveforms,
            apply_auto_groups=apply_auto_groups,
            user_recording_duration_sec=recording_duration_sec,
            max_matlab_spikes=max(1000, int(max_matlab_spikes)),
            random_seed=random_seed,
        )
    except Exception as e:
        if staging_dir.exists():
            shutil.rmtree(staging_dir, ignore_errors=True)
        logger.error(f"Pipeline execution aborted: {e}. Existing output directory was preserved.")
        raise


def _read_tetrode_from_plx(
    reader: Any,
    t_idx: int,
    n_tetrodes: int,
    chan_to_spike_idx: dict[int, int],
    plx_version: int,
    num_points_wave: int,
    num_points_pre_thr: int,
    sampling_rate: float,
    tolerance_samples: int,
    subtract_baseline: bool,
    apply_car: bool,
    car_operator: str,
    temp_buffer_dir: Path,
) -> tuple[np.ndarray, np.memmap] | None:
    """Read and reconstruct unified 4-wire tetrode waveforms into a disk-backed `.npy` memmap."""
    tetrode_num = t_idx + 1
    phys_chans = [4 * t_idx + 1 + w for w in range(4)]
    available_wires = [ch for ch in phys_chans if ch in chan_to_spike_idx]
    if len(available_wires) < 4:
        logger.info(
            f"    Tetrode {tetrode_num:2d}/{n_tetrodes} (phys channels {phys_chans}): "
            f"Incomplete channel group ({len(available_wires)}/4 wires present). Skipping."
        )
        return None

    wire_spike_indices = [chan_to_spike_idx[ch] for ch in phys_chans]
    wire_spike_counts = [reader.spike_count(0, 0, idx) for idx in wire_spike_indices]
    if max(wire_spike_counts) == 0:
        logger.info(f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: Silent (0 spikes across all 4 wires).")
        return None

    raw_timestamps = [reader.get_spike_timestamps(0, 0, idx).astype(np.int64) for idx in wire_spike_indices]
    for w in range(4):
        ts = raw_timestamps[w]
        if len(ts) > 1:
            diffs = np.diff(ts)
            if not np.all(diffs >= 0):
                raise ValueError(f"Tetrode {tetrode_num}, Wire {w}: Timestamps are not monotonically non-decreasing!")

    counts_str = ", ".join(f"Wire {w}: {len(raw_timestamps[w]):,}" for w in range(4))
    is_fully_synchronized = (
        len(raw_timestamps[0]) == len(raw_timestamps[1]) == len(raw_timestamps[2]) == len(raw_timestamps[3])
        and np.array_equal(raw_timestamps[0], raw_timestamps[1])
        and np.array_equal(raw_timestamps[0], raw_timestamps[2])
        and np.array_equal(raw_timestamps[0], raw_timestamps[3])
    )

    idx_wire_matrix = None
    if is_fully_synchronized:
        t_timestamps = raw_timestamps[0].copy()
        if len(t_timestamps) > 1 and not np.all(np.diff(t_timestamps) > 0):
            n_dups = int(np.sum(np.diff(t_timestamps) == 0))
            logger.warning(f"    Tetrode {tetrode_num:2d}: Resolved {n_dups} duplicate timestamp tick(s) in synced stream.")
            for i in range(1, len(t_timestamps)):
                if t_timestamps[i] <= t_timestamps[i - 1]:
                    t_timestamps[i] = t_timestamps[i - 1] + 1
        N_spk = len(t_timestamps)
        logger.info(f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: 100% hardware synchronized ({counts_str}).")
    else:
        for w in range(4):
            if len(raw_timestamps[w]) != len(np.unique(raw_timestamps[w])):
                ts_w = np.copy(raw_timestamps[w])
                for i in range(1, len(ts_w)):
                    if ts_w[i] <= ts_w[i - 1]:
                        ts_w[i] = ts_w[i - 1] + 1
                raw_timestamps[w] = ts_w
        total_raw = sum(len(ts) for ts in raw_timestamps)
        t_timestamps, idx_wire_matrix = match_and_merge_tetrode_spikes_windowed(
            raw_timestamps, tolerance_samples=tolerance_samples
        )
        N_spk = len(t_timestamps)
        tol_ms = (tolerance_samples / sampling_rate) * 1000.0
        logger.info(
            f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: Plan A Windowed Union ({tolerance_samples} ticks / ~{tol_ms:.2f} ms) -> "
            f"{N_spk:,} events from {total_raw:,} wire snippets."
        )
        if N_spk == 0:
            return None

    wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
    t_waveforms_4ch = np.lib.format.open_memmap(
        wf_path, mode="w+", dtype=np.float32, shape=(N_spk, num_points_wave, 4)
    )
    wire_gains_uv = [get_channel_gain_to_uv(reader, idx, plx_version) for idx in wire_spike_indices]
    pre_pts = min(num_points_pre_thr, 16)

    ensure_reader_memmap(reader)
    for w in range(4):
        wire_raw = reader.get_spike_raw_waveforms(0, 0, wire_spike_indices[w]).squeeze(axis=1)
        if wire_raw.shape[1] != num_points_wave:
            raise ValueError(
                f"Tetrode {tetrode_num}, Wire {w}: Waveform length ({wire_raw.shape[1]}) != PLX header ({num_points_wave})!"
            )
        gain_w = wire_gains_uv[w]
        if is_fully_synchronized or idx_wire_matrix is None:
            for c_s in range(0, N_spk, 50000):
                c_e = min(c_s + 50000, N_spk)
                chunk_uV = wire_raw[c_s:c_e].astype(np.float32) * gain_w
                if subtract_baseline and pre_pts > 0:
                    chunk_uV -= np.mean(chunk_uV[:, :pre_pts], axis=1, keepdims=True)
                t_waveforms_4ch[c_s:c_e, :, w] = chunk_uV
        else:
            w_active = idx_wire_matrix[:, w] != -1
            active_dest = np.nonzero(w_active)[0]
            active_src = idx_wire_matrix[w_active, w]
            n_act = len(active_dest)
            for c_s in range(0, n_act, 50000):
                c_e = min(c_s + 50000, n_act)
                chunk_uV = wire_raw[active_src[c_s:c_e]].astype(np.float32) * gain_w
                if subtract_baseline and pre_pts > 0:
                    chunk_uV -= np.mean(chunk_uV[:, :pre_pts], axis=1, keepdims=True)
                t_waveforms_4ch[active_dest[c_s:c_e], :, w] = chunk_uV
        del wire_raw

    t_waveforms_4ch.flush()
    release_reader_memmap(reader)

    if apply_car:
        logger.info(f"    Tetrode {tetrode_num:2d}: Applying official SpikeInterface {car_operator.upper()} across 4 wires...")
        apply_spikeinterface_car_to_snippets(t_waveforms_4ch, sampling_rate=sampling_rate, operator=car_operator)
        t_waveforms_4ch.flush()

    return t_timestamps, t_waveforms_4ch


def _compute_active_gate_indices(
    t_waveforms_4ch: np.ndarray,
    N_spk: int,
    num_points_pre_thr: int,
    detect_threshold_sigma: float,
    min_amplitude_uv: float | None,
    detect_sign: int,
    tetrode_num: int,
) -> np.ndarray | None:
    """Compute supra-threshold event indices (None if all events retained)."""
    use_p2p = min_amplitude_uv is not None and min_amplitude_uv > 0
    if not use_p2p and detect_threshold_sigma <= 0:
        return None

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
        mad_sigma = compute_mad_noise_sigma(np.concatenate(est_chunks, axis=0).reshape(-1))
        del est_chunks
        thr_uv = float(detect_threshold_sigma * mad_sigma)
        gate_mode = "directional peak (MAD baseline)"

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
        f"    Tetrode {tetrode_num:2d}: {gate_mode} gate (>= {thr_uv:.1f} uV): "
        f"{n_active:,}/{N_spk:,} supra-threshold spikes ({N_spk - n_active:,} noise -> Cluster 0)."
    )
    if n_active == N_spk:
        return None
    return np.nonzero(active_mask)[0].astype(np.int64)


def _execute_waveclus3_pipeline(
    plx_path: Path,
    target_output_dir: Path,
    staging_dir: Path,
    plx_info: dict[str, int],
    waveclus_path: Path,
    wc_version: str,
    matlab_exe: Path,
    matlab_workers: int,
    legacy_matlab_cli: bool,
    wc_params: dict[str, Any],
    make_waveclus_plots: bool,
    save_waveclus_outputs: bool,
    n_channels: int,
    selected_tetrodes: set[int],
    probe_pitch: float,
    tolerance_samples: int,
    subtract_baseline: bool,
    apply_car: bool,
    car_operator: str,
    detect_threshold_sigma: float,
    min_amplitude_uv: float | None,
    detect_sign: int,
    npca_per_channel: int,
    waveform_samples_per_cluster: int,
    all_waveforms: bool,
    save_full_waveforms: bool,
    apply_auto_groups: bool,
    user_recording_duration_sec: float | None,
    max_matlab_spikes: int,
    random_seed: int,
) -> Path:
    """Internal 3-stage pipeline writing to staging_dir with Phylib verification and atomic publishing."""
    import neo.rawio

    rng_sub = np.random.default_rng(random_seed)
    t_start = time.time()

    plx_version = plx_info["version"]
    num_points_wave = plx_info["n_pts_wave"]
    num_points_pre_thr = plx_info["n_pre_thr"]

    logger.info("  Step 1: Reading PLX binary header and spike channels (neo.rawio)...")
    reader = neo.rawio.PlexonRawIO(filename=str(plx_path))
    reader.parse_header()
    release_reader_memmap(reader)
    trim_process_memory()

    sampling_rate = float(reader._global_ssampling_rate)
    total_spike_entries = reader.spike_channels_count()
    waveform_freq = float(reader.header["spike_channels"][0]["wf_sampling_rate"])
    clock_ratio = sampling_rate / waveform_freq

    if abs(sampling_rate - float(plx_info["ad_freq"])) >= 1.0:
        raise ValueError(
            f"Sampling rate discrepancy: Neo ({sampling_rate} Hz) != PLX Header ({plx_info['ad_freq']} Hz)."
        )

    rec_duration_sec, duration_source = determine_recording_duration(
        reader, user_duration_sec=user_recording_duration_sec
    )
    dur_msg = (
        f"{rec_duration_sec:.2f} s ({duration_source})"
        if (rec_duration_sec is not None and rec_duration_sec > 0)
        else "Unavailable (firing rate will be exported as NaN)"
    )

    n_tetrodes = n_channels // 4
    export_all_waveforms = bool(all_waveforms or waveform_samples_per_cluster is None or waveform_samples_per_cluster <= 0)
    wf_cloud_str = "100% ALL recorded waveforms" if export_all_waveforms else f"{waveform_samples_per_cluster} snippets / unit"

    logger.info("=" * 74)
    logger.info("  OFFICIAL WAVE_CLUS 3.0 + SUPERPARAMAGNETIC CLUSTERING (SPC) PIPELINE")
    logger.info("  Reference: Chaure, Rey & Quian Quiroga (2018), DOI: 10.1152/jn.00339.2018")
    logger.info("=" * 74)
    logger.info(f"  Input PLX file              : {plx_path}")
    logger.info(f"  Target output directory     : {target_output_dir}")
    logger.info(f"  Official Wave_clus path     : {waveclus_path} (v{wc_version})")
    logger.info(f"  MATLAB executable           : {matlab_exe} (workers: {matlab_workers})")
    logger.info(f"  PLX Binary / Snippet        : v{plx_version}, {num_points_wave} pts (pre: {num_points_pre_thr}), {sampling_rate:,.1f} Hz")
    logger.info(f"  Recording session duration  : {dur_msg}")
    logger.info(f"  Total physical channels     : {n_channels} ({n_tetrodes} tetrodes, selected: {sorted(selected_tetrodes)})")
    logger.info(f"  Wave_clus features / scales : {wc_params['features']} (scales={wc_params['scales']}, min_in={wc_params['min_inputs']}, max_in={wc_params['max_inputs']})")
    logger.info(f"  SPC temperature schedule    : [{wc_params['mintemp']}, {wc_params['maxtemp']}] step {wc_params['tempstep']}, SW={wc_params['SWCycles']}, KNN={wc_params['KNearNeighb']}, min_clus={wc_params['min_clus']}")
    logger.info(f"  Template matching (Step 2)  : max_spk={wc_params['max_spk']:,}, force={wc_params['force_auto']} ({wc_params['template_type']}, sd={wc_params['template_sdnum']}), MATLAB cap={max_matlab_spikes:,}")
    logger.info(f"  Amplitude pre-gate          : {detect_threshold_sigma} sigma (explicit uV: {min_amplitude_uv}, sign: {detect_sign})")
    logger.info(f"  4-wire intra-tetrode CAR/CMR: {'Enabled (' + car_operator.upper() + ')' if apply_car else 'Disabled (default; online CAR/CAR2 already applied)'}")
    logger.info(f"  Pre-trigger baseline zeroing: {'Enabled' if subtract_baseline else 'Disabled'}")
    logger.info(f"  Phy waveform cloud export   : {wf_cloud_str}")

    if total_spike_entries == 0:
        raise ValueError("No spike waveform channels (Type 1 data blocks) found in file.")

    chan_to_spike_idx: dict[int, int] = {}
    for spike_idx, (ch_id, u_id) in enumerate(reader.internal_unit_ids):
        if u_id == 0 and ch_id not in chan_to_spike_idx:
            chan_to_spike_idx[ch_id] = spike_idx

    temp_buffer_dir = staging_dir / "_temp_tetrode_buffers"
    temp_buffer_dir.mkdir(parents=True, exist_ok=True)
    wc_work_root = staging_dir / "_waveclus_work"
    wc_work_root.mkdir(parents=True, exist_ok=True)

    # --- Stage 1: Extract & Stage All Selected Tetrodes into Buffers + MAT inputs ---
    logger.info("  Step 2: Extracting tetrode snippets and preparing Wave_clus 3.0 MATLAB inputs...")
    tetrode_records: list[dict[str, Any]] = []

    for t_idx in range(n_tetrodes):
        tetrode_num = t_idx + 1
        if tetrode_num not in selected_tetrodes:
            continue

        extracted = _read_tetrode_from_plx(
            reader=reader,
            t_idx=t_idx,
            n_tetrodes=n_tetrodes,
            chan_to_spike_idx=chan_to_spike_idx,
            plx_version=plx_version,
            num_points_wave=num_points_wave,
            num_points_pre_thr=num_points_pre_thr,
            sampling_rate=sampling_rate,
            tolerance_samples=tolerance_samples,
            subtract_baseline=subtract_baseline,
            apply_car=apply_car,
            car_operator=car_operator,
            temp_buffer_dir=temp_buffer_dir,
        )
        if extracted is None:
            continue

        t_timestamps, t_waveforms_4ch = extracted
        N_spk = len(t_timestamps)
        np.maximum(t_timestamps, 0, out=t_timestamps)
        np.save(temp_buffer_dir / f"tetrode_{t_idx:02d}_ts.npy", t_timestamps)

        active_inds = _compute_active_gate_indices(
            t_waveforms_4ch=t_waveforms_4ch,
            N_spk=N_spk,
            num_points_pre_thr=num_points_pre_thr,
            detect_threshold_sigma=detect_threshold_sigma,
            min_amplitude_uv=min_amplitude_uv,
            detect_sign=detect_sign,
            tetrode_num=tetrode_num,
        )
        active_inds_path: Path | None = None
        if active_inds is not None:
            active_inds_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_active_inds.npy"
            np.save(active_inds_path, active_inds)

        n_active = len(active_inds) if active_inds is not None else N_spk
        matlab_rel_path: Path | None = None
        needs_matlab = n_active >= 16  # official min_spikes4SPC in Do_clustering.m line 50

        if not needs_matlab:
            logger.info(
                f"    Tetrode {tetrode_num:2d}: {n_active} supra-threshold spike(s) (< 16 min_spikes4SPC); assigning to Noise (Cluster 0)."
            )
            mat_source_path = None
        else:
            # Build uniform strided index into active set if exceeding MATLAB v5 cap
            if n_active > max_matlab_spikes:
                rel_inds = (np.arange(0, max_matlab_spikes, dtype=np.int64) * n_active) // max_matlab_spikes
                matlab_abs_inds = rel_inds if active_inds is None else active_inds[rel_inds]
                matlab_rel_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_matlab_rel.npy"
                np.save(matlab_rel_path, rel_inds)
                logger.info(
                    f"    Tetrode {tetrode_num:2d}: Active count ({n_active:,}) > --max-matlab-spikes ({max_matlab_spikes:,}). "
                    f"Sending {len(rel_inds):,} uniform spikes to official MATLAB Wave_clus 3.0 + remaining center-template assignment."
                )
            else:
                matlab_abs_inds = active_inds

            mat_source_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_spikes.mat"
            n_written = write_waveclus_spikes_mat(
                mat_path=mat_source_path,
                wf_4ch=t_waveforms_4ch,
                timestamps=t_timestamps,
                sampling_rate=waveform_freq,
                n_pre_thr=num_points_pre_thr,
                n_pts_wave=num_points_wave,
                selected_inds=matlab_abs_inds,
                detect_sign=detect_sign,
            )
            logger.info(
                f"    Tetrode {tetrode_num:2d}: Prepared `{mat_source_path.name}` ({n_written:,} spikes, {mat_source_path.stat().st_size / 1e6:.1f} MB)."
            )

        close_memmap_array(t_waveforms_4ch)
        del t_waveforms_4ch, t_timestamps, active_inds
        tetrode_records.append(
            {
                "t_idx": t_idx,
                "tetrode_num": tetrode_num,
                "N_spk": N_spk,
                "n_active": n_active,
                "needs_matlab": needs_matlab,
                "mat_source_path": mat_source_path,
                "active_inds_path": active_inds_path,
                "matlab_rel_path": matlab_rel_path,
                "worker_dir": None,
            }
        )
        trim_process_memory()

    # Release Neo PLX reader cleanly before spawning MATLAB subprocesses
    del reader
    trim_process_memory()

    if not tetrode_records:
        raise ValueError("No active spike events found across any selected tetrode.")

    # --- Stage 2: Load-Balanced Parallel Execution in Official MATLAB Wave_clus 3.0 ---
    active_recs = [r for r in tetrode_records if r["needs_matlab"]]
    if active_recs:
        n_workers_eff = min(matlab_workers, len(active_recs))
        worker_dirs = [wc_work_root / f"worker_{w:02d}" for w in range(1, n_workers_eff + 1)]
        worker_file_lists: list[list[str]] = [[] for _ in range(n_workers_eff)]

        # Sort largest spike counts first and round-robin assign across workers for load balance
        for rank, rec in enumerate(sorted(active_recs, key=lambda x: x["n_active"], reverse=True)):
            w_slot = rank % n_workers_eff
            w_dir = worker_dirs[w_slot]
            w_dir.mkdir(parents=True, exist_ok=True)
            src_mat: Path = rec["mat_source_path"]
            dst_mat = w_dir / src_mat.name
            shutil.move(str(src_mat), str(dst_mat))
            rec["worker_dir"] = w_dir
            worker_file_lists[w_slot].append(dst_mat.name)

        worker_batches = [(d, fnames) for d, fnames in zip(worker_dirs, worker_file_lists) if fnames]
        run_waveclus3_matlab_workers(
            worker_batches=worker_batches,
            waveclus_path=waveclus_path,
            matlab_exe=matlab_exe,
            wc_params=wc_params,
            make_plots=make_waveclus_plots,
            legacy_matlab_cli=legacy_matlab_cli,
            log=logger,
        )

    # Archive official Wave_clus native outputs before cleanup
    wc_native_archive = staging_dir / "waveclus_native_outputs"
    if save_waveclus_outputs:
        wc_native_archive.mkdir(parents=True, exist_ok=True)
        for w_dir in sorted(wc_work_root.glob("worker_*")):
            for pat in ("spc_log.txt", "cluster_results.txt"):
                p = w_dir / pat
                if p.is_file():
                    shutil.copy2(str(p), str(wc_native_archive / f"{w_dir.name}_{pat}"))

    # --- Stage 3: Integrate Cluster Labels, Quality Metrics & Export Phy / SpikeInterface ---
    logger.info("  Step 4: Integrating Wave_clus 3.0 + SPC labels, quality metrics & Phy exports...")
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
    waveclus_tetrode_telemetry: dict[str, Any] = {}

    global_cluster_counter = 1
    global_event_counter = 0
    refractory_period_samples = int(0.0015 * sampling_rate)

    for rec in tetrode_records:
        t_idx = rec["t_idx"]
        tetrode_num = rec["tetrode_num"]
        N_spk = rec["N_spk"]
        phy_chans = [4 * t_idx + w for w in range(4)]

        t_timestamps = np.load(temp_buffer_dir / f"tetrode_{t_idx:02d}_ts.npy")
        wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
        t_waveforms_4ch = np.load(wf_path, mmap_mode="r")
        active_inds = np.load(rec["active_inds_path"]) if rec["active_inds_path"] is not None else None

        if not rec["needs_matlab"]:
            labels = np.zeros(N_spk, dtype=np.int32)
            wc_info = {"n_forced": 0, "n_wavelet_inputs": 0, "spc_temperatures": []}
        else:
            w_dir = rec["worker_dir"]
            stem = f"tetrode_{t_idx:02d}"
            times_mat = w_dir / f"times_{stem}.mat"
            if not times_mat.is_file():
                raise FileNotFoundError(
                    f"Expected Wave_clus output file missing: {times_mat}. Check worker logs for MATLAB/SPC errors."
                )

            wc_info = load_waveclus_times_mat(times_mat)
            sampled_classes = wc_info["classes"]

            if save_waveclus_outputs:
                for p in w_dir.glob(f"*{stem}*"):
                    if not p.name.endswith("_spikes.mat"):
                        shutil.copy2(str(p), str(wc_native_archive / p.name))

            if rec["matlab_rel_path"] is not None:
                matlab_rel = np.load(rec["matlab_rel_path"])
                active_labels = assign_remaining_waveclus_center_templates(
                    wf_4ch=t_waveforms_4ch,
                    active_inds=active_inds,
                    sampled_rel_inds=matlab_rel,
                    sampled_classes=sampled_classes,
                    template_sdnum=float(wc_params["template_sdnum"]),
                )
            else:
                active_labels = sampled_classes

            if active_inds is not None:
                labels = np.zeros(N_spk, dtype=np.int32)
                labels[active_inds] = active_labels
            else:
                labels = active_labels

        waveclus_tetrode_telemetry[f"tetrode_{tetrode_num:02d}"] = {
            "total_events": N_spk,
            "supra_threshold_events": rec["n_active"],
            "n_wavelet_features_selected": wc_info["n_wavelet_inputs"],
            "spc_temperatures": wc_info["spc_temperatures"],
            "n_forced_template_matched": wc_info["n_forced"],
            "n_spc_clusters": int(len([c for c in np.unique(labels) if c > 0])),
        }

        # Fixed (N_spk, npca_per_channel, 4) per-wire PCA features for Phy FeatureView
        feat_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_feat.npy"
        t_feat_3d = np.lib.format.open_memmap(
            feat_path, mode="w+", dtype=np.float32, shape=(N_spk, npca_per_channel, 4)
        )
        for w in range(4):
            w_feat = compute_per_wire_pca_official(t_waveforms_4ch[:, :, w], npca=npca_per_channel)
            cols = min(w_feat.shape[1], npca_per_channel)
            t_feat_3d[:, :cols, w] = w_feat[:, :cols]
        close_memmap_array(t_feat_3d)
        del t_feat_3d

        tetrode_global_starts[t_idx] = global_event_counter
        global_event_counter += N_spk

        unique_local = np.unique(labels)
        local_to_global: dict[int, int] = {}
        sorted_unit_labels = [int(l) for l in unique_local if l > 0]
        for l_lbl in sorted_unit_labels:
            local_to_global[l_lbl] = global_cluster_counter
            global_cluster_counter += 1

        has_noise_cluster = 0 in unique_local
        if has_noise_cluster:
            noise_gid = global_cluster_counter
            local_to_global[0] = noise_gid
            global_cluster_counter += 1
            cluster_labels[noise_gid] = "noise"
            cluster_auto_qc[noise_gid] = "unassigned_noise"
            cluster_tetrodes[noise_gid] = tetrode_num
            cluster_primary_chans[noise_gid] = phy_chans[0]
            cluster_snrs[noise_gid] = 0.0
            cluster_isi_ratios[noise_gid] = 0.0
            cluster_p2p_uvs[noise_gid] = 0.0

        max_local = int(np.max(labels)) if len(labels) > 0 else 0
        lut_local = np.zeros(max_local + 1, dtype=np.int32)
        for k_loc, k_glob in local_to_global.items():
            if k_loc <= max_local:
                lut_local[k_loc] = k_glob
        t_global_clusters = lut_local[labels]

        noise_cnt = int(np.sum(labels == 0))
        noise_msg = f" + 1 noise cluster ({noise_cnt:,} spikes)" if has_noise_cluster else ""
        logger.info(
            f"    Tetrode {tetrode_num:2d}/{n_tetrodes}: Wave_clus 3.0 SPC ({wc_info['n_wavelet_inputs']} wav features) -> "
            f"{len(sorted_unit_labels)} unit(s){noise_msg}"
        )

        t_primary_channels = np.zeros(N_spk, dtype=np.int32)
        t_amplitudes_scaling = np.ones(N_spk, dtype=np.float32)
        t_amplitudes_uv = np.zeros(N_spk, dtype=np.float32)
        t_sub_local_indices: list[np.ndarray] = []

        for l_lbl, g_lbl in local_to_global.items():
            mask = t_global_clusters == g_lbl
            u_times = t_timestamps[mask]
            n_u = len(u_times)
            if n_u == 0:
                continue
            u_local_indices = np.nonzero(mask)[0]

            mean_template_4ch = np.zeros((num_points_wave, 4), dtype=np.float32)
            unit_noise_std_wires = np.zeros(4, dtype=np.float32)
            for w in range(4):
                sum_w = np.zeros(num_points_wave, dtype=np.float64)
                for c_s in range(0, n_u, 50000):
                    c_inds = u_local_indices[c_s : c_s + 50000]
                    sum_w += np.sum(t_waveforms_4ch[c_inds, :, w], axis=0, dtype=np.float64)
                mean_w = (sum_w / n_u).astype(np.float32)
                mean_template_4ch[:, w] = mean_w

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

            p2p_wires = np.ptp(mean_template_4ch, axis=0)
            best_wire_idx = int(np.argmax(p2p_wires))
            primary_ch = phy_chans[best_wire_idx]
            cluster_primary_chans[g_lbl] = primary_ch
            t_primary_channels[mask] = primary_ch

            denom_p2p = max(float(p2p_wires[best_wire_idx]), 1e-4)
            for c_s in range(0, n_u, 50000):
                c_inds = u_local_indices[c_s : c_s + 50000]
                u_p2p = np.ptp(t_waveforms_4ch[c_inds, :, best_wire_idx], axis=1)
                t_amplitudes_uv[c_inds] = u_p2p
                t_amplitudes_scaling[c_inds] = (u_p2p / denom_p2p).astype(np.float32)

            if not export_all_waveforms:
                k_sub = min(waveform_samples_per_cluster, n_u)
                if k_sub > 0:
                    sub_sel = u_local_indices if k_sub == n_u else rng_sub.choice(u_local_indices, size=k_sub, replace=False)
                    t_sub_local_indices.append(sub_sel)

            if l_lbl == 0:
                continue

            if len(u_times) > 1:
                u_sorted = np.sort(u_times)
                isis = np.diff(u_sorted)
                violation_ratio = float(np.sum(isis < refractory_period_samples) / (len(u_sorted) - 1))
            else:
                violation_ratio = 0.0

            p2p_val = float(p2p_wires[best_wire_idx])
            snr = float(p2p_val / unit_noise_std_wires[best_wire_idx])
            cluster_snrs[g_lbl] = snr
            cluster_isi_ratios[g_lbl] = violation_ratio
            cluster_p2p_uvs[g_lbl] = p2p_val

            if violation_ratio < 0.015 and snr > 2.5 and len(u_times) >= 50:
                qc_group = "good"
            elif len(u_times) >= 20:
                qc_group = "mua"
            else:
                qc_group = "noise"

            cluster_auto_qc[g_lbl] = qc_group
            cluster_labels[g_lbl] = qc_group if apply_auto_groups else "unsorted"

        if not export_all_waveforms and t_sub_local_indices:
            tetrode_sub_inds = np.concatenate(t_sub_local_indices).astype(np.int64)
            np.save(temp_buffer_dir / f"tetrode_{t_idx:02d}_subwf.npy", t_waveforms_4ch[tetrode_sub_inds])
            np.save(temp_buffer_dir / f"tetrode_{t_idx:02d}_subsel.npy", tetrode_sub_inds)
            del tetrode_sub_inds

        all_spike_times_list.append(t_timestamps)
        all_spike_clusters_list.append(t_global_clusters)
        all_spike_channels_list.append(t_primary_channels)
        all_spike_amplitudes_scaling_list.append(t_amplitudes_scaling)
        all_spike_amplitudes_uv_list.append(t_amplitudes_uv)

        close_memmap_array(t_waveforms_4ch)
        del t_waveforms_4ch
        if not export_all_waveforms and not save_full_waveforms and wf_path.exists():
            wf_path.unlink()
        trim_process_memory()

    # Remove isolated Wave_clus temp workspace now that all results are archived & parsed
    if wc_work_root.exists():
        shutil.rmtree(wc_work_root, ignore_errors=True)

    # --- Step 5: Assemble Chronological Phy / SpikeInterface Exports ---
    logger.info("  Step 5: Assembling global dataset and exporting Phy + SpikeInterface artifacts...")
    spike_times = np.concatenate(all_spike_times_list)
    spike_clusters = np.concatenate(all_spike_clusters_list)
    spike_channels = np.concatenate(all_spike_channels_list)
    spike_amplitudes_scaling = np.concatenate(all_spike_amplitudes_scaling_list)
    spike_amplitudes_uv = np.concatenate(all_spike_amplitudes_uv_list)
    del all_spike_times_list, all_spike_clusters_list, all_spike_channels_list, all_spike_amplitudes_scaling_list, all_spike_amplitudes_uv_list

    N_total = len(spike_times)
    order = np.argsort(spike_times)
    spike_times = spike_times[order]
    spike_clusters = spike_clusters[order]
    spike_channels = spike_channels[order]
    spike_amplitudes_scaling = spike_amplitudes_scaling[order].astype(np.float32)
    spike_amplitudes_uv = spike_amplitudes_uv[order].astype(np.float32)

    if rec_duration_sec is not None and len(spike_times) > 0:
        max_spike_sec = float(spike_times[-1]) / sampling_rate
        if max_spike_sec > rec_duration_sec:
            rec_duration_sec = max_spike_sec

    orig_to_new_order = np.empty(N_total, dtype=np.int64)
    orig_to_new_order[order] = np.arange(N_total, dtype=np.int64)
    del order
    trim_process_memory()

    unique_units = np.unique(spike_clusters)
    n_unique_units = len(unique_units)
    cluster_id_to_idx = {int(cid): idx for idx, cid in enumerate(unique_units)}
    max_cid = int(np.max(unique_units)) if len(unique_units) > 0 else 0
    lut_phy = np.zeros(max_cid + 1, dtype=np.int32)
    for idx, cid in enumerate(unique_units):
        lut_phy[cid] = idx
    phy_spike_clusters = lut_phy[spike_clusters]
    phy_spike_templates = phy_spike_clusters.copy()

    good_cnt = sum(1 for u in unique_units if cluster_labels.get(int(u)) == "good")
    mua_cnt = sum(1 for u in unique_units if cluster_labels.get(int(u)) == "mua")
    noise_cnt_u = sum(1 for u in unique_units if cluster_labels.get(int(u)) == "noise")
    logger.info(
        f"    Wave_clus 3.0 Summary: {n_unique_units} cluster(s) "
        f"[good: {good_cnt}, mua: {mua_cnt}, noise: {noise_cnt_u}] across {N_total:,} events."
    )

    templates = np.zeros((n_unique_units, num_points_wave, n_channels), dtype=np.float32)
    for cid in unique_units:
        cid_i = int(cid)
        idx = cluster_id_to_idx[cid_i]
        if cid_i in cluster_templates_multi:
            group_chans, mean_tmpl = cluster_templates_multi[cid_i]
            for w_i, ch in enumerate(group_chans):
                if ch < n_channels:
                    templates[idx, :, ch] = mean_tmpl[:, w_i]

    probe, probegroup = create_tetrode_probegroup(n_channels=n_channels, pitch=probe_pitch)
    channel_positions = probe.contact_positions.astype(np.float32)
    channel_map = np.arange(n_channels, dtype=np.int32)
    channel_shanks = probe.shank_ids.astype(np.int32)
    pi.write_probeinterface(staging_dir / "probeinterface_probe.json", probegroup)

    flat_templates = templates.reshape(n_unique_units, -1)
    norm = np.linalg.norm(flat_templates, axis=1, keepdims=True) + 1e-8
    normalized = flat_templates / norm
    similar_templates = np.clip(np.dot(normalized, normalized.T).astype(np.float32), 0.0, 1.0)
    np.fill_diagonal(similar_templates, 1.0)

    whitening = np.eye(n_channels, dtype=np.float32)
    np.save(staging_dir / "spike_times.npy", spike_times)
    np.save(staging_dir / "spike_clusters.npy", phy_spike_clusters)
    np.save(staging_dir / "spike_templates.npy", phy_spike_templates)
    np.save(staging_dir / "templates.npy", templates)
    np.save(staging_dir / "templates_ind.npy", np.tile(np.arange(n_channels), (n_unique_units, 1)).astype(np.int32))
    np.save(staging_dir / "amplitudes.npy", spike_amplitudes_scaling)
    np.save(staging_dir / "spike_amplitude_uv.npy", spike_amplitudes_uv)
    np.save(staging_dir / "channel_map.npy", channel_map)
    np.save(staging_dir / "channel_positions.npy", channel_positions)
    np.save(staging_dir / "channel_shanks.npy", channel_shanks)
    np.save(staging_dir / "similar_templates.npy", similar_templates)
    np.save(staging_dir / "whitening_mat.npy", whitening)
    np.save(staging_dir / "whitening_mat_inv.npy", whitening)

    pc_feature_ind = np.zeros((n_unique_units, 4), dtype=np.int32)
    for cid in unique_units:
        cid_i = int(cid)
        if cid_i in cluster_templates_multi:
            pc_feature_ind[cluster_id_to_idx[cid_i], :] = cluster_templates_multi[cid_i][0]
    np.save(staging_dir / "pc_feature_ind.npy", pc_feature_ind)

    assert np.array_equal(np.unique(phy_spike_clusters), np.arange(n_unique_units)), "Phy cluster IDs not contiguous 0..K-1!"

    # Stream pc_features.npy
    pc_mmap = np.lib.format.open_memmap(
        staging_dir / "pc_features.npy", mode="w+", dtype=np.float32, shape=(N_total, npca_per_channel, 4)
    )
    for rec in tetrode_records:
        t_idx = rec["t_idx"]
        feat_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_feat.npy"
        if not feat_path.exists():
            continue
        feat_k = np.load(feat_path, mmap_mode="r")
        N_k = len(feat_k)
        dest_idx = orig_to_new_order[tetrode_global_starts[t_idx] : tetrode_global_starts[t_idx] + N_k]
        for c_s in range(0, N_k, 50000):
            c_e = min(c_s + 50000, N_k)
            pc_mmap[dest_idx[c_s:c_e]] = feat_k[c_s:c_e]
        close_memmap_array(feat_k)
        del feat_k
        feat_path.unlink()
    close_memmap_array(pc_mmap)
    del pc_mmap

    # Stream waveform cloud / optional raw_waveforms.npy
    if export_all_waveforms:
        sub_wf_mmap = np.lib.format.open_memmap(
            staging_dir / "_phy_spikes_subset.waveforms.npy", mode="w+", dtype=np.float32, shape=(N_total, num_points_wave, 4)
        )
        for rec in tetrode_records:
            t_idx = rec["t_idx"]
            wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
            if not wf_path.exists():
                continue
            wf_k = np.load(wf_path, mmap_mode="r")
            N_k = len(wf_k)
            dest_idx = orig_to_new_order[tetrode_global_starts[t_idx] : tetrode_global_starts[t_idx] + N_k]
            for c_s in range(0, N_k, 50000):
                c_e = min(c_s + 50000, N_k)
                sub_wf_mmap[dest_idx[c_s:c_e]] = wf_k[c_s:c_e]
            close_memmap_array(wf_k)
            del wf_k
            if not save_full_waveforms:
                wf_path.unlink()
        close_memmap_array(sub_wf_mmap)
        del sub_wf_mmap
        np.save(staging_dir / "_phy_spikes_subset.spikes.npy", np.arange(N_total, dtype=np.int64))
        sub_ch_mmap = np.lib.format.open_memmap(
            staging_dir / "_phy_spikes_subset.channels.npy", mode="w+", dtype=np.int32, shape=(N_total, 4)
        )
        for c_s in range(0, N_total, 100000):
            c_e = min(c_s + 100000, N_total)
            t_inds = spike_channels[c_s:c_e] // 4
            sub_ch_mmap[c_s:c_e] = np.column_stack([4 * t_inds + w for w in range(4)]).astype(np.int32)
        close_memmap_array(sub_ch_mmap)
        del sub_ch_mmap
        if save_full_waveforms:
            shutil.copyfile(staging_dir / "_phy_spikes_subset.waveforms.npy", staging_dir / "raw_waveforms.npy")
            for rec in tetrode_records:
                wf_p = temp_buffer_dir / f"tetrode_{rec['t_idx']:02d}_wf.npy"
                if wf_p.exists():
                    wf_p.unlink()
    else:
        sub_spikes_list = []
        N_sub_total = 0
        for rec in tetrode_records:
            t_idx = rec["t_idx"]
            subsel_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_subsel.npy"
            if subsel_path.exists():
                subsel_k = np.load(subsel_path)
                if len(subsel_k) > 0:
                    sub_spikes_list.append(orig_to_new_order[tetrode_global_starts[t_idx] + subsel_k])
                    N_sub_total += len(subsel_k)

        if N_sub_total > 0:
            sub_spikes_all = np.concatenate(sub_spikes_list)
            del sub_spikes_list
            sub_order = np.argsort(sub_spikes_all)
            sub_spikes_sorted = sub_spikes_all[sub_order]
            concat_to_sorted = np.empty(N_sub_total, dtype=np.int64)
            concat_to_sorted[sub_order] = np.arange(N_sub_total, dtype=np.int64)
            del sub_spikes_all, sub_order

            sub_wf_mmap = np.lib.format.open_memmap(
                staging_dir / "_phy_spikes_subset.waveforms.npy", mode="w+", dtype=np.float32, shape=(N_sub_total, num_points_wave, 4)
            )
            sub_ch_mmap = np.lib.format.open_memmap(
                staging_dir / "_phy_spikes_subset.channels.npy", mode="w+", dtype=np.int32, shape=(N_sub_total, 4)
            )
            offset = 0
            for rec in tetrode_records:
                t_idx = rec["t_idx"]
                subsel_p = temp_buffer_dir / f"tetrode_{t_idx:02d}_subsel.npy"
                subwf_p = temp_buffer_dir / f"tetrode_{t_idx:02d}_subwf.npy"
                if not subsel_p.exists() or not subwf_p.exists():
                    continue
                subwf_k = np.load(subwf_p)
                k_len = len(subwf_k)
                if k_len > 0:
                    dest_sub = concat_to_sorted[offset : offset + k_len]
                    for c_s in range(0, k_len, 50000):
                        c_e = min(c_s + 50000, k_len)
                        sub_wf_mmap[dest_sub[c_s:c_e]] = subwf_k[c_s:c_e]
                        sub_ch_mmap[dest_sub[c_s:c_e]] = [4 * t_idx + w for w in range(4)]
                    offset += k_len
                del subwf_k
                subsel_p.unlink()
                subwf_p.unlink()
            close_memmap_array(sub_wf_mmap)
            close_memmap_array(sub_ch_mmap)
            del sub_wf_mmap, sub_ch_mmap, concat_to_sorted
            np.save(staging_dir / "_phy_spikes_subset.spikes.npy", sub_spikes_sorted)
            del sub_spikes_sorted

        if save_full_waveforms:
            raw_wf_mmap = np.lib.format.open_memmap(
                staging_dir / "raw_waveforms.npy", mode="w+", dtype=np.float32, shape=(N_total, num_points_wave, 4)
            )
            for rec in tetrode_records:
                t_idx = rec["t_idx"]
                wf_p = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
                if not wf_p.exists():
                    continue
                wf_k = np.load(wf_p, mmap_mode="r")
                N_k = len(wf_k)
                dest_idx = orig_to_new_order[tetrode_global_starts[t_idx] : tetrode_global_starts[t_idx] + N_k]
                for c_s in range(0, N_k, 50000):
                    c_e = min(c_s + 50000, N_k)
                    raw_wf_mmap[dest_idx[c_s:c_e]] = wf_k[c_s:c_e]
                close_memmap_array(wf_k)
                del wf_k
                wf_p.unlink()
            close_memmap_array(raw_wf_mmap)
            del raw_wf_mmap

    del orig_to_new_order
    if temp_buffer_dir.exists():
        shutil.rmtree(temp_buffer_dir, ignore_errors=True)
    trim_process_memory()

    # Write params.py and Phy single-attribute TSV files
    params_content = (
        "# Phy configuration file generated by sort_tetrode_snippets_waveclus3.py (Official Wave_clus 3.0 + SPC)\n"
        "dat_path = []\n"
        f"n_channels_dat = {n_channels}\n"
        "dtype = 'int16'\n"
        "offset = 0\n"
        f"sample_rate = {sampling_rate}\n"
        "hp_filtered = True\n"
    )
    (staging_dir / "params.py").write_text(params_content, encoding="utf-8")

    def _write_cluster_tsv(filename: str, col_name: str, value_fn: Any) -> None:
        with open(staging_dir / filename, "w", encoding="utf-8") as f:
            f.write(f"cluster_id\t{col_name}\n")
            for u_id in unique_units:
                u_i = int(u_id)
                f.write(f"{cluster_id_to_idx[u_i]}\t{value_fn(u_i)}\n")

    _write_cluster_tsv("cluster_group.tsv", "group", lambda u: cluster_labels.get(u, "unsorted"))
    _write_cluster_tsv("cluster_p2p_uv.tsv", "p2p_uv", lambda u: f"{cluster_p2p_uvs.get(u, 0.0):.1f}")
    _write_cluster_tsv("cluster_snr.tsv", "snr", lambda u: f"{cluster_snrs.get(u, 0.0):.2f}")
    _write_cluster_tsv("cluster_auto_qc.tsv", "auto_qc", lambda u: cluster_auto_qc.get(u, "unsorted"))
    _write_cluster_tsv("cluster_tetrode.tsv", "tetrode", lambda u: cluster_tetrodes.get(u, 1))

    with open(staging_dir / "sorting_summary_table.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["cluster_id", "group", "auto_qc", "n_spikes", "ch", "tetrode", "p2p_uv", "snr", "isi_violation_rate", "firing_rate"])
        for u_id in unique_units:
            u_i = int(u_id)
            phy_cid = cluster_id_to_idx[u_i]
            n_spk = int(np.sum(phy_spike_clusters == phy_cid))
            fr_str = f"{n_spk / rec_duration_sec:.2f}" if (rec_duration_sec is not None and rec_duration_sec > 0) else "nan"
            w.writerow([
                phy_cid,
                cluster_labels.get(u_i, "unsorted"),
                cluster_auto_qc.get(u_i, "unsorted"),
                n_spk,
                cluster_primary_chans.get(u_i, 0),
                cluster_tetrodes.get(u_i, 1),
                f"{cluster_p2p_uvs.get(u_i, 0.0):.1f}",
                f"{cluster_snrs.get(u_i, 0.0):.2f}",
                f"{cluster_isi_ratios.get(u_i, 0.0):.4f}",
                fr_str,
            ])

    with open(staging_dir / "sorting_auto_qc_report.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["phy_cluster_id", "original_global_cluster_id", "tetrode_id", "qc_suggested_label", "n_spikes", "snr", "p2p_uv", "isi_violation_rate", "firing_rate"])
        for u_id in unique_units:
            u_i = int(u_id)
            phy_cid = cluster_id_to_idx[u_i]
            n_spk = int(np.sum(phy_spike_clusters == phy_cid))
            fr_str = f"{n_spk / rec_duration_sec:.2f}" if (rec_duration_sec is not None and rec_duration_sec > 0) else "nan"
            w.writerow([
                phy_cid, u_i, cluster_tetrodes.get(u_i, 1), cluster_auto_qc.get(u_i, "unsorted"),
                n_spk, f"{cluster_snrs.get(u_i, 0.0):.2f}", f"{cluster_p2p_uvs.get(u_i, 0.0):.1f}",
                f"{cluster_isi_ratios.get(u_i, 0.0):.4f}", fr_str,
            ])

    with open(staging_dir / "unit_id_mapping.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["phy_cluster_id", "original_global_cluster_id", "tetrode_id", "primary_channel", "initial_group"])
        for u_id in unique_units:
            u_i = int(u_id)
            w.writerow([
                cluster_id_to_idx[u_i], u_i, cluster_tetrodes.get(u_i, 1),
                cluster_primary_chans.get(u_i, 0), cluster_labels.get(u_i, "unsorted"),
            ])

    # Export official SpikeInterface Sorting and recordingless SortingAnalyzer
    logger.info("    Exporting official SpikeInterface Sorting & SortingAnalyzer objects...")
    try:
        sorting = sc.NumpySorting.from_samples_and_labels(
            [spike_times], [phy_spike_clusters], sampling_frequency=sampling_rate
        )
        si_uids = sorting.unit_ids
        idx_to_orig = {cluster_id_to_idx[int(u)]: int(u) for u in unique_units}
        sorting.set_property("tetrode", np.array([cluster_tetrodes.get(idx_to_orig[int(u)], 1) for u in si_uids], dtype=np.int32))
        sorting.set_property("group", np.array([cluster_tetrodes.get(idx_to_orig[int(u)], 1) - 1 for u in si_uids], dtype=np.int32))
        sorting.set_property("primary_channel", np.array([cluster_primary_chans.get(idx_to_orig[int(u)], 0) for u in si_uids], dtype=np.int32))
        sorting.set_property("snr", np.array([cluster_snrs.get(idx_to_orig[int(u)], 0.0) for u in si_uids], dtype=np.float32))
        sorting.set_property("p2p_uv", np.array([cluster_p2p_uvs.get(idx_to_orig[int(u)], 0.0) for u in si_uids], dtype=np.float32))
        sorting.set_property("auto_qc", np.array([cluster_auto_qc.get(idx_to_orig[int(u)], "unsorted") for u in si_uids]))
        sorting.save(folder=staging_dir / "spikeinterface_sorting")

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

    # Save full reproducible metadata JSON
    session_metadata = {
        "pipeline_name": "Official Wave_clus 3.0 + Superparamagnetic Clustering (SPC) Plexon Tetrode Snippet Pipeline",
        "waveclus_version": wc_version,
        "doi": "10.1152/jn.00339.2018",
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
            "selected_tetrodes": sorted(selected_tetrodes),
            "probe_pitch_um": probe_pitch,
            "tolerance_samples": tolerance_samples,
            "subtract_baseline": subtract_baseline,
            "apply_car": apply_car,
            "car_operator": car_operator,
            "detect_threshold_sigma": detect_threshold_sigma,
            "min_amplitude_uv": min_amplitude_uv,
            "detect_sign": detect_sign,
            "npca_per_channel": npca_per_channel,
            "max_matlab_spikes": max_matlab_spikes,
            "matlab_workers": matlab_workers,
            "waveclus_params": wc_params,
            "random_seed": random_seed,
        },
        "waveclus_tetrode_telemetry": waveclus_tetrode_telemetry,
        "sorting_summary": {
            "total_events": N_total,
            "n_units_detected": n_unique_units,
            "initial_groups_assigned": {
                "good": good_cnt,
                "mua": mua_cnt,
                "unsorted": sum(1 for u in unique_units if cluster_labels.get(int(u)) == "unsorted"),
                "noise": noise_cnt_u,
            },
        },
    }
    (staging_dir / "sorting_metadata.json").write_text(json.dumps(session_metadata, indent=2), encoding="utf-8")

    # Step 6: Isolated subprocess verification with phylib before publishing
    logger.info("  Step 6: Verifying staging artifacts using phylib.io.model.load_model in isolated process...")
    params_path_str = str((staging_dir / "params.py").resolve()).replace("\\", "/")
    verify_cmd = [
        sys.executable,
        "-c",
        (
            f"import numpy as np, phylib.io.model; "
            f"m = phylib.io.model.load_model(r'{params_path_str}'); "
            f"assert len(m.cluster_ids) == {n_unique_units}, f'Cluster count mismatch ({{len(m.cluster_ids)}} != {n_unique_units})'; "
            f"assert np.array_equal(m.cluster_ids, np.arange({n_unique_units})), 'Cluster IDs not contiguous 0..K-1'; "
            f"print(f'Phylib model validation passed: {{m.n_spikes:,}} spikes, {{len(m.cluster_ids)}} clusters.')"
        ),
    ]
    res = subprocess.run(verify_cmd, capture_output=True, text=False)
    res_out = decode_subprocess_bytes(res.stdout).strip()
    res_err = decode_subprocess_bytes(res.stderr).strip()
    if res.returncode != 0:
        raise RuntimeError(f"Phylib pre-publication staging check failed:\n{res_err}\n{res_out}")
    logger.info(f"    {res_out}")

    # Step 7: Atomic move into target output directory
    logger.info(f"  Step 7: Publishing verified results to final destination ({target_output_dir})...")
    try:
        if target_output_dir.exists():
            shutil.rmtree(target_output_dir)
        shutil.move(str(staging_dir), str(target_output_dir))
    except PermissionError as pe:
        logger.error(
            f"Cannot publish results into {target_output_dir}: {pe}.\n"
            f"All verified sorting results remain safe in staging directory: {staging_dir}"
        )
        raise

    elapsed = time.time() - t_start
    logger.info("=" * 74)
    logger.info(f"  SORTING COMPLETE (Wave_clus 3.0 + SPC) in {elapsed:.1f} s ({elapsed / 60:.1f} min)")
    logger.info(f"  Total tetrode events : {N_total:,}")
    logger.info(f"  Phy output directory : {target_output_dir}")
    logger.info("  To launch Phy GUI    : python launch_phy.py " + str(target_output_dir / "params.py"))
    logger.info("=" * 74)
    return target_output_dir


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Official Wave_clus 3.0 + Superparamagnetic Clustering (SPC) Pipeline for Plexon Tetrode Snippets (DOI: 10.1152/jn.00339.2018).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # Standard PLX / Tetrode / Phy parameters
    parser.add_argument("--data-path", type=str, required=True, help="Path to Plexon .plx file.")
    parser.add_argument("--output-dir", type=str, default="./phy_waveclus3_results", help="Output directory for sorted Phy results.")
    parser.add_argument("--n-channels", type=int, default=64, help="Total recording channels (multiple of 4; 64 = 16 tetrodes).")
    parser.add_argument("--tetrodes", type=str, default=None, help="Optional 1-indexed subset of tetrodes to sort (e.g. '1,2' or '1-4'). Default: all.")
    parser.add_argument("--probe-pitch", type=float, default=25.0, help="Electrode pitch in um within each tetrode for Phy visualization.")
    parser.add_argument("--tolerance-samples", type=int, default=6, help="Windowed union tolerance in samples (~150 us at 40 kHz) for 4-wire event merging.")
    parser.add_argument("--subtract-baseline", action=argparse.BooleanOptionalAction, default=True, help="Subtract pre-trigger baseline mean (first 16 points) per waveform.")
    parser.add_argument("--apply-car", action=argparse.BooleanOptionalAction, default=False, help="Apply 4-wire intra-tetrode CMR/CAR (default False; PlexControl DRef SPKC already ran 32-ch CAR online).")
    parser.add_argument("--car-operator", type=str, default="median", choices=["median", "average"], help="CAR operator when --apply-car is enabled.")
    parser.add_argument("--detect-threshold-sigma", type=float, default=0.0, help="Amplitude pre-gate in MAD baseline sigmas (below-threshold -> Cluster 0 Noise).")
    parser.add_argument("--min-amplitude-uv", type=float, default=None, help="Explicit peak-to-peak uV threshold overriding --detect-threshold-sigma when > 0.")
    parser.add_argument("--detect-sign", type=int, default=-1, choices=[-1, 1], help="Spike detection polarity: -1 for negative peaks/valleys, 1 for positive.")
    parser.add_argument("--npca-per-channel", type=int, default=3, help="Per-wire PCA components for Phy FeatureView pc_features.npy (N, K, 4).")
    parser.add_argument("--waveform-samples-per-cluster", type=int, default=500, help="Raw waveforms per cluster sampled into Phy WaveformView (0 or <=0 exports all).")
    parser.add_argument("--all-waveforms", action="store_true", default=False, help="Export 100 percent of raw waveforms into _phy_spikes_subset.*.")
    parser.add_argument("--save-full-waveforms", action="store_true", default=False, help="Also save 100 percent raw waveforms in uV to raw_waveforms.npy.")
    parser.add_argument("--apply-auto-groups", action=argparse.BooleanOptionalAction, default=True, help="Write automated good/mua/noise groups to cluster_group.tsv.")
    parser.add_argument("--recording-duration-sec", type=float, default=None, help="Explicit session duration in seconds (otherwise auto-inferred from LFP/Stop events).")
    parser.add_argument("--max-threads", type=int, default=None, help="Cap BLAS/OpenMP thread pool size.")
    parser.add_argument("--random-seed", type=int, default=42, help="Random seed forwarded to SPC and waveform subsampling.")

    # Official Wave_clus 3.0 + SPC parameters
    parser.add_argument("--waveclus-path", type=str, default=None, help="Path to official `wave_clus` directory (auto-discovered if omitted).")
    parser.add_argument("--matlab-exe", type=str, default=None, help="Path to `matlab.exe` (auto-discovered via PATH or standard MATLAB roots if omitted).")
    parser.add_argument("--matlab-workers", type=int, default=1, help="Number of parallel isolated MATLAB Wave_clus workers (recommended: 2-4).")
    parser.add_argument("--legacy-matlab-cli", action="store_true", default=False, help="Use `-nosplash -nodesktop -wait -r` instead of `-batch` for MATLAB < R2019a.")
    parser.add_argument("--features", type=str, default="wav", choices=["wav", "pca"], help="Wave_clus feature representation ('wav' Haar wavelets per Chaure et al. 2018 or 'pca').")
    parser.add_argument("--scales", type=int, default=4, help="Wavelet decomposition levels (`par.scales`, default: 4).")
    parser.add_argument("--min-inputs", type=int, default=10, help="Minimum number of selected KS/Lilliefors wavelet features (`par.min_inputs`).")
    parser.add_argument("--max-inputs", type=float, default=0.75, help="Max fraction (<1) or count (>=1) of candidate wavelet features (`par.max_inputs`).")
    parser.add_argument("--mintemp", type=float, default=0.00, help="Minimum SPC temperature (`par.mintemp`).")
    parser.add_argument("--maxtemp", type=float, default=0.251, help="Maximum SPC temperature (`par.maxtemp`).")
    parser.add_argument("--tempstep", type=float, default=0.01, help="SPC temperature step (`par.tempstep`).")
    parser.add_argument("--sw-cycles", type=int, default=100, help="Swendsen-Wang Monte Carlo cycles per SPC temperature (`par.SWCycles`).")
    parser.add_argument("--k-near-neighb", type=int, default=11, help="K nearest neighbors for SPC interaction graph (`par.KNearNeighb`).")
    parser.add_argument("--min-clus", type=int, default=20, help="Minimum SPC cluster size (`par.min_clus`).")
    parser.add_argument("--c-ov", type=float, default=0.7, help="SPC temperature inclusion overlap coefficient (`par.c_ov`).")
    parser.add_argument("--elbow-min", type=float, default=0.4, help="SPC paramagnetic-to-ferromagnetic regime elbow threshold (`par.elbow_min`).")
    parser.add_argument("--max-spk", type=int, default=40000, help="Max random spikes fed directly into SPC `cluster_64.exe` before template matching (`par.max_spk`).")
    parser.add_argument("--template-sdnum", type=float, default=3.0, help="Max SD radius for Wave_clus template matching (`par.template_sdnum`).")
    parser.add_argument("--template-type", type=str, default="center", choices=["center", "nn", "ml", "mahal"], help="Official Wave_clus template matcher (`par.template_type`).")
    parser.add_argument("--force-feature", type=str, default="spk", choices=["spk", "wav"], help="Wave_clus template matching feature space (`par.force_feature`).")
    parser.add_argument("--force-auto", action=argparse.BooleanOptionalAction, default=True, help="Automatically assign edge/unclustered spikes via template matching (`par.force_auto`).")
    parser.add_argument("--max-matlab-spikes", type=int, default=500000, help="Safety cap on spikes serialized per `.mat` for MATLAB; excess assigned via exact Wave_clus center templates.")
    parser.add_argument("--make-waveclus-plots", action=argparse.BooleanOptionalAction, default=True, help="Generate official Wave_clus `fig2print_*.png` temperature/ISI diagnostic figures.")
    parser.add_argument("--save-waveclus-outputs", action=argparse.BooleanOptionalAction, default=True, help="Preserve native `times_*.mat`, `.dg_01`, `spc_log.txt`, and plots in `waveclus_native_outputs/`.")

    args = parser.parse_args()
    sort_tetrode_spikes_waveclus3(
        plx_path=args.data_path,
        output_dir=args.output_dir,
        n_channels=args.n_channels,
        tetrodes_spec=args.tetrodes,
        probe_pitch=args.probe_pitch,
        tolerance_samples=args.tolerance_samples,
        subtract_baseline=args.subtract_baseline,
        apply_car=args.apply_car,
        car_operator=args.car_operator,
        detect_threshold_sigma=args.detect_threshold_sigma,
        min_amplitude_uv=args.min_amplitude_uv,
        detect_sign=args.detect_sign,
        npca_per_channel=args.npca_per_channel,
        waveform_samples_per_cluster=args.waveform_samples_per_cluster,
        all_waveforms=args.all_waveforms,
        save_full_waveforms=args.save_full_waveforms,
        apply_auto_groups=args.apply_auto_groups,
        recording_duration_sec=args.recording_duration_sec,
        max_threads=args.max_threads,
        random_seed=args.random_seed,
        waveclus_path=args.waveclus_path,
        matlab_exe=args.matlab_exe,
        matlab_workers=args.matlab_workers,
        legacy_matlab_cli=args.legacy_matlab_cli,
        features=args.features,
        scales=args.scales,
        min_inputs=args.min_inputs,
        max_inputs=args.max_inputs,
        mintemp=args.mintemp,
        maxtemp=args.maxtemp,
        tempstep=args.tempstep,
        sw_cycles=args.sw_cycles,
        k_near_neighb=args.k_near_neighb,
        min_clus=args.min_clus,
        c_ov=args.c_ov,
        elbow_min=args.elbow_min,
        max_spk=args.max_spk,
        template_sdnum=args.template_sdnum,
        template_type=args.template_type,
        force_feature=args.force_feature,
        force_auto=args.force_auto,
        max_matlab_spikes=args.max_matlab_spikes,
        make_waveclus_plots=args.make_waveclus_plots,
        save_waveclus_outputs=args.save_waveclus_outputs,
    )


if __name__ == "__main__":
    main()
