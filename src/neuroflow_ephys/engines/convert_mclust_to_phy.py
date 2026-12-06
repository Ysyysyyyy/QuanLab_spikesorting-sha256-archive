"""Official MClust 4.4 (RunClustBatch + Manual Curation) to Phy 2.1.0 Converter.

Author: Laboratory Computational Neuroscience & In-Vivo Electrophysiology Pipeline
Architecture:
1. Binary Neuralynx `.ntt` & Sibling Plexon `.plx` Calibration:
   - Memory-mapped 304-byte Neuralynx `.ntt` reader supporting both standard 16,384-byte
     ASCII-headered `.ntt` (`-ADBitVolts`, `-SamplingFrequency`) and headerless `Mat2NlxTT`
     files (`FieldSelection = [1 1 0 0 1 0]`).
   - Instant binary `.plx` header calibration (`GlobalHeader` + `DspChannelHeader`, < 2 ms
     without full-file block scan) recovering exact per-channel microvolt (`uV/AD-bit`)
     gains, hardware sampling frequency, and session duration.
2. Mixed Per-Tetrode MClust 4.4 Ingestion (`--mode auto|curated|kkwik`):
   - Curated mode: parses big-endian MClust T-files (`.t64`, `.t32`, `.t`, `.raw64`, `.raw32`,
     and MUA underscore variants `._t64`, `._t32`, `._t`, `._raw64`, `._raw32`), matches
     `0.1 ms` (`100 us`) timestamps against `.ntt` microsecond records via vectorized
     `np.searchsorted`, and extracts `L_Ratio` & `IsolationDistance` from `-CluQual.mat`.
   - Configurable overlap resolution (`--overlap-policy duplicate|smallest-wins|last-wins|first-wins`)
     plus 100% spike retention via per-tetrode `noise` clusters for unassigned `.ntt` triggers
     (optional `--curated-only` to omit unassigned triggers).
   - Uncurated `RunClustBatch` mode: reads `FD/<stem>.KKmat.<k>` (`spikesToInclude`) and
     `FD/<stem>.clu.<k>` (ignoring `.temp.clu.<k>`), cleanly offsetting multi-split cluster IDs.
3. Official SpikeInterface, ProbeInterface & Phylib Export:
   - `probeinterface` 4-wire tetrode `ProbeGroup` (`25 um` intra-tetrode, `300 um` spacing).
   - Recordingless sparse `SortingAnalyzer` computing all 9 official extensions (`random_spikes`,
     `waveforms`, `templates`, `template_similarity`, `template_metrics`, `unit_locations`,
     `correlograms`, `isi_histograms`, `quality_metrics`), persisted in `binary_folder`.
   - `spikeinterface.exporters.export_to_phy` augmented with per-wire 12D `pc_features.npy`,
     zero-scaled physical `uV` `amplitudes.npy`, identity `whitening_mat*.npy`,
     `channel_shanks.npy`, custom MClust quality columns (`cluster_l_ratio.tsv`,
     `cluster_isolation_distance.tsv`, `cluster_mclust_source.tsv`, `cluster_mclust_file.tsv`),
     and isolated subprocess `phylib.io.model.load_model` verification before atomic publish.
"""

from __future__ import annotations

import os
import sys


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
import re
import shutil
import subprocess
import time
from datetime import datetime
from pathlib import Path
from typing import Any

import neo.rawio.plexonrawio as praw
import numpy as np
import probeinterface as pi
import scipy.io as sio
from sklearn import decomposition

import spikeinterface.core as sc
import spikeinterface.exporters as se
import spikeinterface.metrics  # noqa: F401 - registers quality_metrics extension
import spikeinterface.postprocessing  # noqa: F401 - registers postprocessing extensions
from spikeinterface.core.sortinganalyzer import get_extension_class


logger = logging.getLogger("MClustToPhy")

NTT_HEADER_BYTES = 16384
NTT_DTYPE = np.dtype(
    [
        ("qwTimeStamp", "<u8"),
        ("dwScNumber", "<u4"),
        ("dwCellNumber", "<u4"),
        ("dnParams", "<i4", (8,)),
        ("snData", "<i2", (32, 4)),
    ]
)
assert NTT_DTYPE.itemsize == 304

TFILE_PATTERN_RE = re.compile(
    r"^(.+)_([^_]+)\.(_?t64|_?t32|_?t|_?raw64|_?raw32)$",
    re.IGNORECASE,
)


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


def _natural_sort_key(text: str) -> list[Any]:
    return [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r"(\d+)", text)]


# =============================================================================
# Geometry & Selection Helpers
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


# =============================================================================
# Binary Neuralynx `.ntt` & Sibling `.plx` Calibration Readers
# =============================================================================
def _parse_ntt_ascii_header(header_bytes: bytes) -> dict[str, Any]:
    text = header_bytes.rstrip(b"\x00").decode("latin1", errors="replace")
    ad_bit_volts_uv: list[float] | None = None
    sampling_rate: float | None = None
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("-ADBitVolts"):
            vals = []
            for tok in s.split()[1:]:
                try:
                    vals.append(float(tok) * 1e6)
                except ValueError:
                    pass
            if len(vals) >= 4:
                ad_bit_volts_uv = vals[:4]
            elif len(vals) == 1:
                ad_bit_volts_uv = [vals[0]] * 4
        elif s.startswith("-SamplingFrequency"):
            parts = s.split()
            if len(parts) >= 2:
                try:
                    sr = float(parts[1])
                    if sr > 0:
                        sampling_rate = sr
                except ValueError:
                    pass
    return {
        "ad_bit_volts_uv": ad_bit_volts_uv,
        "header_sampling_rate": sampling_rate,
    }


def _looks_like_neuralynx_header(header_bytes: bytes) -> bool:
    if header_bytes.startswith(b"########") or header_bytes.startswith(b"-"):
        return True
    sample = header_bytes[:1024]
    if any(marker in sample for marker in (b"Neuralynx", b"ADBitVolts", b"FileType", b"Time Opened", b"Cheetah")):
        return True
    return False


def open_ntt_memmap(ntt_path: Path) -> tuple[np.memmap | np.ndarray, dict[str, Any]]:
    """Open a Neuralynx `.ntt` file as a 304-byte record memmap (supports 16 KB header or headerless Mat2NlxTT)."""
    file_size = ntt_path.stat().st_size
    if file_size == 0:
        empty = np.zeros(0, dtype=NTT_DTYPE)
        return empty, {
            "n_records": 0,
            "header_bytes": 0,
            "ad_bit_volts_uv": None,
            "header_sampling_rate": None,
            "sc_number": -1,
        }

    header_offset = 0
    header_meta: dict[str, Any] = {"ad_bit_volts_uv": None, "header_sampling_rate": None}

    if file_size >= NTT_HEADER_BYTES and (file_size - NTT_HEADER_BYTES) % NTT_DTYPE.itemsize == 0:
        with open(ntt_path, "rb") as f:
            hdr = f.read(NTT_HEADER_BYTES)
        if _looks_like_neuralynx_header(hdr) or (file_size % NTT_DTYPE.itemsize != 0):
            header_offset = NTT_HEADER_BYTES
            header_meta = _parse_ntt_ascii_header(hdr)
        elif file_size % NTT_DTYPE.itemsize == 0:
            header_offset = 0
    elif file_size % NTT_DTYPE.itemsize == 0:
        header_offset = 0
    else:
        raise ValueError(
            f"Invalid Neuralynx .ntt file size for {ntt_path}: {file_size} bytes "
            f"(neither divisible by 304 nor 16384 + k*304)."
        )

    n_records = (file_size - header_offset) // NTT_DTYPE.itemsize
    if n_records == 0:
        arr: np.memmap | np.ndarray = np.zeros(0, dtype=NTT_DTYPE)
        sc_number = -1
    else:
        arr = np.memmap(ntt_path, dtype=NTT_DTYPE, mode="r", offset=header_offset, shape=(n_records,))
        sc_number = int(arr["dwScNumber"][0])

    return arr, {
        "n_records": int(n_records),
        "header_bytes": int(header_offset),
        "ad_bit_volts_uv": header_meta["ad_bit_volts_uv"],
        "header_sampling_rate": header_meta["header_sampling_rate"],
        "sc_number": sc_number,
    }


def read_plx_calibration_header(plx_path: Path) -> dict[str, Any]:
    """Read Plexon `.plx` binary GlobalHeader + DspChannelHeader (< 2 ms, zero block scan)."""
    with open(plx_path, "rb") as f:
        magic = f.read(4)
        if magic != b"PLEX":
            raise ValueError(f"Invalid PLX magic header in {plx_path}: {magic!r}")
        f.seek(0)
        gh = praw.read_as_dict(f, praw.GlobalHeader)

    version = int(gh["Version"])
    ad_freq = float(gh["ADFrequency"])
    n_dsp = int(gh["NumDSPChannels"])
    n_pts_wave = int(gh["NumPointsWave"])
    n_pre_thr = int(gh["NumPointsPreThr"])
    last_ts = float(gh["LastTimestamp"])
    duration_sec = (last_ts / ad_freq) if (ad_freq > 0 and last_ts > 0) else None

    channel_gains_uv: dict[int, float] = {}
    if n_dsp > 0:
        off_dsp = np.dtype(praw.GlobalHeader).itemsize
        dsp = np.memmap(plx_path, dtype=praw.DspChannelHeader, mode="r", offset=off_dsp, shape=(n_dsp,))
        try:
            bits = int(gh["BitsPerSpikeSample"])
            max_mv = float(gh["SpikeMaxMagnitudeMV"])
            preamp = float(gh["SpikePreAmpGain"]) if version >= 105 else 1000.0
            for i in range(n_dsp):
                ch_num = int(dsp[i]["Channel"])
                gain = float(dsp[i]["Gain"])
                if gain <= 0:
                    continue
                if version < 103:
                    wf_gain_mv = 3000.0 / (2048.0 * gain * 1000.0)
                elif version < 105:
                    wf_gain_mv = max_mv / (0.5 * (2.0 ** bits) * gain * 1000.0)
                else:
                    wf_gain_mv = max_mv / (0.5 * (2.0 ** bits) * gain * max(1.0, preamp))
                channel_gains_uv[ch_num] = float(wf_gain_mv * 1000.0)
        finally:
            close_mmap_safely(dsp)
            del dsp

    return {
        "plx_path": str(plx_path),
        "version": version,
        "ad_freq": ad_freq,
        "n_dsp": n_dsp,
        "n_pts_wave": n_pts_wave,
        "n_pre_thr": n_pre_thr,
        "last_timestamp": last_ts,
        "duration_sec": duration_sec,
        "channel_gains_uv": channel_gains_uv,
    }


def resolve_plx_calibration(
    input_dir: Path,
    plx_path_override: str | None,
    no_plx_calibration: bool,
) -> dict[str, Any] | None:
    """Locate and parse sibling `.plx` calibration header unless disabled."""
    if no_plx_calibration:
        return None
    if plx_path_override is not None:
        p = Path(plx_path_override)
        if not p.is_file():
            raise FileNotFoundError(f"--plx-path not found: {p}")
        return read_plx_calibration_header(p)

    plx_files = sorted(
        [p for p in input_dir.iterdir() if p.is_file() and p.suffix.lower() == ".plx"],
        key=lambda p: p.stat().st_size,
        reverse=True,
    )
    if not plx_files:
        return None
    if len(plx_files) > 1:
        logger.warning(
            f"Found {len(plx_files)} .plx files in {input_dir}; using largest ({plx_files[0].name}) for header calibration."
        )
    return read_plx_calibration_header(plx_files[0])


def discover_ntt_tetrodes(
    input_dir: Path,
    n_channels_override: int | None,
    plx_cal: dict[str, Any] | None,
) -> tuple[list[dict[str, Any]], int]:
    """Discover `.ntt` files in `input_dir` and map each to a 0-based tetrode index `t_idx`."""
    ntt_files = sorted(
        [p for p in input_dir.iterdir() if p.is_file() and p.suffix.lower() == ".ntt"],
        key=lambda p: _natural_sort_key(p.stem),
    )
    if not ntt_files:
        raise FileNotFoundError(f"No .ntt files found in MClust directory: {input_dir}")

    records: list[dict[str, Any]] = []
    for p in ntt_files:
        arr, meta = open_ntt_memmap(p)
        close_mmap_safely(arr)
        del arr
        records.append({"ntt_path": p, "stem": p.stem, **meta})

    sc_vals = [r["sc_number"] for r in records if r["sc_number"] >= 0]
    all_valid_sc = len(sc_vals) == len(records)
    plx_ndsp = int(plx_cal["n_dsp"]) if plx_cal is not None else 0

    if all_valid_sc and len(set(sc_vals)) == len(records):
        all_1based_ch = all(sc >= 1 and (sc - 1) % 4 == 0 for sc in sc_vals)
        looks_like_chan_index = (
            any(sc > len(records) for sc in sc_vals)
            or (plx_ndsp >= max(sc_vals) + 3)
            or all(re.search(r"\d+", r["stem"]) is not None for r in records)
        )
        if all_1based_ch and looks_like_chan_index and (max(sc_vals) > len(records) or len(records) == 1):
            t_indices = [(r["sc_number"] - 1) // 4 for r in records]
        elif min(sc_vals) == 0 and max(sc_vals) < max(len(records) * 2, 64):
            t_indices = [r["sc_number"] for r in records]
        elif min(sc_vals) >= 1 and max(sc_vals) <= max(len(records) * 2, 16):
            t_indices = [r["sc_number"] - 1 for r in records]
        else:
            t_indices = list(range(len(records)))
    else:
        t_indices = list(range(len(records)))

    # Ensure uniqueness if a pathological header produced duplicate t_idx
    if len(set(t_indices)) != len(t_indices):
        t_indices = list(range(len(records)))

    for r, t_idx in zip(records, t_indices):
        r["t_idx"] = int(t_idx)
        r["tetrode_num"] = int(t_idx) + 1

    records.sort(key=lambda r: r["t_idx"])
    max_t_idx = max(r["t_idx"] for r in records)
    inferred_ch = max((max_t_idx + 1) * 4, plx_ndsp)
    if inferred_ch % 4 != 0:
        inferred_ch = ((inferred_ch + 3) // 4) * 4

    if n_channels_override is not None:
        if n_channels_override < (max_t_idx + 1) * 4:
            raise ValueError(
                f"--n-channels {n_channels_override} is too small for tetrode {(max_t_idx + 1)} "
                f"(requires >= {(max_t_idx + 1) * 4})."
            )
        if n_channels_override % 4 != 0:
            raise ValueError(f"--n-channels must be divisible by 4, got {n_channels_override}.")
        n_channels = int(n_channels_override)
    else:
        n_channels = int(inferred_ch)

    return records, n_channels


# =============================================================================
# MClust 4.4 Curated T-Files, CluQual & RunClustBatch (FD/*.clu) Readers
# =============================================================================
def discover_mclust_tfiles(input_dir: Path, stem: str) -> list[dict[str, Any]]:
    """Discover curated MClust T-files in `input_dir` matching `<stem>_<suffix>.<ext>`."""
    found: list[dict[str, Any]] = []
    prefix = f"{stem}_"
    for p in input_dir.iterdir():
        if not p.is_file():
            continue
        if not p.name.startswith(prefix):
            continue
        m = TFILE_PATTERN_RE.match(p.name)
        if not m:
            continue
        matched_stem, suffix_lbl, ext = m.group(1), m.group(2), m.group(3).lower()
        if matched_stem != stem:
            continue
        found.append(
            {
                "path": p,
                "name": p.name,
                "suffix": suffix_lbl,
                "ext": ext,
                "is_mua": ext.startswith("._"),
            }
        )
    found.sort(key=lambda d: _natural_sort_key(d["name"]))
    return found


def read_mclust_tfile_us(tfile_path: Path, ntt_max_ts_us: int) -> np.ndarray:
    """Parse MClust big-endian T-file timestamps and convert to integer microseconds (`us`)."""
    raw = tfile_path.read_bytes()
    end_idx = raw.find(b"%%ENDHEADER")
    if end_idx == -1:
        raise ValueError(f"MClust T-file missing %%ENDHEADER marker: {tfile_path}")
    nl_idx = raw.find(b"\n", end_idx)
    body = raw[nl_idx + 1 :] if nl_idx != -1 else raw[end_idx + len(b"%%ENDHEADER") :]

    ext = tfile_path.suffix.lower().lstrip(".")
    is_64 = ext.endswith("64")
    is_raw = ext.startswith("raw") or ext.startswith("_raw")
    dtype = ">u8" if is_64 else ">u4"
    elem_bytes = 8 if is_64 else 4

    if len(body) % elem_bytes != 0:
        raise ValueError(
            f"Corrupt MClust T-file body in {tfile_path}: {len(body)} bytes not divisible by {elem_bytes}."
        )
    if len(body) == 0:
        return np.zeros(0, dtype=np.int64)

    vals = np.frombuffer(body, dtype=dtype).astype(np.int64)
    if not is_raw:
        return vals * 100

    # Raw MClust files can store microseconds directly or 0.1 ms depending on engine
    if ntt_max_ts_us > 0 and int(np.max(vals)) <= int(ntt_max_ts_us * 1.5):
        return vals
    return vals * 100


def read_mclust_cluqual(tfile_path: Path) -> tuple[float, float]:
    """Read `(L_Ratio, IsolationDistance)` from sibling `<tfile_stem>-CluQual.mat` if present."""
    cq_path = tfile_path.with_name(f"{tfile_path.stem}-CluQual.mat")
    if not cq_path.is_file():
        return float("nan"), float("nan")
    try:
        mat = sio.loadmat(str(cq_path), simplify_cells=True)
        clu_sep = mat.get("CluSep", {})
        if not isinstance(clu_sep, dict):
            return float("nan"), float("nan")
        lr_obj = clu_sep.get("L_Ratio", float("nan"))
        if isinstance(lr_obj, dict):
            l_ratio = float(lr_obj.get("Lratio", float("nan")))
        else:
            l_ratio = float(lr_obj)
        iso_dist = float(clu_sep.get("IsolationDistance", float("nan")))
        return l_ratio, iso_dist
    except Exception as exc:
        logger.debug(f"Could not parse CluQual {cq_path.name}: {exc}")
        return float("nan"), float("nan")


def match_tfile_to_ntt(
    ntt_ts_us: np.ndarray,
    tfile_ts_us: np.ndarray,
    tolerance_us: float = 150.0,
    sorted_order: np.ndarray | None = None,
    ntt_ts_sorted: np.ndarray | None = None,
) -> tuple[np.ndarray, float, int]:
    """Match MClust T-file timestamps (us) to `.ntt` record indices via vectorized `np.searchsorted`."""
    n_ntt = len(ntt_ts_us)
    if len(tfile_ts_us) == 0 or n_ntt == 0:
        return np.zeros(0, dtype=np.int64), 0.0, int(len(tfile_ts_us))

    if ntt_ts_sorted is None:
        ntt_ts_sorted = ntt_ts_us

    pos = np.searchsorted(ntt_ts_sorted, tfile_ts_us)
    pr = np.clip(pos, 0, n_ntt - 1)
    pl = np.clip(pos - 1, 0, n_ntt - 1)
    dr = np.abs(ntt_ts_sorted[pr] - tfile_ts_us)
    dl = np.abs(ntt_ts_sorted[pl] - tfile_ts_us)
    best_sorted_idx = np.where(dl <= dr, pl, pr)
    d_min = np.minimum(dr, dl)

    ok_mask = d_min <= tolerance_us
    n_unmatched = int(np.sum(~ok_mask))
    matched_sorted = best_sorted_idx[ok_mask]
    matched_indices = sorted_order[matched_sorted] if sorted_order is not None else matched_sorted
    max_delta_us = float(np.max(d_min[ok_mask])) if np.any(ok_mask) else 0.0
    return matched_indices.astype(np.int64), max_delta_us, n_unmatched


def resolve_curated_assignments(
    tfile_entries: list[dict[str, Any]],
    n_ntt: int,
    stem: str,
    overlap_policy: str,
    curated_only: bool,
) -> tuple[np.ndarray, np.ndarray, list[dict[str, Any]], list[dict[str, Any]]]:
    """Resolve curated T-file spike index lists into Phy cluster assignments + overlap diagnostics."""
    overlap_records: list[dict[str, Any]] = []
    index_counts = np.zeros(n_ntt, dtype=np.int32)
    for entry in tfile_entries:
        idx = entry["matched_indices"]
        if len(idx) > 0:
            np.add.at(index_counts, idx, 1)

    n_overlap_spikes = int(np.sum(index_counts >= 2))
    if n_overlap_spikes > 0:
        sets = [set(e["matched_indices"].tolist()) for e in tfile_entries]
        for i in range(len(tfile_entries)):
            for j in range(i + 1, len(tfile_entries)):
                ov = len(sets[i] & sets[j])
                if ov > 0:
                    overlap_records.append(
                        {
                            "tetrode_stem": stem,
                            "file_a": tfile_entries[i]["name"],
                            "file_b": tfile_entries[j]["name"],
                            "overlap_spikes": int(ov),
                        }
                    )
        logger.warning(
            f"    [{stem}] Detected {n_overlap_spikes:,} overlapping spikes across {len(overlap_records)} "
            f"T-file pair(s); applying overlap_policy='{overlap_policy}'."
        )

    emitted_local_list: list[np.ndarray] = []
    emitted_local_cid_list: list[np.ndarray] = []
    cluster_metas: list[dict[str, Any]] = []
    assigned_mask = np.zeros(n_ntt, dtype=bool)

    if overlap_policy == "duplicate":
        for cid, entry in enumerate(tfile_entries):
            idx = entry["matched_indices"]
            if len(idx) == 0:
                continue
            assigned_mask[idx] = True
            emitted_local_list.append(idx)
            emitted_local_cid_list.append(np.full(len(idx), len(cluster_metas), dtype=np.int32))
            cluster_metas.append(
                {
                    "group": "mua" if entry["is_mua"] else "good",
                    "l_ratio": entry["l_ratio"],
                    "isolation_distance": entry["isolation_distance"],
                    "mclust_source": "curated_tfile_mua" if entry["is_mua"] else "curated_tfile",
                    "mclust_file": entry["name"],
                }
            )
    else:
        owner = np.full(n_ntt, -1, dtype=np.int32)
        if overlap_policy == "smallest-wins":
            order_entries = sorted(
                enumerate(tfile_entries),
                key=lambda item: (len(item[1]["matched_indices"]), item[0]),
            )
            # Assign largest first, smallest last so smallest overwrites nested subsets cleanly
            iter_entries = list(reversed(order_entries))
        elif overlap_policy == "last-wins":
            iter_entries = list(enumerate(tfile_entries))
        elif overlap_policy == "first-wins":
            iter_entries = list(reversed(list(enumerate(tfile_entries))))
        else:
            raise ValueError(f"Unsupported --overlap-policy: {overlap_policy}")

        for orig_pos, entry in iter_entries:
            idx = entry["matched_indices"]
            if len(idx) > 0:
                owner[idx] = orig_pos

        for orig_pos, entry in enumerate(tfile_entries):
            idx = np.flatnonzero(owner == orig_pos).astype(np.int64)
            if len(idx) == 0:
                logger.warning(f"    [{stem}] {entry['name']} has 0 spikes after '{overlap_policy}' resolution; skipping.")
                continue
            assigned_mask[idx] = True
            emitted_local_list.append(idx)
            emitted_local_cid_list.append(np.full(len(idx), len(cluster_metas), dtype=np.int32))
            cluster_metas.append(
                {
                    "group": "mua" if entry["is_mua"] else "good",
                    "l_ratio": entry["l_ratio"],
                    "isolation_distance": entry["isolation_distance"],
                    "mclust_source": "curated_tfile_mua" if entry["is_mua"] else "curated_tfile",
                    "mclust_file": entry["name"],
                }
            )

    if not curated_only:
        unassigned_idx = np.flatnonzero(~assigned_mask).astype(np.int64)
        if len(unassigned_idx) > 0:
            emitted_local_list.append(unassigned_idx)
            emitted_local_cid_list.append(np.full(len(unassigned_idx), len(cluster_metas), dtype=np.int32))
            cluster_metas.append(
                {
                    "group": "noise",
                    "l_ratio": float("nan"),
                    "isolation_distance": float("nan"),
                    "mclust_source": "curated_unassigned_noise",
                    "mclust_file": f"{stem}.ntt#unassigned",
                }
            )

    if not emitted_local_list:
        return (
            np.zeros(0, dtype=np.int64),
            np.zeros(0, dtype=np.int32),
            [],
            overlap_records,
        )

    emitted_local_indices = np.concatenate(emitted_local_list).astype(np.int64)
    emitted_local_cids = np.concatenate(emitted_local_cid_list).astype(np.int32)
    return emitted_local_indices, emitted_local_cids, cluster_metas, overlap_records


def _find_fd_dir(input_dir: Path) -> Path | None:
    direct = input_dir / "FD"
    if direct.is_dir():
        return direct
    for p in input_dir.iterdir():
        if p.is_dir() and p.name.lower() == "fd":
            return p
    return None


def load_mclust_kkwik_assignments(
    input_dir: Path,
    stem: str,
    n_ntt: int,
) -> tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]:
    """Load RunClustBatch `FD/<stem>.KKmat.<k>` and `FD/<stem>.clu.<k>` assignments."""
    fd_dir = _find_fd_dir(input_dir)
    if fd_dir is None:
        raise FileNotFoundError(f"FD directory not found inside {input_dir} for KlustaKwik mode.")

    clu_re = re.compile(rf"^{re.escape(stem)}\.clu\.(\d+)$")
    splits: list[tuple[int, Path]] = []
    for p in fd_dir.iterdir():
        if not p.is_file():
            continue
        m = clu_re.match(p.name)
        if m:
            splits.append((int(m.group(1)), p))
    splits.sort(key=lambda x: x[0])

    if not splits:
        raise FileNotFoundError(f"No {stem}.clu.<k> files found in {fd_dir}")

    assigned_mask = np.zeros(n_ntt, dtype=bool)
    emitted_local_list: list[np.ndarray] = []
    emitted_local_cid_list: list[np.ndarray] = []
    cluster_metas: list[dict[str, Any]] = []

    for split_k, clu_path in splits:
        with open(clu_path, "r", encoding="utf-8", errors="replace") as f:
            lines = [int(tok) for tok in f.read().split() if tok]
        if len(lines) < 2:
            continue
        labels = np.asarray(lines[1:], dtype=np.int32)

        kkmat_path = fd_dir / f"{stem}.KKmat.{split_k}"
        if kkmat_path.is_file():
            mat = sio.loadmat(str(kkmat_path), simplify_cells=True)
            if "spikesToInclude" not in mat:
                raise KeyError(f"Missing 'spikesToInclude' in {kkmat_path}")
            ntt_indices = np.asarray(mat["spikesToInclude"], dtype=np.int64).ravel() - 1
        elif len(labels) == n_ntt:
            ntt_indices = np.arange(n_ntt, dtype=np.int64)
        else:
            raise FileNotFoundError(
                f"Missing {kkmat_path.name} and {clu_path.name} length ({len(labels)}) != n_ntt ({n_ntt})."
            )

        if len(ntt_indices) != len(labels):
            raise ValueError(
                f"Length mismatch on {stem} split {split_k}: spikesToInclude={len(ntt_indices)} != clu={len(labels)}"
            )
        if np.any(ntt_indices < 0) or np.any(ntt_indices >= n_ntt):
            raise ValueError(f"Out-of-bounds spikesToInclude in {kkmat_path.name} for n_ntt={n_ntt}")

        assigned_mask[ntt_indices] = True
        uniq_cids = sorted(int(c) for c in np.unique(labels))
        local_cid_map = np.empty(len(labels), dtype=np.int32)
        for orig_cid in uniq_cids:
            new_cid = len(cluster_metas)
            local_cid_map[labels == orig_cid] = new_cid
            cluster_metas.append(
                {
                    "group": "unsorted",
                    "l_ratio": float("nan"),
                    "isolation_distance": float("nan"),
                    "mclust_source": "kkwik_clu",
                    "mclust_file": f"{clu_path.name}#{orig_cid}",
                }
            )
        emitted_local_list.append(ntt_indices)
        emitted_local_cid_list.append(local_cid_map)

    unassigned_idx = np.flatnonzero(~assigned_mask).astype(np.int64)
    if len(unassigned_idx) > 0:
        emitted_local_list.append(unassigned_idx)
        emitted_local_cid_list.append(np.full(len(unassigned_idx), len(cluster_metas), dtype=np.int32))
        cluster_metas.append(
            {
                "group": "noise",
                "l_ratio": float("nan"),
                "isolation_distance": float("nan"),
                "mclust_source": "kkwik_unassigned_noise",
                "mclust_file": f"{stem}.ntt#unassigned",
            }
        )

    return (
        np.concatenate(emitted_local_list).astype(np.int64),
        np.concatenate(emitted_local_cid_list).astype(np.int32),
        cluster_metas,
    )


# =============================================================================
# Waveform Calibration, Baseline Zeroing & 12D Per-Wire PCA (Memmap Streaming)
# =============================================================================
def resolve_tetrode_wire_gains(
    t_idx: int,
    ntt_meta: dict[str, Any],
    plx_cal: dict[str, Any] | None,
    uv_per_bit_override: float | None,
) -> tuple[np.ndarray, str]:
    """Resolve 4-wire ADC -> microvolt scaling factors with strict provenance."""
    if uv_per_bit_override is not None:
        return np.full(4, float(uv_per_bit_override), dtype=np.float32), "cli_uv_per_bit"
    if ntt_meta.get("ad_bit_volts_uv") is not None:
        return np.asarray(ntt_meta["ad_bit_volts_uv"][:4], dtype=np.float32), "ntt_ADBitVolts"
    if plx_cal is not None:
        ch_gains = plx_cal.get("channel_gains_uv", {})
        phys_chans = [4 * t_idx + 1 + w for w in range(4)]
        if all(ch in ch_gains for ch in phys_chans):
            return np.array([ch_gains[ch] for ch in phys_chans], dtype=np.float32), "plx_header_gain"
    return np.ones(4, dtype=np.float32), "raw_adc_counts"


def stream_calibrated_ntt_waveforms_and_pca(
    ntt_arr: np.memmap | np.ndarray,
    wire_gains_uv: np.ndarray,
    subtract_baseline: bool,
    pre_pts: int,
    npca_per_channel: int,
    wf_path: Path,
    feat_path: Path,
) -> tuple[np.ndarray, np.ndarray]:
    """Stream `.ntt` int16 snippets into float32 uV memmap, compute amplitudes & per-wire PCA."""
    n_spk = len(ntt_arr)
    n_pts = 32
    n_wires = 4
    wf_mmap = np.lib.format.open_memmap(wf_path, mode="w+", dtype=np.float32, shape=(n_spk, n_pts, n_wires))
    feat_mmap = np.lib.format.open_memmap(
        feat_path, mode="w+", dtype=np.float32, shape=(n_spk, npca_per_channel, n_wires)
    )
    spike_amplitudes_uv = np.empty(n_spk, dtype=np.float32)

    try:
        gain_row = wire_gains_uv.astype(np.float32)[None, None, :]
        for c_s in range(0, n_spk, 50000):
            c_e = min(c_s + 50000, n_spk)
            chunk = ntt_arr["snData"][c_s:c_e].astype(np.float32) * gain_row
            if subtract_baseline and pre_pts > 0:
                chunk -= np.median(chunk[:, :pre_pts, :], axis=1, keepdims=True)
            wf_mmap[c_s:c_e] = chunk
            p2p = np.max(chunk, axis=1) - np.min(chunk, axis=1)
            spike_amplitudes_uv[c_s:c_e] = np.max(p2p, axis=1).astype(np.float32)
        wf_mmap.flush()

        # Estimate robust per-wire baseline noise sigma
        sample_step = max(1, n_spk // 50000)
        base_sub = np.asarray(wf_mmap[::sample_step, : max(1, pre_pts), :], dtype=np.float32)
        wire_mad_scales = np.array(
            [compute_mad_noise_sigma(base_sub[:, :, w]) for w in range(n_wires)],
            dtype=np.float32,
        )
        del base_sub

        # Fit per-wire PCA on strided subsample (<= 200,000 spikes), then stream transform
        fit_step = max(1, n_spk // 200000)
        fit_wf = np.asarray(wf_mmap[::fit_step], dtype=np.float32)
        pcas: list[decomposition.PCA | None] = []
        for w in range(n_wires):
            x_w = fit_wf[:, :, w]
            if len(x_w) >= npca_per_channel:
                pca = decomposition.PCA(n_components=npca_per_channel, svd_solver="full")
                pca.fit(x_w)
                pcas.append(pca)
            else:
                pcas.append(None)
        del fit_wf

        for c_s in range(0, n_spk, 50000):
            c_e = min(c_s + 50000, n_spk)
            wf_c = np.asarray(wf_mmap[c_s:c_e], dtype=np.float32)
            for w in range(n_wires):
                if pcas[w] is not None:
                    feat_mmap[c_s:c_e, :, w] = pcas[w].transform(wf_c[:, :, w]).astype(np.float32)
                else:
                    feat_mmap[c_s:c_e, :, w] = 0.0
        feat_mmap.flush()
    finally:
        close_mmap_safely(wf_mmap)
        close_mmap_safely(feat_mmap)
        del wf_mmap, feat_mmap
        trim_process_memory()

    return spike_amplitudes_uv, wire_mad_scales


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
    """Gather sparse 4-wire waveforms for `SortingAnalyzer.extensions['waveforms']` in low RAM."""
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
    sorting.set_property("isi_violation_rate", np.array([r["isi_violation_rate"] for r in unit_records], dtype=np.float32))
    sorting.set_property("firing_rate", np.array([r["firing_rate"] for r in unit_records], dtype=np.float32))
    sorting.set_property("l_ratio", np.array([r["l_ratio"] for r in unit_records], dtype=np.float32))
    sorting.set_property("isolation_distance", np.array([r["isolation_distance"] for r in unit_records], dtype=np.float32))
    sorting.set_property("mclust_source", np.array([r["mclust_source"] for r in unit_records], dtype=object))
    sorting.set_property("mclust_file", np.array([r["mclust_file"] for r in unit_records], dtype=object))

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
        f"  Computing official SortingAnalyzer extensions across {n_units} clusters "
        f"(up to {sa_max_waveforms_per_unit:,} waveforms/cluster)..."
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
    active_tetrodes: list[int],
    temp_buffer_dir: Path,
    tetrode_global_starts: dict[int, int],
    tetrode_emitted_local_indices: dict[int, np.ndarray],
    orig_to_new_order: np.ndarray,
    n_total: int,
    n_pts: int,
    save_raw_copy: bool,
) -> None:
    """Stream 100% of emitted waveforms into `_phy_spikes_subset.waveforms.npy` via memmap."""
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
                local_idx = tetrode_emitted_local_indices[t_idx]
                n_k = len(local_idx)
                start_g = tetrode_global_starts[t_idx]
                dest_idx = orig_to_new_order[start_g : start_g + n_k]
                for c_s in range(0, n_k, 50000):
                    c_e = min(c_s + 50000, n_k)
                    sub_wf_mmap[dest_idx[c_s:c_e]] = wf_k[local_idx[c_s:c_e]]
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
    """Validate Phy folder via `phylib.io.model.load_model` inside an isolated subprocess."""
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
# Main MClust -> Phy Conversion Pipeline
# =============================================================================
def convert_mclust_directory_to_phy(
    input_dir: str | Path,
    output_dir: str | Path,
    mode: str = "auto",
    overlap_policy: str = "duplicate",
    curated_only: bool = False,
    n_channels: int | None = None,
    tetrodes_spec: str | None = None,
    ntt_stems_spec: str | None = None,
    plx_path: str | None = None,
    no_plx_calibration: bool = False,
    uv_per_bit: float | None = None,
    sampling_rate_override: float | None = None,
    recording_duration_sec_override: float | None = None,
    subtract_baseline: bool = True,
    t_match_tolerance_us: float = 150.0,
    npca_per_channel: int = 3,
    waveform_samples_per_cluster: int = 500,
    export_all_waveforms: bool = False,
    save_full_waveforms: bool = False,
    probe_pitch: float = 25.0,
    max_threads: int | None = None,
    random_seed: int = 42,
) -> Path:
    t0_wall = time.time()
    in_dir = Path(input_dir).resolve()
    out_dir = Path(output_dir).resolve()
    if not in_dir.is_dir():
        raise FileNotFoundError(f"MClust input directory not found: {in_dir}")

    staging_dir = out_dir.parent / f"._{out_dir.name}_staging_{os.getpid()}"
    if staging_dir.exists():
        shutil.rmtree(staging_dir)
    staging_dir.mkdir(parents=True, exist_ok=True)
    log_path = staging_dir / "conversion.log"
    setup_pipeline_logging(log_path)

    logger.info("=" * 72)
    logger.info("MClust 4.4 -> Official SpikeInterface / Phy 2.1.0 Converter")
    logger.info(f"Input  : {in_dir}")
    logger.info(f"Output : {out_dir}")
    logger.info(f"Mode   : {mode} | OverlapPolicy={overlap_policy} | CuratedOnly={curated_only}")
    logger.info("=" * 72)

    try:
        plx_cal = resolve_plx_calibration(
            input_dir=in_dir,
            plx_path_override=plx_path,
            no_plx_calibration=no_plx_calibration,
        )
        if plx_cal is not None:
            logger.info(
                f"  Sibling PLX header calibration: {Path(plx_cal['plx_path']).name} "
                f"(v{plx_cal['version']}, fs={plx_cal['ad_freq']:.0f} Hz, "
                f"Wave={plx_cal['n_pts_wave']}, PreThr={plx_cal['n_pre_thr']}, "
                f"Dur={plx_cal['duration_sec']:.2f} s)"
            )
        else:
            logger.info("  Sibling PLX calibration: disabled or not found (using .ntt header / CLI / raw ADC).")

        tetrode_recs, resolved_n_channels = discover_ntt_tetrodes(
            input_dir=in_dir,
            n_channels_override=n_channels,
            plx_cal=plx_cal,
        )
        n_tetrodes = resolved_n_channels // 4
        selected_tetrodes = parse_tetrode_selection(tetrodes_spec, n_tetrodes)
        stem_filter: set[str] | None = None
        if ntt_stems_spec is not None and ntt_stems_spec.strip():
            stem_filter = {s.strip() for s in ntt_stems_spec.split(",") if s.strip()}

        # Sampling rate resolution: CLI > PLX > NTT header > 40000.0
        ntt_sr = next((r["header_sampling_rate"] for r in tetrode_recs if r.get("header_sampling_rate")), None)
        if sampling_rate_override is not None and sampling_rate_override > 0:
            sampling_rate = float(sampling_rate_override)
            sr_source = "cli"
        elif plx_cal is not None and plx_cal["ad_freq"] > 0:
            sampling_rate = float(plx_cal["ad_freq"])
            sr_source = "plx_header"
        elif ntt_sr is not None and ntt_sr > 0:
            sampling_rate = float(ntt_sr)
            sr_source = "ntt_header"
        else:
            sampling_rate = 40000.0
            sr_source = "default_40khz"

        if plx_cal is not None and plx_cal["n_pts_wave"] > 1:
            effective_pre_thr = int(round((plx_cal["n_pre_thr"] - 1) * 31.0 / (plx_cal["n_pts_wave"] - 1)))
        else:
            effective_pre_thr = 8

        logger.info(
            f"  Discovered {len(tetrode_recs)} .ntt tetrode(s) -> n_channels={resolved_n_channels}, "
            f"sampling_rate={sampling_rate:.0f} Hz [{sr_source}], effective_pre_thr={effective_pre_thr}"
        )

        temp_buffer_dir = staging_dir / "_temp_tetrode_buffers"
        temp_buffer_dir.mkdir(parents=True, exist_ok=True)

        active_tetrodes: list[int] = []
        tetrode_global_starts: dict[int, int] = {}
        tetrode_emitted_local_indices: dict[int, np.ndarray] = {}
        all_spike_times_list: list[np.ndarray] = []
        all_spike_clusters_list: list[np.ndarray] = []
        all_spike_amplitudes_uv_list: list[np.ndarray] = []
        all_tetrode_ids_list: list[np.ndarray] = []
        all_local_indices_list: list[np.ndarray] = []

        unit_records: list[dict[str, Any]] = []
        overlap_diagnostics: list[dict[str, Any]] = []
        tetrode_summaries: list[dict[str, Any]] = []

        phy_unit_counter = 0
        global_event_counter = 0
        max_ntt_ts_us_seen = 0
        refractory_samples = int(0.0015 * sampling_rate)
        pre_pts = 5

        for rec in tetrode_recs:
            t_idx = rec["t_idx"]
            tetrode_num = rec["tetrode_num"]
            stem = rec["stem"]
            if tetrode_num not in selected_tetrodes:
                continue
            if stem_filter is not None and stem not in stem_filter:
                continue

            ntt_arr, ntt_meta = open_ntt_memmap(rec["ntt_path"])
            try:
                n_ntt = int(ntt_meta["n_records"])
                if n_ntt == 0:
                    logger.info(f"  Tetrode {tetrode_num:2d} ({stem}): 0 records, skipping.")
                    continue

                ntt_ts_us = np.asarray(ntt_arr["qwTimeStamp"], dtype=np.int64)
                ntt_max_us = int(np.max(ntt_ts_us))
                max_ntt_ts_us_seen = max(max_ntt_ts_us_seen, ntt_max_us)

                tfiles = discover_mclust_tfiles(in_dir, stem)
                use_curated = False
                if mode == "curated":
                    if not tfiles:
                        raise FileNotFoundError(f"Mode 'curated' requested, but no T-files found for {stem} in {in_dir}")
                    use_curated = True
                elif mode == "kkwik":
                    use_curated = False
                else:  # auto
                    use_curated = len(tfiles) > 0

                if use_curated:
                    is_mono = bool(np.all(np.diff(ntt_ts_us) >= 0))
                    if is_mono:
                        sorted_order = None
                        ntt_ts_sorted = ntt_ts_us
                    else:
                        sorted_order = np.argsort(ntt_ts_us, kind="mergesort")
                        ntt_ts_sorted = ntt_ts_us[sorted_order]

                    tfile_entries: list[dict[str, Any]] = []
                    total_unmatched = 0
                    max_delta_seen = 0.0
                    for tf in tfiles:
                        tf_us = read_mclust_tfile_us(tf["path"], ntt_max_ts_us=ntt_max_us)
                        matched_idx, max_d, n_unmatched = match_tfile_to_ntt(
                            ntt_ts_us=ntt_ts_us,
                            tfile_ts_us=tf_us,
                            tolerance_us=t_match_tolerance_us,
                            sorted_order=sorted_order,
                            ntt_ts_sorted=ntt_ts_sorted,
                        )
                        total_unmatched += n_unmatched
                        max_delta_seen = max(max_delta_seen, max_d)
                        l_ratio, iso_dist = read_mclust_cluqual(tf["path"])
                        tfile_entries.append(
                            {
                                **tf,
                                "matched_indices": matched_idx,
                                "l_ratio": l_ratio,
                                "isolation_distance": iso_dist,
                            }
                        )
                    if total_unmatched > 0:
                        logger.warning(
                            f"    [{stem}] {total_unmatched} T-file timestamp(s) exceeded tolerance {t_match_tolerance_us} us."
                        )

                    emitted_local_idx, emitted_local_cids, clu_metas, ov_recs = resolve_curated_assignments(
                        tfile_entries=tfile_entries,
                        n_ntt=n_ntt,
                        stem=stem,
                        overlap_policy=overlap_policy,
                        curated_only=curated_only,
                    )
                    overlap_diagnostics.extend(ov_recs)
                    source_kind = "curated_tfiles"
                else:
                    emitted_local_idx, emitted_local_cids, clu_metas = load_mclust_kkwik_assignments(
                        input_dir=in_dir,
                        stem=stem,
                        n_ntt=n_ntt,
                    )
                    max_delta_seen = 0.0
                    source_kind = "kkwik_clu"

                n_emitted = len(emitted_local_idx)
                if n_emitted == 0 or not clu_metas:
                    logger.info(f"  Tetrode {tetrode_num:2d} ({stem}): 0 emitted spikes, skipping.")
                    continue

                wire_gains_uv, gain_source = resolve_tetrode_wire_gains(
                    t_idx=t_idx,
                    ntt_meta=ntt_meta,
                    plx_cal=plx_cal,
                    uv_per_bit_override=uv_per_bit,
                )

                wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
                feat_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_feat.npy"
                ntt_amps_uv, wire_mad_scales = stream_calibrated_ntt_waveforms_and_pca(
                    ntt_arr=ntt_arr,
                    wire_gains_uv=wire_gains_uv,
                    subtract_baseline=subtract_baseline,
                    pre_pts=pre_pts,
                    npca_per_channel=npca_per_channel,
                    wf_path=wf_path,
                    feat_path=feat_path,
                )

                emitted_ts_ticks = np.round(ntt_ts_us[emitted_local_idx] * (sampling_rate / 1e6)).astype(np.int64)
                emitted_amps_uv = ntt_amps_uv[emitted_local_idx]
                emitted_global_cids = (emitted_local_cids + phy_unit_counter).astype(np.int32)
                phy_chans = [4 * t_idx + w for w in range(4)]

                wf_mmap_ro = np.load(wf_path, mmap_mode="r")
                try:
                    for local_cid, cmeta in enumerate(clu_metas):
                        mask_c = emitted_local_cids == local_cid
                        n_c = int(np.sum(mask_c))
                        local_rows_c = emitted_local_idx[mask_c]
                        if n_c > 5000:
                            step = max(1, n_c // 5000)
                            tpl_wf = np.median(wf_mmap_ro[local_rows_c[::step][:5000]], axis=0)
                        elif n_c > 0:
                            tpl_wf = np.median(wf_mmap_ro[local_rows_c], axis=0)
                        else:
                            tpl_wf = np.zeros((32, 4), dtype=np.float32)

                        wire_p2p = np.ptp(tpl_wf, axis=0)
                        dom_wire = int(np.argmax(wire_p2p))
                        p2p_uv = float(wire_p2p[dom_wire])
                        snr = float(p2p_uv / max(float(wire_mad_scales[dom_wire]), 1e-3))

                        ts_c = np.sort(emitted_ts_ticks[mask_c])
                        isi_rate = (
                            float(np.sum(np.diff(ts_c) < refractory_samples)) / max(1, n_c - 1)
                            if n_c > 1
                            else 0.0
                        )

                        unit_records.append(
                            {
                                "phy_cid": phy_unit_counter,
                                "tetrode": tetrode_num,
                                "tetrode_stem": stem,
                                "phy_chans": phy_chans,
                                "primary_ch": phy_chans[dom_wire],
                                "n_spikes": n_c,
                                "p2p_uv": p2p_uv,
                                "snr": snr,
                                "isi_violation_rate": isi_rate,
                                "firing_rate": float("nan"),
                                "l_ratio": cmeta["l_ratio"],
                                "isolation_distance": cmeta["isolation_distance"],
                                "group": cmeta["group"],
                                "mclust_source": cmeta["mclust_source"],
                                "mclust_file": cmeta["mclust_file"],
                            }
                        )
                        phy_unit_counter += 1
                finally:
                    close_mmap_safely(wf_mmap_ro)
                    del wf_mmap_ro

                active_tetrodes.append(t_idx)
                tetrode_global_starts[t_idx] = global_event_counter
                tetrode_emitted_local_indices[t_idx] = emitted_local_idx
                global_event_counter += n_emitted

                all_spike_times_list.append(emitted_ts_ticks)
                all_spike_clusters_list.append(emitted_global_cids)
                all_spike_amplitudes_uv_list.append(emitted_amps_uv)
                all_tetrode_ids_list.append(np.full(n_emitted, t_idx, dtype=np.int16))
                all_local_indices_list.append(emitted_local_idx.astype(np.int32))

                tetrode_summaries.append(
                    {
                        "tetrode": tetrode_num,
                        "stem": stem,
                        "source_mode": source_kind,
                        "n_ntt_records": n_ntt,
                        "n_emitted_spikes": n_emitted,
                        "n_clusters": len(clu_metas),
                        "gain_source": gain_source,
                        "wire_gains_uv": [float(g) for g in wire_gains_uv],
                        "max_tfile_match_delta_us": max_delta_seen,
                    }
                )
                logger.info(
                    f"  Tetrode {tetrode_num:2d} ({stem:10s}): [{source_kind:14s}] "
                    f"{n_ntt:,} ntt -> {n_emitted:,} emitted spikes, {len(clu_metas):2d} clusters "
                    f"(gain={gain_source})"
                )
            finally:
                close_mmap_safely(ntt_arr)
                del ntt_arr
                trim_process_memory()

        if not all_spike_times_list or len(unit_records) == 0:
            raise RuntimeError("No valid spikes/clusters extracted from MClust directory.")

        # Determine recording duration: CLI > PLX > max_ts_us / 1e6
        if recording_duration_sec_override is not None and recording_duration_sec_override > 0:
            rec_duration_sec = float(recording_duration_sec_override)
            dur_source = "cli"
        elif plx_cal is not None and plx_cal.get("duration_sec"):
            rec_duration_sec = float(plx_cal["duration_sec"])
            dur_source = "plx_header"
        else:
            rec_duration_sec = float(max_ntt_ts_us_seen) / 1e6 if max_ntt_ts_us_seen > 0 else None
            dur_source = "max_ntt_timestamp"

        if rec_duration_sec is not None and rec_duration_sec > 0:
            for r in unit_records:
                r["firing_rate"] = float(r["n_spikes"]) / rec_duration_sec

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

        n_pts = 32
        n_total_samples = int(spike_times[-1]) + n_pts + 1
        if rec_duration_sec is not None and rec_duration_sec > 0:
            n_total_samples = max(n_total_samples, int(round(rec_duration_sec * sampling_rate)))
        np.clip(spike_times, 0, n_total_samples - 1, out=spike_times)

        probe, probegroup = create_tetrode_probegroup(n_channels=resolved_n_channels, pitch=probe_pitch)
        channel_shanks = probe.shank_ids.astype(np.int32)

        if export_all_waveforms:
            sa_wf_max = max(r["n_spikes"] for r in unit_records) if n_total <= 250000 else 2000
            use_si_phy_waveforms = n_total <= 250000
        else:
            sa_wf_max = max(1, int(waveform_samples_per_cluster))
            use_si_phy_waveforms = True

        build_official_sorting_analyzer(
            spike_times=spike_times,
            phy_spike_clusters=phy_spike_clusters,
            sorted_tetrode_ids=sorted_tetrode_ids,
            sorted_local_indices=sorted_local_indices,
            unit_records=unit_records,
            temp_buffer_dir=temp_buffer_dir,
            n_channels=resolved_n_channels,
            n_pts=n_pts,
            effective_pre_thr=effective_pre_thr,
            sampling_rate=sampling_rate,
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
            additional_properties=[
                "tetrode",
                "snr",
                "p2p_uv",
                "isi_violation_rate",
                "firing_rate",
                "l_ratio",
                "isolation_distance",
                "mclust_source",
                "mclust_file",
            ],
        )
        del sa_reloaded
        trim_process_memory()

        if not use_si_phy_waveforms:
            logger.info(f"  Streaming 100% waveforms ({n_total:,} spikes) to Phy subset...")
            _stream_100pct_phy_waveforms(
                phy_dir=phy_publish_dir,
                sorted_tetrode_ids=sorted_tetrode_ids,
                active_tetrodes=active_tetrodes,
                temp_buffer_dir=temp_buffer_dir,
                tetrode_global_starts=tetrode_global_starts,
                tetrode_emitted_local_indices=tetrode_emitted_local_indices,
                orig_to_new_order=orig_to_new_order,
                n_total=n_total,
                n_pts=n_pts,
                save_raw_copy=save_full_waveforms,
            )
        elif save_full_waveforms:
            raw_mmap = np.lib.format.open_memmap(
                phy_publish_dir / "raw_waveforms.npy",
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
                        local_idx = tetrode_emitted_local_indices[t_idx]
                        n_k = len(local_idx)
                        start_g = tetrode_global_starts[t_idx]
                        dest_idx = orig_to_new_order[start_g : start_g + n_k]
                        for c_s in range(0, n_k, 50000):
                            c_e = min(c_s + 50000, n_k)
                            raw_mmap[dest_idx[c_s:c_e]] = wf_k[local_idx[c_s:c_e]]
                    finally:
                        close_mmap_safely(wf_k)
                        del wf_k
            finally:
                close_mmap_safely(raw_mmap)
                del raw_mmap

        for t_idx in active_tetrodes:
            wf_path = temp_buffer_dir / f"tetrode_{t_idx:02d}_wf.npy"
            if wf_path.exists():
                wf_path.unlink()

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
                    local_idx = tetrode_emitted_local_indices[t_idx]
                    n_k = len(local_idx)
                    start_g = tetrode_global_starts[t_idx]
                    dest_idx = orig_to_new_order[start_g : start_g + n_k]
                    for c_s in range(0, n_k, 50000):
                        c_e = min(c_s + 50000, n_k)
                        pc_mmap[dest_idx[c_s:c_e]] = feat_k[local_idx[c_s:c_e]]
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

        # Physical uV amplitudes + identity whitening + shank map + ProbeInterface JSON
        np.save(phy_publish_dir / "amplitudes.npy", spike_amplitudes_uv[:, np.newaxis])
        np.save(phy_publish_dir / "spike_amplitude_uv.npy", spike_amplitudes_uv)
        whitening_eye = np.eye(resolved_n_channels, dtype=np.float32)
        np.save(phy_publish_dir / "whitening_mat.npy", whitening_eye)
        np.save(phy_publish_dir / "whitening_mat_inv.npy", whitening_eye)
        np.save(phy_publish_dir / "channel_shanks.npy", channel_shanks)
        pi.write_probeinterface(phy_publish_dir / "probeinterface_probe.json", probegroup)

        with open(phy_publish_dir / "cluster_group.tsv", "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["cluster_id", "group"])
            for r in unit_records:
                writer.writerow([r["phy_cid"], r["group"]])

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
            writer.writerow(
                [
                    "cluster_id",
                    "group",
                    "n_spikes",
                    "ch",
                    "tetrode",
                    "tetrode_stem",
                    "p2p_uv",
                    "snr",
                    "isi_violation_rate",
                    "firing_rate",
                    "l_ratio",
                    "isolation_distance",
                    "mclust_source",
                    "mclust_file",
                ]
            )
            for r in unit_records:
                fr_str = f"{r['firing_rate']:.2f}" if np.isfinite(r["firing_rate"]) else "nan"
                lr_str = f"{r['l_ratio']:.4f}" if np.isfinite(r["l_ratio"]) else "nan"
                iso_str = f"{r['isolation_distance']:.2f}" if np.isfinite(r["isolation_distance"]) else "nan"
                writer.writerow(
                    [
                        r["phy_cid"],
                        r["group"],
                        r["n_spikes"],
                        r["primary_ch"],
                        r["tetrode"],
                        r["tetrode_stem"],
                        f"{r['p2p_uv']:.1f}",
                        f"{r['snr']:.2f}",
                        f"{r['isi_violation_rate']:.4f}",
                        fr_str,
                        lr_str,
                        iso_str,
                        r["mclust_source"],
                        r["mclust_file"],
                    ]
                )

        conv_metadata = {
            "pipeline_script": "convert_mclust_to_phy.py",
            "timestamp": datetime.now().isoformat(),
            "input_dir": str(in_dir),
            "output_dir": str(out_dir),
            "plx_calibration": plx_cal,
            "sampling_frequency_hz": sampling_rate,
            "sampling_frequency_source": sr_source,
            "recording_duration_sec": rec_duration_sec,
            "recording_duration_source": dur_source,
            "num_points_wave": n_pts,
            "effective_pre_thr": effective_pre_thr,
            "parameters": {
                "mode": mode,
                "overlap_policy": overlap_policy,
                "curated_only": curated_only,
                "n_channels": resolved_n_channels,
                "tetrodes": sorted(selected_tetrodes),
                "ntt_stems": sorted(stem_filter) if stem_filter else None,
                "no_plx_calibration": no_plx_calibration,
                "uv_per_bit": uv_per_bit,
                "subtract_baseline": subtract_baseline,
                "t_match_tolerance_us": t_match_tolerance_us,
                "npca_per_channel": npca_per_channel,
                "waveform_samples_per_cluster": "all" if export_all_waveforms else waveform_samples_per_cluster,
                "all_waveforms": export_all_waveforms,
                "save_full_waveforms": save_full_waveforms,
                "probe_pitch_um": probe_pitch,
                "max_threads": max_threads,
                "random_seed": random_seed,
            },
            "summary": {
                "total_emitted_spikes": n_total,
                "n_clusters_exported": n_units,
                "group_counts": {
                    grp: sum(1 for r in unit_records if r["group"] == grp)
                    for grp in ("good", "mua", "unsorted", "noise")
                },
                "tetrodes": tetrode_summaries,
                "curated_overlaps": overlap_diagnostics,
            },
        }
        with open(phy_publish_dir / "conversion_metadata.json", "w", encoding="utf-8") as f:
            json.dump(conv_metadata, f, indent=2, ensure_ascii=False)

        if n_units == 1:
            logger.warning(
                "  Only 1 cluster exported; note that upstream `phylib.io.model.load_model` has a known "
                "squeeze() quirk when n_templates == 1."
            )
        else:
            logger.info("  Verifying staged Phy directory with `phylib.io.model.load_model`...")
            verify_phy_in_subprocess(
                phy_publish_dir,
                expected_spikes=n_total,
                expected_units=n_units,
                has_pc=True,
            )

        if out_dir.exists():
            backup_dir = out_dir.parent / f"._{out_dir.name}_backup_{os.getpid()}"
            if backup_dir.exists():
                shutil.rmtree(backup_dir)
            shutil.move(str(out_dir), str(backup_dir))
            try:
                shutil.move(str(phy_publish_dir), str(out_dir))
                shutil.rmtree(backup_dir)
            except Exception:
                if not out_dir.exists() and backup_dir.exists():
                    shutil.move(str(backup_dir), str(out_dir))
                raise
        else:
            out_dir.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(phy_publish_dir), str(out_dir))

        if temp_buffer_dir.exists():
            shutil.rmtree(temp_buffer_dir, ignore_errors=True)
        for handler in list(logger.handlers):
            handler.close()
            logger.removeHandler(handler)
        if log_path.exists():
            shutil.move(str(log_path), str(out_dir / "conversion.log"))
        if staging_dir.exists():
            shutil.rmtree(staging_dir, ignore_errors=True)

        elapsed = time.time() - t0_wall
        print(
            f"[DONE] MClust -> Phy conversion complete in {elapsed:.1f}s: "
            f"{n_total:,} spikes, {n_units} clusters -> {out_dir}"
        )
        return out_dir
    except Exception:
        for handler in list(logger.handlers):
            try:
                handler.close()
                logger.removeHandler(handler)
            except Exception:
                pass
        raise


# =============================================================================
# CLI Entry Point
# =============================================================================
def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Convert MClust 4.4 (RunClustBatch + optional manual curation) directory to official Phy 2.1.0 format.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input-dir", required=True, help="MClust 4.4 directory containing .ntt, FD/*.clu, and/or .t64/.t files.")
    parser.add_argument("--output-dir", required=True, help="Destination Phy 2.1.0 output directory.")
    parser.add_argument(
        "--mode",
        choices=["auto", "curated", "kkwik"],
        default="auto",
        help="Per-tetrode ingestion mode: auto (curated T-files if present else FD/*.clu), curated, or kkwik.",
    )
    parser.add_argument(
        "--overlap-policy",
        choices=["duplicate", "smallest-wins", "last-wins", "first-wins"],
        default="duplicate",
        help="How to handle spikes present in multiple curated MClust T-files.",
    )
    parser.add_argument(
        "--curated-only",
        action="store_true",
        default=False,
        help="On curated tetrodes, omit unassigned .ntt triggers instead of routing them to a per-tetrode 'noise' cluster.",
    )
    parser.add_argument("--n-channels", type=int, default=None, help="Total channel count (auto-inferred if omitted).")
    parser.add_argument("--tetrodes", type=str, default=None, help="Optional 1-based tetrode subset, e.g. '1,2' or '1-4'.")
    parser.add_argument("--ntt-stems", type=str, default=None, help="Optional comma-separated .ntt stems, e.g. 'TETSPK01U,TETSPK05U'.")
    parser.add_argument("--plx-path", type=str, default=None, help="Optional explicit sibling .plx path for header gain/fs calibration.")
    parser.add_argument(
        "--no-plx-calibration",
        action="store_true",
        default=False,
        help="Disable sibling .plx header gain/fs/duration lookup (pure .ntt mode).",
    )
    parser.add_argument("--uv-per-bit", type=float, default=None, help="Manual ADC->uV multiplier overriding .ntt/.plx headers.")
    parser.add_argument("--sampling-rate", type=float, default=None, help="Sampling rate in Hz (auto from .plx/.ntt else 40000).")
    parser.add_argument("--recording-duration-sec", type=float, default=None, help="Recording duration in seconds (auto from .plx/timestamps).")
    parser.add_argument(
        "--no-subtract-baseline",
        action="store_true",
        default=False,
        help="Disable pre-trigger baseline median subtraction on 32-pt waveforms.",
    )
    parser.add_argument(
        "--t-match-tolerance-us",
        type=float,
        default=150.0,
        help="Timestamp matching tolerance in microseconds between MClust T-files (0.1 ms quantized) and .ntt.",
    )
    parser.add_argument("--npca-per-channel", type=int, default=3, help="Number of PC components per tetrode wire.")
    parser.add_argument("--waveform-samples-per-cluster", type=int, default=500, help="Max waveforms per cluster for SortingAnalyzer.")
    parser.add_argument("--all-waveforms", action="store_true", default=False, help="Export 100%% of waveforms to Phy subset.")
    parser.add_argument("--save-full-waveforms", action="store_true", default=False, help="Also save raw_waveforms.npy for Wave_clus plugin.")
    parser.add_argument("--probe-pitch", type=float, default=25.0, help="Intra-tetrode wire pitch in micrometers.")
    parser.add_argument("--max-threads", type=int, default=None, help="Cap BLAS/OMP/Numba worker threads.")
    parser.add_argument("--random-seed", type=int, default=42, help="Deterministic random seed.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    convert_mclust_directory_to_phy(
        input_dir=args.input_dir,
        output_dir=args.output_dir,
        mode=args.mode,
        overlap_policy=args.overlap_policy,
        curated_only=args.curated_only,
        n_channels=args.n_channels,
        tetrodes_spec=args.tetrodes,
        ntt_stems_spec=args.ntt_stems,
        plx_path=args.plx_path,
        no_plx_calibration=args.no_plx_calibration,
        uv_per_bit=args.uv_per_bit,
        sampling_rate_override=args.sampling_rate,
        recording_duration_sec_override=args.recording_duration_sec,
        subtract_baseline=not args.no_subtract_baseline,
        t_match_tolerance_us=args.t_match_tolerance_us,
        npca_per_channel=args.npca_per_channel,
        waveform_samples_per_cluster=args.waveform_samples_per_cluster,
        export_all_waveforms=args.all_waveforms,
        save_full_waveforms=args.save_full_waveforms,
        probe_pitch=args.probe_pitch,
        max_threads=args.max_threads,
        random_seed=args.random_seed,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
