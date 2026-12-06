"""Unified recording ingestion for SpikeGLX, Open Ephys, Intan, Plexon, Neuralynx, and Binary."""

from __future__ import annotations

import logging
from pathlib import Path

import spikeinterface.full as si

from ..config.models import InputConfig


def _detect_format(data_path: Path) -> str:
    if data_path.is_dir() and any(data_path.glob("traces*.raw")):
        return "binary_folder"
    if data_path.is_file():
        suf = data_path.suffix.lower()
        if suf == ".rhd":
            return "intan_rhd"
        if suf == ".rhs":
            return "intan_rhs"
        if suf in (".plx", ".pl2"):
            return "plexon2" if suf == ".pl2" else "plexon"
        return "binary"

    rhd_files = [f for f in data_path.iterdir() if f.is_file() and f.suffix.lower() == ".rhd"]
    rhs_files = [f for f in data_path.iterdir() if f.is_file() and f.suffix.lower() == ".rhs"]
    if (data_path / "info.rhd").exists() or rhd_files:
        return "intan_rhd"
    if (data_path / "info.rhs").exists() or rhs_files:
        return "intan_rhs"
    if any(data_path.glob("*.meta")) or any(data_path.glob("*.bin")):
        return "spikeglx"
    if (data_path / "structure.oebin").exists() or (data_path / "settings.xml").exists():
        return "openephys"
    if any(data_path.glob("*.ncs")):
        return "neuralynx"
    return "openephys"


def load_raw_recording(
    data_path: Path,
    cfg: InputConfig,
    logger: logging.Logger | None = None,
) -> tuple[si.BaseRecording, str]:
    """Load continuous wideband recording, convert unsigned traces, and apply optional time slice."""
    if not data_path.exists():
        raise FileNotFoundError(f"Recording path does not exist: {data_path}")

    format_map = {
        "spikeglx": si.read_spikeglx,
        "openephys": si.read_openephys,
        "intan_rhd": si.read_intan,
        "intan_rhs": si.read_intan,
        "plexon": si.read_plexon,
        "plexon2": si.read_plexon2,
        "neuralynx": si.read_neuralynx,
        "binary": si.read_binary,
    }

    data_format = _detect_format(data_path) if cfg.data_format == "auto" else cfg.data_format
    eff_intan_stream = cfg.stream_id if cfg.stream_id is not None else "0"
    rec: si.BaseRecording

    if data_format == "binary_folder":
        if logger:
            logger.info("  Loading pre-cached SpikeInterface binary folder...")
        rec = si.load(data_path)
    elif data_format in ("intan_rhd", "intan_rhs") and data_path.is_dir():
        header_rhd = data_path / "info.rhd"
        header_rhs = data_path / "info.rhs"
        if header_rhd.exists():
            if logger:
                logger.info("  Loading Intan dataset with info.rhd header...")
            rec = si.read_intan(file_path=str(header_rhd), stream_id=eff_intan_stream)
        elif header_rhs.exists():
            if logger:
                logger.info("  Loading Intan dataset with info.rhs header...")
            rec = si.read_intan(file_path=str(header_rhs), stream_id=eff_intan_stream)
        else:
            target_suffix = ".rhd" if data_format == "intan_rhd" else ".rhs"
            seg_files = sorted([f for f in data_path.iterdir() if f.is_file() and f.suffix.lower() == target_suffix])
            if not seg_files:
                raise FileNotFoundError(f"No Intan {target_suffix} files found in {data_path}")
            if len(seg_files) == 1:
                if logger:
                    logger.info(f"  Loading single Intan file: {seg_files[0].name}...")
                rec = si.read_intan(file_path=str(seg_files[0]), stream_id=eff_intan_stream)
            else:
                if logger:
                    logger.info(f"  Concatenating {len(seg_files)} Intan segments from {data_path.name}...")
                rec_list = []
                for f in seg_files:
                    try:
                        rec_list.append(si.read_intan(file_path=str(f), stream_id=eff_intan_stream))
                    except Exception as exc:
                        if logger:
                            logger.warning(f"    Failed to read segment {f.name}: {exc}")
                if not rec_list:
                    raise RuntimeError(f"Failed to load any valid Intan segments from {data_path}")
                rec = si.concatenate_recordings(rec_list)
    else:
        if data_format not in format_map:
            raise ValueError(f"Unsupported format '{data_format}'. Supported: {list(format_map.keys())}")
        reader = format_map[data_format]
        if logger:
            logger.info(f"  Loading format: {data_format} using {reader.__name__}...")

        if data_format == "binary":
            if cfg.sampling_frequency is None or cfg.n_channels is None:
                raise ValueError("Binary format requires sampling_frequency and n_channels.")
            bin_kwargs = {
                "file_paths": str(data_path),
                "sampling_frequency": cfg.sampling_frequency,
                "num_channels": cfg.n_channels,
                "dtype": cfg.binary_dtype,
            }
            if cfg.gain_to_uv is not None:
                bin_kwargs["gain_to_uV"] = float(cfg.gain_to_uv)
                bin_kwargs["offset_to_uV"] = 0.0
            rec = reader(**bin_kwargs)
        elif data_format in ("intan_rhd", "intan_rhs"):
            rec = reader(file_path=str(data_path), stream_id=eff_intan_stream)
        elif data_format in ("plexon", "plexon2"):
            extra = {"stream_id": cfg.stream_id} if cfg.stream_id is not None else {}
            rec = reader(file_path=str(data_path), **extra)
        else:
            target = data_path if data_path.is_dir() else data_path.parent
            extra = {"stream_id": cfg.stream_id} if cfg.stream_id is not None else {}
            rec = reader(folder_path=str(target), **extra)

    if rec.dtype.kind == "u":
        if logger:
            logger.info(f"  Converting unsigned {rec.dtype} recording to signed int16 via unsigned_to_signed.")
        rec = si.unsigned_to_signed(rec)

    if cfg.start_sec is not None or cfg.end_sec is not None:
        fs = float(rec.get_sampling_frequency())
        total_frames = rec.get_num_samples()
        s_frame = 0 if cfg.start_sec is None else max(0, int(round(float(cfg.start_sec) * fs)))
        e_frame = total_frames if cfg.end_sec is None else min(total_frames, int(round(float(cfg.end_sec) * fs)))
        if s_frame >= e_frame:
            raise ValueError(f"Invalid time slice [{cfg.start_sec}, {cfg.end_sec}] -> frames [{s_frame}, {e_frame}].")
        rec = rec.frame_slice(start_frame=s_frame, end_frame=e_frame)
        if logger:
            logger.info(f"  Applied time slice: {s_frame / fs:.2f}s - {e_frame / fs:.2f}s ({e_frame - s_frame:,} samples)")

    return rec, data_format
