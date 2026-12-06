"""Composable AP preprocessing: phase shift, artifact removal, filter, bad-channel breaker, denoising."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import spikeinterface.full as si

from ..config.models import PreprocessConfig


@dataclass
class PreprocessResult:
    """Outputs of preprocessing stage: referenced stream (`rec_pre`) and un-referenced clean stream (`rec_clean`)."""

    rec_pre: si.BaseRecording
    rec_clean: si.BaseRecording
    bad_channels: list[str] = field(default_factory=list)
    cache_dir: Path | None = None


def parse_channel_selection(rec: si.BaseRecording, spec: list[str] | str) -> list:
    """Resolve channel IDs or 0-based indices against `rec.get_channel_ids()`."""
    tokens = spec if isinstance(spec, list) else [t.strip() for t in spec.split(",") if t.strip()]
    ch_ids = list(rec.get_channel_ids())
    str_map = {str(cid): cid for cid in ch_ids}
    selected = []
    seen = set()
    for raw_tok in tokens:
        tok = str(raw_tok).strip()
        if not tok:
            continue
        if tok in str_map:
            cid = str_map[tok]
        elif tok.lstrip("-").isdigit():
            idx = int(tok)
            if idx < 0 or idx >= len(ch_ids):
                raise ValueError(f"Channel index {idx} out of range [0, {len(ch_ids) - 1}]")
            cid = ch_ids[idx]
        else:
            raise ValueError(f"Channel '{tok}' not found in recording channel IDs.")
        if cid not in seen:
            selected.append(cid)
            seen.add(cid)
    return selected


def preprocess_recording(
    rec: si.BaseRecording,
    cfg: PreprocessConfig,
    scratch_dir: Path | None = None,
    logger: logging.Logger | None = None,
) -> PreprocessResult:
    """Execute official SpikeInterface preprocessing with bad-channel fraction circuit breaker."""
    rec_work = rec
    if rec_work.dtype.kind == "u":
        rec_work = si.unsigned_to_signed(rec_work)

    if cfg.apply_phase_shift:
        if rec_work.get_property("inter_sample_shift") is not None:
            rec_work = si.phase_shift(rec_work)
            if logger:
                logger.info("  Applied ADC inter-sample phase shift correction.")
        elif logger:
            logger.warning("  apply_phase_shift=True, but 'inter_sample_shift' property missing; skipping.")

    if cfg.artifact_removal != "none":
        rec_work = si.detect_and_remove_artifacts(
            rec_work,
            recording_to_detect=rec_work,
            method=cfg.artifact_removal,
            mode=cfg.artifact_mode,
            method_kwargs=cfg.artifact_method_kwargs or None,
        )
        if logger:
            logger.info(f"  Applied artifact removal (method={cfg.artifact_removal}, mode={cfg.artifact_mode}).")

    if cfg.notch_freq is not None:
        rec_work = si.notch_filter(rec_work, freq=float(cfg.notch_freq), q=float(cfg.notch_q))
        if logger:
            logger.info(f"  Applied notch filter at {cfg.notch_freq} Hz (Q={cfg.notch_q}).")

    if cfg.filter_type == "bandpass":
        rec_filtered = si.bandpass_filter(rec_work, freq_min=float(cfg.freq_min), freq_max=float(cfg.freq_max))
    elif cfg.filter_type == "highpass":
        rec_filtered = si.highpass_filter(rec_work, freq_min=float(cfg.freq_min))
    else:
        rec_filtered = rec_work

    rec_clean = rec_filtered
    removed_bad: list[str] = []

    if cfg.remove_channels:
        manual_bad = parse_channel_selection(rec_clean, cfg.remove_channels)
        if manual_bad:
            if logger:
                logger.info(f"  Manually removing {len(manual_bad)} channel(s): {manual_bad}")
            rec_clean = rec_clean.remove_channels(manual_bad)
            removed_bad.extend(str(c) for c in manual_bad)

    if cfg.detect_bad_channels:
        n_before = rec_clean.get_num_channels()
        try:
            bad_ids, _ = si.detect_bad_channels(rec_clean, method=cfg.bad_channel_method)
        except Exception as exc:
            if logger:
                logger.debug(f"  Automatic bad channel detection skipped: {exc}")
            bad_ids = []

        if len(bad_ids) > 0:
            frac = len(bad_ids) / max(n_before, 1)
            if frac > float(cfg.max_bad_channel_fraction):
                msg = (
                    f"Bad-channel circuit breaker triggered: {len(bad_ids)}/{n_before} "
                    f"({frac:.1%}) exceeds max_bad_channel_fraction={cfg.max_bad_channel_fraction:.1%}."
                )
                if not cfg.allow_high_bad_fraction:
                    raise RuntimeError(msg)
                if logger:
                    logger.warning(f"  {msg} Retaining channels because allow_high_bad_fraction=True.")
            else:
                if logger:
                    logger.warning(f"  Detected {len(bad_ids)} bad channel(s): {list(bad_ids)}. Removing.")
                rec_clean = rec_clean.remove_channels(bad_ids)
                removed_bad.extend(str(c) for c in bad_ids)
        elif logger:
            logger.info("  Zero bad channels detected. Retaining all channels.")
    elif logger:
        logger.info("  Automatic bad channel detection disabled.")

    if cfg.denoising == "cmr":
        rec_pre = si.common_reference(rec_clean, reference="global", operator="median")
    elif cfg.denoising == "car":
        rec_pre = si.common_reference(rec_clean, reference="global", operator="average")
    elif cfg.denoising == "local_cmr":
        rec_pre = si.common_reference(rec_clean, reference="local", operator="median")
    elif cfg.denoising == "local_car":
        rec_pre = si.common_reference(rec_clean, reference="local", operator="average")
    elif cfg.denoising == "destripe":
        groups = rec_clean.get_channel_groups()
        if groups is not None and len(np.unique(groups)) > 1:
            split = rec_clean.split_by(property="group")
            for sub in split.values():
                if sub.get_num_channels() < 6:
                    raise ValueError(
                        "denoising='destripe' (IBL highpass_spatial_filter) requires at least 6 channels per shank/group; use 'cmr' or 'car' for 4-wire tetrodes."
                    )
            filtered = [
                si.highpass_spatial_filter(sub, n_channel_pad=min(60, sub.get_num_channels()))
                for sub in split.values()
            ]
            rec_pre = si.aggregate_channels(filtered)
        else:
            if rec_clean.get_num_channels() < 6:
                raise ValueError(
                    "denoising='destripe' (IBL highpass_spatial_filter) requires at least 6 channels per shank/group; use 'cmr' or 'car' for 4-wire tetrodes."
                )
            rec_pre = si.highpass_spatial_filter(
                rec_clean, n_channel_pad=min(60, rec_clean.get_num_channels())
            )
    else:
        rec_pre = rec_clean

    if logger:
        logger.info(f"  Preprocessing configured: filter={cfg.filter_type}, denoising={cfg.denoising}.")

    cache_dir: Path | None = None
    if cfg.cache_preprocessed:
        if scratch_dir is None:
            raise ValueError("scratch_dir must be provided when cache_preprocessed=True.")
        cache_dir = scratch_dir / "preprocessed_cache"
        if logger:
            logger.info(f"  Caching preprocessed recording to binary disk: {cache_dir}")
        rec_pre = rec_pre.save(folder=str(cache_dir), format="binary", overwrite=True)

    return PreprocessResult(rec_pre=rec_pre, rec_clean=rec_clean, bad_channels=removed_bad, cache_dir=cache_dir)
