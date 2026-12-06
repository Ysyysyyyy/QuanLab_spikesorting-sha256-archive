"""Continuous wideband spike sorting engines: KS4, MS5, TDC2, SpyKING CIRCUS 2, and Lupin."""

from __future__ import annotations

import logging
import shutil
from importlib.metadata import PackageNotFoundError, version as pkg_version
from pathlib import Path

import spikeinterface.full as si

try:
    import torch
except ImportError:
    torch = None

from ..config.models import ProbeConfig, SorterConfig
from ..core.compat import si_numpy1_from_samples_compat
from ..core.paths import PathResolver


def _ensure_ks4_universal_templates(resolver: PathResolver, logger: logging.Logger | None) -> None:
    try:
        ks_home = Path.home() / ".kilosort"
        ks_home.mkdir(parents=True, exist_ok=True)
        wtemp_dst = ks_home / "wTEMP.npz"
        if wtemp_dst.is_file():
            return
        import kilosort

        pkg_wtemp = Path(kilosort.__file__).resolve().parent / "wTEMP.npz"
        src = pkg_wtemp if pkg_wtemp.is_file() else resolver.find_third_party("wTEMP.npz")
        if src is not None and src.is_file():
            shutil.copy2(src, wtemp_dst)
            if logger:
                logger.info(f"  Initialized Kilosort 4 universal templates: {wtemp_dst}")
    except Exception as exc:
        if logger:
            logger.debug(f"  Universal template auto-cache check skipped: {exc}")


def _get_sorter_version(name: str) -> str:
    pkg_map = {
        "kilosort4": "kilosort",
        "mountainsort5": "mountainsort5",
        "tridesclous2": "spikeinterface",
        "spykingcircus2": "spikeinterface",
        "lupin": "spikeinterface",
    }
    dist = pkg_map.get(name, "spikeinterface")
    try:
        return pkg_version(dist)
    except PackageNotFoundError:
        return "unknown"


def _resolve_peak_sign(explicit: str | None, detect_sign: int) -> str:
    if explicit is not None:
        return explicit
    return {-1: "neg", 0: "both", 1: "pos"}[int(detect_sign)]


def run_continuous_sorter(
    rec_pre: si.BaseRecording,
    rec_clean: si.BaseRecording,
    cfg: SorterConfig,
    probe_cfg: ProbeConfig,
    work_dir: Path,
    resolver: PathResolver | None = None,
    logger: logging.Logger | None = None,
) -> tuple[si.BaseSorting, str]:
    """Run one of the 5 official continuous sorters and trim excess spikes."""
    resolver = resolver or PathResolver.from_env()
    is_tetrode = probe_cfg.kind == "tetrode"
    group_by_shank = (
        cfg.group_by_shank
        if cfg.group_by_shank is not None
        else (is_tetrode and cfg.name != "kilosort4")
    )

    if cfg.name == "kilosort4":
        if torch is None or not torch.cuda.is_available():
            raise RuntimeError("CUDA is not available. Kilosort 4 requires PyTorch with an NVIDIA GPU.")
        if is_tetrode:
            _ensure_ks4_universal_templates(resolver, logger)

        templates_from_data = (
            cfg.ks4_templates_from_data if cfg.ks4_templates_from_data is not None else (not is_tetrode)
        )
        nblocks = 0 if is_tetrode else int(cfg.nblocks)
        ks4_params: dict = {
            "nblocks": nblocks,
            "batch_size": int(cfg.ks4_batch_size),
            "Th_universal": float(cfg.ks4_th_universal),
            "Th_learned": float(cfg.ks4_th_learned),
            "do_CAR": False,
            "templates_from_data": bool(templates_from_data),
        }
        if cfg.ks4_dmin is not None:
            ks4_params["dmin"] = float(cfg.ks4_dmin)
        if cfg.ks4_artifact_threshold is not None:
            ks4_params["artifact_threshold"] = float(cfg.ks4_artifact_threshold)

        with si_numpy1_from_samples_compat():
            sorting = si.run_sorter(
                sorter_name="kilosort4",
                recording=rec_pre,
                folder=str(work_dir),
                remove_existing_folder=True,
                verbose=True,
                **ks4_params,
            )

    elif cfg.name == "mountainsort5":
        eff_thresh = float(cfg.detect_threshold) if cfg.detect_threshold is not None else 5.5
        scheme = "1" if (is_tetrode and cfg.ms5_scheme == "2") else str(cfg.ms5_scheme)
        ms5_params: dict = {
            "scheme": scheme,
            "detect_threshold": eff_thresh,
            "detect_sign": int(cfg.detect_sign),
            "detect_time_radius_msec": float(cfg.ms5_detect_time_radius_ms),
            "npca_per_channel": int(cfg.ms5_npca_per_channel),
            "npca_per_subdivision": int(cfg.ms5_npca_per_subdivision),
            "filter": False,
        }
        if scheme == "3":
            ms5_params["scheme3_block_duration_sec"] = int(cfg.ms5_scheme3_block_duration_sec)
        runner = si.run_sorter_by_property if group_by_shank else si.run_sorter
        extra = {"grouping_property": "group"} if group_by_shank else {}
        with si_numpy1_from_samples_compat():
            sorting = runner(
                sorter_name="mountainsort5",
                recording=rec_pre,
                folder=str(work_dir),
                remove_existing_folder=True,
                verbose=True,
                **extra,
                **ms5_params,
            )

    elif cfg.name == "tridesclous2":
        eff_thresh = float(cfg.detect_threshold) if cfg.detect_threshold is not None else 5.0
        eff_peak_sign = _resolve_peak_sign(cfg.tdc2_peak_sign, cfg.detect_sign)
        if eff_peak_sign != "neg" and logger:
            logger.warning(
                "  SpikeInterface 0.105.x tridesclous2 tdc-peeler may fail on positive-only prototypes; "
                "use mountainsort5/spykingcircus2/lupin for bidirectional or positive spikes."
            )
        pitch = float(probe_cfg.probe_pitch)
        tdc2_params: dict = {
            "apply_preprocessing": bool(cfg.tdc2_motion_correction),
            "apply_motion_correction": bool(cfg.tdc2_motion_correction),
            "motion_correction_preset": str(cfg.tdc2_motion_preset),
            "detect_threshold": eff_thresh,
            "peak_sign": eff_peak_sign,
            "n_peaks_per_channel": int(cfg.tdc2_n_peaks_per_channel),
            "n_svd_components_per_channel": 5,
            "n_pca_features": 6,
            "template_sparsify_threshold": 1.5,
            "min_firing_rate": float(cfg.tdc2_min_firing_rate),
            "save_array": False,
        }
        if not is_tetrode:
            tdc2_params.update({
                "detection_radius_um": max(pitch * 2.5, 60.0),
                "features_radius_um": max(pitch * 2.0, 50.0),
                "template_radius_um": max(pitch * 3.0, 80.0),
            })
        tdc2_rec = rec_clean if cfg.tdc2_motion_correction else rec_pre
        runner = si.run_sorter_by_property if group_by_shank else si.run_sorter
        extra = {"grouping_property": "group"} if group_by_shank else {}
        with si_numpy1_from_samples_compat():
            sorting = runner(
                sorter_name="tridesclous2",
                recording=tdc2_rec,
                folder=str(work_dir),
                remove_existing_folder=True,
                verbose=True,
                **extra,
                **tdc2_params,
            )

    elif cfg.name == "spykingcircus2":
        eff_thresh = float(cfg.detect_threshold) if cfg.detect_threshold is not None else 5.0
        eff_peak_sign = _resolve_peak_sign(cfg.sc2_peak_sign, cfg.detect_sign)
        det_method = (
            ("locally_exclusive" if eff_peak_sign != "neg" else "matched_filtering")
            if cfg.sc2_detection_method == "auto"
            else cfg.sc2_detection_method
        )
        sc2_params: dict = {
            "apply_preprocessing": bool(cfg.sc2_motion_correction),
            "apply_motion_correction": bool(cfg.sc2_motion_correction),
            "motion_correction": {"preset": str(cfg.sc2_motion_preset)},
            "apply_whitening": bool(cfg.sc2_apply_whitening),
            "detection": {
                "method": det_method,
                "method_kwargs": {"peak_sign": eff_peak_sign, "detect_threshold": eff_thresh},
                "pipeline_kwargs": {},
            },
            "matching": {"method": "circus-omp", "method_kwargs": {}, "pipeline_kwargs": {}},
            "cache_preprocessing": {"mode": "no-cache"},
            "min_firing_rate": float(cfg.sc2_min_firing_rate),
            "seed": int(cfg.sc2_seed),
        }
        sc2_rec = rec_clean if cfg.sc2_motion_correction else rec_pre
        runner = si.run_sorter_by_property if group_by_shank else si.run_sorter
        extra = {"grouping_property": "group"} if group_by_shank else {}
        with si_numpy1_from_samples_compat():
            sorting = runner(
                sorter_name="spykingcircus2",
                recording=sc2_rec,
                folder=str(work_dir),
                remove_existing_folder=True,
                verbose=True,
                **extra,
                **sc2_params,
            )

    elif cfg.name == "lupin":
        eff_thresh = float(cfg.detect_threshold) if cfg.detect_threshold is not None else 5.0
        eff_peak_sign = _resolve_peak_sign(cfg.lupin_peak_sign, cfg.detect_sign)
        lupin_params: dict = {
            "apply_preprocessing": bool(cfg.lupin_motion_correction),
            "apply_motion_correction": bool(cfg.lupin_motion_correction),
            "motion_correction_preset": str(cfg.lupin_motion_preset),
            "peak_sign": eff_peak_sign,
            "detect_threshold": eff_thresh,
            "n_peaks_per_channel": int(cfg.lupin_n_peaks_per_channel),
            "template_matching_engine": str(cfg.lupin_matching_engine),
            "min_firing_rate": float(cfg.lupin_min_firing_rate),
            "save_array": False,
        }
        lupin_rec = rec_clean if cfg.lupin_motion_correction else rec_pre
        runner = si.run_sorter_by_property if group_by_shank else si.run_sorter
        extra = {"grouping_property": "group"} if group_by_shank else {}
        with si_numpy1_from_samples_compat():
            sorting = runner(
                sorter_name="lupin",
                recording=lupin_rec,
                folder=str(work_dir),
                remove_existing_folder=True,
                verbose=True,
                **extra,
                **lupin_params,
            )

    else:
        raise ValueError(f"Unsupported continuous sorter: {cfg.name}")

    with si_numpy1_from_samples_compat():
        sorting = si.remove_excess_spikes(sorting, rec_pre)

    return sorting, _get_sorter_version(cfg.name)
