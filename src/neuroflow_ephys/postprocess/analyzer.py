"""SortingAnalyzer extension computation, optional deduplication, and physiological QC."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import spikeinterface.curation as scur
import spikeinterface.full as si

from ..config.models import PostprocessConfig
from ..core.compat import si_numpy1_from_samples_compat


@dataclass
class PostprocessResult:
    """Computed SortingAnalyzer and quality/template metric tables."""

    sorting: si.BaseSorting
    analyzer: si.SortingAnalyzer
    qm_df: pd.DataFrame
    tm_df: pd.DataFrame | None
    good_count: int
    mua_count: int


def run_postprocessing(
    sorting: si.BaseSorting,
    rec_pre: si.BaseRecording,
    analyzer_dir: Path,
    cfg: PostprocessConfig,
    logger: logging.Logger | None = None,
) -> PostprocessResult:
    """Clean spikes/units, compute SortingAnalyzer extensions, and evaluate auto-QC."""
    with si_numpy1_from_samples_compat():
        if cfg.remove_duplicated_spikes:
            sorting = si.remove_duplicated_spikes(
                sorting,
                censored_period_ms=float(cfg.duplicate_censored_ms),
                method="keep_first",
            )
            if logger:
                logger.info(f"  Removed duplicated spikes within {cfg.duplicate_censored_ms} ms.")

        if cfg.remove_redundant_units and len(sorting.get_unit_ids()) > 1:
            try:
                tmp_analyzer = si.create_sorting_analyzer(sorting=sorting, recording=rec_pre, format="memory")
                tmp_analyzer.compute("random_spikes", method="uniform", max_spikes_per_unit=100)
                tmp_analyzer.compute("templates", ms_before=1.0, ms_after=2.0)
                cleaned = scur.remove_redundant_units(
                    tmp_analyzer,
                    duplicate_threshold=float(cfg.redundant_threshold),
                    remove_strategy="minimum_shift",
                )
                n_before = len(sorting.get_unit_ids())
                n_after = len(cleaned.get_unit_ids())
                sorting = cleaned
                if logger and n_before != n_after:
                    logger.info(f"  Removed {n_before - n_after} redundant unit(s) (threshold={cfg.redundant_threshold}).")
            except Exception as exc:
                if logger:
                    logger.warning(f"  remove_redundant_units skipped: {exc}")

    analyzer = si.create_sorting_analyzer(
        sorting=sorting,
        recording=rec_pre,
        format="binary_folder",
        folder=str(analyzer_dir),
        overwrite=True,
    )

    analyzer.compute("random_spikes", method="uniform", max_spikes_per_unit=int(cfg.max_spikes_per_unit))
    analyzer.compute("waveforms", ms_before=float(cfg.ms_before), ms_after=float(cfg.ms_after))
    analyzer.compute("templates")
    analyzer.compute("noise_levels")
    analyzer.compute("spike_amplitudes")
    analyzer.compute("unit_locations")
    analyzer.compute("principal_components", n_components=3, mode="by_channel_local")
    analyzer.compute("template_similarity", method=str(cfg.similarity_method))

    if cfg.compute_amplitude_scalings:
        try:
            analyzer.compute("amplitude_scalings")
        except Exception as exc:
            if logger:
                logger.warning(f"  amplitude_scalings computation skipped: {exc}")

    tm_df: pd.DataFrame | None = None
    if cfg.compute_template_metrics:
        try:
            tm_ext = analyzer.compute(
                "template_metrics",
                metric_names=["peak_to_trough_duration", "half_width", "repolarization_slope", "recovery_slope"],
            )
            tm_df = tm_ext.get_data()
        except Exception as exc:
            if logger:
                logger.warning(f"  template_metrics computation skipped: {exc}")

    if cfg.compute_correlograms:
        try:
            analyzer.compute("correlograms", window_ms=50.0, bin_ms=1.0)
        except Exception as exc:
            if logger:
                logger.warning(f"  correlograms computation skipped: {exc}")

    if cfg.compute_isi_histograms:
        try:
            analyzer.compute("isi_histograms", window_ms=100.0, bin_ms=5.0)
        except Exception as exc:
            if logger:
                logger.warning(f"  isi_histograms computation skipped: {exc}")

    qm_ext = analyzer.compute(
        "quality_metrics",
        metric_names=[
            "num_spikes",
            "firing_rate",
            "isi_violation",
            "rp_violation",
            "amplitude_cutoff",
            "presence_ratio",
            "snr",
        ],
    )
    qm_df = qm_ext.get_data()

    isi_col = "isi_violation" if "isi_violation" in qm_df.columns else "isi_violations_ratio"
    snr_series = qm_df["snr"] if "snr" in qm_df.columns else pd.Series(10.0, index=qm_df.index)
    good_mask = (
        (qm_df[isi_col] < float(cfg.qc_max_isi))
        & (qm_df["amplitude_cutoff"] < float(cfg.qc_max_amp_cutoff))
        & (qm_df["presence_ratio"] > float(cfg.qc_min_presence))
        & (snr_series > float(cfg.qc_min_snr))
    )
    labels = np.where(good_mask, "good", "mua")
    qm_df["group"] = labels
    good_count = int(np.sum(labels == "good"))
    mua_count = int(np.sum(labels == "mua"))

    if logger:
        logger.info(f"  Single Units (Good): {good_count} / {len(qm_df)}")
        logger.info(f"  Multi-Units (MUA)  : {mua_count} / {len(qm_df)}")

    return PostprocessResult(
        sorting=sorting,
        analyzer=analyzer,
        qm_df=qm_df,
        tm_df=tm_df,
        good_count=good_count,
        mua_count=mua_count,
    )
