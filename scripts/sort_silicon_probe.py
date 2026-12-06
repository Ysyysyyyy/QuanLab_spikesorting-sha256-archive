#!/usr/bin/env python3
"""Backward-compatible CLI wrapper for high-density silicon probe sorting (`neuroflow_ephys`)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

_SRC = Path(__file__).resolve().parents[1] / "src"
if _SRC.is_dir() and str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from neuroflow_ephys.config.models import (  # noqa: E402
    ExportConfig,
    InputConfig,
    PipelineConfig,
    PostprocessConfig,
    PreprocessConfig,
    ProbeConfig,
    RuntimeConfig,
    SorterConfig,
)
from neuroflow_ephys.pipeline.runner import run_recipe  # noqa: E402


def main() -> None:
    p = argparse.ArgumentParser(
        description="High-Density Silicon Probe Spike Sorting (KS4 / MS5 / TDC2 / SC2 / Lupin).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--data-path", required=True, type=str)
    p.add_argument("--output-dir", default="./silicon_sorted_results", type=str)
    p.add_argument("--data-format", default="auto", type=str)
    p.add_argument("--n-channels", default=None, type=int)
    p.add_argument("--sampling-frequency", default=None, type=float)
    p.add_argument("--stream-id", default=None, type=str)
    p.add_argument("--binary-dtype", default="int16", type=str)
    p.add_argument("--gain-to-uv", default=None, type=float)
    p.add_argument("--start-sec", default=None, type=float)
    p.add_argument("--end-sec", default=None, type=float)
    p.add_argument("--n-jobs", default=1, type=int)
    p.add_argument("--chunk-duration", default="1s", type=str)
    p.add_argument("--probe-type", default="linear", choices=["linear", "staggered"])
    p.add_argument("--probe-pitch", default=20.0, type=float)
    p.add_argument("--probe-file", default=None, type=str)
    p.add_argument("--filter-type", default="bandpass", choices=["bandpass", "highpass", "none"])
    p.add_argument("--freq-min", default=300.0, type=float)
    p.add_argument("--freq-max", default=6000.0, type=float)
    p.add_argument("--notch-freq", default=None, type=float)
    p.add_argument("--notch-q", default=30.0, type=float)
    p.add_argument("--apply-phase-shift", action="store_true", default=False)
    p.add_argument("--artifact-removal", default="none", choices=["none", "saturation", "envelope"])
    p.add_argument("--skip-bad-channel-detection", action="store_true", default=False)
    p.add_argument("--remove-channels", default=None, type=str)
    p.add_argument("--denoising", default="cmr", choices=["cmr", "car", "destripe", "local_cmr", "local_car", "none"])
    p.add_argument("--cache-preprocessed", action="store_true", default=False)
    p.add_argument("--sorter", default="kilosort4", choices=["kilosort4", "mountainsort5", "tridesclous2", "spykingcircus2", "lupin"])
    p.add_argument("--nblocks", default=1, type=int)
    p.add_argument("--ms5-scheme", default="2", choices=["1", "2", "3"])
    p.add_argument("--detect-sign", default=-1, type=int, choices=[-1, 0, 1])
    p.add_argument("--detect-threshold", default=None, type=float)
    p.add_argument("--tdc2-peak-sign", default=None, choices=["neg", "pos", "both"])
    p.add_argument("--tdc2-motion-correction", action="store_true", default=False)
    p.add_argument("--sc2-motion-correction", action="store_true", default=False)
    p.add_argument("--lupin-motion-correction", action="store_true", default=False)
    p.add_argument("--remove-duplicated-spikes", action="store_true", default=False)
    p.add_argument("--remove-redundant-units", action="store_true", default=False)
    p.add_argument("--similarity-method", default="l1", choices=["l1", "cosine"])
    p.add_argument("--no-apply-auto-groups", action="store_true", default=False)
    p.add_argument("--no-copy-binary", action="store_true", default=False)
    p.add_argument("--no-waveforms", action="store_true", default=False)

    a = p.parse_args()
    cfg = PipelineConfig(
        kind="continuous",
        input=InputConfig(
            data_path=a.data_path,
            data_format=a.data_format,
            n_channels=a.n_channels,
            sampling_frequency=a.sampling_frequency,
            stream_id=a.stream_id,
            binary_dtype=a.binary_dtype,
            gain_to_uv=a.gain_to_uv,
            start_sec=a.start_sec,
            end_sec=a.end_sec,
        ),
        runtime=RuntimeConfig(n_jobs=a.n_jobs, chunk_duration=a.chunk_duration, skip_if_exists=False),
        probe=ProbeConfig(
            kind="silicon",
            probe_type=a.probe_type,
            probe_pitch=a.probe_pitch,
            probe_file=a.probe_file,
        ),
        preprocess=PreprocessConfig(
            apply_phase_shift=a.apply_phase_shift,
            filter_type=a.filter_type,
            freq_min=a.freq_min,
            freq_max=a.freq_max,
            notch_freq=a.notch_freq,
            notch_q=a.notch_q,
            artifact_removal=a.artifact_removal,
            detect_bad_channels=not a.skip_bad_channel_detection,
            remove_channels=a.remove_channels,
            denoising=a.denoising,
            cache_preprocessed=a.cache_preprocessed,
        ),
        sorter=SorterConfig(
            name=a.sorter,
            nblocks=a.nblocks,
            ms5_scheme=a.ms5_scheme,
            detect_sign=a.detect_sign,
            detect_threshold=a.detect_threshold,
            tdc2_peak_sign=a.tdc2_peak_sign,
            tdc2_motion_correction=a.tdc2_motion_correction,
            sc2_motion_correction=a.sc2_motion_correction,
            lupin_motion_correction=a.lupin_motion_correction,
        ),
        postprocess=PostprocessConfig(
            remove_duplicated_spikes=a.remove_duplicated_spikes,
            remove_redundant_units=a.remove_redundant_units,
            similarity_method=a.similarity_method,
        ),
        export=ExportConfig(
            output_dir=a.output_dir,
            apply_auto_groups=not a.no_apply_auto_groups,
            copy_binary=not a.no_copy_binary,
            add_waveforms=not a.no_waveforms,
        ),
    )
    run_recipe(cfg)


if __name__ == "__main__":
    main()
