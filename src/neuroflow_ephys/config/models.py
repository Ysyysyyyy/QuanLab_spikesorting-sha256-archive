"""Pydantic v2 declarative configuration models with strict validation and canonical hashing."""

from __future__ import annotations

import hashlib
import json
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field


class _StrictModel(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_assignment=True)


class MetadataConfig(_StrictModel):
    lab_name: str = "default_lab"
    experimenter: str = "default_user"
    project: str = "default_project"
    subject_id: str = "unknown_subject"
    species: str = "Mus musculus"
    session_id: str = "unknown_session"
    session_datetime: str | None = None
    insertion_label: str = "probe_0"
    brain_region: str = "unknown"
    modality: str = "ephys"
    notes: str = ""
    extra: dict[str, Any] = Field(default_factory=dict)


class InputConfig(_StrictModel):
    data_path: str
    data_format: str = "auto"
    n_channels: int | None = None
    sampling_frequency: float | None = None
    stream_id: str | None = None
    binary_dtype: str = "int16"
    gain_to_uv: float | None = None
    start_sec: float | None = None
    end_sec: float | None = None


class RuntimeConfig(_StrictModel):
    n_jobs: int = 1
    chunk_duration: str = "1s"
    use_scratch: bool = True
    keep_scratch: bool = False
    skip_if_exists: bool = True
    register_catalog: bool = True


class ProbeConfig(_StrictModel):
    kind: Literal["silicon", "tetrode"] = "silicon"
    probe_type: Literal["linear", "staggered"] = "linear"
    probe_pitch: float = 20.0
    inter_tetrode_spacing: float = 300.0
    probe_file: str | None = None


class PreprocessConfig(_StrictModel):
    apply_phase_shift: bool = False
    filter_type: Literal["bandpass", "highpass", "none"] = "bandpass"
    freq_min: float = 300.0
    freq_max: float = 6000.0
    notch_freq: float | None = None
    notch_q: float = 30.0
    artifact_removal: Literal["none", "saturation", "envelope"] = "none"
    artifact_mode: Literal["zeros", "noise", "apodization"] = "zeros"
    artifact_method_kwargs: dict[str, Any] = Field(default_factory=dict)
    remove_channels: list[str] | str | None = None
    detect_bad_channels: bool = True
    bad_channel_method: str = "coherence+psd"
    max_bad_channel_fraction: float = 0.5
    allow_high_bad_fraction: bool = False
    denoising: Literal["cmr", "car", "destripe", "local_cmr", "local_car", "none"] = "cmr"
    cache_preprocessed: bool = False


class SorterConfig(_StrictModel):
    name: Literal["kilosort4", "mountainsort5", "tridesclous2", "spykingcircus2", "lupin"] = "kilosort4"
    group_by_shank: bool | None = None
    detect_sign: Literal[-1, 0, 1] = -1
    detect_threshold: float | None = None

    # Kilosort 4
    nblocks: int = 1
    ks4_th_universal: float = 9.0
    ks4_th_learned: float = 8.0
    ks4_batch_size: int = 60000
    ks4_dmin: float | None = None
    ks4_artifact_threshold: float | None = None
    ks4_templates_from_data: bool | None = None

    # MountainSort 5
    ms5_scheme: Literal["1", "2", "3"] = "2"
    ms5_detect_time_radius_ms: float = 0.5
    ms5_npca_per_channel: int = 3
    ms5_npca_per_subdivision: int = 10
    ms5_scheme3_block_duration_sec: int = 1800

    # Tridesclous 2
    tdc2_peak_sign: Literal["neg", "pos", "both"] | None = None
    tdc2_motion_correction: bool = False
    tdc2_motion_preset: str = "dredge_fast"
    tdc2_n_peaks_per_channel: int = 5000
    tdc2_min_firing_rate: float = 0.1

    # SpyKING CIRCUS 2
    sc2_peak_sign: Literal["neg", "pos", "both"] | None = None
    sc2_detection_method: Literal["auto", "locally_exclusive", "matched_filtering"] = "auto"
    sc2_motion_correction: bool = False
    sc2_motion_preset: str = "dredge_fast"
    sc2_min_firing_rate: float = 0.1
    sc2_apply_whitening: bool = True
    sc2_seed: int = 42

    # Lupin
    lupin_peak_sign: Literal["neg", "pos", "both"] | None = None
    lupin_motion_correction: bool = False
    lupin_motion_preset: str = "dredge_fast"
    lupin_matching_engine: Literal["wobble", "circus-omp"] = "circus-omp"
    lupin_n_peaks_per_channel: int = 5000
    lupin_min_firing_rate: float = 0.1


class PostprocessConfig(_StrictModel):
    remove_duplicated_spikes: bool = False
    duplicate_censored_ms: float = 0.3
    remove_redundant_units: bool = False
    redundant_threshold: float = 0.9
    max_spikes_per_unit: int = 300
    ms_before: float = 1.0
    ms_after: float = 2.0
    similarity_method: Literal["l1", "cosine"] = "l1"
    compute_amplitude_scalings: bool = True
    compute_template_metrics: bool = True
    compute_correlograms: bool = True
    compute_isi_histograms: bool = False
    qc_max_isi: float = 0.5
    qc_max_amp_cutoff: float = 0.1
    qc_min_presence: float = 0.8
    qc_min_snr: float = 2.0


class ExportConfig(_StrictModel):
    output_dir: str = "./ephys_results"
    export_phy: bool = True
    apply_auto_groups: bool = True
    copy_binary: bool = True
    add_waveforms: bool = True
    verify_phy: bool = True


DEFAULT_STEPS: list[str] = ["load", "probe", "preprocess", "sort", "postprocess", "export_phy", "catalog"]


class PipelineConfig(_StrictModel):
    """Top-level declarative recipe for continuous, snippet, or MClust workflows."""

    kind: Literal["continuous", "snippet", "mclust"] = "continuous"
    steps: list[str] = Field(default_factory=lambda: list(DEFAULT_STEPS))
    metadata: MetadataConfig = Field(default_factory=MetadataConfig)
    input: InputConfig
    runtime: RuntimeConfig = Field(default_factory=RuntimeConfig)
    probe: ProbeConfig = Field(default_factory=ProbeConfig)
    preprocess: PreprocessConfig = Field(default_factory=PreprocessConfig)
    sorter: SorterConfig = Field(default_factory=SorterConfig)
    postprocess: PostprocessConfig = Field(default_factory=PostprocessConfig)
    export: ExportConfig = Field(default_factory=ExportConfig)
    snippet_variant: Literal["ms5_aligned", "ms5_scheme1", "waveclus3", "intersection"] = "ms5_aligned"
    legacy_args: dict[str, Any] = Field(default_factory=dict)

    def algorithmic_dict(self) -> dict[str, Any]:
        """Return the subset of parameters that affect numerical outputs (excluding runtime/output paths)."""
        if self.kind in ("snippet", "mclust"):
            return {
                "kind": self.kind,
                "snippet_variant": self.snippet_variant if self.kind == "snippet" else None,
                "legacy_args": self.legacy_args,
                "input": self.input.model_dump(exclude={"data_path"}),
            }
        return {
            "kind": self.kind,
            "steps": [s for s in self.steps if s != "catalog"],
            "input": self.input.model_dump(exclude={"data_path"}),
            "probe": self.probe.model_dump(),
            "preprocess": self.preprocess.model_dump(),
            "sorter": self.sorter.model_dump(),
            "postprocess": self.postprocess.model_dump(),
        }

    def param_hash(self) -> str:
        """Deterministic 12-char SHA-256 hash of algorithmic parameters."""
        canonical = json.dumps(self.algorithmic_dict(), sort_keys=True, ensure_ascii=True, separators=(",", ":"))
        return hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:12]
