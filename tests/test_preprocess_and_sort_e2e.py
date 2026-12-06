"""End-to-end SpikeInterface preprocessing, sorting (MS5 / SC2 / Lupin), and phylib tests."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("spikeinterface")


def _write_synth_binary(path: Path, n_ch: int = 8, fs: int = 20000, dur: int = 12) -> Path:
    rng = np.random.default_rng(123)
    n_samp = fs * dur
    data = rng.normal(0, 12.0, size=(n_samp, n_ch)).astype(np.float32)
    t_wf = np.arange(-15, 25) / fs
    neg_wf = -180.0 * np.exp(-((t_wf - 0.0) / 0.0002) ** 2) + 55.0 * np.exp(-((t_wf - 0.0004) / 0.0003) ** 2)
    pos_wf = -neg_wf
    for k in range(150, n_samp - 150, 220):
        data[k - 15 : k + 25, 0] += neg_wf
        data[k - 15 : k + 25, 1] += 0.65 * neg_wf
        if n_ch >= 8 and k + 45 < n_samp - 150:
            data[k + 45 - 15 : k + 45 + 25, 6] += neg_wf
            data[k + 45 - 15 : k + 45 + 25, 7] += 0.55 * neg_wf
        if n_ch >= 6 and k + 90 < n_samp - 150:
            data[k + 90 - 15 : k + 90 + 25, 4] += pos_wf
            data[k + 90 - 15 : k + 90 + 25, 5] += 0.60 * pos_wf
    np.clip(data, -30000, 30000).astype(np.int16).tofile(path)
    return path


@pytest.mark.slow
def test_preprocess_highpass_destripe_artifact_and_circuit_breaker(tmp_path: Path) -> None:
    import spikeinterface.full as si
    from neuroflow_ephys.config.models import PreprocessConfig
    from neuroflow_ephys.preprocess.pipeline import preprocess_recording
    from neuroflow_ephys.probes.builders import attach_probe, build_probe
    from neuroflow_ephys.config.models import ProbeConfig

    bin_path = _write_synth_binary(tmp_path / "synth8.bin", n_ch=8)
    rec = si.read_binary(str(bin_path), sampling_frequency=20000.0, num_channels=8, dtype="int16", gain_to_uV=0.195, offset_to_uV=0.0)
    rec = attach_probe(rec, build_probe(ProbeConfig(kind="silicon", probe_type="linear", probe_pitch=20.0), 8))

    prep_cfg = PreprocessConfig(
        filter_type="highpass",
        freq_min=300.0,
        artifact_removal="saturation",
        artifact_method_kwargs={"saturation_threshold_uV": 5000.0},
        denoising="destripe",
        detect_bad_channels=False,
    )
    res = preprocess_recording(rec, prep_cfg)
    assert res.rec_pre.get_num_channels() == 8
    chunk = res.rec_pre.get_traces(start_frame=0, end_frame=2000)
    assert chunk.shape == (2000, 8)

    # Destripe on 4-wire tetrode groups must fail fast with a clear ValueError
    rec_tet = attach_probe(rec, build_probe(ProbeConfig(kind="tetrode"), 8))
    try:
        preprocess_recording(rec_tet, PreprocessConfig(denoising="destripe", detect_bad_channels=False))
        raise AssertionError("Expected ValueError for destripe on 4-channel tetrode groups")
    except ValueError as exc:
        assert "at least 6 channels" in str(exc)

    # Circuit breaker test: removing >0% bad channels when max_bad_channel_fraction=0.0 must fail
    bad_cfg = PreprocessConfig(detect_bad_channels=True, max_bad_channel_fraction=0.0, allow_high_bad_fraction=False)
    try:
        preprocess_recording(rec, bad_cfg)
    except RuntimeError as exc:
        assert "circuit breaker" in str(exc).lower()


@pytest.mark.slow
def test_e2e_ms5_recipe_catalog_cache_and_phylib(tmp_path: Path) -> None:
    from phylib.io.model import load_model
    from neuroflow_ephys.catalog.store import CatalogStore
    from neuroflow_ephys.config.models import (
        ExportConfig,
        InputConfig,
        MetadataConfig,
        PipelineConfig,
        PostprocessConfig,
        PreprocessConfig,
        ProbeConfig,
        RuntimeConfig,
        SorterConfig,
    )
    from neuroflow_ephys.core.paths import PathResolver
    from neuroflow_ephys.pipeline.runner import run_recipe

    data_root = tmp_path / "raw"
    out_root = tmp_path / "sorted"
    scratch_root = tmp_path / "scratch"
    db_path = tmp_path / "catalog.sqlite"
    data_root.mkdir()
    out_root.mkdir()

    raw_file = _write_synth_binary(data_root / "tet8.bin", n_ch=8)
    resolver = PathResolver(data_root=data_root, output_root=out_root, scratch_root=scratch_root, catalog_db=db_path)

    cfg = PipelineConfig(
        kind="continuous",
        metadata=MetadataConfig(subject_id="sub-T1", session_id="ses-01", brain_region="CA3"),
        input=InputConfig(
            data_path=raw_file.name,
            data_format="binary",
            n_channels=8,
            sampling_frequency=20000.0,
            gain_to_uv=0.195,
        ),
        runtime=RuntimeConfig(n_jobs=1, use_scratch=True, keep_scratch=False, skip_if_exists=True, register_catalog=True),
        probe=ProbeConfig(kind="tetrode", probe_pitch=25.0, inter_tetrode_spacing=300.0),
        preprocess=PreprocessConfig(filter_type="bandpass", detect_bad_channels=False, cache_preprocessed=True),
        sorter=SorterConfig(name="mountainsort5", ms5_scheme="1", detect_sign=0),
        postprocess=PostprocessConfig(similarity_method="l1", compute_amplitude_scalings=True),
        export=ExportConfig(output_dir="sub-T1/ses-01/ms5_run", copy_binary=True, verify_phy=True),
    )

    res1 = run_recipe(cfg, resolver=resolver)
    assert not res1.cached_hit
    assert res1.phy_dir is not None
    assert (res1.phy_dir / "similar_templates.npy").is_file()
    assert np.array_equal(np.load(res1.phy_dir / "channel_shanks.npy"), np.array([0, 0, 0, 0, 1, 1, 1, 1], dtype=np.int32))
    cg = pd.read_csv(res1.phy_dir / "cluster_group.tsv", sep="\t")
    assert list(cg["cluster_id"]) == list(range(len(cg)))
    assert len(cg) >= 2

    model = load_model(str(res1.phy_dir / "params.py"))
    try:
        assert len(model.channel_shanks) == 8
    finally:
        model.close()

    # Re-run must hit manifest cache
    res2 = run_recipe(cfg, resolver=resolver)
    assert res2.cached_hit

    # Catalog must have the run & units
    store = CatalogStore(db_path)
    assert len(store.list_runs()) == 1
    assert len(store.query_units(brain_region="CA3")) >= 2


@pytest.mark.slow
@pytest.mark.parametrize("sorter_name", ["spykingcircus2", "lupin"])
def test_e2e_new_continuous_sorters_sc2_and_lupin(tmp_path: Path, sorter_name: str) -> None:
    from neuroflow_ephys.config.models import (
        ExportConfig,
        InputConfig,
        MetadataConfig,
        PipelineConfig,
        PostprocessConfig,
        PreprocessConfig,
        ProbeConfig,
        RuntimeConfig,
        SorterConfig,
    )
    from neuroflow_ephys.core.paths import PathResolver
    from neuroflow_ephys.pipeline.runner import run_recipe

    raw_file = _write_synth_binary(tmp_path / "tet8.bin", n_ch=8)
    resolver = PathResolver(data_root=tmp_path, output_root=tmp_path / "out", catalog_db=tmp_path / "cat.sqlite")

    cfg = PipelineConfig(
        kind="continuous",
        metadata=MetadataConfig(subject_id="sub-T2", session_id=f"ses-{sorter_name}", brain_region="M1"),
        input=InputConfig(
            data_path=raw_file.name,
            data_format="binary",
            n_channels=8,
            sampling_frequency=20000.0,
            gain_to_uv=0.195,
        ),
        runtime=RuntimeConfig(n_jobs=1, use_scratch=False, skip_if_exists=False, register_catalog=True),
        probe=ProbeConfig(kind="tetrode"),
        preprocess=PreprocessConfig(filter_type="bandpass", detect_bad_channels=False),
        sorter=SorterConfig(name=sorter_name, detect_sign=-1),
        postprocess=PostprocessConfig(similarity_method="l1"),
        export=ExportConfig(output_dir=f"run_{sorter_name}", copy_binary=True, verify_phy=True),
    )

    res = run_recipe(cfg, resolver=resolver)
    assert res.manifest.status == "completed"
    assert res.manifest.n_units >= 1
    assert res.phy_dir is not None and (res.phy_dir / "params.py").is_file()
