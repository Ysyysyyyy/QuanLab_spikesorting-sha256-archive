"""Composable pipeline orchestrator supporting continuous, snippet, and MClust workflows."""

from __future__ import annotations

import json
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import spikeinterface.full as si

from ..config.models import PipelineConfig
from ..core.logging_utils import setup_logger
from ..core.manifest import RunManifest, SortingResult
from ..core.paths import PathResolver
from ..export.phy import export_to_phy_bundle
from ..io.readers import load_raw_recording
from ..postprocess.analyzer import run_postprocessing
from ..preprocess.pipeline import preprocess_recording
from ..probes.builders import attach_probe, build_probe
from ..sort.adapters import run_mclust_adapter, run_snippet_adapter
from ..sort.continuous import run_continuous_sorter
from ..version import __version__


def _detect_git_commit(repo_root: Path | None) -> str | None:
    if repo_root is None or not (repo_root / ".git").exists():
        return None
    try:
        res = subprocess.run(
            ["git", "-C", str(repo_root), "rev-parse", "--short", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
        return res.stdout.strip() or None
    except Exception:
        return None


def _register_manifest_if_enabled(
    cfg: PipelineConfig,
    manifest: RunManifest,
    summary_path: Path | None,
    resolver: PathResolver,
    logger,
) -> None:
    if not cfg.runtime.register_catalog or resolver.catalog_db is None:
        return
    try:
        from ..catalog.store import CatalogStore
    except ImportError:
        logger.debug("  sqlmodel not installed; skipping local catalog registration.")
        return
    store = CatalogStore(resolver.catalog_db)
    store.init_db()
    store.register_manifest(manifest, summary_tsv=summary_path)
    logger.info(f"  Registered run '{manifest.run_id}' in catalog: {resolver.catalog_db}")


def run_recipe(cfg: PipelineConfig, resolver: PathResolver | None = None) -> SortingResult:
    """Execute a validated PipelineConfig end-to-end with caching, NAS scratch tiering, and catalog sync."""
    resolver = resolver or PathResolver.from_env()
    output_dir = resolver.resolve_output(cfg.export.output_dir)
    logger = setup_logger("neuroflow_ephys", output_dir)
    param_hash = cfg.param_hash()
    manifest_path = output_dir / "run_manifest.json"

    if cfg.runtime.skip_if_exists and manifest_path.is_file():
        try:
            existing = RunManifest.load(manifest_path)
            if existing.param_hash == param_hash and existing.status == "completed":
                logger.info(f"  Cache hit: matching completed manifest ({param_hash}) at {manifest_path}")
                phy_dir = output_dir / "phy_export" if existing.phy_rel_path else None
                analyzer_dir = output_dir / "sorting_analyzer" if existing.analyzer_rel_path else None
                return SortingResult(
                    run_id=existing.run_id,
                    param_hash=param_hash,
                    output_dir=output_dir,
                    phy_dir=phy_dir if (phy_dir and phy_dir.is_dir()) else None,
                    analyzer_dir=analyzer_dir if (analyzer_dir and analyzer_dir.is_dir()) else None,
                    manifest_path=manifest_path,
                    cached_hit=True,
                    manifest=existing,
                )
        except Exception as exc:
            logger.debug(f"  Existing manifest ignored: {exc}")

    if cfg.kind == "snippet":
        res = run_snippet_adapter(cfg, resolver=resolver, logger=logger)
        _register_manifest_if_enabled(cfg, res.manifest, None, resolver, logger)
        return res
    if cfg.kind == "mclust":
        res = run_mclust_adapter(cfg, resolver=resolver, logger=logger)
        _register_manifest_if_enabled(cfg, res.manifest, None, resolver, logger)
        return res

    t0 = time.time()
    steps = set(cfg.steps)
    si.set_global_job_kwargs(
        n_jobs=int(cfg.runtime.n_jobs),
        chunk_duration=str(cfg.runtime.chunk_duration),
        progress_bar=True,
    )

    data_path = resolver.resolve_data(cfg.input.data_path)
    run_id = f"{cfg.metadata.session_id}_{cfg.sorter.name}_{param_hash}"
    scratch_dir = resolver.resolve_scratch(run_id, output_dir) if cfg.runtime.use_scratch else (output_dir / "_work")
    scratch_dir.mkdir(parents=True, exist_ok=True)

    logger.info("=" * 70)
    logger.info(f"  NEUROFLOW EPHYS v{__version__} | run_id={run_id}")
    logger.info("=" * 70)

    rec, resolved_fmt = load_raw_recording(data_path=data_path, cfg=cfg.input, logger=logger)
    fs = float(rec.get_sampling_frequency())
    num_ch_raw = int(rec.get_num_channels())
    duration_s = float(rec.get_total_duration())
    if fs < 15000.0:
        raise ValueError(f"Sampling rate ({fs} Hz) is insufficient for AP spike sorting (requires >= 15 kHz).")

    if "probe" in steps:
        probe = build_probe(cfg.probe, num_channels=num_ch_raw)
        rec = attach_probe(rec, probe)

    if "preprocess" in steps:
        prep = preprocess_recording(rec=rec, cfg=cfg.preprocess, scratch_dir=scratch_dir, logger=logger)
        rec_pre, rec_clean = prep.rec_pre, prep.rec_clean
        bad_channels, cache_dir = prep.bad_channels, prep.cache_dir
    else:
        rec_pre = rec_clean = rec
        bad_channels, cache_dir = [], None

    phy_dir: Path | None = None
    analyzer_dir: Path | None = None
    summary_path: Path | None = None
    n_units = good_count = mua_count = n_spikes = 0
    sorter_version = "skipped"

    if "sort" in steps:
        sorter_work = scratch_dir / f"sorter_{cfg.sorter.name}_work"
        sorting, sorter_version = run_continuous_sorter(
            rec_pre=rec_pre,
            rec_clean=rec_clean,
            cfg=cfg.sorter,
            probe_cfg=cfg.probe,
            work_dir=sorter_work,
            resolver=resolver,
            logger=logger,
        )
        n_units = len(sorting.get_unit_ids())
        logger.info(f"  {cfg.sorter.name} ({sorter_version}) found {n_units} unit(s).")

        if n_units > 0 and "postprocess" in steps:
            analyzer_dir = output_dir / "sorting_analyzer"
            post = run_postprocessing(
                sorting=sorting,
                rec_pre=rec_pre,
                analyzer_dir=analyzer_dir,
                cfg=cfg.postprocess,
                logger=logger,
            )
            post.qm_df.to_csv(output_dir / "curation_report.csv")
            good_count, mua_count = post.good_count, post.mua_count
            n_units = len(post.qm_df)

            if cfg.export.export_phy and "export_phy" in steps:
                phy_dir, summary_path, n_spikes = export_to_phy_bundle(
                    analyzer=post.analyzer,
                    rec_pre=rec_pre,
                    output_dir=output_dir,
                    qm_df=post.qm_df,
                    tm_df=post.tm_df,
                    cfg=cfg.export,
                    logger=logger,
                )
                if n_spikes == 0 and (phy_dir / "spike_times.npy").is_file():
                    n_spikes = int(len(np.load(phy_dir / "spike_times.npy", mmap_mode="r")))

    manifest = RunManifest(
        package_version=__version__,
        git_commit=_detect_git_commit(resolver.repo_root),
        run_id=run_id,
        pipeline_kind="continuous",
        lab_name=cfg.metadata.lab_name,
        experimenter=cfg.metadata.experimenter,
        project=cfg.metadata.project,
        subject_id=cfg.metadata.subject_id,
        species=cfg.metadata.species,
        session_id=cfg.metadata.session_id,
        session_datetime=cfg.metadata.session_datetime,
        insertion_label=cfg.metadata.insertion_label,
        brain_region=cfg.metadata.brain_region,
        raw_rel_path=resolver.to_relative_data(data_path),
        output_rel_path=resolver.to_relative_output(output_dir),
        phy_rel_path=resolver.to_relative_output(phy_dir) if phy_dir else None,
        analyzer_rel_path=resolver.to_relative_output(analyzer_dir) if analyzer_dir else None,
        summary_rel_path=resolver.to_relative_output(summary_path) if summary_path else None,
        cache_rel_path=resolver.to_relative_output(cache_dir) if cache_dir else None,
        sorter=cfg.sorter.name if "sort" in steps else "preprocess_only",
        sorter_version=sorter_version,
        param_hash=param_hash,
        params=cfg.algorithmic_dict(),
        data_format=resolved_fmt,
        sampling_frequency_hz=fs,
        num_channels_raw=num_ch_raw,
        num_channels=int(rec_pre.get_num_channels()),
        bad_channels=bad_channels,
        duration_sec=duration_s,
        n_units=n_units,
        good_units=good_count,
        mua_units=mua_count,
        n_spikes=n_spikes,
        elapsed_sec=round(time.time() - t0, 2),
    )
    manifest.save(manifest_path)

    # Keep sorting_metadata.json for backward compatibility with downstream lab scripts
    (output_dir / "sorting_metadata.json").write_text(
        json.dumps(manifest.model_dump(), indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    if "catalog" in steps:
        _register_manifest_if_enabled(cfg, manifest, summary_path, resolver, logger)

    if cfg.runtime.use_scratch and not cfg.runtime.keep_scratch and scratch_dir.exists():
        shutil.rmtree(scratch_dir, ignore_errors=True)

    logger.info(f"  Finished in {manifest.elapsed_sec:.1f}s -> {output_dir}")
    return SortingResult(
        run_id=run_id,
        param_hash=param_hash,
        output_dir=output_dir,
        phy_dir=phy_dir,
        analyzer_dir=analyzer_dir,
        manifest_path=manifest_path,
        manifest=manifest,
    )
