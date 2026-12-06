"""Thin Strangler-Fig adapters wrapping byte-for-byte unchanged legacy snippet and MClust engines."""

from __future__ import annotations

import logging
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import pandas as pd

from ..config.models import PipelineConfig
from ..core.manifest import RunManifest, SortingResult
from ..core.paths import PathResolver
from ..version import __version__

_SNIPPET_SCRIPTS = {
    "ms5_aligned": "sort_tetrode_snippets_ms5_aligned.py",
    "ms5_scheme1": "sort_tetrode_snippets_ms5_scheme1.py",
    "waveclus3": "sort_tetrode_snippets_waveclus3.py",
    "intersection": "sort_tetrode_snippets.py",
}


def _dict_to_cli_flags(extra: dict[str, Any]) -> list[str]:
    flags: list[str] = []
    for k, v in extra.items():
        flag = f"--{k.replace('_', '-')}"
        if isinstance(v, bool):
            if v:
                flags.append(flag)
        elif v is not None:
            flags.extend([flag, str(v)])
    return flags


def _summarize_phy_counts(phy_dir: Path) -> tuple[int, int, int, int, int]:
    if not phy_dir.is_dir():
        return 0, 0, 0, 0, 0
    n_spikes = 0
    st_path = phy_dir / "spike_times.npy"
    if st_path.is_file():
        import numpy as np

        n_spikes = int(len(np.load(st_path, mmap_mode="r")))
    cg_path = phy_dir / "cluster_group.tsv"
    if not cg_path.is_file():
        return 0, 0, 0, 0, n_spikes
    df = pd.read_csv(cg_path, sep="\t")
    groups = df["group"].astype(str).str.lower() if "group" in df.columns else pd.Series([], dtype=str)
    return (
        len(df),
        int((groups == "good").sum()),
        int((groups == "mua").sum()),
        int((groups == "noise").sum()),
        n_spikes,
    )


def _locate_phy_dir(output_dir: Path) -> Path | None:
    for cand in (output_dir / "phy_export", output_dir):
        if (cand / "params.py").is_file():
            return cand
    return None


def run_snippet_adapter(
    cfg: PipelineConfig,
    resolver: PathResolver,
    logger: logging.Logger | None = None,
) -> SortingResult:
    """Invoke a protected snippet sorting engine under `engines/` and emit a standard RunManifest."""
    t0 = time.time()
    script_name = _SNIPPET_SCRIPTS[cfg.snippet_variant]
    engine_path = Path(__file__).resolve().parent.parent / "engines" / script_name
    data_path = resolver.resolve_data(cfg.input.data_path)
    output_dir = resolver.resolve_output(cfg.export.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        sys.executable,
        str(engine_path),
        "--plx-file",
        str(data_path),
        "--output-dir",
        str(output_dir),
        *_dict_to_cli_flags(cfg.legacy_args),
    ]
    env = os.environ.copy()
    if cfg.snippet_variant == "waveclus3":
        wc_dir = resolver.find_third_party("wave_clus")
        if wc_dir is not None and "WAVECLUS_PATH" not in env:
            env["WAVECLUS_PATH"] = str(wc_dir)

    if logger:
        logger.info(f"  Executing legacy snippet engine via adapter: {script_name}")
    subprocess.run(cmd, env=env, check=True)

    phy_dir = _locate_phy_dir(output_dir)
    n_units, good_u, mua_u, noise_u, n_spikes = _summarize_phy_counts(phy_dir) if phy_dir else (0, 0, 0, 0, 0)
    param_hash = cfg.param_hash()
    run_id = f"{cfg.metadata.session_id}_{cfg.snippet_variant}_{param_hash}"
    manifest = RunManifest(
        package_version=__version__,
        run_id=run_id,
        pipeline_kind="snippet",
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
        sorter=f"snippet_{cfg.snippet_variant}",
        param_hash=param_hash,
        params=cfg.algorithmic_dict(),
        data_format="plexon_snippets",
        n_units=n_units,
        good_units=good_u,
        mua_units=mua_u,
        noise_units=noise_u,
        n_spikes=n_spikes,
        elapsed_sec=round(time.time() - t0, 2),
    )
    manifest_path = manifest.save(output_dir / "run_manifest.json")
    return SortingResult(
        run_id=run_id,
        param_hash=param_hash,
        output_dir=output_dir,
        phy_dir=phy_dir,
        manifest_path=manifest_path,
        manifest=manifest,
    )


def run_mclust_adapter(
    cfg: PipelineConfig,
    resolver: PathResolver,
    logger: logging.Logger | None = None,
) -> SortingResult:
    """Invoke the protected MClust 4.4 -> Phy converter under `engines/` and emit RunManifest."""
    t0 = time.time()
    engine_path = Path(__file__).resolve().parent.parent / "engines" / "convert_mclust_to_phy.py"
    data_path = resolver.resolve_data(cfg.input.data_path)
    output_dir = resolver.resolve_output(cfg.export.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        sys.executable,
        str(engine_path),
        "--mclust-dir",
        str(data_path),
        "--output-dir",
        str(output_dir),
        *_dict_to_cli_flags(cfg.legacy_args),
    ]
    if logger:
        logger.info("  Executing MClust 4.4 -> Phy converter via adapter...")
    subprocess.run(cmd, check=True)

    phy_dir = _locate_phy_dir(output_dir)
    n_units, good_u, mua_u, noise_u, n_spikes = _summarize_phy_counts(phy_dir) if phy_dir else (0, 0, 0, 0, 0)
    param_hash = cfg.param_hash()
    run_id = f"{cfg.metadata.session_id}_mclust_{param_hash}"
    manifest = RunManifest(
        package_version=__version__,
        run_id=run_id,
        pipeline_kind="mclust",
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
        sorter="mclust4.4",
        param_hash=param_hash,
        params=cfg.algorithmic_dict(),
        data_format="mclust",
        n_units=n_units,
        good_units=good_u,
        mua_units=mua_u,
        noise_units=noise_u,
        n_spikes=n_spikes,
        elapsed_sec=round(time.time() - t0, 2),
    )
    manifest_path = manifest.save(output_dir / "run_manifest.json")
    return SortingResult(
        run_id=run_id,
        param_hash=param_hash,
        output_dir=output_dir,
        phy_dir=phy_dir,
        manifest_path=manifest_path,
        manifest=manifest,
    )
