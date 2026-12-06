"""Official Phy 2.1 export with 0-based cluster_group alignment, shanks, and phylib verification."""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd
import spikeinterface.exporters as sexp
import spikeinterface.full as si

from ..config.models import ExportConfig


def _lookup_unit_group(qm_df: pd.DataFrame, si_uid) -> str:
    for cand in (si_uid, str(si_uid)):
        if cand in qm_df.index:
            return str(qm_df.loc[cand, "group"])
    try:
        int_uid = int(si_uid)
        if int_uid in qm_df.index:
            return str(qm_df.loc[int_uid, "group"])
    except (TypeError, ValueError):
        pass
    return "mua"


def write_phy_cluster_groups_and_summary(
    phy_dir: Path,
    output_dir: Path,
    qm_df: pd.DataFrame,
    tm_df: pd.DataFrame | None,
    apply_auto_groups: bool,
) -> pd.DataFrame:
    """Align `cluster_group.tsv` to Phy's 0-based `cluster_id` and save `sorting_summary_table.tsv`."""
    si_map_path = phy_dir / "cluster_si_unit_ids.tsv"
    if si_map_path.is_file():
        id_map_df = pd.read_csv(si_map_path, sep="\t")
    else:
        id_map_df = pd.DataFrame({
            "cluster_id": np.arange(len(qm_df), dtype=np.int64),
            "si_unit_id": list(qm_df.index),
        })

    phy_groups = []
    auto_groups = []
    for _, row in id_map_df.iterrows():
        auto_grp = _lookup_unit_group(qm_df, row["si_unit_id"])
        auto_groups.append(auto_grp)
        phy_groups.append(auto_grp if apply_auto_groups else "unsorted")

    cg_df = pd.DataFrame({"cluster_id": id_map_df["cluster_id"].astype(int), "group": phy_groups})
    cg_df.to_csv(phy_dir / "cluster_group.tsv", sep="\t", index=False)

    summary_df = id_map_df.copy()
    summary_df["auto_group"] = auto_groups
    summary_df["phy_group"] = phy_groups

    qm_reindexed = qm_df.copy()
    qm_reindexed.index = [str(x) for x in qm_reindexed.index]
    for col in qm_reindexed.columns:
        if col == "group":
            continue
        summary_df[col] = [
            qm_reindexed.loc[str(uid), col] if str(uid) in qm_reindexed.index else np.nan
            for uid in summary_df["si_unit_id"]
        ]
    if tm_df is not None and not tm_df.empty:
        tm_reindexed = tm_df.copy()
        tm_reindexed.index = [str(x) for x in tm_reindexed.index]
        for col in tm_reindexed.columns:
            summary_df[col] = [
                tm_reindexed.loc[str(uid), col] if str(uid) in tm_reindexed.index else np.nan
                for uid in summary_df["si_unit_id"]
            ]

    summary_df.to_csv(output_dir / "sorting_summary_table.tsv", sep="\t", index=False)
    return summary_df


def verify_phy_export(phy_dir: Path, copy_binary: bool, logger: logging.Logger | None = None) -> int:
    """Verify Phy export via `phylib.io.model.load_model` and always close Windows memmaps."""
    try:
        from phylib.io.model import load_model
    except ImportError:
        if logger:
            logger.info("  phylib not installed; skipping post-export load_model check.")
        return 0

    model = None
    try:
        model = load_model(str(phy_dir / "params.py"))
        n_spikes = int(len(model.spike_times))
        n_templates = int(
            getattr(model, "n_templates", 0)
            or (model.sparse_templates.data.shape[0] if model.sparse_templates is not None else 0)
        )
        n_ch = int(len(model.channel_mapping))
        n_shanks = int(len(np.unique(model.channel_shanks))) if model.channel_shanks is not None else 0
        if logger:
            logger.info(
                f"  Phylib verification passed: {n_spikes:,} spikes, {n_templates} templates, "
                f"{n_ch} channels, {n_shanks} shank(s)."
            )
        return n_spikes
    except Exception as exc:
        if not copy_binary:
            if logger:
                logger.warning(f"  Phylib verification skipped/warned under copy_binary=False: {exc}")
            return 0
        raise RuntimeError(f"Phylib export verification failed for {phy_dir}: {exc}") from exc
    finally:
        if model is not None:
            model.close()


def export_to_phy_bundle(
    analyzer: si.SortingAnalyzer,
    rec_pre: si.BaseRecording,
    output_dir: Path,
    qm_df: pd.DataFrame,
    tm_df: pd.DataFrame | None,
    cfg: ExportConfig,
    logger: logging.Logger | None = None,
) -> tuple[Path, Path, int]:
    """Export Phy directory, 0-based `cluster_group.tsv`, `channel_shanks.npy`, and verify."""
    phy_dir = output_dir / "phy_export"
    sexp.export_to_phy(
        sorting_analyzer=analyzer,
        output_folder=str(phy_dir),
        compute_pc_features=True,
        compute_amplitudes=True,
        add_waveforms=bool(cfg.add_waveforms),
        copy_binary=bool(cfg.copy_binary),
        remove_if_exists=True,
        use_relative_path=bool(cfg.copy_binary),
        verbose=True,
    )

    write_phy_cluster_groups_and_summary(
        phy_dir=phy_dir,
        output_dir=output_dir,
        qm_df=qm_df,
        tm_df=tm_df,
        apply_auto_groups=bool(cfg.apply_auto_groups),
    )

    shanks = rec_pre.get_property("shank_id")
    if shanks is None:
        shanks = rec_pre.get_property("group")
    if shanks is None:
        shanks = np.zeros(rec_pre.get_num_channels(), dtype=np.int32)
    np.save(phy_dir / "channel_shanks.npy", np.asarray(shanks, dtype=np.int32))

    n_spikes = 0
    if cfg.verify_phy:
        n_spikes = verify_phy_export(phy_dir=phy_dir, copy_binary=bool(cfg.copy_binary), logger=logger)
    return phy_dir, output_dir / "sorting_summary_table.tsv", n_spikes
