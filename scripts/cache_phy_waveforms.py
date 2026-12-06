#!/usr/bin/env python3
"""Phy Pre-cached Waveforms Generator (Fast Hotfix for Existing Sorting Results).

Pre-computes and caches _phy_spikes_subset.*.npy directly into an existing Phy directory
from the already computed SortingAnalyzer. This permanently eliminates:
1. Warning: 'Skipping spike waveforms that do not exist, they will be extracted on the fly from the raw data as needed.'
2. Dynamic disk seeking delays / UI freezing when selecting clusters in Phy.

Usage:
    python cache_phy_waveforms.py --result-dir "E:\\ZZL\\LCA3\\output20261116-m"
    python cache_phy_waveforms.py --result-dir "E:\\ZZL\\LCA3\\output20261116-k"
"""
from __future__ import annotations

import argparse
import logging
from pathlib import Path
import numpy as np

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("cache_phy_waveforms")


def cache_waveforms_for_phy(result_dir: Path) -> None:
    result_dir = Path(result_dir).resolve()
    analyzer_dir = result_dir / "sorting_analyzer"
    phy_dir = result_dir / "phy_export"

    if not analyzer_dir.is_dir():
        # Check if user passed phy_export directory directly
        if result_dir.name == "phy_export" and (result_dir.parent / "sorting_analyzer").is_dir():
            phy_dir = result_dir
            analyzer_dir = result_dir.parent / "sorting_analyzer"
        else:
            raise FileNotFoundError(f"sorting_analyzer directory not found in {result_dir}")

    if not phy_dir.is_dir():
        raise FileNotFoundError(f"phy_export directory not found in {result_dir}")

    wf_file = phy_dir / "_phy_spikes_subset.waveforms.npy"
    if wf_file.is_file():
        logger.info(f"Pre-cached waveforms file already exists: {wf_file}")
        logger.info("Phy waveform caching is already complete for this directory.")
        return

    logger.info("=" * 70)
    logger.info(f"  Loading SortingAnalyzer from: {analyzer_dir}")
    import spikeinterface.full as si

    analyzer = si.load_sorting_analyzer(str(analyzer_dir))

    if not analyzer.has_extension("random_spikes") or not analyzer.has_extension("waveforms"):
        logger.info("  Computing random_spikes (300 per unit) and waveforms...")
        analyzer.compute("random_spikes", method="uniform", max_spikes_per_unit=300)
        analyzer.compute("waveforms", ms_before=1.0, ms_after=2.0)

    rs_ext = analyzer.get_extension("random_spikes")
    wf_ext = analyzer.get_extension("waveforms")

    subset_indices = rs_ext.get_data()
    subset_waveforms = wf_ext.get_data()

    logger.info(f"  Sorting and formatting {len(subset_indices):,} representative waveform snippets...")
    order = np.argsort(subset_indices, kind="stable")
    subset_indices = subset_indices[order]
    subset_waveforms = subset_waveforms[order]

    num_subset = len(subset_indices)
    num_ch = analyzer.recording.get_num_channels()

    spike_channels = np.tile(np.arange(num_ch, dtype=np.int32), (num_subset, 1))

    # Save _phy_spikes_subset.*.npy
    np.save(phy_dir / "_phy_spikes_subset.spikes.npy", subset_indices.astype("int64"))
    np.save(phy_dir / "_phy_spikes_subset.channels.npy", spike_channels)
    np.save(phy_dir / "_phy_spikes_subset.waveforms.npy", subset_waveforms)

    logger.info("  Successfully wrote pre-cached waveform files:")
    logger.info(f"    - {phy_dir / '_phy_spikes_subset.spikes.npy'}")
    logger.info(f"    - {phy_dir / '_phy_spikes_subset.channels.npy'}")
    logger.info(f"    - {phy_dir / '_phy_spikes_subset.waveforms.npy'}")
    logger.info("=" * 70)
    logger.info("  PHY ACCELERATION COMPLETE! You can now launch Phy:")
    logger.info(f"    python launch_phy.py \"{phy_dir / 'params.py'}\"")
    logger.info("=" * 70)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Pre-cache spike waveforms into phy_export to eliminate Phy loading lag and disk-seek warnings."
    )
    parser.add_argument(
        "--result-dir",
        type=str,
        required=True,
        help="Path to sorter result directory containing sorting_analyzer and phy_export.",
    )
    args = parser.parse_args()
    cache_waveforms_for_phy(Path(args.result_dir))


if __name__ == "__main__":
    main()
