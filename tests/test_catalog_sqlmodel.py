"""Fast unit tests for 10-table SQLModel CatalogStore: register, query, sync-phy, rebuild."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from neuroflow_ephys.catalog.store import CatalogStore
from neuroflow_ephys.core.manifest import RunManifest


def test_catalog_register_query_sync_and_rebuild(tmp_path: Path) -> None:
    out_root = tmp_path / "sorted_root"
    run_dir = out_root / "sub-M01" / "ses-01" / "run_ms5"
    phy_dir = run_dir / "phy_export"
    phy_dir.mkdir(parents=True)

    summary_path = run_dir / "sorting_summary_table.tsv"
    pd.DataFrame({
        "cluster_id": [0, 1],
        "si_unit_id": ["1", "2"],
        "auto_group": ["good", "mua"],
        "phy_group": ["good", "mua"],
        "num_spikes": [1200, 450],
        "firing_rate": [8.0, 3.0],
        "snr": [6.5, 2.2],
        "isi_violations_ratio": [0.05, 0.8],
        "amplitude_cutoff": [0.02, 0.25],
        "presence_ratio": [0.98, 0.70],
        "peak_to_trough_duration": [0.00045, 0.00030],
    }).to_csv(summary_path, sep="\t", index=False)

    cg_path = phy_dir / "cluster_group.tsv"
    pd.DataFrame({"cluster_id": [0, 1], "group": ["good", "mua"]}).to_csv(cg_path, sep="\t", index=False)

    manifest = RunManifest(
        run_id="ses-01_mountainsort5_abc123",
        subject_id="sub-M01",
        session_id="ses-01",
        brain_region="CA3",
        raw_rel_path="sub-M01/ses-01/rec.bin",
        output_rel_path="sub-M01/ses-01/run_ms5",
        phy_rel_path="sub-M01/ses-01/run_ms5/phy_export",
        sorter="mountainsort5",
        param_hash="abc123",
        params={"probe": {"kind": "tetrode"}},
        n_units=2,
        good_units=1,
        mua_units=1,
        n_spikes=1650,
    )
    manifest.save(run_dir / "run_manifest.json")

    db_path = tmp_path / "catalog.sqlite"
    store = CatalogStore(db_path)
    store.register_manifest(manifest, summary_tsv=summary_path)

    runs_df = store.list_runs()
    assert len(runs_df) == 1
    assert runs_df.iloc[0]["brain_region"] == "CA3"

    good_df = store.query_units(brain_region="CA3", group="good", min_snr=4.0)
    assert len(good_df) == 1
    assert int(good_df.iloc[0]["cluster_id"]) == 0

    # Simulate manual Phy curation promotion of cluster 1 -> good
    pd.DataFrame({"cluster_id": [0, 1], "group": ["good", "good"]}).to_csv(cg_path, sep="\t", index=False)
    cur2 = store.sync_phy_curation(run_id=manifest.run_id, phy_dir=phy_dir, curator="tester")
    assert cur2.version == 2
    assert cur2.good_units == 2

    latest_good = store.query_units(brain_region="CA3", group="good", latest_curation_only=True)
    assert len(latest_good) == 2

    # Disaster recovery: delete SQLite DB and rebuild from disk manifests
    store.engine.dispose()
    db_path.unlink()
    rebuilt_store = CatalogStore(db_path)
    n_rebuilt = rebuilt_store.rebuild_from_root(out_root)
    assert n_rebuilt == 1
    assert len(rebuilt_store.list_runs()) == 1
