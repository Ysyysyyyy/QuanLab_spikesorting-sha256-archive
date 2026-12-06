"""SQLModel-backed local catalog store with Phy curation sync and full disk rebuild."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import pandas as pd
from sqlmodel import Session as DbSession, SQLModel, create_engine, select

from ..core.manifest import RunManifest
from ..core.paths import PathResolver
from .models import (
    Curation,
    Lab,
    ParamSet,
    PreprocessingRun,
    ProbeInsertion,
    Recording,
    Session,
    SortingRun,
    Subject,
    UnitMetric,
)


def _opt_float(val: Any) -> float | None:
    if val is None:
        return None
    try:
        f = float(val)
        return None if math.isnan(f) else f
    except (TypeError, ValueError):
        return None


def _opt_int(val: Any) -> int | None:
    f = _opt_float(val)
    return int(round(f)) if f is not None else None


class CatalogStore:
    """High-level interface to the 10-table SQLite/SQLAlchemy metadata catalog."""

    def __init__(self, db_path: str | Path) -> None:
        self.db_path = Path(db_path).expanduser().resolve()
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self.engine = create_engine(f"sqlite:///{self.db_path.as_posix()}", echo=False)

    def init_db(self) -> None:
        """Create all tables if they do not exist."""
        SQLModel.metadata.create_all(self.engine)

    def register_manifest(
        self,
        manifest: RunManifest,
        summary_tsv: Path | None = None,
    ) -> SortingRun:
        """Idempotently register or update a run and its initial curation/unit metrics."""
        self.init_db()
        with DbSession(self.engine) as db:
            if db.get(Lab, manifest.lab_name) is None:
                db.add(Lab(lab_name=manifest.lab_name))

            if db.get(Subject, manifest.subject_id) is None:
                db.add(Subject(subject_id=manifest.subject_id, lab_name=manifest.lab_name, species=manifest.species))

            if db.get(Session, manifest.session_id) is None:
                db.add(
                    Session(
                        session_id=manifest.session_id,
                        subject_id=manifest.subject_id,
                        project=manifest.project,
                        experimenter=manifest.experimenter,
                        session_datetime=manifest.session_datetime,
                    )
                )
            db.flush()

            ins = db.exec(
                select(ProbeInsertion).where(
                    ProbeInsertion.session_id == manifest.session_id,
                    ProbeInsertion.insertion_label == manifest.insertion_label,
                )
            ).first()
            if ins is None:
                probe_kind = manifest.params.get("probe", {}).get("kind", manifest.pipeline_kind)
                ins = ProbeInsertion(
                    session_id=manifest.session_id,
                    insertion_label=manifest.insertion_label,
                    probe_kind=str(probe_kind),
                    brain_region=manifest.brain_region,
                    n_channels=manifest.num_channels_raw or manifest.num_channels,
                )
                db.add(ins)
                db.flush()

            rec_row = db.exec(
                select(Recording).where(
                    Recording.insertion_id == ins.id,
                    Recording.raw_rel_path == manifest.raw_rel_path,
                )
            ).first()
            if rec_row is None:
                rec_row = Recording(
                    insertion_id=ins.id,
                    modality=manifest.modality,
                    data_format=manifest.data_format,
                    raw_rel_path=manifest.raw_rel_path,
                    sampling_frequency_hz=manifest.sampling_frequency_hz,
                    num_channels=manifest.num_channels_raw or manifest.num_channels,
                    duration_sec=manifest.duration_sec,
                )
                db.add(rec_row)
                db.flush()

            if db.get(ParamSet, manifest.param_hash) is None:
                db.add(
                    ParamSet(
                        param_hash=manifest.param_hash,
                        pipeline_kind=manifest.pipeline_kind,
                        sorter=manifest.sorter,
                        config_json=json.dumps(manifest.params, ensure_ascii=False),
                    )
                )
                db.flush()

            prep_row = db.exec(
                select(PreprocessingRun).where(
                    PreprocessingRun.recording_id == rec_row.id,
                    PreprocessingRun.param_hash == manifest.param_hash,
                )
            ).first()
            if prep_row is None:
                prep_row = PreprocessingRun(
                    recording_id=rec_row.id,
                    param_hash=manifest.param_hash,
                    num_channels_clean=manifest.num_channels,
                    bad_channels_json=json.dumps(manifest.bad_channels),
                    cache_rel_path=manifest.cache_rel_path,
                )
                db.add(prep_row)
                db.flush()

            sort_row = db.get(SortingRun, manifest.run_id)
            if sort_row is None:
                sort_row = SortingRun(
                    run_id=manifest.run_id,
                    recording_id=rec_row.id,
                    preprocessing_id=prep_row.id,
                    param_hash=manifest.param_hash,
                    sorter=manifest.sorter,
                    sorter_version=manifest.sorter_version,
                    package_version=manifest.package_version,
                    git_commit=manifest.git_commit,
                    output_rel_path=manifest.output_rel_path,
                    phy_rel_path=manifest.phy_rel_path,
                    analyzer_rel_path=manifest.analyzer_rel_path,
                    n_units=manifest.n_units,
                    n_spikes=manifest.n_spikes,
                    elapsed_sec=manifest.elapsed_sec,
                    status=manifest.status,
                    created_at=manifest.timestamp,
                )
                db.add(sort_row)
                db.flush()

                cur = Curation(
                    run_id=manifest.run_id,
                    version=1,
                    source="auto_qc",
                    curator="auto",
                    good_units=manifest.good_units,
                    mua_units=manifest.mua_units,
                    noise_units=manifest.noise_units,
                )
                db.add(cur)
                db.flush()

                if summary_tsv is not None and summary_tsv.is_file():
                    self._insert_unit_metrics(db, cur.id, manifest.run_id, pd.read_csv(summary_tsv, sep="\t"))

            db.commit()
            db.refresh(sort_row)
            return sort_row

    def _insert_unit_metrics(self, db: DbSession, curation_id: int, run_id: str, df: pd.DataFrame) -> None:
        for _, row in df.iterrows():
            grp = str(row.get("phy_group", row.get("group", "unsorted")))
            db.add(
                UnitMetric(
                    curation_id=curation_id,
                    run_id=run_id,
                    cluster_id=int(row["cluster_id"]),
                    si_unit_id=str(row.get("si_unit_id", row["cluster_id"])),
                    group=grp,
                    num_spikes=_opt_int(row.get("num_spikes")),
                    firing_rate=_opt_float(row.get("firing_rate")),
                    snr=_opt_float(row.get("snr")),
                    isi_violations_ratio=_opt_float(row.get("isi_violations_ratio", row.get("isi_violation"))),
                    rp_contamination=_opt_float(row.get("rp_contamination")),
                    amplitude_cutoff=_opt_float(row.get("amplitude_cutoff")),
                    presence_ratio=_opt_float(row.get("presence_ratio")),
                    peak_to_trough_duration=_opt_float(row.get("peak_to_trough_duration")),
                )
            )

    def sync_phy_curation(
        self,
        run_id: str,
        phy_dir: Path | None = None,
        resolver: PathResolver | None = None,
        curator: str = "manual",
        notes: str = "",
    ) -> Curation:
        """Read edited Phy `cluster_group.tsv` and record a new versioned Curation + UnitMetric snapshot."""
        resolver = resolver or PathResolver.from_env()
        with DbSession(self.engine) as db:
            run_row = db.get(SortingRun, run_id)
            if run_row is None:
                raise KeyError(f"SortingRun '{run_id}' not found in catalog.")
            if phy_dir is None:
                if not run_row.phy_rel_path:
                    raise ValueError(f"Run '{run_id}' has no phy_rel_path.")
                phy_dir = resolver.resolve_output(run_row.phy_rel_path)

            cg_path = Path(phy_dir) / "cluster_group.tsv"
            if not cg_path.is_file():
                raise FileNotFoundError(f"cluster_group.tsv not found in {phy_dir}")
            cg_df = pd.read_csv(cg_path, sep="\t")

            existing_curs = db.exec(select(Curation).where(Curation.run_id == run_id)).all()
            next_ver = max((c.version for c in existing_curs), default=0) + 1
            prev_cur = max(existing_curs, key=lambda c: c.version) if existing_curs else None
            prev_metrics: dict[int, UnitMetric] = {}
            if prev_cur is not None:
                for um in db.exec(select(UnitMetric).where(UnitMetric.curation_id == prev_cur.id)).all():
                    prev_metrics[um.cluster_id] = um

            groups_lower = cg_df["group"].astype(str).str.lower()
            new_cur = Curation(
                run_id=run_id,
                version=next_ver,
                source="phy_manual",
                curator=curator,
                good_units=int((groups_lower == "good").sum()),
                mua_units=int((groups_lower == "mua").sum()),
                noise_units=int((groups_lower == "noise").sum()),
                unsorted_units=int((groups_lower == "unsorted").sum()),
                notes=notes,
            )
            db.add(new_cur)
            db.flush()

            for _, row in cg_df.iterrows():
                cid = int(row["cluster_id"])
                prev = prev_metrics.get(cid)
                db.add(
                    UnitMetric(
                        curation_id=new_cur.id,
                        run_id=run_id,
                        cluster_id=cid,
                        si_unit_id=prev.si_unit_id if prev else str(cid),
                        group=str(row["group"]),
                        num_spikes=prev.num_spikes if prev else None,
                        firing_rate=prev.firing_rate if prev else None,
                        snr=prev.snr if prev else None,
                        isi_violations_ratio=prev.isi_violations_ratio if prev else None,
                        rp_contamination=prev.rp_contamination if prev else None,
                        amplitude_cutoff=prev.amplitude_cutoff if prev else None,
                        presence_ratio=prev.presence_ratio if prev else None,
                        peak_to_trough_duration=prev.peak_to_trough_duration if prev else None,
                    )
                )

            db.commit()
            db.refresh(new_cur)
            return new_cur

    def rebuild_from_root(self, output_root: Path) -> int:
        """Scan `output_root` recursively for `run_manifest.json` and rebuild the SQLite catalog."""
        self.init_db()
        count = 0
        for m_path in sorted(Path(output_root).rglob("run_manifest.json")):
            manifest = RunManifest.load(m_path)
            summary = m_path.parent / "sorting_summary_table.tsv"
            self.register_manifest(manifest, summary_tsv=summary if summary.is_file() else None)
            count += 1
        return count

    def list_runs(self) -> pd.DataFrame:
        """Return all registered sorting runs joined with subject, session, and brain region."""
        self.init_db()
        with DbSession(self.engine) as db:
            stmt = (
                select(SortingRun, Recording, ProbeInsertion, Session)
                .join(Recording, SortingRun.recording_id == Recording.id)
                .join(ProbeInsertion, Recording.insertion_id == ProbeInsertion.id)
                .join(Session, ProbeInsertion.session_id == Session.session_id)
            )
            rows = []
            for run, rec, ins, ses in db.exec(stmt).all():
                rows.append({
                    "run_id": run.run_id,
                    "subject_id": ses.subject_id,
                    "session_id": ses.session_id,
                    "brain_region": ins.brain_region,
                    "sorter": run.sorter,
                    "param_hash": run.param_hash,
                    "n_units": run.n_units,
                    "n_spikes": run.n_spikes,
                    "output_rel_path": run.output_rel_path,
                    "phy_rel_path": run.phy_rel_path,
                    "status": run.status,
                    "created_at": run.created_at,
                })
            return pd.DataFrame(rows)

    def query_units(
        self,
        brain_region: str | None = None,
        subject_id: str | None = None,
        group: str | None = None,
        min_snr: float | None = None,
        max_isi: float | None = None,
        latest_curation_only: bool = True,
    ) -> pd.DataFrame:
        """Query units across sessions and brain regions with optional latest-curation filtering."""
        self.init_db()
        with DbSession(self.engine) as db:
            stmt = (
                select(UnitMetric, Curation, SortingRun, Recording, ProbeInsertion, Session)
                .join(Curation, UnitMetric.curation_id == Curation.id)
                .join(SortingRun, UnitMetric.run_id == SortingRun.run_id)
                .join(Recording, SortingRun.recording_id == Recording.id)
                .join(ProbeInsertion, Recording.insertion_id == ProbeInsertion.id)
                .join(Session, ProbeInsertion.session_id == Session.session_id)
            )
            if brain_region is not None:
                stmt = stmt.where(ProbeInsertion.brain_region == brain_region)
            if subject_id is not None:
                stmt = stmt.where(Session.subject_id == subject_id)
            if group is not None:
                stmt = stmt.where(UnitMetric.group == group)
            if min_snr is not None:
                stmt = stmt.where(UnitMetric.snr >= float(min_snr))
            if max_isi is not None:
                stmt = stmt.where(UnitMetric.isi_violations_ratio <= float(max_isi))

            results = db.exec(stmt).all()
            if latest_curation_only and results:
                max_ver_by_run: dict[str, int] = {}
                for _, cur, run, _, _, _ in results:
                    cur_max = max_ver_by_run.get(run.run_id, 0)
                    if cur.version > cur_max:
                        max_ver_by_run[run.run_id] = cur.version
                results = [r for r in results if r[1].version == max_ver_by_run[r[2].run_id]]

            rows = []
            for um, cur, run, _, ins, ses in results:
                rows.append({
                    "subject_id": ses.subject_id,
                    "session_id": ses.session_id,
                    "brain_region": ins.brain_region,
                    "run_id": run.run_id,
                    "curation_version": cur.version,
                    "curation_source": cur.source,
                    "cluster_id": um.cluster_id,
                    "group": um.group,
                    "snr": um.snr,
                    "firing_rate": um.firing_rate,
                    "isi_violations_ratio": um.isi_violations_ratio,
                    "presence_ratio": um.presence_ratio,
                    "phy_rel_path": run.phy_rel_path,
                })
            return pd.DataFrame(rows)
