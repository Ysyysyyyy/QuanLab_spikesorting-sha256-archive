"""10-table official SQLModel schema (SQLAlchemy 2 + Pydantic v2) modeled on DataJoint Elements."""

from __future__ import annotations

from datetime import datetime
from typing import Optional

from sqlmodel import Field, SQLModel


class Lab(SQLModel, table=True):
    __tablename__ = "lab"
    lab_name: str = Field(primary_key=True)
    institution: str = ""
    description: str = ""


class Subject(SQLModel, table=True):
    __tablename__ = "subject"
    subject_id: str = Field(primary_key=True)
    lab_name: str = Field(foreign_key="lab.lab_name", index=True)
    species: str = "Mus musculus"
    sex: str = "U"
    genotype: str = ""
    notes: str = ""


class Session(SQLModel, table=True):
    __tablename__ = "session"
    session_id: str = Field(primary_key=True)
    subject_id: str = Field(foreign_key="subject.subject_id", index=True)
    project: str = "default_project"
    experimenter: str = "default_user"
    session_datetime: Optional[str] = None
    notes: str = ""
    extra_json: str = "{}"


class ProbeInsertion(SQLModel, table=True):
    __tablename__ = "probe_insertion"
    id: Optional[int] = Field(default=None, primary_key=True)
    session_id: str = Field(foreign_key="session.session_id", index=True)
    insertion_label: str = Field(index=True)
    probe_kind: str = "silicon"
    brain_region: str = Field(default="unknown", index=True)
    n_channels: int = 0
    probe_rel_path: Optional[str] = None
    extra_json: str = "{}"


class Recording(SQLModel, table=True):
    __tablename__ = "recording"
    id: Optional[int] = Field(default=None, primary_key=True)
    insertion_id: int = Field(foreign_key="probe_insertion.id", index=True)
    modality: str = Field(default="ephys", index=True)
    data_format: str = "auto"
    raw_rel_path: str = Field(index=True)
    sampling_frequency_hz: float = 0.0
    num_channels: int = 0
    duration_sec: float = 0.0
    extra_json: str = "{}"


class ParamSet(SQLModel, table=True):
    __tablename__ = "param_set"
    param_hash: str = Field(primary_key=True)
    pipeline_kind: str = "continuous"
    sorter: str = Field(index=True)
    config_json: str = "{}"
    created_at: str = Field(default_factory=lambda: datetime.now().isoformat())


class PreprocessingRun(SQLModel, table=True):
    __tablename__ = "preprocessing_run"
    id: Optional[int] = Field(default=None, primary_key=True)
    recording_id: int = Field(foreign_key="recording.id", index=True)
    param_hash: str = Field(foreign_key="param_set.param_hash", index=True)
    num_channels_clean: int = 0
    bad_channels_json: str = "[]"
    cache_rel_path: Optional[str] = None
    created_at: str = Field(default_factory=lambda: datetime.now().isoformat())


class SortingRun(SQLModel, table=True):
    __tablename__ = "sorting_run"
    run_id: str = Field(primary_key=True)
    recording_id: int = Field(foreign_key="recording.id", index=True)
    preprocessing_id: Optional[int] = Field(default=None, foreign_key="preprocessing_run.id")
    param_hash: str = Field(foreign_key="param_set.param_hash", index=True)
    sorter: str = Field(index=True)
    sorter_version: str = "unknown"
    package_version: str = "2.0.0"
    git_commit: Optional[str] = None
    output_rel_path: str
    phy_rel_path: Optional[str] = None
    analyzer_rel_path: Optional[str] = None
    n_units: int = 0
    n_spikes: int = 0
    elapsed_sec: float = 0.0
    status: str = "completed"
    created_at: str = Field(default_factory=lambda: datetime.now().isoformat())
    extra_json: str = "{}"


class Curation(SQLModel, table=True):
    __tablename__ = "curation"
    id: Optional[int] = Field(default=None, primary_key=True)
    run_id: str = Field(foreign_key="sorting_run.run_id", index=True)
    version: int = 1
    source: str = "auto_qc"
    curator: str = "auto"
    good_units: int = 0
    mua_units: int = 0
    noise_units: int = 0
    unsorted_units: int = 0
    created_at: str = Field(default_factory=lambda: datetime.now().isoformat())
    notes: str = ""


class UnitMetric(SQLModel, table=True):
    __tablename__ = "unit_metric"
    id: Optional[int] = Field(default=None, primary_key=True)
    curation_id: int = Field(foreign_key="curation.id", index=True)
    run_id: str = Field(foreign_key="sorting_run.run_id", index=True)
    cluster_id: int = Field(index=True)
    si_unit_id: str = ""
    group: str = Field(default="unsorted", index=True)
    num_spikes: Optional[int] = None
    firing_rate: Optional[float] = None
    snr: Optional[float] = None
    isi_violations_ratio: Optional[float] = None
    rp_contamination: Optional[float] = None
    amplitude_cutoff: Optional[float] = None
    presence_ratio: Optional[float] = None
    peak_to_trough_duration: Optional[float] = None
    extra_json: str = "{}"
