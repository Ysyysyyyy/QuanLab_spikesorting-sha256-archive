"""Official DataJoint + DataJoint Elements integration layer (lazy-imported, MySQL 8.0 compatible).

Reuses official `element-lab`, `element-animal`, and `element-session` via `activate()` and pairs
them with declarative ephys tables modeled on `element-array-ephys` whose `make()` delegates to
`neuroflow_ephys.pipeline.run_recipe`.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any


def activate_pipeline(db_prefix: str | None = None) -> dict[str, Any]:
    """Activate DataJoint Elements + neuroflow_ephys schemas against configured MySQL 8.0 server."""
    import datajoint as dj
    from element_animal import subject
    from element_lab import lab
    from element_session import session_with_datetime as session

    prefix = db_prefix if db_prefix is not None else os.getenv("DATABASE_PREFIX", "nf_")
    if "custom" not in dj.config:
        dj.config["custom"] = {}
    dj.config["custom"]["database.prefix"] = prefix
    dj.config["custom"]["ephys_root_data_dir"] = os.getenv("EPHYS_DATA_ROOT", "")

    lab.activate(prefix + "lab")
    subject.activate(prefix + "subject", linking_module=__name__)
    session.activate(prefix + "session", linking_module=__name__)

    @lab.schema
    class SkullReference(dj.Lookup):
        definition = """
        skull_reference : varchar(60)
        """
        contents = zip(["Bregma", "Lambda"])

    ephys_schema = dj.schema(prefix + "ephys")

    @ephys_schema
    class ProbeInsertion(dj.Manual):
        definition = """
        -> session.Session
        insertion_number : tinyint unsigned
        ---
        -> lab.Location
        probe_kind       : enum('silicon', 'tetrode')
        n_channels       : smallint unsigned
        probe_rel_path='' : varchar(255)
        """

    @ephys_schema
    class Recording(dj.Manual):
        definition = """
        -> ProbeInsertion
        recording_id     : smallint unsigned
        ---
        modality='ephys' : varchar(32)
        data_format      : varchar(32)
        raw_rel_path     : varchar(512)
        """

    @ephys_schema
    class ParamSet(dj.Lookup):
        definition = """
        param_hash       : varchar(16)
        ---
        pipeline_kind    : varchar(32)
        sorter           : varchar(32)
        recipe_json      : longblob
        """

    @ephys_schema
    class SortingRun(dj.Computed):
        definition = """
        -> Recording
        -> ParamSet
        ---
        run_id           : varchar(128)
        output_rel_path  : varchar(512)
        phy_rel_path=''  : varchar(512)
        n_units          : int unsigned
        n_spikes         : bigint unsigned
        elapsed_sec      : float
        manifest_json    : longblob
        """

        def make(self, key: dict[str, Any]) -> None:
            from ..config.models import PipelineConfig
            from ..core.paths import PathResolver
            from ..pipeline.runner import run_recipe

            rec_row = (Recording & key).fetch1()
            ins_row = (ProbeInsertion & key).fetch1()
            param_row = (ParamSet & key).fetch1()
            cfg = PipelineConfig.model_validate(param_row["recipe_json"])
            cfg.input.data_path = rec_row["raw_rel_path"]
            cfg.input.data_format = rec_row["data_format"]
            cfg.metadata.subject_id = str(key["subject_id"])
            cfg.metadata.session_id = f"{key['subject_id']}_{key['session_datetime']}"
            cfg.metadata.brain_region = str(ins_row.get("location", "unknown"))

            resolver = PathResolver.from_env()
            out_dir = Path(cfg.export.output_dir)
            if not out_dir.is_absolute():
                cfg.export.output_dir = str(
                    Path(cfg.metadata.subject_id)
                    / cfg.metadata.session_id
                    / f"ins{key['insertion_number']}_{key['param_hash']}"
                )

            result = run_recipe(cfg, resolver=resolver)
            m = result.manifest
            self.insert1({
                **key,
                "run_id": m.run_id,
                "output_rel_path": m.output_rel_path,
                "phy_rel_path": m.phy_rel_path or "",
                "n_units": m.n_units,
                "n_spikes": m.n_spikes,
                "elapsed_sec": m.elapsed_sec,
                "manifest_json": m.model_dump(),
            })

    @ephys_schema
    class Curation(dj.Manual):
        definition = """
        -> SortingRun
        curation_id      : smallint unsigned
        ---
        source           : varchar(32)
        curator          : varchar(64)
        good_units       : int unsigned
        mua_units        : int unsigned
        noise_units      : int unsigned
        """

        class Unit(dj.Part):
            definition = """
            -> master
            cluster_id   : int unsigned
            ---
            group        : varchar(16)
            snr=null     : float
            firing_rate=null : float
            isi_violations_ratio=null : float
            """

    return {
        "lab": lab,
        "subject": subject,
        "session": session,
        "ephys": ephys_schema,
        "SkullReference": SkullReference,
        "ProbeInsertion": ProbeInsertion,
        "Recording": Recording,
        "ParamSet": ParamSet,
        "SortingRun": SortingRun,
        "Curation": Curation,
    }
