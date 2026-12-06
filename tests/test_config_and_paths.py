"""Fast unit tests for Pydantic v2 config validation, hashing, YAML overrides, and PathResolver."""

from __future__ import annotations

import ast
from pathlib import Path

import pytest
from pydantic import ValidationError

from neuroflow_ephys.config.io import export_json_schema, load_config
from neuroflow_ephys.config.models import InputConfig, PipelineConfig
from neuroflow_ephys.core.paths import PathResolver


def test_config_strict_forbids_typos() -> None:
    with pytest.raises(ValidationError):
        PipelineConfig(
            input=InputConfig(data_path="sub-01/rec.bin"),
            preprocess={"unknown_typo_flag": True},
        )


def test_param_hash_deterministic_and_ignores_paths() -> None:
    c1 = PipelineConfig(input=InputConfig(data_path="D:/raw/a.bin", n_channels=8, sampling_frequency=20000.0))
    c2 = PipelineConfig(input=InputConfig(data_path="Z:/nas/a.bin", n_channels=8, sampling_frequency=20000.0))
    assert c1.param_hash() == c2.param_hash()

    c3 = PipelineConfig(
        input=InputConfig(data_path="Z:/nas/a.bin", n_channels=8, sampling_frequency=20000.0),
        preprocess={"filter_type": "highpass"},
    )
    assert c3.param_hash() != c1.param_hash()


def test_yaml_recipe_load_with_dotted_overrides(tmp_path: Path) -> None:
    recipe = tmp_path / "test.yaml"
    recipe.write_text(
        "kind: continuous\ninput:\n  data_path: sub-01/rec.bin\nsorter:\n  name: kilosort4\n",
        encoding="utf-8",
    )
    cfg = load_config(recipe, overrides=["sorter.name=spykingcircus2", "preprocess.filter_type=highpass"])
    assert cfg.sorter.name == "spykingcircus2"
    assert cfg.preprocess.filter_type == "highpass"


def test_json_schema_export(tmp_path: Path) -> None:
    out = tmp_path / "schema.json"
    schema = export_json_schema(out)
    assert out.is_file()
    assert "properties" in schema
    assert "preprocess" in schema["properties"]


def test_path_resolver_nas_migration_roundtrip(tmp_path: Path) -> None:
    host_a_raw = tmp_path / "host_a_nas" / "raw"
    host_a_out = tmp_path / "host_a_nas" / "sorted"
    host_a_raw.mkdir(parents=True)
    host_a_out.mkdir(parents=True)

    r_a = PathResolver(data_root=host_a_raw, output_root=host_a_out)
    rel_in = r_a.to_relative_data(host_a_raw / "sub-M01" / "ses-01" / "rec.rhd")
    rel_out = r_a.to_relative_output(host_a_out / "sub-M01" / "ses-01" / "run1")
    assert rel_in == "sub-M01/ses-01/rec.rhd"
    assert rel_out == "sub-M01/ses-01/run1"

    host_b_raw = tmp_path / "host_b_desktop" / "raw"
    host_b_out = tmp_path / "host_b_desktop" / "sorted"
    r_b = PathResolver(data_root=host_b_raw, output_root=host_b_out)
    assert r_b.resolve_data(rel_in) == (host_b_raw / "sub-M01" / "ses-01" / "rec.rhd").resolve()
    assert r_b.resolve_output(rel_out) == (host_b_out / "sub-M01" / "ses-01" / "run1").resolve()


def test_third_party_discovery_and_dj_pipeline_syntax() -> None:
    resolver = PathResolver.from_env()
    assert resolver.find_third_party("wTEMP.npz") is not None
    dj_file = Path(resolver.repo_root) / "src" / "neuroflow_ephys" / "catalog" / "dj_pipeline.py"
    tree = ast.parse(dj_file.read_text(encoding="utf-8"), filename=str(dj_file))
    compile(tree, str(dj_file), "exec")
