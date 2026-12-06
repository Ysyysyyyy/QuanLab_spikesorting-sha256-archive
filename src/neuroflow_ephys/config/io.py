"""YAML/JSON recipe loader with dotted CLI override support and JSON Schema export."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import yaml

from .models import PipelineConfig


def _coerce_scalar(raw: str) -> Any:
    low = raw.lower()
    if low == "true":
        return True
    if low == "false":
        return False
    if low in ("null", "none"):
        return None
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        pass
    if raw.startswith("[") or raw.startswith("{"):
        try:
            return json.loads(raw)
        except json.JSONDecodeError:
            pass
    return raw


def _apply_dotted_overrides(data: dict[str, Any], overrides: list[str]) -> dict[str, Any]:
    for item in overrides:
        if "=" not in item:
            raise ValueError(f"Override must be 'key.path=value', got '{item}'")
        key_path, raw_val = item.split("=", 1)
        parts = [p.strip() for p in key_path.split(".") if p.strip()]
        if not parts:
            raise ValueError(f"Empty override key in '{item}'")
        cur = data
        for part in parts[:-1]:
            if part not in cur or not isinstance(cur[part], dict):
                cur[part] = {}
            cur = cur[part]
        cur[parts[-1]] = _coerce_scalar(raw_val.strip())
    return data


def load_config(path: str | Path, overrides: list[str] | None = None) -> PipelineConfig:
    """Load a YAML or JSON recipe and validate it via Pydantic v2."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Recipe file not found: {p}")
    text = p.read_text(encoding="utf-8")
    if p.suffix.lower() == ".json":
        raw = json.loads(text)
    else:
        raw = yaml.safe_load(text) or {}
    if not isinstance(raw, dict):
        raise ValueError(f"Recipe root must be a mapping, got {type(raw).__name__}")
    if overrides:
        raw = _apply_dotted_overrides(raw, overrides)
    return PipelineConfig.model_validate(raw)


def export_json_schema(output_path: str | Path | None = None) -> dict[str, Any]:
    """Generate official JSON Schema for PipelineConfig (optionally writing to disk)."""
    schema = PipelineConfig.model_json_schema()
    if output_path is not None:
        out = Path(output_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(schema, indent=2, ensure_ascii=False), encoding="utf-8")
    return schema
