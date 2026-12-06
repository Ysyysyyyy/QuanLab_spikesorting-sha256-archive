"""Unified CLI entry point (`nf-ephys`) for recipes, catalog, continuous/snippet sorting, and plugins."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .config.io import export_json_schema, load_config
from .config.models import ExportConfig, InputConfig, PipelineConfig, PreprocessConfig, ProbeConfig, RuntimeConfig, SorterConfig
from .core.paths import PathResolver
from .pipeline.runner import run_recipe
from .version import __version__


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="nf-ephys",
        description=f"NeuroFlow Ephys v{__version__} - Modular Extracellular Electrophysiology & Catalog CLI",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # 1. nf-ephys run <recipe.yaml>
    p_run = sub.add_parser("run", help="Run a YAML/JSON pipeline recipe.")
    p_run.add_argument("recipe", type=str, help="Path to YAML or JSON recipe.")
    p_run.add_argument("--set", dest="overrides", action="append", default=[], help="Dotted override (e.g. --set sorter.name=spykingcircus2).")
    p_run.add_argument("--env-file", type=str, default=None, help="Optional .env file for root paths.")

    # 2. nf-ephys schema
    p_schema = sub.add_parser("schema", help="Print or export PipelineConfig JSON Schema.")
    p_schema.add_argument("--output", type=str, default=None, help="Optional output .json path.")

    # 3. nf-ephys catalog ...
    p_cat = sub.add_parser("catalog", help="Manage and query the local SQLite metadata catalog.")
    cat_sub = p_cat.add_subparsers(dest="catalog_cmd", required=True)
    cat_sub.add_parser("list", help="List all registered sorting runs.")

    p_q = cat_sub.add_parser("query", help="Query units across sessions and brain regions.")
    p_q.add_argument("--brain-region", type=str, default=None)
    p_q.add_argument("--subject-id", type=str, default=None)
    p_q.add_argument("--group", type=str, default=None)
    p_q.add_argument("--min-snr", type=float, default=None)
    p_q.add_argument("--max-isi", type=float, default=None)

    p_sync = cat_sub.add_parser("sync-phy", help="Sync edited Phy cluster_group.tsv back into catalog.")
    p_sync.add_argument("--run-id", type=str, required=True)
    p_sync.add_argument("--phy-dir", type=str, default=None)
    p_sync.add_argument("--curator", type=str, default="manual")
    p_sync.add_argument("--notes", type=str, default="")

    p_reb = cat_sub.add_parser("rebuild", help="Rebuild SQLite catalog by scanning run_manifest.json files.")
    p_reb.add_argument("--output-root", type=str, default=None)

    # 4. nf-ephys sort-continuous
    p_cont = sub.add_parser("sort-continuous", help="Quick CLI for continuous silicon probe or tetrode sorting.")
    p_cont.add_argument("--data-path", type=str, required=True)
    p_cont.add_argument("--output-dir", type=str, default="./ephys_results")
    p_cont.add_argument("--data-format", type=str, default="auto")
    p_cont.add_argument("--probe-kind", type=str, default="tetrode", choices=["silicon", "tetrode"])
    p_cont.add_argument("--probe-type", type=str, default="linear", choices=["linear", "staggered"])
    p_cont.add_argument("--probe-pitch", type=float, default=25.0)
    p_cont.add_argument("--inter-tetrode-spacing", type=float, default=300.0)
    p_cont.add_argument("--probe-file", type=str, default=None)
    p_cont.add_argument("--n-channels", type=int, default=None)
    p_cont.add_argument("--sampling-frequency", type=float, default=None)
    p_cont.add_argument("--gain-to-uv", type=float, default=None)
    p_cont.add_argument("--sorter", type=str, default="kilosort4", choices=["kilosort4", "mountainsort5", "tridesclous2", "spykingcircus2", "lupin"])
    p_cont.add_argument("--detect-sign", type=int, default=-1, choices=[-1, 0, 1])
    p_cont.add_argument("--detect-threshold", type=float, default=None)
    p_cont.add_argument("--filter-type", type=str, default="bandpass", choices=["bandpass", "highpass", "none"])
    p_cont.add_argument("--denoising", type=str, default="cmr", choices=["cmr", "car", "destripe", "local_cmr", "local_car", "none"])
    p_cont.add_argument("--n-jobs", type=int, default=1)
    p_cont.add_argument("--cache-preprocessed", action="store_true", default=False)

    # 5. nf-ephys sort-snippets
    p_snip = sub.add_parser("sort-snippets", help="Invoke protected Plexon snippet sorting engines via adapter.")
    p_snip.add_argument("--variant", type=str, default="ms5_aligned", choices=["ms5_aligned", "ms5_scheme1", "waveclus3", "intersection"])
    p_snip.add_argument("--data-path", type=str, required=True)
    p_snip.add_argument("--output-dir", type=str, default="./snippet_results")

    # 6. nf-ephys convert-mclust
    p_mc = sub.add_parser("convert-mclust", help="Invoke protected MClust 4.4 -> Phy converter via adapter.")
    p_mc.add_argument("--data-path", type=str, required=True)
    p_mc.add_argument("--output-dir", type=str, default="./mclust_phy_results")

    # 7. nf-ephys install-plugins
    sub.add_parser("install-plugins", help="Install Phy 2.1 tetrode plugins & binaries into ~/.phy/.")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args, unknown = parser.parse_known_args(argv)

    if args.command == "run":
        resolver = PathResolver.from_env(env_file=args.env_file)
        cfg = load_config(args.recipe, overrides=args.overrides)
        res = run_recipe(cfg, resolver=resolver)
        print(f"Completed run_id={res.run_id} (param_hash={res.param_hash}, cached={res.cached_hit}) -> {res.output_dir}")
        return 0

    if args.command == "schema":
        schema = export_json_schema(args.output)
        if args.output is None:
            print(json.dumps(schema, indent=2, ensure_ascii=False))
        else:
            print(f"Exported JSON schema -> {args.output}")
        return 0

    if args.command == "catalog":
        from .catalog.store import CatalogStore

        resolver = PathResolver.from_env()
        db_path = resolver.catalog_db or Path("./catalog.sqlite").resolve()
        store = CatalogStore(db_path)
        if args.catalog_cmd == "list":
            df = store.list_runs()
            print(df.to_string(index=False) if not df.empty else "No runs registered.")
        elif args.catalog_cmd == "query":
            df = store.query_units(
                brain_region=args.brain_region,
                subject_id=args.subject_id,
                group=args.group,
                min_snr=args.min_snr,
                max_isi=args.max_isi,
            )
            print(df.to_string(index=False) if not df.empty else "No matching units found.")
        elif args.catalog_cmd == "sync-phy":
            cur = store.sync_phy_curation(
                run_id=args.run_id,
                phy_dir=Path(args.phy_dir) if args.phy_dir else None,
                resolver=resolver,
                curator=args.curator,
                notes=args.notes,
            )
            print(f"Synced Phy curation v{cur.version} for {cur.run_id} (good={cur.good_units}, mua={cur.mua_units}, noise={cur.noise_units})")
        elif args.catalog_cmd == "rebuild":
            root = Path(args.output_root) if args.output_root else (resolver.output_root or Path(".").resolve())
            n = store.rebuild_from_root(root)
            print(f"Rebuilt catalog at {db_path} from {n} run_manifest.json file(s).")
        return 0

    if args.command == "sort-continuous":
        cfg = PipelineConfig(
            kind="continuous",
            input=InputConfig(
                data_path=args.data_path,
                data_format=args.data_format,
                n_channels=args.n_channels,
                sampling_frequency=args.sampling_frequency,
                gain_to_uv=args.gain_to_uv,
            ),
            runtime=RuntimeConfig(n_jobs=args.n_jobs),
            probe=ProbeConfig(
                kind=args.probe_kind,
                probe_type=args.probe_type,
                probe_pitch=args.probe_pitch,
                inter_tetrode_spacing=args.inter_tetrode_spacing,
                probe_file=args.probe_file,
            ),
            preprocess=PreprocessConfig(
                filter_type=args.filter_type,
                denoising=args.denoising,
                cache_preprocessed=args.cache_preprocessed,
            ),
            sorter=SorterConfig(
                name=args.sorter,
                detect_sign=args.detect_sign,
                detect_threshold=args.detect_threshold,
            ),
            export=ExportConfig(output_dir=args.output_dir),
        )
        run_recipe(cfg)
        return 0

    if args.command == "sort-snippets":
        legacy_args: dict[str, object] = {}
        i = 0
        while i < len(unknown):
            tok = unknown[i]
            if tok.startswith("--"):
                key = tok[2:].replace("-", "_")
                if i + 1 < len(unknown) and not unknown[i + 1].startswith("--"):
                    legacy_args[key] = unknown[i + 1]
                    i += 2
                else:
                    legacy_args[key] = True
                    i += 1
            else:
                i += 1
        cfg = PipelineConfig(
            kind="snippet",
            snippet_variant=args.variant,
            input=InputConfig(data_path=args.data_path),
            export=ExportConfig(output_dir=args.output_dir),
            legacy_args=legacy_args,
        )
        run_recipe(cfg)
        return 0

    if args.command == "convert-mclust":
        cfg = PipelineConfig(
            kind="mclust",
            input=InputConfig(data_path=args.data_path),
            export=ExportConfig(output_dir=args.output_dir),
        )
        run_recipe(cfg)
        return 0

    if args.command == "install-plugins":
        resolver = PathResolver.from_env()
        repo = resolver.repo_root or Path(__file__).resolve().parents[2]
        installer = repo / "scripts" / "install_phy_plugins.py"
        import subprocess

        subprocess.run([sys.executable, str(installer)], check=True)
        return 0

    parser.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
