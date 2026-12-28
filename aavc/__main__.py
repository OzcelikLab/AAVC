"""Run the local AAVC pipeline and manage reproducible reference releases."""

import argparse
import json
import logging
import sys
import traceback
from pathlib import Path

from . import __version__
from . import references as ref
from .config import add_run_options, resolve_config


def audit(db):
    """Count data patterns that affect legacy lookups, without selecting winners."""
    repeated, conflicts = db.execute("""
        WITH groups AS (
          SELECT chr, pos, ref, alt, strand, count(*) AS n,
                 count(DISTINCT (frame, trunc_start, trunc_end, csq_imp,
                                 perc_lost, escapes_nmd, csq_pos)) AS outcomes
          FROM vault GROUP BY chr, pos, ref, alt, strand
        )
        SELECT count(*) FILTER (WHERE n > 1), count(*) FILTER (WHERE outcomes > 1)
        FROM groups""").fetchone()
    result = {
        "vault_repeated_exact_key_groups": repeated,
        "vault_groups_with_different_fields_used_by_loader": conflicts,
        "homopolymer_intervals_start_ge_end": db.execute(
            "SELECT count(*) FROM homopolymers WHERE start_pos >= end_pos"
        ).fetchone()[0],
        "mitochondrial_labels": {},
    }
    for name in ("repeats", "domains", "clinvar", "exons", "functional"):
        result["mitochondrial_labels"][name] = dict(
            db.execute(
                f"""SELECT chr, count(*) FROM "{name}" WHERE chr IN ('MT','M','chrMT','chrM') GROUP BY chr"""
            ).fetchall()
        )
    return result


def main():
    parser = argparse.ArgumentParser(prog="python -m aavc", description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="action", required=True)
    add_run_options(commands.add_parser("run", help="Prepare and classify variants"))
    store_option = argparse.ArgumentParser(add_help=False)
    store_option.add_argument("--references", type=Path, default=ref.STORE,
                              help="Reference store (default: references/ in the project)")

    def management(name, help_text):
        return commands.add_parser(name, help=help_text, parents=[store_option])

    for cmd, desc in [
        ("init", "Copy and select the first reference release"),
        ("stage", "Build a candidate release without selecting it"),
    ]:
        group = management(cmd, desc)
        group.add_argument(
            "--source",
            type=Path,
            required=True,
            help="Folder with the core database and reference files",
        )
        group.add_argument(
            "--name", required=True, help="Folder name for a new release, e.g. GRCh38-v2"
        )
        group.add_argument("--profile", type=Path, default=ref.INITIAL)
        for name in ref.PARQUET:
            group.add_argument(
                "--" + name, type=Path, help="Exact path if automatic discovery is ambiguous"
            )
    group = management("import-release", "Copy one release from another reference store")
    group.add_argument(
        "source", type=Path, help="Reference store containing CURRENT and release directories"
    )
    group.add_argument("--name", required=True, help="New local name, e.g. GRCh38-v2")
    group.add_argument("--release", help="Source name or digest (default CURRENT)")
    group = management("bundle", "Export one reference release as a verified ZIP64 archive")
    group.add_argument("output", type=Path)
    group.add_argument("--release", help="Name or digest (default CURRENT)")
    for cmd, desc in [
        ("verify", "Verify hashes, schema and counts"),
        ("audit", "Inspect potential sources of differences"),
    ]:
        group = management(cmd, desc)
        group.add_argument("release", nargs="?")
    management("list", "List locally available releases")
    group = management("use", "Verify and select a release for future sessions")
    group.add_argument("release")
    args = parser.parse_args()
    if args.action == "run":
        logging.basicConfig(
            level=logging.DEBUG if args.debug else logging.INFO,
            format="%(asctime)s %(levelname)s %(message)s",
            datefmt="%H:%M:%S",
        )
        try:
            from .pipeline import run

            run(resolve_config(args))
            return 0
        except KeyboardInterrupt:
            logging.getLogger("aavc").error("Run interrupted")
            return 130
        except Exception as exc:  # noqa: BLE001 - CLI boundary, preserve --debug tracebacks
            logging.getLogger("aavc").error("Run failed (%s): %s", type(exc).__name__, exc)
            if args.debug:
                traceback.print_exc()
            return 1
    try:
        store = args.references.expanduser().resolve()
        if args.action in ("init", "stage"):
            first = args.action == "init"
            version = ref.stage(
                args.source,
                profile_path=args.profile,
                store=store,
                initial=first,
                name=args.name,
                overrides={k: getattr(args, k) for k in ref.PARQUET},
            )
            print("Active release" if first else "Candidate release", version)
            print(
                "14 sources opened. Assembly and classifier equivalence still require validation."
            )
        elif args.action == "import-release":
            version = ref.import_release(args.source, args.name, store=store, release=args.release)
            print("Imported", args.name, version)
            print("Active release", ref.release_id(store=store))
        elif args.action == "bundle":
            from .bundle import build

            version = build(args.output, args.release, store=store)
            print("Archived", version, "to", args.output)
            print("ZIP SHA-256", ref.checksum(args.output.expanduser()))
        elif args.action == "verify":
            print(
                "Verified 5 SHA-256 hashes, 10 tables and 4 views for", ref.verify(args.release, store=store)
            )
        elif args.action == "audit":
            version = ref.release_id(args.release, store)
            db = ref.connect(version, store=store)
            try:
                print(json.dumps({"release": version, **audit(db)}, indent=2, sort_keys=True))
            finally:
                db.close()
        elif args.action == "list":
            current = ref.release_id(store=store) if (store / "CURRENT").exists() else None
            for path in sorted(store.glob("*/manifest.json")):
                name = path.parent.name
                if name.startswith("."):
                    continue
                version = ref.release_id(name, store)
                print(
                    "*" if current == version else " ", name, "" if name == version else version
                )
        else:
            ref.select(args.release, store=store)
            print("Active release", args.release)
    except (
        ref.ReferenceError,
        OSError,
        KeyError,
        ValueError,
        TypeError,
        ref.duckdb.Error,
    ) as exc:
        print(f"Setup failed ({type(exc).__name__}): {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
