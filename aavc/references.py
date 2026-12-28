"""Versioned read-only DuckDB releases. Setup and verification are explicit."""

import hashlib
import json
import os
import re
import shutil
import tempfile
from pathlib import Path

import duckdb

ROOT = Path(__file__).resolve().parents[1]
STORE = ROOT / "references"
INITIAL = ROOT / "profiles" / "initial.json"
PARQUET = ("funcvep", "gnomad", "phylop", "pangolin")
FILES = ("core.duckdb",) + tuple(f"{name}.parquet" for name in PARQUET)
PANGOLIN_DOI = "https://doi.org/10.5281/zenodo.15649338"
PANGOLIN_ATTRIBUTION = (
    "Nils Wagner and Aleksandr Neverov (2025), Pangolin precomputed scores v1, "
    + PANGOLIN_DOI
    + ". CC BY 4.0 https://creativecommons.org/licenses/by/4.0/. "
    "Converted masked GRCh38 SNVs to Parquet with gene IDs and normalized chromosome labels."
)
PANGOLIN_EXPECTED_MD5 = "679ef0b50e511b6102b4b88fbf811108"
PANGOLIN_GENE_FILES = 19_913
PANGOLIN_COLUMNS = {
    "CHROM": "VARCHAR",
    "POS": "INTEGER",
    "REF": "VARCHAR",
    "ALT": "VARCHAR",
    "ensg_id": "VARCHAR",
    "pangolin_gain_score": "DOUBLE",
    "pangolin_gain_pos": "SMALLINT",
    "pangolin_loss_score": "DOUBLE",
    "pangolin_loss_pos": "SMALLINT",
}
TABLES = {
    "exons",
    "gene_metrics",
    "disease_assoc",
    "clinvar",
    "functional",
    "domains",
    "regional_constraints",
    "repeats",
    "homopolymers",
    "vault",
}
SKIP = {"patient_variants", "output", "input", "cache", "prepared", "backup", "__pycache__"}


class ReferenceError(RuntimeError):
    pass


def require(value, message):
    if not value:
        raise ReferenceError(message)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def checksum(path, dest=None):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(4 * 1024**2), b""):
            h.update(part)
            if dest is not None:
                dest.write(part)
    return h.hexdigest()


def check_profile(profile, *, template=False):
    require(profile["format"] == 1, "Unsupported release profile")
    require(
        set(profile["parquet"]) == set(PARQUET),
        "AAVC v2 requires FuncVEP, gnomAD, phyloP and Pangolin. "
        "Install a complete GRCh38 reference bundle. See DATABASE.md.",
    )
    require(set(profile["core"]["tables"]) == TABLES, "Expected the ten AAVC evidence tables")
    require(profile.get("target_assembly") == "GRCh38", "Expected GRCh38 references")
    meta = profile["parquet"]["pangolin"]
    if template and meta["rows"] is None and meta["bytes"] is None:
        return
    for key in ("rows", "bytes"):
        require(type(meta[key]) is int and meta[key] > 0, f"Expected pinned Pangolin {key}")


def _pangolin_audit(report):
    """Validate the REF=N accounting and keep per-gene counts in the build log only."""
    fields = {"source_rows", "skipped_ref_n", "skipped_ref_n_by_gene", "genes_all_ref_n"}
    if fields.isdisjoint(report):
        return {}  # Older reports predate the REF=N audit.
    require(fields <= report.keys(), "Incomplete Pangolin REF=N audit")
    source, skipped = report["source_rows"], report["skipped_ref_n"]
    counts, omitted = report["skipped_ref_n_by_gene"], report["genes_all_ref_n"]
    require(
        type(source) is int
        and type(skipped) is int
        and isinstance(counts, dict)
        and len(counts) <= report["gene_files"]
        and all(
            re.fullmatch(r"ENSG[0-9]{11}(?:_PAR_Y)?", gene) and type(n) is int and n > 0
            for gene, n in counts.items()
        )
        and skipped == sum(counts.values())
        and source == report["rows"] + skipped
        and isinstance(omitted, list)
        and all(isinstance(gene, str) and gene in counts for gene in omitted)
        and len(set(omitted)) == len(omitted) < report["gene_files"],
        "Invalid Pangolin REF=N audit",
    )
    return {
        "source_rows": source,
        "skipped_ref_n": skipped,
        "genes_with_ref_n": len(counts),
        "genes_all_ref_n": omitted,
    }


def pangolin_profile(path):
    """Validate the Pangolin build report and retain portable source metadata."""
    require(path.is_file(), f"Missing Pangolin Parquet file: {path}")
    sidecar = Path(str(path) + ".json")
    require(sidecar.is_file(), f"Missing Pangolin build report: {sidecar}")
    report = read_json(sidecar)
    require(
        isinstance(report, dict)
        and report.get("full_build") is True
        and report.get("gene_files") == PANGOLIN_GENE_FILES,
        f"Expected a full Pangolin build from all {PANGOLIN_GENE_FILES:,} gene files",
    )
    archive = report["archive"]
    require(
        isinstance(archive, dict)
        and report.get("doi") == PANGOLIN_DOI
        and archive.get("md5") == PANGOLIN_EXPECTED_MD5
        and report.get("assembly") == "GRCh38"
        and report.get("masked") is True
        and report.get("window_nt") == 50,
        "Wrong Pangolin archive. Use masked GRCh38 SNVs from " + PANGOLIN_DOI,
    )
    for item, label in [(archive, "archive"), (report, "Parquet")]:
        require(
            type(item["bytes"]) is int and item["bytes"] > 0 and SHA.fullmatch(item["sha256"]),
            f"Invalid Pangolin {label} size or SHA-256",
        )
    require(type(report["rows"]) is int, "Invalid Pangolin row count")
    audit = _pangolin_audit(report)
    require(
        report["rows"] >= PANGOLIN_GENE_FILES - len(audit.get("genes_all_ref_n", [])),
        "Invalid Pangolin row count",
    )
    require(path.stat().st_size == report["bytes"], "Pangolin file size differs from report")
    require(SHA.fullmatch(report["builder_sha256"]), "Invalid Pangolin builder SHA-256")
    meta = read_json(INITIAL)["parquet"]["pangolin"]
    meta.update(
        source_release=PANGOLIN_DOI,
        source=PANGOLIN_ATTRIBUTION,
        archive={key: archive[key] for key in ("md5", "sha256", "bytes")},
        gene_files=PANGOLIN_GENE_FILES,
        masked=True,
        window_nt=50,
        builder_sha256=report["builder_sha256"],
        duckdb_version=report["duckdb_version"],
        sha256=report["sha256"],
        bytes=report["bytes"],
        rows=report["rows"],
        **audit,
    )
    return meta


def discover(source, profile, overrides):
    """Only consider the project top level and its reference directories."""
    require(source.is_dir(), "Supply --source pointing to a folder of reference files.")
    sources = [
        source / name
        for name in ("core.duckdb", "aavc_zenodo.duckdb")
        if (source / name).is_file()
    ]
    require(len(sources) == 1, "Supply exactly one core.duckdb or aavc_zenodo.duckdb.")
    db = sources[0]
    require(not Path(str(db) + ".wal").exists(), "Close database writers before staging.")
    paths = {"core.duckdb": db}
    found = {name: set() for name in PARQUET}

    def consider(p):
        if p.suffix.lower() != ".parquet" or not p.is_file():
            return
        size = p.stat().st_size
        for name, meta in profile["parquet"].items():
            if size == meta["bytes"] or (meta["bytes"] is None and p.name == name + ".parquet"):
                found[name].add(p.resolve())

    for path in source.iterdir():
        consider(path)
    for folder in ("annotation_database", "other_data", "data"):
        for directory, dirs, names in os.walk(source / folder, followlinks=False):
            dirs[:] = [s for s in dirs if s not in SKIP and not s.startswith(".")]
            for name in names:
                consider(Path(directory) / name)
    for name, meta in profile["parquet"].items():
        if overrides.get(name):
            file = Path(overrides[name]).expanduser().resolve()
        else:
            require(
                len(found[name]) == 1,
                f"Found {len(found[name])} candidates for {name}. Use --{name} with the exact file.",
            )
            file = next(iter(found[name]))
        require(
            file.is_file() and (meta["bytes"] is None or file.stat().st_size == meta["bytes"]),
            f"{name} does not match the profile size",
        )
        paths[name + ".parquet"] = file
    return paths


def _open(folder, profile, *, threads=None):
    """Check raw schemas. Never change biological identifiers or scoring behavior."""
    check_profile(profile)
    require(not (folder / "core.duckdb.wal").exists(), "Unexpected DuckDB WAL in release")
    options = {} if threads is None else {"threads": int(threads)}
    db = duckdb.connect(str(folder / "core.duckdb"), read_only=True, config=options)
    try:
        require(
            {r[0] for r in db.execute("SHOW TABLES").fetchall()} == TABLES,
            "Unexpected set of core tables",
        )
        for name in sorted(TABLES):
            meta = profile["core"]["tables"][name]
            cols = db.execute(f'DESCRIBE main."{name}"').fetchall()
            require(
                {r[0]: r[1] for r in cols} == meta["columns"], f"Unexpected columns in {name}"
            )
            n = db.execute(f'SELECT count(*) FROM main."{name}"').fetchone()[0]
            require(n == meta["rows"], f"Unexpected row count in {name}")
        for name in PARQUET:
            path = str((folder / (name + ".parquet")).resolve())
            require(
                not any(c in path for c in "*?["),
                "Avoid wildcard characters in the release path",
            )
            meta = profile["parquet"][name]
            cols = db.execute(
                "SELECT name,type FROM parquet_schema(?) WHERE type IS NOT NULL", [path]
            ).fetchall()
            require(
                len(cols) == len(meta["physical_types"])
                and dict(cols) == meta["physical_types"],
                f"Unexpected Parquet fields in {name}",
            )
            counts = db.execute(
                "SELECT num_rows FROM parquet_file_metadata(?)", [path]
            ).fetchall()
            require(counts == [(meta["rows"],)], f"Unexpected Parquet row count in {name}")
            literal = path.replace("'", "''")
            db.execute(f"""CREATE TEMP VIEW "{name}" AS SELECT * FROM
                           read_parquet('{literal}', hive_partitioning=false)""")
            if name == "pangolin":
                # INTEGER and SMALLINT both have physical Parquet type INT32.
                fields = db.execute("DESCRIBE pangolin").fetchall()
                require(
                    {r[0]: r[1] for r in fields} == PANGOLIN_COLUMNS,
                    "Unexpected logical types in Pangolin",
                )
            require(
                db.execute(f'SELECT * FROM "{name}" LIMIT 1').fetchone() is not None,
                f"Empty annotation source {name}",
            )
        return db
    except BaseException:
        db.close()
        raise


ID_FILE = "RELEASE.sha256"
SHA = re.compile(r"[0-9a-f]{64}")


def check_name(name):
    require(
        bool(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,62}", name))
        and not name.endswith(".")
        and name.upper() != "CURRENT",
        "Choose a short release name such as GRCh38-v2, without spaces or slashes",
    )


def release_id(value=None, store=STORE):
    """Resolve a name once. CURRENT, workers and run records always use the full digest."""
    if value is None:
        marker = store / "CURRENT"
        require(
            marker.is_file(), "No selected release. Install a reference bundle or run init."
        )
    elif SHA.fullmatch(value):
        return value
    else:
        check_name(value)
        marker = store / value / ID_FILE
        require(
            marker.is_file() and not marker.parent.is_symlink(), f"Unknown release: {value}"
        )
    require(not marker.is_symlink(), f"Expected a regular file at {marker}")
    version = marker.read_text(encoding="ascii").strip()
    require(bool(SHA.fullmatch(version)), f"Invalid SHA-256 release ID in {marker}")
    return version


def _locations(version, store):
    require(bool(SHA.fullmatch(version)), "Expected a full SHA-256 release ID")
    legacy = store / version
    if legacy.is_dir() and not legacy.is_symlink():
        yield legacy
    for marker in store.glob("*/" + ID_FILE):
        folder = marker.parent
        if folder.name.startswith(".") or folder.is_symlink() or marker.is_symlink():
            continue
        if marker.is_file() and marker.read_bytes().strip() == version.encode("ascii"):
            check_name(folder.name)
            yield folder


def release_directory(version, store=STORE):
    """Resolve a pinned ID in either a named store or an older hash-named store."""
    matches = list(_locations(version, store))
    require(len(matches) <= 1, f"Multiple folders for {version}. Keep one copy per store.")
    require(matches, f"Cannot find release {version} in {store}. Check CURRENT and {ID_FILE}.")
    return matches[0]


def manifest(release=None, *, store=STORE, full=False):
    version = release_id(release, store)
    folder = release_directory(version, store)
    require(not (folder / "manifest.json").is_symlink(), "Expected a local manifest")
    doc = read_json(folder / "manifest.json")
    require(digest(doc) == version, "Release manifest was changed")
    require(doc["format"] == 1, "Unsupported release manifest")
    check_profile(doc["profile"])
    require(set(doc["files"]) == set(FILES), "Incomplete release manifest")
    for fn in FILES:
        path = folder / fn
        meta = doc["files"][fn]
        require(
            path.is_file() and not path.is_symlink() and path.stat().st_size == meta["bytes"],
            f"Missing or unexpected file size for {fn}",
        )
        if full:
            require(checksum(path) == meta["sha256"], f"SHA-256 mismatch for {fn}")
    return doc


def connect(release=None, *, store=STORE, full=False, threads=None):
    """Open all 14 sources. Pass one fixed release ID to every worker of a run."""
    version = release_id(release, store)
    doc = manifest(version, store=store, full=full)
    return _open(release_directory(version, store), doc["profile"], threads=threads)


def verify(release=None, *, store=STORE):
    version = release_id(release, store)
    connect(version, store=store, full=True).close()
    return version


def _point(store, version):
    with tempfile.TemporaryDirectory(dir=store) as temp:
        pointer = Path(temp) / "CURRENT"
        pointer.write_text(version + "\n", encoding="ascii")
        os.replace(pointer, store / "CURRENT")


def select(version, *, store=STORE):
    """Switch future sessions only, after verifying the complete release."""
    _point(store, verify(version, store=store))


def stage(
    source, *, profile_path=INITIAL, overrides=None, store=STORE, initial=False, name=None
):
    """Copy exactly five data files. Check the copy before publishing it."""
    source = Path(source).expanduser().resolve()
    profile = read_json(Path(profile_path))
    check_profile(profile, template=True)
    if initial and (store / "CURRENT").exists():
        raise ReferenceError("A release is active. Run verify or stage a separate candidate.")
    paths = discover(source, profile, overrides or {})
    if profile["parquet"]["pangolin"]["rows"] is None:
        profile["parquet"]["pangolin"] = pangolin_profile(paths["pangolin.parquet"])
    source_report = source / "aavc_zenodo.json"
    provenance = {}
    if paths["core.duckdb"].name == "aavc_zenodo.duckdb" and source_report.exists():
        data = read_json(source_report)
        require(
            data["archive"]["sha256"] == profile["core"]["archive_sha256"],
            "Builder report does not match the declared source archive",
        )
        require(
            data.get("verified_after_reopen") is True,
            "Core builder verification was incomplete",
        )
        provenance = {k: data.get(k) for k in ("duckdb_version", "pandas_version")}
    doc = {"format": 1, "profile": profile, "core_builder_report": provenance, "files": {}}
    return _publish(paths, doc, store, name, initial)


def import_release(source, name, *, store=STORE, release=None):
    """Copy a published release with its original identity. Activate only in a new store."""
    source = Path(source).expanduser().resolve()
    version = release_id(release, source)
    folder = release_directory(version, source)
    doc = manifest(version, store=source)
    paths = {fn: folder / fn for fn in FILES}
    return _publish(paths, doc, store, name, not (store / "CURRENT").exists(), expected=version)


def _publish(paths, doc, store, name, initial, *, expected=None):
    check_profile(doc["profile"])
    if name is not None:
        check_name(name)
        require(
            not (store / name).exists() and not (store / name).is_symlink(),
            f"Release name already exists: {name}",
        )
    profile = doc["profile"]
    store.mkdir(parents=True, exist_ok=True)
    total = sum(f.stat().st_size for f in paths.values())
    require(
        shutil.disk_usage(store).free >= total + 16 * 1024**2,
        f"Not enough free space. Need about {total / 1e9:.2f} GB plus working space.",
    )
    with tempfile.TemporaryDirectory(dir=store, prefix=".staging-") as tmp:
        folder = Path(tmp) / "release"
        folder.mkdir()
        for fn, path in paths.items():
            print(f"Copying and hashing {fn}", flush=True)
            if fn == "core.duckdb":
                require(not Path(str(path) + ".wal").exists(), "Close database writers first.")
            before = path.stat()
            with (folder / fn).open("xb") as dest:
                h = checksum(path, dest)
            after = path.stat()
            require(
                (before.st_size, before.st_mtime_ns, before.st_ino)
                == (after.st_size, after.st_mtime_ns, after.st_ino),
                f"{fn} changed while copying. Stage again with stable sources.",
            )
            target = (
                profile["core"] if fn == "core.duckdb" else profile["parquet"][Path(fn).stem]
            )
            require(
                not target.get("sha256") or target["sha256"] == h,
                f"Wrong source checksum for {fn}",
            )
            if expected:
                require(h == doc["files"][fn]["sha256"], f"Source SHA-256 mismatch for {fn}")
            require(checksum(folder / fn) == h, f"Copy verification failed for {fn}")
            if expected is None:
                doc["files"][fn] = {"sha256": h, "bytes": after.st_size}
        require(
            not Path(str(paths["core.duckdb"]) + ".wal").exists(),
            "Source DB changed during setup",
        )
        _open(folder, profile).close()
        version = digest(doc)
        (folder / "manifest.json").write_text(
            json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        require(not expected or version == expected, "Imported release changed identity")
        if name is not None:
            (folder / ID_FILE).write_text(version + "\n", encoding="ascii")
        if any(_locations(version, store)):
            require(name is None, f"Release {version} is already installed. See aavc list.")
            verify(version, store=store)
        else:
            destination = store / (name or version)
            require(not destination.exists(), f"Release already exists: {destination.name}")
            folder.rename(destination)
    if initial:
        require(not (store / "CURRENT").exists(), "Another release was activated during setup")
        _point(store, version)
    return version
