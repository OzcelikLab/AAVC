"""Predictor-independent rule evidence and its parent-process SQLite store.

The lookup table contains ordered pointers, never a second copy of a result.
A partially evaluated group must go through preparation again. Previously
committed individual annotations in that group are still reusable.
"""

from __future__ import annotations

import hashlib
import json
import math
import sqlite3
import sys
import time
from collections.abc import Iterable, Iterator, Mapping
from itertools import islice
from operator import itemgetter
from pathlib import Path
from types import SimpleNamespace
from typing import Any, TypeVar

import pandas as pd

from .config import OUTPUT_COLUMNS, RunConfig, source_digest
from .pangolin import COLUMNS as PANGOLIN_COLUMNS
from .pangolin import policy
from .prediction import SPLICE_CODES
from .protein_loss import NOT_APPLICABLE
from .rules import ACMG
from .variants import optional_float

# This application ID intentionally differs from the PostgreSQL-era cache.
APPLICATION_ID = 0x41415644
SCHEMA_VERSION = 2
_WRITE_ROWS = 65_536
_WRITE_BYTES = 128 * 1024 * 1024
_NUMERIC_FIELDS = ("phylop", *PANGOLIN_COLUMNS, "grpmax", "POS", "nhomalt")
_OMIT = (
    frozenset(OUTPUT_COLUMNS).difference({"annotation_id"}).union({"__row_index", "predictor"})
)
Row = dict[str, Any]
State = dict[str, Any]
_T = TypeVar("_T")


class CacheContractError(RuntimeError):
    """The current evidence format cannot safely represent this assessment."""


def collect_evidence(variant, predictor: str) -> tuple[ACMG, State]:
    """Run the same rule order as the uncached classifier, deferring FuncVEP."""
    assessment = ACMG(variant, predictor=predictor)
    assessment.classify(defer_funcvep=True)
    pending = assessment.funcvep_deferred
    if pending and (assessment.criteria["PP3"] != 0 or assessment.criteria["BP4"] != 0):
        raise CacheContractError("Deferred FuncVEP slots were subsequently overwritten")
    pct, basis = getattr(variant, "protein_loss", NOT_APPLICABLE)
    return assessment, {
        "criteria": list(assessment.criteria.items()),
        "flags": list(assessment.flags),
        "funcvep_deferred": bool(pending),
        "mixed_splice_band": assessment.mixed_splice_band,
        "protein_loss_pct": pct,
        "protein_loss_basis": basis,
    }


def finish_assessment(
    assessment: ACMG, evidence: State, deactivate_pm2: bool, deactivate_pp5_bp6: bool
):
    """Reapply the current model and final scoring switches on a private copy."""
    pairs = evidence["criteria"]
    pending = evidence["funcvep_deferred"]
    if [name for name, _ in pairs] != list(assessment.criteria) or not isinstance(
        pending, bool
    ):
        raise CacheContractError("Invalid cached criteria schema or order")
    band = evidence["mixed_splice_band"]
    if band is not None and (not pending or band not in SPLICE_CODES):
        raise CacheContractError("Invalid deferred mixed splice band")
    assessment.mixed_splice_band = band
    assessment.criteria = dict(pairs)
    assessment.flags = list(evidence["flags"])
    assessment._defer_funcvep = False
    if pending:
        assessment._apply_funcvep_cte_prediction()
    deactivated = []
    if deactivate_pm2:
        deactivated.append("PM2")
    if deactivate_pp5_bp6:
        deactivated.extend(("PP5", "BP6"))
    assessment.calc_ACMG_class(deactivated)
    return assessment.variant


def score_cached(config: RunConfig, record: Row, evidence: State) -> Row:
    """Use the normal ACMG scorer even when no database lookup is necessary."""
    start = time.perf_counter()
    variant = SimpleNamespace(FuncVEP=optional_float(record.get("funcvep_score")))
    assessment = ACMG(variant, predictor=config.predictor)
    finish_assessment(
        assessment, evidence, not config.activate_pm2, not config.activate_pp5_bp6
    )
    return {
        "annotation_id": record["annotation_id"],
        "ACMG_class": variant.ACMG_classification,
        "ACMG_score": variant.ACMG_score,
        "ACMG_criteria": str(variant.ACMG_criteria),
        "ACMG_flags": str(variant.ACMG_flags),
        "ACMG_probability": variant.post_prob,
        "AAVC_status": "ok",
        "AAVC_error": None,
        "AAVC_seconds": round(time.perf_counter() - start, 4),
        "protein_loss_pct": evidence["protein_loss_pct"],
        "protein_loss_basis": evidence["protein_loss_basis"],
    }


def scalar(value: Any) -> Any:
    """Convert nullable pandas and NumPy scalars to JSON-compatible values."""
    if value is None or value is pd.NA:
        return None
    if isinstance(value, (int, str)):
        return value
    if isinstance(value, float):
        return None if math.isnan(value) else float(value)
    if pd.isna(value):
        return None
    return value.item() if hasattr(value, "item") else value


def _dump(value: Any, *, sort: bool = False) -> str:
    # Preserve input column order on disk. Canonicalize only when hashing.
    return json.dumps(value, sort_keys=sort, separators=(",", ":"), ensure_ascii=False)


def digest(value: Any) -> str:
    return hashlib.sha256(_dump(value, sort=True).encode()).hexdigest()


def _encode(key: str, value: Any) -> tuple[str, bytes]:
    """Bind the serialized state or ordered group membership to its lookup key."""
    payload = _dump(value)
    checksum = hashlib.sha256((key + payload).encode()).digest()
    return payload, checksum


def _verify(key: str, payload: str, checksum: bytes) -> None:
    if hashlib.sha256((key + payload).encode()).digest() != checksum:
        raise CacheContractError("AAVC cache payload integrity check failed")


def _decode(key: str, payload: str, checksum: bytes) -> Any:
    _verify(key, payload, checksum)
    return json.loads(payload)


def _stamp(path: Path | None) -> tuple[str, int, int] | None:
    if path is None:
        return None
    resolved = Path(path).resolve()
    try:
        stat = resolved.stat()
    except FileNotFoundError:
        return str(resolved), -1, -1
    return str(resolved), stat.st_size, stat.st_mtime_ns


def namespaces(config: RunConfig) -> tuple[str, str, str]:
    """Identify evaluated evidence, local joins and VEP input independently.

    The complete release digest includes FuncVEP, which must be refreshed on
    every run. Only the other effective file hashes enter evidence identity.
    The explicit snapshot tag also covers in-place VEP cache directory edits.
    """
    hashes = config.reference_hashes
    base = digest(
        {
            "schema": SCHEMA_VERSION,
            "source_sha256": source_digest(),
            "pangolin": policy(config),
            "snapshot": config.cache_version,
            "assembly": config.assembly,
            "core": hashes["core.duckdb"],
            "pandas": pd.__version__,
        }
    )
    local = digest(
        [
            base,
            hashes["phylop.parquet"],
            hashes["pangolin.parquet"],
            hashes.get("gnomad.parquet"),
            config.allow_missing_frequency,
        ]
    )
    raw = digest(
        [
            local,
            _stamp(config.vep_path),
            _stamp(config.fasta_path),
            _stamp(config.vep_cache_dir),
            config.vep_version,
            config.vep_extra,
        ]
    )
    return base, local, raw


def evidence_rows(frame: pd.DataFrame) -> Iterator[Row]:
    """Select non-predictor fields once per frame, including any user metadata."""
    fields = [
        key for key in frame if key not in _OMIT and not key.lower().startswith("funcvep_")
    ]
    for values in frame[fields].itertuples(index=False, name=None):
        yield dict(zip(fields, map(scalar, values), strict=True))


def row_data(record: Mapping[str, Any]) -> Row:
    """Strip transient, predictor and classification fields from an annotation."""
    return {
        k: scalar(v)
        for k, v in record.items()
        if k not in _OMIT and not k.lower().startswith("funcvep_")
    }


def annotation_key(base: str, record: Row) -> str:
    """Hash a stripped annotation, normalizing only legacy numeric conversions."""
    normalized = {
        k: None if isinstance(v, str) and not v.strip() else v for k, v in record.items()
    }
    if normalized.get("strand_vep") is not None:
        normalized["strand_vep"] = str(normalized["strand_vep"])
    for name in _NUMERIC_FIELDS:
        if normalized.get(name) is not None:
            try:
                number = float(normalized[name])
                normalized[name] = int(number) if name in {"POS", "nhomalt"} else number
            except (TypeError, ValueError, OverflowError):
                # Malformed input still belongs to the per-annotation error path.
                pass
    return digest([base, normalized])


def _blocks(values: Iterable[_T], size: int = 500) -> Iterator[list[_T]]:
    """Bound SQL placeholders and memory even when the caller passes a generator."""
    iterator = iter(values)
    while block := list(islice(iterator, size)):
        yield block


_Encoded = tuple[str, str, str, bytes]


def _insert_evidence(db: sqlite3.Connection, rows: Iterable[_Encoded]) -> int:
    with db:
        return db.executemany(
            "INSERT OR REPLACE INTO evidence VALUES (?, ?, ?, ?)", rows
        ).rowcount


class EvidenceBuffer:
    """Hold encoded SQL parameters for one chunk, independent of scoring tasks."""

    def __init__(self):
        self.rows: list[_Encoded] = []
        self.size = 0

    def add(self, record: _Encoded) -> bool:
        self.rows.append(record)
        self.size += sys.getsizeof(record) + sum(map(sys.getsizeof, record))
        return len(self.rows) >= _WRITE_ROWS or self.size >= _WRITE_BYTES

    def flush(self, db: sqlite3.Connection) -> int:
        if not self.rows:
            return 0
        # Stable order preserves last-write-wins for repeated keys.
        self.rows.sort(key=itemgetter(0))
        count = _insert_evidence(db, self.rows)
        self.rows.clear()
        self.size = 0
        return count


class EvidenceCache:
    """A single SQLite connection owned by the parent. Each write batch is atomic."""

    def __init__(self, path: Path, base: str):
        self.base = base
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(path, timeout=60)
        try:
            # Typical annotation + evidence rows exceed the in-page payload
            # threshold of a 4 KiB WITHOUT ROWID B-tree. Set this before the
            # first transaction to avoid an overflow page per annotation.
            self.db.execute("PRAGMA page_size=16384")
            # On-demand page cache for the single parent connection.
            self.db.execute("PRAGMA cache_size=-262144")
            self.db.execute("PRAGMA synchronous=FULL")
            self._initialize()
        except BaseException:
            self.close()
            raise

    def _initialize(self) -> None:
        with self.db:
            # Check identity before making any changes to an existing file.
            self.db.execute("BEGIN IMMEDIATE")
            app = self.db.execute("PRAGMA application_id").fetchone()[0]
            version = self.db.execute("PRAGMA user_version").fetchone()[0]
            if (app, version) == (APPLICATION_ID, SCHEMA_VERSION):
                evidence = [col[1] for col in self.db.execute("PRAGMA table_info(evidence)")]
                index = [col[1] for col in self.db.execute("PRAGMA table_info(lookup_index)")]
                if evidence == ["key", "annotation", "state", "checksum"] and index == [
                    "key",
                    "evidence_keys",
                    "checksum",
                ]:
                    return
            if (
                app
                or version
                or self.db.execute("SELECT 1 FROM sqlite_master LIMIT 1").fetchone()
            ):
                raise ValueError("Incompatible AAVC cache. Choose a new SQLite file")
            self.db.execute(f"PRAGMA application_id={APPLICATION_ID}")
            self.db.execute(f"PRAGMA user_version={SCHEMA_VERSION}")
            self.db.execute(
                "CREATE TABLE evidence (key TEXT PRIMARY KEY, annotation TEXT NOT NULL, "
                "state TEXT NOT NULL, checksum BLOB NOT NULL) WITHOUT ROWID"
            )
            self.db.execute(
                "CREATE TABLE lookup_index (key TEXT PRIMARY KEY, "
                "evidence_keys TEXT NOT NULL, checksum BLOB NOT NULL) WITHOUT ROWID"
            )

    def has_evidence(self) -> bool:
        """A new store cannot have any reusable rows, regardless of namespace."""
        return self.db.execute("SELECT 1 FROM evidence LIMIT 1").fetchone() is not None

    def close(self) -> None:
        self.db.close()

    def _lookup(self, table: str, fields: str, keys: Iterable[str]) -> Iterator[tuple]:
        # Table and projection are private constants, only values are supplied.
        for block in _blocks(keys):
            placeholders = ",".join("?" for _ in block)
            yield from self.db.execute(
                f"SELECT key, {fields} FROM {table} WHERE key IN ({placeholders})",
                block,
            )

    def evidence(
        self, keys: Iterable[str], *, include_state: bool = True
    ) -> dict[str, tuple[Row, State | None]]:
        found = {}
        fields = "annotation, state, checksum" if include_state else "annotation, NULL, NULL"
        for key, annotation, state, checksum in self._lookup("evidence", fields, keys):
            row = json.loads(annotation)
            if annotation_key(self.base, row) != key:
                raise CacheContractError("AAVC cache annotation integrity check failed")
            found[key] = (row, _decode(key, state, checksum) if include_state else None)
        return found

    def states(self, keys: Iterable[str]) -> dict[str, State]:
        """Verify every entry, sharing identical read-only evidence within this block.

        Many annotations have identical pre-predictor evidence. The scorer
        copies criteria and flags before applying per-row predictor values.
        """
        decoded = {}
        found = {}
        for key, state, checksum in self._lookup("evidence", "state, checksum", keys):
            _verify(key, state, checksum)
            if state not in decoded:
                decoded[state] = json.loads(state)
            found[key] = decoded[state]
        return found

    def indexes(self, keys: Iterable[str]) -> dict[str, list[str]]:
        return {
            key: _decode(key, refs, checksum)
            for key, refs, checksum in self._lookup(
                "lookup_index", "evidence_keys, checksum", keys
            )
        }

    def complete_groups(self, keys: Iterable[str]) -> dict[str, list[Row]]:
        """Resolve a batch of ordered groups, rejecting empty or partial groups."""
        groups = {}
        for block in _blocks(keys, 2000):
            index = self.indexes(block)
            found = self.evidence(
                (key for refs in index.values() for key in refs), include_state=False
            )
            for group, refs in index.items():
                if refs and all(ref in found for ref in refs):
                    groups[group] = [found[ref][0] for ref in refs]
        return groups

    def store_indexes(
        self, groups: Mapping[str, list[str]] | Iterable[tuple[str, list[str]]]
    ) -> None:
        pairs = groups.items() if isinstance(groups, Mapping) else groups
        with self.db:
            # Keep one transaction and preserve the order within each group.
            for block in _blocks(pairs, _WRITE_ROWS):
                block.sort(key=itemgetter(0))
                self.db.executemany(
                    "INSERT OR REPLACE INTO lookup_index VALUES (?, ?, ?)",
                    ((key, *_encode(key, refs)) for key, refs in block if refs),
                )

    def store_evidence(
        self,
        records: Iterable[tuple[str, Row, State]],
        *,
        buffer: EvidenceBuffer | None = None,
        final: bool = True,
    ) -> int:
        """Keep direct writes atomic. With a buffer, commit batches and the final tail."""
        rows = ((key, _dump(row), *_encode(key, state)) for key, row, state in records)
        if buffer is None:
            if not final:
                raise ValueError("A partial write requires a reusable evidence buffer")
            return _insert_evidence(self.db, rows)
        written = 0
        for record in rows:
            if buffer.add(record):
                written += buffer.flush(self.db)
        if final:
            written += buffer.flush(self.db)
        return written
