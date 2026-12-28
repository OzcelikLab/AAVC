"""Compare two AAVC v2 output TSVs by annotation_id.

Run python -m aavc.compare baseline.tsv candidate.tsv. The JSON summary uses
"legacy" for the baseline file.
Exit 0 means all compared annotations succeeded and matched, 1 means differences
or failed annotations, and 2 means unreadable or invalid input. The first file
is indexed in memory by default. With --disk the temporary index goes in
--temp-dir or the system temporary directory. Compare runs with the same settings.

Only the fields listed below are compared. Row and column order, elapsed time,
and unrecognized extra columns are ignored. List order is immaterial. Criteria
retain their multiplicities, while flags are sets. Numeric comparisons use
exact decimal values and probabilities must be percentages with a % suffix.
Protein loss is compared when present in both files. An older baseline lacking
both protein columns is accepted and reported as protein_loss_compared=false.
"""

import argparse
import ast
import csv
import json
import sqlite3
import sys
import tempfile
import warnings
from collections import Counter
from contextlib import closing, contextmanager
from decimal import Decimal, InvalidOperation
from functools import lru_cache
from pathlib import Path

from .pangolin import COLUMNS as PANGOLIN_COLUMNS

RESULT = ("ACMG_class", "ACMG_score", "ACMG_criteria", "ACMG_flags", "ACMG_probability")
REQUIRED = ("annotation_id", "enst_id", "AAVC_status", "AAVC_error", *RESULT)
PROTEIN = ("protein_loss_pct", "protein_loss_basis")
_NO_PERCENT = {"not_applicable", "unknown", "conflict", "error"}
OPTIONAL = (
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "id",
    "gene",
    "ensg_id",
    "nt_change",
    "aa_change",
    "effect",
    "impact",
    "biotype",
    "mane_select",
    "canonical",
    "strand_vep",
    "funcvep_model",
    "funcvep_score",
    "phylop",
    *PANGOLIN_COLUMNS,
    "grpmax",
    "nhomalt",
    *PROTEIN,
)
NUMERIC = {
    "POS",
    "strand_vep",
    "funcvep_score",
    "phylop",
    *PANGOLIN_COLUMNS,
    "grpmax",
    "nhomalt",
}
CLASSES = {
    "BENIGN",
    "LIKELY_BENIGN",
    "VUS-LOW",
    "VUS-MID",
    "VUS-HIGH",
    "LIKELY_PATHOGENIC",
    "PATHOGENIC",
}
HOMOPOLYMER = "FRAMESHIFT_IN_HOMOPOLYMER"


class InvalidResult(ValueError):
    """A diagnostic that omits file names, annotation IDs and row values."""


@lru_cache(maxsize=2048)
def _list_value(field, value):
    """Many millions of rows share a small set of criteria and flags."""
    # A Python parser warning can quote part of the source field.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        items = ast.literal_eval(value)
    if not isinstance(items, list) or any(
        not isinstance(s, str) or not s.strip() for s in items
    ):
        raise ValueError
    return frozenset(items) if field == "ACMG_flags" else tuple(sorted(items))


def _normal(field, value):
    if field in ("ACMG_flags", "ACMG_criteria"):
        return _list_value(field, value)
    if field == "ACMG_probability" or (field == "protein_loss_pct" and value):
        if field == "ACMG_probability":
            if not value.endswith("%"):
                raise ValueError
            value = value[:-1]
        percent = Decimal(value)
        if not percent.is_finite() or not 0 <= percent <= 100:
            raise ValueError
        return percent
    if field == "ACMG_score" or (field in NUMERIC and value):
        number = Decimal(value)
        # The original scorer allows infinite absolute evidence scores.
        if number.is_nan() or (field != "ACMG_score" and not number.is_finite()):
            raise ValueError
        return number
    if field == "ACMG_class" and value not in CLASSES:
        raise ValueError
    return value


def _rows(reader, side, fields):
    selected = [
        (i, name) for i, name in enumerate(fields) if name in REQUIRED or name in OPTIONAL
    ]
    any_rows = False
    for raw in reader:
        where = f"{side} line {reader.line_num}"
        if len(raw) != len(fields):
            raise InvalidResult(f"{where} has an invalid column count")
        row = {name: raw[i] for i, name in selected}
        for key in ("annotation_id", "enst_id"):
            if row[key].strip().lower() in {"", "nan", "none", "null", "na"}:
                raise InvalidResult(f"{where} has an invalid {key}")
        aid = row.pop("annotation_id")
        any_rows = True
        yield aid, (where, row)
    if not any_rows:
        raise InvalidResult(f"{side} has no annotations")


def _validate(where, row):
    status = row["AAVC_status"]
    if status not in {"ok", "error"}:
        raise InvalidResult(f"{where} has an invalid AAVC_status")
    if status == "error":
        if not row["AAVC_error"].strip() or any(row[f] for f in RESULT):
            raise InvalidResult(f"{where} has an inconsistent error result")
    elif row["AAVC_error"]:
        raise InvalidResult(f"{where} has an unexpected AAVC_error")
    values = {}
    for field in (*REQUIRED[1:], *OPTIONAL):
        if field not in row:
            continue
        if status == "error" and field in RESULT:
            values[field] = None
            continue
        try:
            values[field] = _normal(field, row[field])
        except (
            ValueError,
            InvalidOperation,
            SyntaxError,
            RecursionError,
            TypeError,
            Warning,
        ):
            raise InvalidResult(f"{where} has an invalid {field}") from None
    if "protein_loss_basis" in values:
        basis, pct = values["protein_loss_basis"], values["protein_loss_pct"]
        if not basis.strip() or (basis == "error") != (status == "error"):
            raise InvalidResult(f"{where} has an inconsistent protein_loss_basis")
        if (basis in _NO_PERCENT) != (pct == "") or (basis == "predicted_nmd" and pct != 100):
            raise InvalidResult(f"{where} has an inconsistent protein_loss_pct")
    return values


class _DiskIndex:
    """Keep one compact legacy record per key, replacing visited records with NULL."""

    def __init__(self, db, fields):
        self.db = db
        self.fields = [f for f in fields if f in REQUIRED[1:] or f in OPTIONAL]
        db.execute("PRAGMA cache_size=-65536")
        db.execute("PRAGMA journal_mode=OFF")  # Scratch database, discarded on failure.
        db.execute("CREATE TABLE records (id TEXT PRIMARY KEY, data TEXT) WITHOUT ROWID")

    def _decode(self, data):
        if data is None:
            return None
        where, values = json.loads(data)
        return where, dict(zip(self.fields, values, strict=True))

    def get(self, aid, default=None):
        hit = self.db.execute("SELECT data FROM records WHERE id=?", (aid,)).fetchone()
        return self._decode(hit[0]) if hit else default

    def __setitem__(self, aid, record):
        data = None
        if record is not None:
            where, row = record
            data = json.dumps((where, [row[k] for k in self.fields]), separators=(",", ":"))
        self.db.execute("INSERT OR REPLACE INTO records VALUES (?, ?)", (aid, data))

    def values(self):
        for (data,) in self.db.execute("SELECT data FROM records WHERE data IS NOT NULL"):
            yield self._decode(data)


@contextmanager
def _index(fields, disk, temp_dir):
    if not disk:
        yield {}
        return
    with (
        tempfile.TemporaryDirectory(prefix="aavc-compare-", dir=temp_dir) as scratch,
        closing(sqlite3.connect(Path(scratch) / "index.db")) as db,
    ):
        yield _DiskIndex(db, fields)


def _pairs(legacy, candidate, index):
    """Each key is absent, pending a match, or already visited by the candidate."""
    absent = object()
    for aid, record in legacy:
        if index.get(aid) is not None:
            raise InvalidResult(f"{record[0]} has a duplicate annotation_id")
        index[aid] = record
    for aid, record in candidate:
        before = index.get(aid, absent)
        if before is None:
            raise InvalidResult(f"{record[0]} has a duplicate annotation_id")
        index[aid] = None
        yield None if before is absent else _validate(*before), _validate(*record)
    for before in index.values():
        if before is not None:
            yield _validate(*before), None


def _header(reader, side):
    fields = next(reader, [])
    if len(set(fields)) != len(fields) or any(not f.strip() for f in fields):
        raise InvalidResult(f"{side} has a duplicate or blank header")
    missing = sorted(set(REQUIRED) - set(fields))
    if missing:
        raise InvalidResult(f"{side} lacks required columns " + ", ".join(missing))
    if len(set(PROTEIN).intersection(fields)) == 1:
        raise InvalidResult(f"{side} has an incomplete protein loss column pair")
    return fields


def compare(legacy, candidate, *, disk=False, temp_dir=None):
    """Return non-identifying counts. Raise InvalidResult for malformed TSVs."""
    with (
        Path(legacy).open(encoding="utf-8-sig", newline="") as old,
        Path(candidate).open(encoding="utf-8-sig", newline="") as new,
    ):
        a = csv.reader(old, delimiter="\t", strict=True)
        b = csv.reader(new, delimiter="\t", strict=True)
        left, right = _header(a, "legacy"), _header(b, "candidate")
        old_only = sorted(set(OPTIONAL).intersection(left).difference(right))
        new_only = sorted(set(OPTIONAL).intersection(right).difference(left))
        # Adding both protein fields is compatible. Losing them or changing any other
        # recognized column still fails ordinary schema checks.
        schema_changed = bool(old_only or set(new_only).difference(PROTEIN))
        total = unmatched = old_errors = 0
        new_errors = failed_both = added = changed = flag_only = equal_ok = 0
        field_changes = Counter()
        with _index(left, disk, temp_dir) as index:
            pairs = _pairs(_rows(a, "legacy", left), _rows(b, "candidate", right), index)
            for before, after in pairs:
                if after is not None:
                    new_errors += after["AAVC_status"] == "error"
                if before is None:
                    added += 1
                    continue
                total += 1
                old_errors += before["AAVC_status"] == "error"
                if after is None:
                    unmatched += 1
                    continue
                failed_both += before["AAVC_status"] == after["AAVC_status"] == "error"
                diff = {k for k in before.keys() & after.keys() if before[k] != after[k]}
                field_changes.update(diff)
                if diff:
                    changed += 1
                    if (
                        not schema_changed
                        and diff == {"ACMG_flags"}
                        and before["ACMG_flags"] ^ after["ACMG_flags"] == {HOMOPOLYMER}
                    ):
                        flag_only += 1
                elif before["AAVC_status"] == "ok" and not schema_changed:
                    equal_ok += 1
    return {
        "match": not any((schema_changed, unmatched, added, changed, old_errors, new_errors)),
        "protein_loss_compared": PROTEIN[0] in left and PROTEIN[0] in right,
        "legacy_rows": total,
        "candidate_rows": total - unmatched + added,
        "only_legacy": unmatched,
        "only_candidate": added,
        "fields_only_legacy": old_only,
        "fields_only_candidate": new_only,
        "legacy_errors": old_errors,
        "candidate_errors": new_errors,
        "failed_both": failed_both,
        "identical_ok": equal_ok,
        "changed_common_rows": changed,
        "homopolymer_flag_only": flag_only,
        "changes_by_field": dict(field_changes),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("legacy", metavar="baseline", help="Baseline v2 results TSV")
    parser.add_argument("candidate", help="Candidate v2 results TSV")
    parser.add_argument("--disk", action="store_true", help="Use temporary SQLite storage")
    parser.add_argument("--temp-dir", type=Path, help="Existing directory for the --disk index")
    args = parser.parse_args(argv)
    if args.temp_dir is not None and not args.disk:
        parser.error("--temp-dir requires --disk")
    try:
        if args.temp_dir is not None and not args.temp_dir.is_dir():
            raise InvalidResult("The temporary index directory must already exist")
        summary = compare(args.legacy, args.candidate, disk=args.disk, temp_dir=args.temp_dir)
    except sqlite3.Error:
        print(json.dumps({"error": "Could not use the temporary disk index"}), file=sys.stderr)
        return 2
    except InvalidResult as exc:
        print(json.dumps({"error": str(exc)}), file=sys.stderr)
        return 2
    except (OSError, UnicodeError, csv.Error):
        print(json.dumps({"error": "Could not read both files as UTF-8 TSVs"}), file=sys.stderr)
        return 2
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0 if summary["match"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
