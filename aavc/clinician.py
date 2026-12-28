"""Sample calls for one run. Never include genotypes in annotation or evidence rows."""

from __future__ import annotations

import csv
import sqlite3
from contextlib import ExitStack
from functools import lru_cache
from operator import itemgetter
from pathlib import Path

from .clinician_xlsx import workbook
from .streaming import open_tsv
from .variants import VCF_PLACEHOLDERS

_DETAILS = (
    "alt_index",
    "alt_copies",
    "ploidy",
    "DP",
    "GQ",
    "AD",
    "FT",
    "FILTER",
    "QUAL",
    "GT",
)
_ANNOTATIONS = (
    "id",
    "gene",
    "effect",
    "nt_change",
    "aa_change",
    "ACMG_class",
    "ACMG_score",
    "ACMG_criteria",
    "ACMG_flags",
    "ACMG_probability",
    "AAVC_status",
    "AAVC_error",
    "funcvep_score",
    "pangolin",
    "grpmax",
    "nhomalt",
    "protein_loss_pct",
    "ensg_id",
    "enst_id",
)
COLUMNS = ("IID", "allele", *_ANNOTATIONS, "carrier_count", "sample_count", "freq", *_DETAILS)
_INSERT = "INSERT INTO calls VALUES (?,?,?,?,?,?,?,?,?,?)"


@lru_cache(maxsize=4096)
def _decode(gt: str, n_alt: int):
    """Return distinct ALT indices and dosages, or None for an incomplete call."""
    if gt in ("0/0", "0|0", "0"):
        return ()
    if gt in ("", ".", "./.", ".|."):
        return None
    # VCF 4.5 also permits a leading phasing indicator.
    tokens = gt[1:] if gt[0] in "|/" else gt
    alleles = tokens.replace("|", "/").split("/")
    for value in alleles:
        if value != "." and (
            not value.isascii() or not value.isdecimal() or int(value) > n_alt
        ):
            raise ValueError("invalid GT allele index")
    if "." in alleles:
        return None
    values = list(map(int, alleles))
    return tuple((index, values.count(index), len(values)) for index in set(values) if index)


def _label(copies, ploidy):
    if ploidy == 1:
        return "haploid"
    if ploidy > 2:
        return "polyploid"
    return "hom" if copies == 2 else "het"


def _conflict(sample, line):
    raise ValueError(
        f"Conflicting ALT calls in duplicate records through VCF line {line}, "
        f"sample column {sample + 1}. Reconcile the calls or use --no-clinician-output."
    )


class CarrierIndex:
    """Keep only ALT calls in private scratch, keyed by allele and sample ordinal.

    The original VCF is consumed once. Resolve carriers after the last chunk so
    repeated records and aliases can contribute to an earlier annotation.
    """

    def __init__(self, scratch: Path, raw: bool):
        self.path = scratch / "carriers.sqlite3"
        self.raw = raw
        self.db = None
        self.samples = ()
        self.records = self.incomplete = self.without_gt = 0
        self.header_seen = False

    def close(self):
        if self.db is not None:
            self.db.close()
        _decode.cache_clear()

    def header(self, line: str):
        if self.header_seen:
            raise ValueError("Repeated VCF #CHROM header")
        self.header_seen = True
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) <= 9:
            return
        if fields[8] != "FORMAT":
            raise ValueError("Expected VCF FORMAT before sample columns")
        self.samples = tuple(fields[9:])
        if len(set(self.samples)) != len(self.samples) or any(
            not s.strip() or s == "." or "\ufffd" in s for s in self.samples
        ):
            raise ValueError("VCF sample names must be present and unique")

    def _open(self):
        self.db = sqlite3.connect(self.path)
        self.db.executescript("""
            PRAGMA journal_mode=OFF;
            PRAGMA synchronous=OFF;
            PRAGMA cache_size=-32768;
            CREATE TABLE sites (
                source TEXT, line INTEGER, idx INTEGER,
                filter TEXT, qual TEXT, missing BLOB,
                PRIMARY KEY (source, line)
            ) WITHOUT ROWID;
            CREATE TABLE calls (
                line INTEGER, idx INTEGER, sample INTEGER, gt TEXT, copies INTEGER,
                ploidy INTEGER, dp TEXT, gq TEXT, ad TEXT, ft TEXT,
                PRIMARY KEY (line, idx, sample)
            ) WITHOUT ROWID;
            CREATE TABLE origins (
                target TEXT, source TEXT,
                PRIMARY KEY (target, source)
            ) WITHOUT ROWID;
        """)

    def record(self, fields, line_number: int, chrom: str, pos: int, ref: str, alts: list[str]):
        """Read FORMAT by name, including records with a non-leading GT field."""
        if len(fields) != 9 + len(self.samples):
            raise ValueError(
                f"VCF sample column count differs from header on line {line_number}"
            )
        keys = fields[8].split(":")
        if "GT" not in keys:
            self.without_gt += 1
            return
        if len(set(keys)) != len(keys) or len(set(alts)) != len(alts):
            raise ValueError(f"Repeated VCF FORMAT key or ALT on line {line_number}")
        if self.db is None:
            self._open()
        self.records += 1
        gt_index = keys.index("GT")
        quality = [keys.index(k) if k in keys else None for k in ("DP", "GQ", "AD", "FT")]
        # Only duplicate sites need a distinction between a reference call and
        # an incomplete GT. One bit per sample is enough, omitted when complete.
        missing = bytearray()

        def rows():
            for sample in range(len(self.samples)):
                value = fields[sample + 9]
                # Avoid splitting depth/likelihood fields for the many noncarriers.
                if gt_index == 0:
                    gt = value.partition(":")[0]
                else:
                    parts = value.split(":", gt_index + 1)
                    gt = parts[gt_index] if len(parts) > gt_index else "."
                try:
                    called = _decode(gt, len(alts))
                except ValueError:
                    raise ValueError(
                        f"Invalid VCF GT on line {line_number}, sample column {sample + 1}"
                    ) from None
                if not called:
                    if called is None:
                        self.incomplete += 1
                        if not missing:
                            missing.extend(bytes((len(self.samples) + 7) // 8))
                        missing[sample >> 3] |= 1 << (sample & 7)
                    continue
                parts = value.split(":")
                metrics = tuple(
                    parts[i] if i is not None and i < len(parts) and parts[i] != "." else ""
                    for i in quality
                )
                for idx, copies, ploidy in called:
                    if alts[idx - 1] in VCF_PLACEHOLDERS:
                        continue
                    yield (line_number, idx, sample, gt, copies, ploidy, *metrics)

        self.db.executemany(_INSERT, rows())
        self.db.executemany(
            "INSERT INTO sites VALUES (?,?,?,?,?,?)",
            (
                (
                    f"{chrom}-{pos}-{ref}-{alt}",
                    line_number,
                    i,
                    fields[6],
                    fields[5],
                    missing,
                )
                for i, alt in enumerate(alts, 1)
                if alt not in VCF_PLACEHOLDERS
            ),
        )

    def link(self, pairs):
        """Associate each raw VEP or cache result with its original input allele."""
        self.db.executemany("INSERT OR IGNORE INTO origins VALUES (?, ?)", pairs)

    def _carriers(self, variant):
        if self.raw:
            sql = """SELECT s.* FROM origins o JOIN sites s ON s.source=o.source
                     WHERE o.target=? ORDER BY s.line"""
        else:
            sql = "SELECT * FROM sites WHERE source=? ORDER BY line"
        sites = self.db.execute(sql, (variant,)).fetchall()
        # The first supporting call supplies the original GT and quality data.
        # For duplicates, compare ALT dosage including fully called negatives.
        carriers = {}
        support = {}
        for _, line, idx, filt, qual, missing in sites:
            calls = self.db.execute(
                "SELECT sample,gt,copies,ploidy,dp,gq,ad,ft FROM calls WHERE line=? AND idx=?",
                (line, idx),
            )
            for sample, gt, copies, ploidy, *metrics in calls:
                if len(sites) > 1:
                    support[sample] = support.get(sample, 0) + 1
                if sample in carriers:
                    if carriers[sample][1][1:3] != (copies, ploidy):
                        _conflict(sample, line)
                    continue
                carriers[sample] = (
                    (self.samples[sample], _label(copies, ploidy)),
                    (idx, copies, ploidy, *metrics, filt, qual, gt),
                )
        if len(sites) > 1:
            for sample, count in support.items():
                incomplete = sum(
                    1 for *_, mask in sites if mask and mask[sample >> 3] & (1 << (sample & 7))
                )
                if count + incomplete != len(sites):
                    _conflict(sample, sites[-1][1])
            return [carriers[i] for i in sorted(carriers)]
        return carriers.values()

    def write(self, results_stage, results_path, stages, destinations):
        """Join once for both formats, retaining at most one allele's carriers."""
        self.db.commit()
        n = len(self.samples)
        count = 0
        previous = None
        with open_tsv(results_stage, results_path, "rt") as results, ExitStack() as files:
            reader = csv.reader(results, delimiter="\t")
            header = next(reader)
            project = itemgetter(*(header.index(name) for name in _ANNOTATIONS))
            writers = []
            if "tsv" in stages:
                handle = files.enter_context(open_tsv(stages["tsv"], destinations["tsv"], "wt"))
                tsv = csv.writer(handle, delimiter="\t", lineterminator="\n")
                tsv.writerow(COLUMNS)
                writers.append(tsv.writerow)
            if "xlsx" in stages:
                book = files.enter_context(workbook(stages["xlsx"], COLUMNS, self.path.parent))
                writers.append(book.writerow)
            for row in reader:
                annotation = project(row)
                if annotation[0] != previous:
                    previous = annotation[0]
                    calls = self._carriers(previous)
                    totals = (len(calls), n, len(calls) / n)
                for prefix, details in calls:
                    values = prefix + annotation + totals + details
                    for write_row in writers:
                        write_row(values)
                count += len(calls)
        return count, book.sheets if "xlsx" in stages else 0

    def report(self):
        return {
            "status": "written" if self.records else "no_gt" if self.samples else "no_samples",
            "samples": len(self.samples),
            "records_with_gt": self.records,
            "records_without_gt": self.without_gt,
            "incomplete_calls": self.incomplete,
            "rows": 0,
            "sha256": None,
        }
