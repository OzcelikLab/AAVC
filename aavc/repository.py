"""Read-only classification evidence, scoped to one worker and one release.

Batch tables contain just the keys needed by the current block. Small interval
and aggregate indexes are built once, on first use, and shared across blocks.
The order of matching rows matters to the historical classifier. In particular
we retain source order for tied domains and multiple matching vault records.
"""

from __future__ import annotations

import re
import warnings
from bisect import bisect_left, bisect_right
from collections import defaultdict
from collections.abc import Iterable, Mapping
from functools import cached_property, lru_cache
from typing import Any

import duckdb
import numpy as np

from .splice_ps1 import SpliceMotif, literal_allele, local_counts
from .variants import is_missing

_TRANSCRIPT = re.compile(r"(?<![\w.])(ENST[0-9]+)(?:\.([0-9]+))?(?![\w.])")
_INDELS = {"frameshift_variant", "inframe_deletion", "inframe_insertion"}


@lru_cache(maxsize=512)
def _like_pattern(fragment: str) -> re.Pattern:
    """Translate LIKE wildcards, including PostgreSQL's default escape."""
    pattern = iter(f"%{fragment}%")
    parts = []
    for token in pattern:
        if token == "%":
            if not parts or parts[-1] != ".*":
                parts.append(".*")
        elif token == "_":
            parts.append(".")
        elif token == "\\":
            parts.append(re.escape(next(pattern)))
        else:
            parts.append(re.escape(token))
    return re.compile("".join(parts), re.DOTALL)


def like_contains(text: str | None, fragment: str) -> bool:
    """Case-sensitive LIKE with a wildcard at either end, as in AAVC."""
    if text is None:
        return False
    if "%" not in fragment and "_" not in fragment and "\\" not in fragment:
        return fragment in text
    return _like_pattern(fragment).fullmatch(text) is not None


def _select(db, table, columns, key, values):
    """Semi-join a single key without multiplying reference rows.

    Identifiers are internal constants. All external values use parameters.
    Stream results so a large set of transcripts needs only one Python copy.
    """
    if not values:
        return
    sql_type = "BIGINT" if key == "pos" else "VARCHAR"
    result = db.execute(
        f"""SELECT {columns} FROM {table} t
            SEMI JOIN (SELECT unnest(?::{sql_type}[]) AS {key}) USING ({key})
            ORDER BY t.rowid""",
        [list(values)],
    )
    while rows := result.fetchmany(8192):
        yield from rows


def _group(db, table, key, columns, values, *, by_gene=False):
    groups = defaultdict(list)
    fields = columns.split(", ")
    projection = f"{key}, ensg_id, {columns}" if by_gene else f"{key}, {columns}"
    for label, *row in _select(db, table, projection, key, values):
        if by_gene:
            label = (label, row.pop(0))
        groups[label].append(dict(zip(fields, row, strict=True)))
    return dict(groups)


class _Domains:
    """A compact per-chromosome interval index including nested domains."""

    def __init__(self, db):
        data = db.execute(
            """SELECT rowid AS rid, chr, strand, start_pos, end_pos, domain_id
               FROM domains WHERE start_pos IS NOT NULL AND end_pos IS NOT NULL
               ORDER BY chr, strand, start_pos, rowid"""
        ).fetchnumpy()
        self.order = data["rid"]
        self.ids = data["domain_id"]
        self.starts = data["start_pos"]
        self.ends = data["end_pos"]
        self.prefix = np.empty_like(self.ends)
        self.groups = {}
        chrom, strand = data["chr"], data["strand"]
        changes = (chrom[:-1] != chrom[1:]) | (strand[:-1] != strand[1:])
        first = 0
        for stop in [*(np.flatnonzero(changes) + 1), len(chrom)]:
            if first < stop:
                self.groups[chrom[first], strand[first]] = first, int(stop)
                np.maximum.accumulate(self.ends[first:stop], out=self.prefix[first:stop])
            first = int(stop)

    @cached_property
    def _range_index(self):
        """Index both coordinate orientations for strand-aware interval queries."""
        groups = {}
        for key, (first, stop) in self.groups.items():
            starts, ends = self.starts[first:stop], self.ends[first:stop]
            low, high = np.minimum(starts, ends), np.maximum(starts, ends)
            order = np.argsort(low, kind="stable")
            high = high[order]
            groups[key] = low[order], high, np.maximum.accumulate(high), order + first
        return groups

    def query(self, chrom, strand, start, end, extent):
        first, stop = self.groups.get((chrom, strand), (0, 0))
        starts, ends = self.starts, self.ends
        if start is None or end is None or first == stop:
            return []
        if extent == "range":
            low, high = sorted((start, end))
            lefts, rights, prefix, original = self._range_index[chrom, strand]
            # Each interval intersects [low, high] iff left <= high and right >= low.
            left = bisect_left(prefix, low)
            right = bisect_right(lefts, high, left)
            indexes = (original[i] for i in range(left, right) if rights[i] >= low)
        elif extent == "variant":
            left = bisect_left(self.prefix, start, first, stop)
            right = bisect_right(starts, start, left, stop)
            index = min(
                (i for i in range(left, right) if ends[i] >= start),
                key=lambda i: (ends[i] - starts[i], self.order[i]),
                default=None,
            )
            indexes = [] if index is None else [index]
        elif extent == "tcpt":
            low, high = (start, end) if strand == 1 else (end, start)
            left = bisect_left(starts, low, first, stop)
            right = bisect_right(starts, high, left, stop)
            indexes = (i for i in range(left, right) if low <= ends[i] <= high)
        else:
            raise ValueError(f"Unknown domain extent {extent!r}")
        return [
            {
                "domain_id": self.ids[i],
                "start_pos": int(starts[i]),
                "end_pos": int(ends[i]),
            }
            for i in sorted(indexes, key=self.order.__getitem__)
        ]


class Repository:
    """Lookup API for a Variant. Call prefetch before classifying each block."""

    def __init__(self, db: duckdb.DuckDBPyConnection):
        self.db = db
        self.last_vault_conflict = False
        self.vault_multimatches = self.vault_conflicts = 0
        self._spans = {}
        self._gene_totals = {}

    @cached_property
    def legacy_clinvar(self) -> bool:
        """Choose one lookup policy per release. Never retry a miss without its gene."""
        columns = self.db.execute("DESCRIBE clinvar").fetchall()
        legacy = not any(name.lower() == "ensg_id" for name, *_ in columns)
        if legacy:
            warnings.warn(
                "Legacy ClinVar has no ensg_id. Evidence can cross genes at overlapping loci.",
                RuntimeWarning,
            )
        return legacy

    def prefetch(self, rows: Iterable[Mapping[str, Any]]) -> None:
        """Replace the worker's current block using finalized task records."""
        self.vault_multimatches = self.vault_conflicts = 0
        records = list(rows)
        transcripts = {
            str(r["enst_id"]).strip() for r in records if not is_missing(r.get("enst_id"))
        }
        genes = {str(r["ensg_id"]) for r in records if not is_missing(r.get("ensg_id"))}
        self._exons = _group(
            self.db,
            "exons",
            "enst_id",
            "strand, is_canonical, prot_length, alt_start, alt_stop, tss, tcpt_start, "
            "tcpt_end, exon_start, exon_end, coding_end, highest_freq, exon_rank, exon_count",
            transcripts,
            by_gene=not self.legacy_clinvar,
        )
        self._metrics = _group(
            self.db,
            "gene_metrics",
            "enst_id",
            "pli, loeuf, mis_z, hi_score, mis_perc, lof_perc, freq_cutoff, nhomalt",
            transcripts,
            by_gene=not self.legacy_clinvar,
        )
        self._associations = _group(self.db, "disease_assoc", "ensg_id", "mop, moi", genes)

        positions, missense, splice = set(), set(), set()
        repeats, homopolymers = set(), set()
        for row in records:
            transcript = str(row.get("enst_id")).strip()
            exons = self.exons(transcript, row.get("ensg_id"))
            if not exons:
                continue
            pos = int(row["__position"])
            positions.add(pos)
            effect = str(row.get("effect"))
            major = effect.lstrip("&").partition("&")[0]
            if "missense" in major:
                missense.add(pos)
            if "splic" in effect:
                splice.add(pos)
                if major.startswith("splice_") and "frameshift_variant" in effect:
                    major = "frameshift_variant"
            elif "synonymous_variant" in effect or "intron_variant" in effect:
                # BP7 checks for SpliceVault records even without a splice consequence.
                splice.add(pos)
            if major in _INDELS:
                ref = str(row["__ref"]).partition("-")[0]
                end = pos + max(0, len(ref) - 1)
                interval = (str(row["__chromosome"]), exons[0]["strand"], pos, end)
                repeats.add(interval)
                if major == "frameshift_variant":
                    homopolymers.add(interval)
        self._load_clinical(positions, missense)
        self._functional = defaultdict(list)
        for chrom, pos, ref, alt, cls in _select(
            self.db, "functional", "chr, pos, ref, alt, cls", "pos", positions
        ):
            self._functional[chrom, pos, ref, alt].append({"cls": cls})
        self._vault = defaultdict(list)
        fields = "frame, trunc_start, trunc_end, csq_imp, perc_lost, escapes_nmd, csq_pos"
        names = fields.split(", ")
        for chrom, pos, ref, strand, alt, *data in _select(
            self.db, "vault", "chr, pos, ref, strand, alt, " + fields, "pos", splice
        ):
            self._vault[chrom, pos, ref, strand].append(
                (alt, dict(zip(names, data, strict=True)))
            )
        self._repeats = self._interval_matches("repeats", repeats)
        self._homopolymers = self._interval_matches("homopolymers", homopolymers)

    def exons(self, tcpt_id, gene_id=None):
        if not self.legacy_clinvar and not gene_id:
            return ()
        key = tcpt_id if self.legacy_clinvar else (tcpt_id, gene_id)
        return self._exons.get(key, ())

    def metrics(self, tcpt_id, gene_id=None):
        if not self.legacy_clinvar and not gene_id:
            return None
        key = tcpt_id if self.legacy_clinvar else (tcpt_id, gene_id)
        rows = self._metrics.get(key)
        return rows[0] if rows else None

    def associations(self, gene_id):
        return self._associations.get(gene_id, ())

    def functional(self, chrom, pos, ref, alt):
        return self._functional.get((chrom, pos, ref, alt), ())

    def vault(self, chrom, pos, ref, alt, strand):
        # Report ambiguities without changing the legacy first-hit decision.
        rows = [
            row
            for candidate, row in self._vault.get((chrom, pos, ref, strand), ())
            if like_contains(candidate, alt)
        ]
        self.last_vault_conflict = any(row != rows[0] for row in rows[1:])
        if len(rows) > 1:
            self.vault_multimatches += 1
            self.vault_conflicts += self.last_vault_conflict
        return rows[0] if rows else None

    def _load_clinical(self, positions, missense):
        self._clinical = {}
        self._nearby = {}
        clinical = defaultdict(list)
        gene = "NULL" if self.legacy_clinvar else "ensg_id"
        for chrom, pos, ref, alt, ensg, intrans, denovo, star, cls in _select(
            self.db,
            "clinvar",
            f"chr, pos, ref, alt, {gene}, is_intrans, is_denovo, star, cls",
            "pos",
            positions,
        ):
            key = (chrom, pos, ref, alt, ensg)
            if not self.legacy_clinvar:
                if not ensg or not ensg.strip():
                    raise ValueError(f"Missing ENSG for ClinVar allele {key[:4]}")
                if key in clinical:
                    raise ValueError(f"Duplicate ClinVar allele and gene {key}")
            clinical[key].append(
                {"is_intrans": intrans, "is_denovo": denovo, "star": star, "cls": cls}
            )
        if missense:
            window = {point for pos in missense for point in range(pos - 2, pos + 3)}
            columns = "enst_id, aa_pos, aa_change, nt_change, star"
            if not self.legacy_clinvar:
                columns += ", chr, ref, alt, ensg_id"
            self._nearby = _group(
                self.db,
                "(SELECT * , rowid FROM clinvar WHERE is_missense = 1 AND cls IN ('P', 'LP'))",
                "pos",
                columns,
                window,
            )
        self._clinical = clinical

    @cached_property
    def _clinical_transcripts(self):
        """Index splice comparators once per worker.

        Legacy rows can list multiple transcripts and discordant labels. New
        releases have one row per allele and gene. A selected ENST without a
        matched VEP effect supplies no transcript-specific evidence.
        """
        if self.legacy_clinvar:
            query = """SELECT chr, pos, ref, alt, NULL, enst_id, cls FROM clinvar
               SEMI JOIN (
                   SELECT chr, pos, ref, alt FROM clinvar
                   WHERE cls IN ('P','LP') AND enst_id IS NOT NULL
               ) candidates USING (chr, pos, ref, alt)
               WHERE enst_id IS NOT NULL"""
        else:
            query = """SELECT chr, pos, ref, alt, ensg_id, enst_id, cls FROM clinvar
                       WHERE cls IN ('P','LP') AND effect IS NOT NULL
                       AND enst_id IS NOT NULL AND ensg_id IS NOT NULL"""
        result = self.db.execute(query)
        index = defaultdict(list)
        while batch := result.fetchmany(8192):
            for chrom, pos, ref, alt, ensg, transcripts, cls in batch:
                key = literal_allele(pos, ref, alt)
                if key is None:
                    continue
                if self.legacy_clinvar:
                    for tid, version in _TRANSCRIPT.findall(transcripts):
                        index[chrom, None, tid].append((*key, version, cls))
                else:
                    index[chrom, ensg, transcripts].append((*key, None, cls))
        for rows in index.values():
            rows.sort(key=lambda row: row[0])
        return index

    def splice_counts(self, tcpt_id, allele, motif: SpliceMotif, gene_id=None):
        """Look up only the selected transcript and local donor or acceptor."""
        chrom, pos, ref, alt = allele
        query = literal_allele(pos, ref, alt)
        if query is None or not motif.start <= query[0] <= motif.end:
            return (0, 0, 0, 0, 0)
        version = None
        if self.legacy_clinvar:
            token = _TRANSCRIPT.fullmatch(tcpt_id)
            if not token:
                return (0, 0, 0, 0, 0)
            gene_id, tcpt_id, version = None, token[1], token[2]
        elif not gene_id or not tcpt_id:
            return (0, 0, 0, 0, 0)
        rows = self._clinical_transcripts.get((chrom, gene_id, tcpt_id), ())
        return local_counts(rows, query, version, motif)

    def clinvar(self, chrom, pos, ref, alt, gene_id=None):
        key = (chrom, pos, ref, alt, None if self.legacy_clinvar else gene_id)
        return self._clinical.get(key, ())

    def nearby(self, pos, *, chrom=None, gene_id=None, tcpt_id=None, ref=None, alt=None):
        """Exclude the query itself from PS1/PM5 in gene-specific releases."""
        rows = []
        for point in range(pos - 2, pos + 3):
            for row in self._nearby.get(point, ()):
                if not self.legacy_clinvar:
                    if not gene_id or not tcpt_id or row["chr"] != chrom:
                        continue
                    if row["ensg_id"] != gene_id or row["enst_id"] != tcpt_id:
                        continue
                    if point == pos and row["ref"] == ref and row["alt"] == alt:
                        continue
                rows.append(row)
        return rows

    @cached_property
    def _clinical_positions(self):
        # The new table has one row per allele and gene. Different ALTs at
        # the same position contribute separately, even in one-base windows.
        gene = "NULL" if self.legacy_clinvar else "ensg_id"
        rows = self.db.execute(
            f"""SELECT chr, {gene}, cls IN ('P','LP') AS pathogenic, list(pos ORDER BY pos)
               FROM clinvar WHERE is_missense = 1 AND cls IN ('P','LP','B','LB')
               AND pos IS NOT NULL GROUP BY 1, 2, 3"""
        ).fetchall()
        return {(chrom, ensg, path): points for chrom, ensg, path, points in rows}

    def clinvar_counts(self, chrom, start, end, gene_id=None):
        if start is None or end is None:
            return (0, 0)
        if self.legacy_clinvar:
            gene_id = None
        elif not gene_id:
            return (0, 0)
        low, high = sorted((start, end))

        def count(pathogenic):
            points = self._clinical_positions.get((chrom, gene_id, pathogenic), ())
            return bisect_right(points, high) - bisect_left(points, low)

        return count(True), count(False)

    @cached_property
    def _clinical_genes(self):
        # Legacy PP2 matches *substrings*, including substrings of other
        # symbols. Filter grouped labels by their trigrams before exact tests.
        counts = self.db.execute(
            """SELECT gene, count(*) FILTER (WHERE cls IN ('P','LP')),
                            count(*) FILTER (WHERE cls IN ('B','LB'))
               FROM clinvar WHERE is_missense = 1 AND cls IN ('P','LP','B','LB')
               AND gene IS NOT NULL GROUP BY gene"""
        ).fetchall()
        index = defaultdict(list)
        for row in counts:
            name = row[0]
            for gram in {name[i : i + 3] for i in range(len(name) - 2)}:
                index[gram].append(row)
        return counts, index

    def gene_counts(self, gene, chrom=None, gene_id=None):
        if not self.legacy_clinvar:
            if not gene_id:
                return (0, 0)
            counts = self._clinical_positions
            return (
                len(counts.get((chrom, gene_id, True), ())),
                len(counts.get((chrom, gene_id, False), ())),
            )
        name = str(gene)
        if name not in self._gene_totals:
            rows, index = self._clinical_genes
            if len(name) >= 3 and not any(ch in name for ch in "%_\\"):
                rows = index.get(name[:3], ())
            path = benign = 0
            for label, p, b in rows:
                if like_contains(label, name):
                    path += p
                    benign += b
            self._gene_totals[name] = (path, benign)
        return self._gene_totals[name]

    @cached_property
    def _domains(self):
        return _Domains(self.db)

    def domains(self, chrom, strand, start, end, extent):
        return self._domains.query(chrom, strand, start, end, extent)

    @cached_property
    def _constraints(self):
        regions = defaultdict(list)
        for chrom, start, end in self.db.execute(
            """SELECT chr, start_pos, end_pos FROM regional_constraints
               WHERE start_pos IS NOT NULL AND end_pos IS NOT NULL"""
        ).fetchall():
            regions[chrom].append((start, end))
        return regions

    def regional_constraint(self, chrom, strand, pos, query_start=None, query_end=None):
        intervals = self._constraints.get(chrom, ())
        if query_start:
            if query_end is None:
                return False
            lo, hi = (query_start, query_end) if strand == 1 else (query_end, query_start)
            return any(lo <= a <= hi and lo <= b <= hi for a, b in intervals)
        if strand == 1:
            return any(a <= pos <= b for a, b in intervals)
        return any(b <= pos <= a for a, b in intervals)

    def _interval_matches(self, table, intervals):
        """Match only endpoints, without a chromosome-wide Cartesian join.

        The maximum interval length bounds the start to one of two bins.
        Derive that bound from this release, including reversed intervals.
        Keep original row order, counting an interval hitting both ends once.
        """
        if not intervals:
            return {}
        columns = ", t.rep_name, t.rep_class, t.pat_vars" if table == "repeats" else ""
        keys = list(intervals)
        if len(keys) <= 24:
            rows = self._sparse_intervals(table, columns, keys)
        else:
            rows = self._binned_intervals(table, columns, keys)
        if table == "homopolymers":
            # Only existence is consumed. Repeat lookups also need the payload.
            return {keys[i] for i, _ in rows}
        matches = defaultdict(list)
        for i, _, *data in rows:
            matches[keys[i]].append(
                dict(zip(("rep_name", "rep_class", "pat_vars"), data, strict=True))
            )
        return matches

    def _sparse_intervals(self, table, columns, keys):
        # A small UNION gives DuckDB constants for zone-map pruning. This
        # avoids reading either full interval table for a handful of indels.
        queries, params = [], []
        for i, (chrom, strand, start, end) in enumerate(keys):
            lo, hi = "start_pos", "end_pos"
            params.append(chrom)
            strand_test = ""
            if table == "repeats":
                strand_test = "AND strand = ?"
                params.append(strand)
            elif strand == 1:
                start, end = start - 1, end + 1
            else:
                lo, hi = hi, lo
                start, end = start + 1, end - 1
            params.extend((max(start, end), min(start, end), start, end))
            queries.append(
                f"""SELECT {i} AS idx, t.rowid AS rid {columns} FROM {table} t
                    WHERE chr = ? {strand_test} AND {lo} <= ? AND {hi} >= ?
                    AND (? BETWEEN {lo} AND {hi} OR ? BETWEEN {lo} AND {hi})"""
            )
        return self.db.execute(" UNION ALL ".join(queries) + " ORDER BY rid", params).fetchall()

    def _binned_intervals(self, table, columns, keys):
        repeats = table == "repeats"
        if table not in self._spans:
            self._spans[table] = self.db.execute(
                f"SELECT min(end_pos - start_pos), max(end_pos - start_pos) FROM {table}"
            ).fetchone()
        shortest, longest = self._spans[table]
        if shortest is None:
            return []
        width = max(abs(shortest), abs(longest), 1)
        endpoints = []
        for i, (chrom, strand, start, end) in enumerate(keys):
            if not repeats and (
                (strand == 1 and longest < 0) or (strand != 1 and shortest > 0)
            ):
                continue
            # Reverse-strand homopolymers use the original reversed inequalities.
            direction = 1 if repeats or strand == 1 else -1
            points = {start, end} if repeats else {start - direction, end + direction}
            for point in points:
                bucket = point // width
                for candidate in (bucket, bucket - direction):
                    endpoints.append((i, chrom, strand, point, candidate))
        if not endpoints:
            return []
        if repeats:
            predicate = "t.strand = q.strand AND q.point BETWEEN t.start_pos AND t.end_pos"
        else:
            predicate = """((q.strand = 1 AND q.point BETWEEN t.start_pos AND t.end_pos)
                        OR (q.strand <> 1 AND q.point BETWEEN t.end_pos AND t.start_pos))"""
        sql = f"""
            WITH q AS (SELECT unnest(?::BIGINT[]) AS idx, unnest(?::VARCHAR[]) AS chr,
                              unnest(?::BIGINT[]) AS strand, unnest(?::BIGINT[]) AS point,
                              unnest(?::BIGINT[]) AS bucket)
            SELECT DISTINCT q.idx, t.rowid {columns} FROM {table} t JOIN q
              ON t.start_pos // {width} = q.bucket AND t.chr = q.chr AND {predicate}
            ORDER BY t.rowid"""
        return self.db.execute(
            sql, [list(col) for col in zip(*endpoints, strict=True)]
        ).fetchall()

    def repeats(self, chrom, strand, pos, end_pos):
        return self._repeats.get((chrom, strand, pos, end_pos), ())

    def homopolymer(self, chrom, strand, pos, end_pos):
        return (chrom, strand, pos, end_pos) in self._homopolymers
