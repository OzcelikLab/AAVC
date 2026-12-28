"""Bounded input readers for the three AAVC entry points."""

from __future__ import annotations

import logging
import sqlite3
import tempfile
from collections.abc import Iterator
from contextlib import closing
from itertools import islice
from operator import itemgetter
from pathlib import Path

import pandas as pd

from .config import RunConfig
from .variants import CHROMOSOME_ORDER, iter_prepared_frames, iter_variant_records
from .vep import iter_vep_frames

LOG = logging.getLogger(__name__)
_BY_RANK = {rank: name for name, rank in CHROMOSOME_ORDER.items()}


def input_chunks(config: RunConfig, scratch: Path, *, carriers=None) -> Iterator[pd.DataFrame]:
    """Supply raw alleles, selected VEP consequences or prepared annotations."""
    path, size = config.input_path, config.chunk_size
    if size <= 0:
        raise ValueError("Chunk size must be positive")
    if config.input_mode == "variants":
        yield from _raw_chunks(path, size, scratch, carriers=carriers)
    elif config.input_mode == "annotated_vcf":
        yield from iter_vep_frames(path, size, carriers=carriers)
    elif config.input_mode == "prepared":
        yield from iter_prepared_frames(
            path, config.predictor, size, reload_funcvep=config.reload_funcvep
        )
    else:
        raise ValueError(f"Unsupported input mode {config.input_mode!r}")


def _raw_frame(rows: list[tuple]) -> pd.DataFrame:
    frame = pd.DataFrame.from_records(
        rows, columns=["CHROM", "POS", "REF", "ALT", "input_order"]
    )
    frame["CHROM"] = frame["CHROM"].map(_BY_RANK)
    # The VEP adapter only needs input_variant for error messages. Keep the
    # canonical allele ID instead of retaining source lines with VCF genotypes.
    ids = [f"{_BY_RANK[rank]}-{pos}-{ref}-{alt}" for rank, pos, ref, alt, _ in rows]
    rows.clear()
    frame["input_variant"] = ids
    frame["id"] = frame["input_variant"]
    return frame


def _raw_chunks(
    path: Path, size: int, scratch: Path, *, carriers=None
) -> Iterator[pd.DataFrame]:
    """Sort globally and keep the first ordinal of each allele, even across chunks."""
    records = (
        (CHROMOSOME_ORDER[chrom], pos, ref, alt, order)
        for chrom, pos, ref, alt, order, _ in iter_variant_records(path, carriers=carriers)
    )
    first = list(islice(records, size + 1))
    if len(first) <= size:
        first.sort(key=itemgetter(0, 1))  # Stable for ties, as in write_vep_input.
        yield _raw_frame(first).drop_duplicates("id", ignore_index=True)
        return

    # A disposable index keeps the process size independent of the cohort size.
    # Order by the original ordinal within each position, including multi-ALT ties.
    LOG.info("Indexing raw alleles for globally ordered chunks of up to %d", size)
    with (
        tempfile.TemporaryDirectory(prefix="alleles_", dir=scratch) as folder,
        closing(sqlite3.connect(Path(folder) / "input.sqlite3")) as db,
    ):
        db.execute("PRAGMA journal_mode=OFF")
        db.execute("PRAGMA synchronous=OFF")
        db.execute("PRAGMA cache_size=-32768")
        db.execute(
            """CREATE TABLE alleles (
                   chrom INTEGER, pos INTEGER, ref TEXT, alt TEXT, ordinal INTEGER,
                   PRIMARY KEY (chrom, pos, ref, alt)
               ) WITHOUT ROWID"""
        )
        insert = "INSERT OR IGNORE INTO alleles VALUES (?, ?, ?, ?, ?)"
        db.executemany(insert, first)
        del first
        db.executemany(insert, records)
        db.commit()
        LOG.info("Indexed %d unique raw alleles", db.total_changes)
        cursor = db.execute("SELECT * FROM alleles ORDER BY chrom, pos, ordinal")
        while rows := cursor.fetchmany(size):
            yield _raw_frame(rows)
