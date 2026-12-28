"""Cross-chunk transcript selection and incremental, atomic TSV publication."""

from __future__ import annotations

import bz2
import gzip
import lzma
import os
import sqlite3
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import TextIO

import pandas as pd


@contextmanager
def staged_file(path: Path):
    """Keep the old destination intact until every write has succeeded."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix=f".{path.name}.", suffix=".partial", delete=False
    ) as file:
        tmp = Path(file.name)
    try:
        yield tmp
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


class TSVWriter:
    """Append one frame at a time. Validate the column layout before each write."""

    def __init__(self, stream: TextIO):
        self.stream = stream
        self.columns = None
        self.rows = 0

    def append(self, frame: pd.DataFrame) -> None:
        if frame.empty:
            return
        if not frame.columns.is_unique:
            raise ValueError("Duplicate TSV column names")
        if self.columns is None:
            self.columns = frame.columns.copy()
        elif not frame.columns.equals(self.columns):
            raise ValueError("TSV columns or column order changed across chunks")
        frame.to_csv(self.stream, sep="\t", index=False, header=self.rows == 0)
        self.stream.flush()
        self.rows += len(frame)


def open_tsv(stage: Path, destination: Path, mode: str):
    """A stage ends in .partial, so use the destination's compression suffix."""
    opener = {".gz": gzip.open, ".bz2": bz2.open, ".xz": lzma.open}.get(
        destination.suffix, open
    )
    return opener(stage, mode, encoding="utf-8", newline="")


@contextmanager
def tsv_writer(stage: Path, destination: Path):
    """Leave the stage closed for hashing before publishing it."""
    with open_tsv(stage, destination, "wt") as handle:
        yield TSVWriter(handle)


class TranscriptSelection:
    """Extend first-row and conflicting-transcript checks across input chunks.

    The index lives only for this run. A variant can be normalized by VEP to
    another allele's coordinates, even if the raw inputs were already unique.
    """

    def __init__(self, scratch: Path):
        self.db = sqlite3.connect(scratch / "transcripts.sqlite3")
        self.db.executescript("""
            PRAGMA journal_mode=OFF;
            PRAGMA synchronous=OFF;
            PRAGMA cache_size=-32768;
            CREATE TABLE seen (
                variant TEXT NOT NULL, gene TEXT NOT NULL, transcript TEXT NOT NULL,
                PRIMARY KEY (variant, gene)
            ) WITHOUT ROWID;
        """)

    def close(self) -> None:
        self.db.close()

    def select(self, frame: pd.DataFrame) -> pd.DataFrame:
        if frame.empty:
            return frame
        repeated = []
        cursor = self.db.cursor()
        keys = zip(frame["id"], frame["ensg_id"], frame["enst_id"], strict=True)
        with self.db:
            for index, (variant, gene, transcript) in enumerate(keys):
                cursor.execute(
                    "INSERT OR IGNORE INTO seen VALUES (?, ?, ?)", (variant, gene, transcript)
                )
                if cursor.rowcount:
                    continue
                prior = cursor.execute(
                    "SELECT transcript FROM seen WHERE variant=? AND gene=?", (variant, gene)
                ).fetchone()
                if prior != (transcript,):
                    raise ValueError("Multiple ENSTs for the same ID+ENSG across input chunks")
                repeated.append(index)
        if repeated:
            frame = frame.drop(index=frame.index[repeated]).reset_index(drop=True)
            frame["__row_index"] = frame.index
        return frame
