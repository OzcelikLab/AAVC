"""Bounded block scheduling. Workers own DuckDB connections. Only the parent writes."""

from __future__ import annotations

import logging
import multiprocessing
from collections.abc import Iterator
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import closing
from dataclasses import dataclass
from multiprocessing.util import Finalize

import numpy as np
import pandas as pd

from . import references
from .cache import EvidenceBuffer, EvidenceCache, annotation_key, evidence_rows, score_cached
from .classification import classify_one
from .config import OUTPUT_COLUMNS, RunConfig
from .repository import Repository

LOG = logging.getLogger(__name__)
_FIELDS = (
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "__row_index",
    "annotation_id",
    "gene",
    "ensg_id",
    "enst_id",
    "nt_change",
    "aa_change",
    "effect",
    "funcvep_score",
    "pangolin",
    "phylop",
    "grpmax",
    "nhomalt",
)
_NAMES = ("__chromosome", "__position", "__ref", "__alt", *_FIELDS[4:])


def _tasks(frame, indexes, size):
    """Send only the fields the classifier consumes, retaining an output ordinal."""
    columns = [frame.columns.get_loc(col) for col in _FIELDS]
    for start in range(0, len(indexes), size):
        selected = frame.iloc[indexes[start : start + size], columns]
        yield [
            dict(zip(_NAMES, values, strict=True))
            for values in selected.itertuples(index=False, name=None)
        ]


def _open(config, threads):
    return references.connect(config.release, store=config.references, threads=threads)


def _block(rows, repository, config):
    repository.prefetch(rows)
    results = [classify_one(row, config, repository) for row in rows]
    return results, repository.vault_multimatches, repository.vault_conflicts


_worker = None


def _initialize(config, threads):
    global _worker
    # Spawned workers only use their private connection. Release DuckDB's
    # implicit in-memory connection and its machine-sized thread pool.
    references.duckdb.close()
    db = _open(config, threads)
    Finalize(None, db.close, exitpriority=10)
    _worker = Repository(db), config


def _worker_block(rows):
    return _block(rows, *_worker)


def _evaluate(tasks: Iterator[list[dict]], config: RunConfig, workers: int):
    if workers == 1:
        with closing(_open(config, config.threads)) as db:
            repository = Repository(db)
            for rows in tasks:
                yield _block(rows, repository, config)
        return
    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=multiprocessing.get_context("spawn"),
        initializer=_initialize,
        initargs=(config, max(1, config.threads // workers)),
    ) as pool:
        pending = set()
        while True:
            while len(pending) < 2 * workers:
                batch = next(tasks, None)
                if batch is None:
                    break
                pending.add(pool.submit(_worker_block, batch))
            if not pending:
                break
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                yield future.result()


@dataclass(frozen=True)
class RunStats:
    annotations: int
    cache_hits: int
    cached_writes: int
    errors: int
    workers_used: int
    fresh_vault_lookups_with_multiple_matches: int
    fresh_vault_lookups_with_conflicts: int
    nonfinite_probabilities: int
    pangolin_scored: int
    pangolin_missing: int
    pangolin_zero: int

    def combined(self, other: RunStats) -> RunStats:
        """Sum row counts across successive chunks and report peak parallelism."""
        return RunStats(
            annotations=self.annotations + other.annotations,
            cache_hits=self.cache_hits + other.cache_hits,
            cached_writes=self.cached_writes + other.cached_writes,
            errors=self.errors + other.errors,
            workers_used=max(self.workers_used, other.workers_used),
            fresh_vault_lookups_with_multiple_matches=(
                self.fresh_vault_lookups_with_multiple_matches
                + other.fresh_vault_lookups_with_multiple_matches
            ),
            fresh_vault_lookups_with_conflicts=(
                self.fresh_vault_lookups_with_conflicts
                + other.fresh_vault_lookups_with_conflicts
            ),
            nonfinite_probabilities=self.nonfinite_probabilities
            + other.nonfinite_probabilities,
            pangolin_scored=self.pangolin_scored + other.pangolin_scored,
            pangolin_missing=self.pangolin_missing + other.pangolin_missing,
            pangolin_zero=self.pangolin_zero + other.pangolin_zero,
        )


class _Output:
    """Populate columns by row number without a string-key DataFrame merge."""

    def __init__(self, frame):
        self.ids = frame["annotation_id"].to_numpy()
        self.values = {name: [None] * len(frame) for name in OUTPUT_COLUMNS[1:]}

    def put(self, index, result):
        if (
            self.ids[index] != result["annotation_id"]
            or self.values["AAVC_status"][index] is not None
        ):
            raise RuntimeError("Inconsistent or repeated classification result")
        for name, column in self.values.items():
            column[index] = result.get(name)

    def finish(self, frame):
        if None in self.values["AAVC_status"]:
            raise RuntimeError("Missing classification result")
        columns = [
            name for name in frame if name not in OUTPUT_COLUMNS and name != "__row_index"
        ]
        data = {name: frame[name] for name in (*columns, "annotation_id")}
        return pd.DataFrame({**data, **self.values}, copy=False)


def _score_hits(frame, sink, config, cache):
    """Keep decoded cache state bounded even when the entire run is cached."""
    missing = np.ones(len(frame), dtype=bool)
    for start in range(0, len(frame), 2048):
        block = frame.iloc[start : start + 2048]
        keys = [annotation_key(cache.base, row) for row in evidence_rows(block)]
        found = cache.states(keys)
        if not found:
            continue
        for i, (key, model_score) in enumerate(
            zip(keys, block["funcvep_score"], strict=True), start
        ):
            if key not in found:
                continue
            try:
                record = {"annotation_id": sink.ids[i], "funcvep_score": model_score}
                result = score_cached(config, record, found[key])
            except (
                ArithmeticError,
                AttributeError,
                KeyError,
                TypeError,
                ValueError,
                RuntimeError,
            ):
                LOG.warning("Incompatible cached state at row %d. Recomputing evidence.", i + 1)
                continue
            sink.put(i, result)
            missing[i] = False
    return np.flatnonzero(missing)


def _commit(frame, cache, results, buffer, *, final):
    def entries():
        successful = [r for r in results if "__cache_evidence" in r]
        if not successful:
            return
        rows = frame.iloc[[r["__row_index"] for r in successful]]
        for row, result in zip(evidence_rows(rows), successful, strict=True):
            yield annotation_key(cache.base, row), row, result.pop("__cache_evidence")

    # Even a final block with no cacheable results must flush earlier successes.
    return cache.store_evidence(entries(), buffer=buffer, final=final)


def worker_count(uncached: int, config: RunConfig) -> int:
    """Count scoring tasks, avoiding another process for a small residual block."""
    blocks = (uncached + config.batch_size // 2) // config.batch_size
    return min(config.workers, max(1, blocks)) if uncached else 0


def classify(frame: pd.DataFrame, config: RunConfig, cache: EvidenceCache | None):
    if frame.empty:
        raise ValueError("No annotations left after transcript selection")
    sink = _Output(frame)
    missing = (
        _score_hits(frame, sink, config, cache)
        if cache and cache.has_evidence()
        else np.arange(len(frame))
    )
    hits = len(frame) - len(missing)
    workers = worker_count(len(missing), config)
    LOG.info("Scoring %d annotations, %d cache hits, %d workers", len(frame), hits, workers)
    if config.group_by_transcript and len(missing) > config.batch_size:
        values = frame["enst_id"].iloc[missing].fillna("").astype(str)
        missing = values.sort_values(kind="stable").index.to_numpy()
    writes = completed = multiple = conflicts = 0
    if workers:
        tasks = _tasks(frame, missing, config.batch_size)
        buffer = EvidenceBuffer() if cache else None
        for results, tied, different in _evaluate(tasks, config, workers):
            multiple += tied
            conflicts += different
            for result in results:
                sink.put(result["__row_index"], result)
            completed += len(results)
            if cache:
                writes += _commit(frame, cache, results, buffer, final=completed == len(missing))
            LOG.info("Scored %d / %d uncached annotations", completed, len(missing))
    output = sink.finish(frame)
    errors = int((output["AAVC_status"] != "ok").sum())
    invalid = int(output["ACMG_probability"].isin(["nan%", "inf%", "-inf%"]).sum())
    if invalid:
        LOG.warning(
            "%d legacy probabilities are non-finite. Review these rows before use.", invalid
        )
    if conflicts:
        LOG.warning(
            "%d fresh vault lookups have conflicting matches. Selected the first source row.",
            conflicts,
        )
    return output, RunStats(
        len(frame),
        hits,
        writes,
        errors,
        workers,
        multiple,
        conflicts,
        invalid,
        int(frame["pangolin"].count()),
        int(frame["pangolin"].isna().sum()),
        int(frame["pangolin"].eq(0).sum()),
    )
