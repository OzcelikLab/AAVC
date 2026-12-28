"""Orchestrate one local run without mutating its selected reference release."""

from __future__ import annotations

import json
import logging
import tempfile
from contextlib import ExitStack, closing, contextmanager
from pathlib import Path
from time import perf_counter

from . import pangolin
from . import references as ref
from .cache import EvidenceCache, namespaces
from .chunks import input_chunks
from .clinician import CarrierIndex
from .config import RunConfig
from .execution import RunStats, classify
from .preparation import prepare_chunk
from .provenance import run_record
from .streaming import TranscriptSelection, tsv_writer
from .streaming import staged_file as _staged_file

LOG = logging.getLogger(__name__)


@contextmanager
def working_directory(config: RunConfig):
    if config.work_dir:
        config.work_dir.mkdir(parents=True, exist_ok=True)
        yield config.work_dir
    elif config.keep_intermediates:
        path = Path(tempfile.mkdtemp(prefix="aavc_work_", dir=Path.cwd()))
        LOG.info("Keeping intermediates in %s", path)
        yield path
    else:
        with tempfile.TemporaryDirectory(prefix="aavc_", dir=config.temp_dir) as name:
            yield Path(name)


def _apply_overrides(db, config):
    """Override only temporary views on the private preparation connection."""
    folder = ref.release_directory(config.release, config.references)
    for name in ref.PARQUET:
        path = getattr(config, name + "_path")
        if path == folder / (name + ".parquet"):
            continue
        db.execute(f'DROP VIEW "{name}"')
        if path is None:
            continue
        if any(ch in str(path) for ch in "*?["):
            raise ValueError("Reference override paths cannot contain wildcard characters")
        literal = str(path).replace("'", "''")
        if path.suffix.lower() == ".parquet":
            source = f"read_parquet('{literal}', hive_partitioning=false)"
        else:
            delim = "," if path.suffix.lower() == ".csv" else "\t"
            source = f"read_csv('{literal}', delim='{delim}', header=true, all_varchar=true, hive_partitioning=false)"
        db.execute(f'CREATE TEMP VIEW "{name}" AS SELECT * FROM {source}')


@contextmanager
def _part_directory(config: RunConfig, work: Path, number: int):
    """Discard each VEP pair promptly, or keep every pair if explicitly requested."""
    if config.input_mode != "variants":
        yield work
    elif config.work_dir or config.keep_intermediates:
        # Preserve the original file names for a single-chunk run.
        yield (
            work
            if number == 1
            else Path(tempfile.mkdtemp(prefix=f"chunk_{number:06d}_", dir=work))
        )
    else:
        with tempfile.TemporaryDirectory(dir=work) as path:
            yield Path(path)


def _process_chunks(config, work, scratch, output, prepared, start, carriers):
    """Own one cache and one preparation connection for the whole run."""
    totals = None
    chunks = empty = 0
    elapsed = {"preparation": 0.0, "classification": 0.0, "write": 0.0}
    with ExitStack() as stack:
        spaces = namespaces(config)
        cache = None
        if config.cache_path:
            cache = stack.enter_context(closing(EvidenceCache(config.cache_path, spaces[0])))
        db = stack.enter_context(
            closing(
                ref.connect(config.release, store=config.references, threads=config.threads)
            )
        )
        _apply_overrides(db, config)
        selection = stack.enter_context(closing(TranscriptSelection(scratch)))
        source = stack.enter_context(closing(input_chunks(config, scratch, carriers=carriers)))
        last = start
        for chunks, block in enumerate(source, 1):
            LOG.info("Chunk %d: preparing %d input rows", chunks, len(block))
            with _part_directory(config, work, chunks) as part:
                frame = prepare_chunk(
                    db,
                    config,
                    part,
                    cache,
                    spaces,
                    block,
                    carriers=carriers if carriers is not None and carriers.records else None,
                )
            del block
            frame = selection.select(frame)
            if frame.empty:
                empty += 1
                del frame
                LOG.info("Chunk %d: no new eligible annotations", chunks)
                continue

            ready = perf_counter()
            elapsed["preparation"] += ready - last
            result, stats = classify(frame, config, cache)
            scored = perf_counter()
            elapsed["classification"] += scored - ready
            if prepared is not None:
                prepared.append(frame.drop(columns="__row_index"))
            output.append(result)
            totals = stats if totals is None else totals.combined(stats)
            del result, frame
            LOG.info(
                "Chunk %d: flushed %d annotations (%d total)",
                chunks,
                stats.annotations,
                output.rows,
            )
            last = perf_counter()
            elapsed["write"] += last - scored
        elapsed["preparation"] += perf_counter() - last
    if totals is None:
        raise ValueError("No protein-coding transcript annotations found")
    if output.rows != totals.annotations or (prepared and prepared.rows != output.rows):
        raise RuntimeError("Output row count does not match the classification totals")
    return totals, elapsed, chunks, empty


def run(config: RunConfig) -> RunStats:
    start = perf_counter()
    LOG.info("Release %s, %s, %s", config.release, config.assembly, config.predictor)
    LOG.info(
        "PP5/BP6 %s, PM2 %s, chunk size %d, up to %d scoring workers",
        "on" if config.activate_pp5_bp6 else "off",
        "on" if config.activate_pm2 else "off",
        config.chunk_size,
        config.workers,
    )
    if not pangolin.scoring_enabled(config):
        LOG.info("Pangolin scores are reported only. No splice score thresholds are active.")
    input_hash = ref.checksum(config.input_path)
    if config.temp_dir:
        config.temp_dir.mkdir(parents=True, exist_ok=True)
    with working_directory(config) as work, ExitStack() as stages:
        prepared_path = config.prepared_output_path
        if not prepared_path and config.keep_intermediates:
            prepared_path = work / "aavc_prepared.tsv"
        report_stage = stages.enter_context(_staged_file(config.report_path))
        output_stage = stages.enter_context(_staged_file(config.output_path))
        prepared_stage = (
            stages.enter_context(_staged_file(prepared_path)) if prepared_path else None
        )
        destinations = config.clinician_paths
        clinician = {
            "status": "not_applicable" if config.input_mode == "prepared" else "disabled",
            "rows": 0,
            "sha256": None,
        }
        with ExitStack() as resources:
            scratch = Path(
                resources.enter_context(
                    tempfile.TemporaryDirectory(prefix="aavc_index_", dir=config.temp_dir)
                )
            )
            carriers = None
            if destinations:
                carriers = resources.enter_context(
                    closing(CarrierIndex(scratch, raw=config.input_mode == "variants"))
                )
            with ExitStack() as streams:
                output = streams.enter_context(tsv_writer(output_stage, config.output_path))
                prepared = (
                    streams.enter_context(tsv_writer(prepared_stage, prepared_path))
                    if prepared_stage
                    else None
                )
                stats, timing, chunks, empty = _process_chunks(
                    config, work, scratch, output, prepared, start, carriers
                )
            if carriers is not None:
                clinician = carriers.report()
                if carriers.records:
                    writing = perf_counter()
                    review_stages = {
                        kind: stages.enter_context(_staged_file(path))
                        for kind, path in destinations.items()
                    }
                    clinician["rows"], sheets = carriers.write(
                        output_stage, config.output_path, review_stages, destinations
                    )
                    outputs = {
                        kind: {"sha256": ref.checksum(stage)}
                        for kind, stage in review_stages.items()
                    }
                    if sheets:
                        outputs["xlsx"]["sheets"] = sheets
                    # Keep a single primary checksum for existing report readers.
                    clinician["sha256"] = next(iter(outputs.values()))["sha256"]
                    clinician["outputs"] = outputs
                    timing["clinician"] = perf_counter() - writing
                elif carriers.header_seen or config.clinician_output:
                    LOG.info("No clinician table generated: %s", clinician["status"])
        # Hash only closed streams. Any failure up to this point discards all stages.
        report = run_record(
            config,
            stats,
            timing,
            input_hash,
            ref.checksum(output_stage),
            ref.checksum(prepared_stage) if prepared_stage else None,
        )
        report["clinician"] = clinician
        report["execution"].update(chunks=chunks, empty_chunks=empty)
        report_stage.write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
    LOG.info(
        "Wrote %d annotations (%d errors) across %d chunk(s) in %.2fs to %s",
        stats.annotations,
        stats.errors,
        chunks,
        perf_counter() - start,
        config.output_path,
    )
    LOG.info(
        "Pangolin coverage: %d scored (%d zero), %d missing or unsupported",
        stats.pangolin_scored,
        stats.pangolin_zero,
        stats.pangolin_missing,
    )
    if clinician["status"] == "written":
        LOG.info(
            "Wrote %d clinician rows for %d VCF samples to %s",
            clinician["rows"],
            clinician["samples"],
            ", ".join(map(str, destinations.values())),
        )
    # A custom workbook can share the main TSV's stem. Only check requested
    # paths in that case, since its unrequested sibling may be the main file.
    review_paths = destinations if config.clinician_output else config.review_filenames
    for kind, path in review_paths.items():
        if path in (config.output_path, prepared_path):
            continue
        if kind not in clinician.get("outputs", {}) and path.is_file():
            LOG.warning("The existing file at %s was not generated by this run.", path)
    return stats
