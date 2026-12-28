"""A run record with hashes, effective settings and aggregate counts only."""

from __future__ import annotations

import platform
from dataclasses import asdict
from datetime import datetime, timezone

import duckdb
import numpy as np
import pandas as pd

from . import __version__
from .cache import SCHEMA_VERSION
from .config import RunConfig, source_digest
from .pangolin import policy
from .references import checksum, digest


def run_record(cfg: RunConfig, stats, timing, input_hash, output_hash, prepared_hash):
    """Do not copy file paths, VEP argument contents, input IDs or result rows."""
    vep = None
    if cfg.input_mode == "variants":
        vep = {
            "version_supplied_by_user": cfg.vep_version,
            "launcher_sha256": checksum(cfg.vep_path),
            "extra_args_sha256": digest(cfg.vep_extra),
            "forks": cfg.vep_forks,
            "fasta": None
            if cfg.fasta_path is None
            else {
                "bytes": cfg.fasta_path.stat().st_size,
                "mtime_ns": cfg.fasta_path.stat().st_mtime_ns,
            },
        }
    return {
        "format": 1,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "software": {
            "aavc": __version__,
            "source_sha256": source_digest(),
            "python": platform.python_version(),
            "duckdb": duckdb.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "input_mode": cfg.input_mode,
        "input_sha256": input_hash,
        "written_prepared_sha256": prepared_hash,
        "output_sha256": output_hash,
        "release": cfg.release,
        "effective_reference_sha256": cfg.reference_hashes,
        "assembly": cfg.assembly,
        "vep": vep,
        "predictor": cfg.predictor,
        "pangolin": {
            **policy(cfg),
            "source": "prepared" if cfg.input_mode == "prepared" else "lookup",
        },
        "activate_pm2": cfg.activate_pm2,
        "activate_pp5_bp6": cfg.activate_pp5_bp6,
        "reload_funcvep": cfg.reload_funcvep,
        "allow_missing_frequency": cfg.allow_missing_frequency,
        "cache": {
            "enabled": cfg.cache_path is not None,
            "version_tag": cfg.cache_version if cfg.cache_path else None,
            "schema": SCHEMA_VERSION,
        },
        "execution": {
            "max_workers": cfg.workers,
            "threads": cfg.threads,
            "batch_size": cfg.batch_size,
            "chunk_size": cfg.chunk_size,
            "group_by_transcript": cfg.group_by_transcript,
            "annotation_chunk_size": cfg.annotation_chunk_size,
        },
        "counts": asdict(stats),
        "seconds": {key: round(value, 6) for key, value in timing.items()},
    }
