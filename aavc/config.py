"""Validate one command and pin all resources before opening worker processes."""

from __future__ import annotations

import argparse
import logging
import os
import shlex
from dataclasses import dataclass
from datetime import datetime
from functools import lru_cache
from pathlib import Path

from . import pangolin
from . import references as ref
from .variants import normalize_funcvep_model
from .vep import detect_fasta, find_vep_executable

LOG = logging.getLogger("aavc")
DEFAULT_CHUNK_SIZE = 250_000

OUTPUT_COLUMNS = [
    "annotation_id",
    "ACMG_class",
    "ACMG_score",
    "ACMG_criteria",
    "ACMG_flags",
    "ACMG_probability",
    "AAVC_status",
    "AAVC_error",
    "AAVC_seconds",
    "protein_loss_pct",
    "protein_loss_basis",
]


@lru_cache(maxsize=1)
def source_digest():
    """Identify the code used by this CLI process independently of its location."""
    files = sorted(Path(__file__).parent.glob("*.py"))
    return ref.digest({p.name: ref.checksum(p) for p in files})


@dataclass(frozen=True)
class RunConfig:
    input_path: Path
    input_mode: str
    output_path: Path
    prepared_output_path: Path | None
    work_dir: Path | None
    keep_intermediates: bool
    references: Path
    release: str
    reference_hashes: dict[str, str]
    assembly: str
    predictor: str
    activate_pm2: bool
    activate_pp5_bp6: bool
    vep_path: Path | None
    vep_cache_dir: Path
    vep_version: str | None
    fasta_path: Path | None
    vep_forks: int
    vep_extra: tuple[str, ...]
    funcvep_path: Path | None
    phylop_path: Path | None
    pangolin_path: Path | None
    gnomad_path: Path | None
    reload_funcvep: bool
    allow_missing_frequency: bool
    annotation_chunk_size: int
    cache_path: Path | None
    cache_version: str | None
    workers: int
    threads: int
    batch_size: int
    group_by_transcript: bool
    debug: bool
    chunk_size: int = DEFAULT_CHUNK_SIZE
    temp_dir: Path | None = None
    pangolin_mode: str = pangolin.DEFAULT_MODE
    pangolin_bp4_max: float = pangolin.BP4_MAX
    pangolin_pp3_min: float = pangolin.PP3_MIN
    clinician: bool = True
    clinician_output: Path | None = None
    clinician_format: str = "xlsx"

    def __post_init__(self):
        pangolin.validate_thresholds(self.pangolin_bp4_max, self.pangolin_pp3_min)

    @property
    def report_path(self) -> Path:
        return self.output_path.with_name(self.output_path.name + ".run.json")

    @property
    def clinician_path(self) -> Path | None:
        """Primary review output, preferring the workbook when writing both."""
        return next(iter(self.clinician_paths.values()), None)

    @property
    def review_filenames(self) -> dict[str, Path]:
        """Return both review filenames for stale output checks."""
        path = self.output_path
        compression = path.suffix if path.suffix in {".gz", ".bz2", ".xz"} else ""
        stem = path.name.removesuffix(compression).removesuffix(".tsv") + ".clinician"
        custom = self.clinician_output
        if custom is None:
            xlsx = path.with_name(stem + ".xlsx")
            tsv = path.with_name(stem + ".tsv" + compression)
        elif custom.suffix.lower() == ".xlsx":
            xlsx = custom
            tsv = custom.with_suffix(".tsv" + compression)
        else:
            tsv = custom
            plain = (
                custom.with_suffix("") if custom.suffix in {".gz", ".bz2", ".xz"} else custom
            )
            xlsx = plain.with_suffix(".xlsx")
        return {"xlsx": xlsx, "tsv": tsv}

    @property
    def clinician_paths(self) -> dict[str, Path]:
        if not self.clinician or self.input_mode == "prepared":
            return {}
        paths = self.review_filenames
        if self.clinician_format == "both":
            return paths
        return {self.clinician_format: paths[self.clinician_format]}


def _cpus():
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def _positive(value):
    result = int(value)
    if result < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return result


def add_run_options(parser: argparse.ArgumentParser):
    parser.add_argument(
        "input", type=Path, help="Variant list, raw or VEP VCF, or prepared TSV"
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--vcf-mode",
        "--vcf_mode",
        action="store_true",
        help="Read a VEP VCF with one eligible transcript per allele and gene",
    )
    mode.add_argument(
        "--svcf-mode",
        "--svcf_mode",
        "--prepared-mode",
        action="store_true",
        help="Read a prepared TSV",
    )
    parser.add_argument("--output", type=Path, help="Results TSV (default AAVC_TIMESTAMP.tsv)")
    clinician = parser.add_mutually_exclusive_group()
    clinician.add_argument(
        "--no-clinician-output",
        "--no-clinician",
        dest="clinician",
        action="store_false",
        help="Skip VCF sample genotypes and write only the usual allele/gene results",
    )
    clinician.add_argument(
        "--clinician-output",
        type=Path,
        help="Custom clinician filename (.xlsx or .tsv, optionally compressed for TSV)",
    )
    parser.add_argument(
        "--clinician-format",
        choices=("xlsx", "tsv", "both"),
        help="Review table for VCF with samples and GT (default xlsx, or infer from --clinician-output)",
    )
    parser.add_argument(
        "--prepared-output", type=Path, help="Save prepared annotations before scoring"
    )
    parser.add_argument(
        "--work-dir", type=Path, help="Use and retain a specific work directory"
    )
    parser.add_argument("--keep-intermediates", action="store_true")
    parser.add_argument(
        "--debug", action="store_true", help="Include tracebacks in local errors"
    )

    refs = parser.add_argument_group("Reference data")
    refs.add_argument(
        "--references",
        type=Path,
        default=ref.STORE,
        help="Reference store containing CURRENT and release folders",
    )
    refs.add_argument("--release", help="Pin a release by name or full SHA-256 digest")
    refs.add_argument(
        "--verify-files",
        action="store_true",
        help="Rehash the entire reference release before running",
    )
    for name in ref.PARQUET:
        detail = " Also reload scores in prepared mode." if name == "funcvep" else ""
        refs.add_argument(
            f"--{name}-path",
            type=Path,
            help=f"Override {name} with one local Parquet or text file.{detail}",
        )
    refs.add_argument(
        "--allow-missing-frequency",
        action="store_true",
        help="Permit a missing explicit gnomAD file, substituting zeros",
    )

    rules = parser.add_argument_group("Classification")
    rules.add_argument(
        "--predictor",
        type=normalize_funcvep_model,
        default="funcvep_cte",
        help="FuncVEP CTE (default), CTI or SP",
    )
    rules.add_argument(
        "--pangolin-mode",
        choices=pangolin.MODES,
        default=pangolin.DEFAULT_MODE,
        help="Use Pangolin for splice evidence (default) or report predictions without scoring them",
    )
    rules.add_argument(
        "--pangolin-bp4-max",
        type=float,
        default=pangolin.BP4_MAX,
        help="Inclusive upper bound for low splice evidence (default %(default)s)",
    )
    rules.add_argument(
        "--pangolin-pp3-min",
        type=float,
        default=pangolin.PP3_MIN,
        help="Inclusive lower bound for high splice evidence (default %(default)s)",
    )
    rules.add_argument(
        "--activate-PM2",
        "--activate_PM2",
        dest="activate_pm2",
        action="store_true",
        help="Include PM2 (default off)",
    )
    switches = rules.add_mutually_exclusive_group()
    switches.add_argument(
        "--activate-PP5-BP6",
        "--activate_PP5_BP6",
        dest="activate_pp5_bp6",
        action="store_true",
        help="Include PP5/BP6 (default)",
    )
    switches.add_argument(
        "--deactivate-PP5-BP6",
        "--deactivate_PP5_BP6",
        dest="activate_pp5_bp6",
        action="store_false",
    )
    rules.set_defaults(activate_pp5_bp6=True)

    vep = parser.add_argument_group("Offline Ensembl VEP")
    vep.add_argument("--vep-path", type=Path)
    vep.add_argument("--vep-cache-dir", type=Path, default=Path("~/.vep"))
    vep.add_argument(
        "--vep-version",
        help="Record the installed VEP/cache release in the run and cache identity",
    )
    vep.add_argument("--fasta", type=Path)
    vep.add_argument("--assembly", help="Defaults to the pinned reference profile target")
    vep.add_argument(
        "--vep-forks",
        type=_positive,
        default=min(8, _cpus()),
        help="Fork count passed to offline Ensembl VEP for raw input (default %(default)s)",
    )
    vep.add_argument(
        "--vep-extra",
        default="",
        help="Additional VEP arguments as one shell-style quoted string",
    )

    runtime = parser.add_argument_group("Execution and evidence reuse")
    runtime.add_argument(
        "--chunk-size",
        type=_positive,
        default=DEFAULT_CHUNK_SIZE,
        help="Unique raw alleles, selected VCF annotations or prepared rows per chunk (default %(default)s)",
    )
    runtime.add_argument(
        "--temp-dir",
        type=Path,
        help="Parent directory for temporary indexes and VEP files (default system temp)",
    )
    runtime.add_argument(
        "--workers",
        type=_positive,
        default=min(4, _cpus()),
        help="Maximum scoring processes (default %(default)s)",
    )
    runtime.add_argument(
        "--threads",
        type=_positive,
        default=min(8, _cpus()),
        help="DuckDB threads shared across scoring workers, minimum one each (default %(default)s)",
    )
    runtime.add_argument(
        "--batch-size",
        type=_positive,
        help="Uncached annotations per scoring task (default: automatic from chunk size and workers)",
    )
    runtime.add_argument(
        "--annotation-chunk-size",
        type=_positive,
        default=1_000_000,
        help="Maximum matched rows per fetch from the Parquet joins",
    )
    runtime.add_argument("--no-group-by-transcript", action="store_true")
    for name in ("sql-cache-size", "reconnect-retries"):
        runtime.add_argument("--" + name, type=int, help=argparse.SUPPRESS)
    cache = runtime.add_mutually_exclusive_group()
    cache.add_argument(
        "--cache",
        type=Path,
        default=ref.ROOT / "cache" / "aavc_evidence.sqlite3",
        help="SQLite evidence file",
    )
    cache.add_argument(
        "--no-cache",
        dest="cache",
        action="store_const",
        const=None,
        help="Bypass all persistent caching",
    )
    runtime.add_argument(
        "--cache-tag", "--cache-version", dest="cache_version",
        help="Optional cache tag for external changes such as updated VEP plugins"
    )


def _resolve(path):
    return path.expanduser().resolve() if path is not None else None


def _review_format(args, mode):
    if args.clinician_format and not args.clinician:
        raise ValueError("--clinician-format cannot be used with --no-clinician-output")
    if mode == "prepared" and (args.clinician_output or args.clinician_format):
        raise ValueError("--clinician-output and --clinician-format require VCF input")
    path = args.clinician_output
    if not path:
        return args.clinician_format or "xlsx"
    if _resolve(path).suffix.lower() != path.suffix.lower():
        raise ValueError("Use a clinician filename with the same extension as its target")
    if path.name.lower().endswith((".xls", ".xlsx.gz", ".xlsx.bz2", ".xlsx.xz")):
        raise ValueError("Use .xlsx for workbooks or .tsv for text output")
    # An explicit text destination, including .tsv.gz, selects TSV output.
    kind = "xlsx" if path.suffix.lower() == ".xlsx" else "tsv"
    if args.clinician_format not in (None, "both", kind):
        raise ValueError("--clinician-output extension conflicts with --clinician-format")
    return args.clinician_format or kind


def resolve_config(args) -> RunConfig:
    src = _resolve(args.input)
    if not src.is_file():
        raise FileNotFoundError(f"Input file not found: {src}")
    if args.cache_version is not None and (
        not args.cache_version.strip() or args.cache is None
    ):
        raise ValueError("--cache-tag requires a nonempty value and an enabled cache")
    if args.sql_cache_size is not None or args.reconnect_retries is not None:
        LOG.warning("Ignoring PostgreSQL connection options in DuckDB mode")
    mode = "prepared" if args.svcf_mode else "annotated_vcf" if args.vcf_mode else "variants"
    clinician_format = _review_format(args, mode)
    store = _resolve(args.references)
    release = ref.release_id(args.release, store)
    manifest = ref.manifest(release, store=store, full=args.verify_files)
    folder = ref.release_directory(release, store)
    hashes = {name: entry["sha256"] for name, entry in manifest["files"].items()}
    target = manifest["profile"]["target_assembly"]
    assembly = args.assembly or target
    if assembly != target or target != "GRCh38":
        raise ValueError("The masked Pangolin reference requires GRCh38 coordinates")
    files = {}
    for name in ref.PARQUET:
        key = name + ".parquet"
        default = folder / key
        path = _resolve(getattr(args, name + "_path")) or default
        if mode == "prepared" and name != "funcvep":
            path = default  # No local lookups for those fields in prepared mode.
        if path != default:
            if not path.is_file():
                if name == "gnomad" and args.allow_missing_frequency:
                    LOG.warning("Explicit gnomAD source absent. Using zero frequencies.")
                    path = None
                    del hashes[key]
                else:
                    raise FileNotFoundError(f"Missing {name} override: {path}")
            else:
                hashes[key] = ref.checksum(path)
        files[name + "_path"] = path
    vep = None
    fasta = _resolve(args.fasta)
    vep_cache = _resolve(args.vep_cache_dir)
    if mode == "variants":
        vep = find_vep_executable(_resolve(args.vep_path))
        fasta = fasta or detect_fasta(vep_cache, assembly)
        if fasta is None:
            LOG.warning("No FASTA detected. Check VEP HGVS output or supply --fasta.")
        elif not fasta.is_file():
            raise FileNotFoundError(f"Reference FASTA absent: {fasta}")
    batch_size = args.batch_size
    if batch_size is None:
        # Aim for two tasks per worker in a full chunk, keeping small batches bounded.
        batch_size = 16_384
        if args.workers > 1:
            batch_size = min(batch_size, max(2_048, args.chunk_size // (2 * args.workers)))
    cfg = RunConfig(
        input_path=src,
        input_mode=mode,
        output_path=_resolve(args.output)
        or Path.cwd() / f"AAVC_{datetime.now():%Y%m%d_%H%M%S}.tsv",
        prepared_output_path=_resolve(args.prepared_output),
        clinician=args.clinician,
        clinician_output=_resolve(args.clinician_output),
        clinician_format=clinician_format,
        work_dir=_resolve(args.work_dir),
        keep_intermediates=args.keep_intermediates,
        references=store,
        release=release,
        reference_hashes=hashes,
        assembly=assembly,
        predictor=args.predictor,
        pangolin_mode=args.pangolin_mode,
        pangolin_bp4_max=args.pangolin_bp4_max,
        pangolin_pp3_min=args.pangolin_pp3_min,
        activate_pm2=args.activate_pm2,
        activate_pp5_bp6=args.activate_pp5_bp6,
        vep_path=vep,
        vep_cache_dir=vep_cache,
        vep_version=args.vep_version,
        fasta_path=fasta,
        vep_forks=args.vep_forks,
        vep_extra=tuple(shlex.split(args.vep_extra)),
        **files,
        reload_funcvep=args.funcvep_path is not None,
        allow_missing_frequency=args.allow_missing_frequency,
        annotation_chunk_size=args.annotation_chunk_size,
        cache_path=_resolve(args.cache),
        cache_version=args.cache_version,
        workers=args.workers,
        threads=args.threads,
        batch_size=batch_size,
        group_by_transcript=not args.no_group_by_transcript,
        debug=args.debug,
        chunk_size=args.chunk_size,
        temp_dir=_resolve(args.temp_dir),
    )
    protected = {src, vep, fasta, *files.values()}
    paths = [
        x
        for x in (
            cfg.output_path,
            cfg.report_path,
            cfg.prepared_output_path,
            cfg.cache_path,
            *cfg.clinician_paths.values(),
        )
        if x
    ]
    if cfg.work_dir and cfg.input_mode == "variants":
        paths.extend((cfg.work_dir / "aavc_input.txt", cfg.work_dir / "aavc_vep.vcf"))
    if cfg.work_dir and cfg.keep_intermediates and not cfg.prepared_output_path:
        paths.append(cfg.work_dir / "aavc_prepared.tsv")
    paths = [p.resolve() for p in paths]
    if len(paths) != len(set(paths)) or protected.intersection(paths):
        raise ValueError(
            "Keep input, output, clinician, prepared, report, cache and reference paths separate"
        )
    if any(p.is_dir() for p in paths):
        raise ValueError("Output and cache paths must name files, not directories")
    directories = [d for d in (cfg.work_dir, cfg.temp_dir) if d]
    if any(d in paths or (d.exists() and not d.is_dir()) for d in directories):
        raise ValueError("Temporary and work directories must be separate from data files")
    if any(x.is_relative_to(store) for x in paths + directories):
        raise ValueError("Choose writable paths outside the reference store")
    return cfg
