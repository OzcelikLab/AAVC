"""Assemble prepared annotations from raw variants, VEP output or a prepared TSV.

During cached preparation the DataFrame index is the original input position.
It can repeat for overlapping genes and survives joining fresh and cached rows.
The public result instead has one contiguous row number per selected annotation.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator
from itertools import groupby
from operator import itemgetter
from pathlib import Path

import duckdb
import pandas as pd

from .annotations import annotate, attach_funcvep
from .cache import EvidenceCache, annotation_key, digest, row_data, scalar
from .config import RunConfig
from .pangolin import COMPONENTS
from .variants import (
    CHROMOSOME_ORDER,
    FUNCVEP_SCORE_COLUMNS,
    finalize_prepared_frame,
    read_prepared_table,
    read_variant_list,
)
from .vep import parse_vep_vcf, run_vep, write_vep_input

LOG = logging.getLogger(__name__)
_BATCH = 2000
SourceMap = dict[str, list[tuple[str, str, str]]]


def _vep(
    config: RunConfig,
    work: Path,
    variants: pd.DataFrame,
    sources: SourceMap | None = None,
    *,
    sign_sources: bool = True,
) -> pd.DataFrame:
    if config.vep_path is None:
        raise RuntimeError("VEP path was not resolved")
    input_path = work / "aavc_input.txt"
    output_path = work / "aavc_vep.vcf"
    write_vep_input(variants, input_path)
    run_vep(
        input_path,
        output_path,
        config.vep_path,
        config.vep_cache_dir,
        config.fasta_path,
        config.vep_forks,
        config.assembly,
        config.vep_extra,
    )
    return parse_vep_vcf(
        output_path, source_map=sources, allow_empty=True, sign_sources=sign_sources
    )


def _link_sources(carriers, variants, sources):
    """Use VEP's input ordinals, never a coordinate guess after normalization."""
    originals = {
        f"aavc_{i}": source
        for i, source in zip(variants["input_order"], variants["id"], strict=True)
    }

    def pairs():
        for name, consequences in sources.items():
            if name not in originals:
                raise ValueError(
                    "Cannot match VEP records to VCF genotypes. Preserve aavc_ input IDs "
                    "or use --no-clinician-output."
                )
            for target, _, _ in consequences:
                yield target, originals[name]

    carriers.link(pairs())


def _full_vep(config, work, variants, carriers):
    sources = {} if carriers is not None else None
    selected = _vep(config, work, variants, sources, sign_sources=False)
    if carriers is not None:
        _link_sources(carriers, variants, sources)
    return selected


def _annotate(
    db: duckdb.DuckDBPyConnection,
    config: RunConfig,
    frame: pd.DataFrame,
    *,
    include_funcvep: bool,
) -> pd.DataFrame:
    if frame.empty:
        return frame
    joined = annotate(
        db,
        frame,
        config.predictor,
        include_funcvep=include_funcvep,
        allow_missing_frequency=config.allow_missing_frequency,
        chunk_size=config.annotation_chunk_size,
    )
    prepared = finalize_prepared_frame(joined, config.predictor)
    if include_funcvep:
        return prepared
    # Both sides of a partial hit must share the same predictor-free layout.
    return prepared.drop(columns=["funcvep_score", "funcvep_model", "__row_index"])


def _lookup(cache: EvidenceCache, keys: list[str]) -> tuple[list[pd.DataFrame], list[int]]:
    """Materialize hits in columnar blocks, releasing decoded JSON after each."""
    hits, missing = [], []
    for start in range(0, len(keys), _BATCH):
        block = keys[start : start + _BATCH]
        found = cache.complete_groups(block)
        rows, positions = [], []
        for position, key in enumerate(block, start):
            group = found.get(key)
            if group:
                rows.extend(group)
                positions.extend([position] * len(group))
            else:
                missing.append(position)
        if rows:
            hits.append(pd.DataFrame.from_records(rows, index=positions))
    LOG.info(
        "Preparation cache has %d complete groups and %d misses",
        len(keys) - len(missing),
        len(missing),
    )
    return hits, missing


def _new_indexes(
    base: str, keys: list[str], fresh: pd.DataFrame
) -> Iterator[tuple[str, list[str]]]:
    """Stream pointers for nonempty groups. Each group occupies consecutive rows."""
    columns = fresh.columns
    rows = fresh.itertuples(index=True, name=None)
    for position, group in groupby(rows, key=itemgetter(0)):
        yield (
            keys[position],
            [
                annotation_key(base, row_data(dict(zip(columns, values[1:], strict=True))))
                for values in group
            ],
        )


def _combine(
    cache: EvidenceCache, keys: list[str], hits: list[pd.DataFrame], fresh: pd.DataFrame
) -> pd.DataFrame | None:
    """Restore order and discard exact aliases. Conflicts require full VEP selection."""
    if not fresh.empty:
        hits = [*hits, fresh]
    if not hits:
        return fresh
    # Empty joins and cached JSON nulls can infer different numeric dtypes.
    # Restore nullable offsets to keep their TSV formatting on a warm run.
    for frame in hits:
        for field in ("phylop", "pangolin"):
            if frame[field].dtype == object:
                frame[field] = pd.to_numeric(frame[field])
        for field, (_, _, dtype) in COMPONENTS.items():
            if frame[field].dtype != dtype:
                frame[field] = frame[field].astype(dtype)
    result = pd.concat(hits) if len(hits) > 1 else hits[0]
    if not result.index.is_monotonic_increasing:
        result = result.sort_index(kind="stable")
    duplicates = result.duplicated("annotation_id", keep=False)
    if duplicates.any():
        seen = {}
        for values in result.loc[duplicates].itertuples(index=False, name=None):
            row = row_data(dict(zip(result.columns, values, strict=True)))
            key = annotation_key(cache.base, row)
            if seen.setdefault(row["annotation_id"], key) != key:
                return None
        result = result.drop_duplicates("annotation_id", keep="first")
    if not fresh.empty:
        cache.store_indexes(_new_indexes(cache.base, keys, fresh))
    return result


def _cached_vcf(
    db: duckdb.DuckDBPyConnection,
    config: RunConfig,
    cache: EvidenceCache,
    local: str,
    selected: pd.DataFrame,
) -> pd.DataFrame:
    # Include every selected consequence field, including the transcript.
    keys = [
        digest([local, "vep", dict(zip(selected.columns, map(scalar, values), strict=True))])
        for values in selected.itertuples(index=False, name=None)
    ]
    hits, missing = _lookup(cache, keys)
    fresh = pd.DataFrame()
    if missing:
        subset = selected.iloc[missing] if hits else selected
        fresh = _annotate(db, config, subset, include_funcvep=False)
        # The four annotation joins preserve cardinality and input order.
        # Verify this before associating any new index with a cache key.
        if len(fresh) != len(missing) or any(
            not fresh[column].equals(subset[column].reset_index(drop=True))
            for column in ("id", "ensg_id")
        ):
            raise RuntimeError("Selected VEP annotations changed during preparation")
        fresh.index = missing
    result = _combine(cache, keys, hits, fresh)
    if result is None:
        LOG.warning("Conflicting cached annotations. Repeating local joins")
        return _annotate(db, config, selected, include_funcvep=False)
    return result


def _reliable_sources(sources: SourceMap, positions: dict[str, int]) -> bool:
    """Require retained input IDs and identical consequences for normalized aliases."""
    seen = {}
    for source, records in sources.items():
        if source not in positions:
            return False
        for variant, gene, signature in records:
            if seen.setdefault((variant, gene), signature) != signature:
                return False
    return True


def _group_raw(
    prepared: pd.DataFrame, sources: SourceMap, positions: dict[str, int]
) -> pd.DataFrame:
    """Expand aliases in selected gene order, without inventing empty hits."""
    if prepared.empty:
        return prepared
    lookup = {
        pair: i for i, pair in enumerate(zip(prepared["id"], prepared["ensg_id"], strict=True))
    }
    indices, order = [], []
    for source, records in sources.items():
        for pair in dict.fromkeys((vid, gene) for vid, gene, _ in records):
            if pair not in lookup:
                raise RuntimeError("Selected VEP annotation lost during preparation")
            indices.append(lookup[pair])
            order.append(positions[source])
    # The common case has one unique selection per output row. Reuse the
    # already aligned frame instead of copying every annotation column.
    aligned = len(indices) == len(prepared) and all(
        value == pos for pos, value in enumerate(indices)
    )
    grouped = prepared if aligned else prepared.iloc[indices]
    grouped.index = order
    return grouped


def _cached_raw(
    db: duckdb.DuckDBPyConnection,
    config: RunConfig,
    work: Path,
    cache: EvidenceCache,
    raw: str,
    variants: pd.DataFrame,
    carriers=None,
) -> pd.DataFrame:
    keys = [digest([raw, "raw", vid]) for vid in variants["id"]]
    hits, missing = _lookup(cache, keys)
    fresh = pd.DataFrame()
    if missing:
        subset = variants.iloc[missing] if hits else variants
        sources: SourceMap = {}
        parsed = _vep(config, work, subset, sources)
        positions = {
            f"aavc_{i}": position
            for i, position in zip(subset["input_order"], missing, strict=True)
        }
        if not _reliable_sources(sources, positions):
            # Coordinates cannot safely identify normalized indels. Fall back
            # without speculating about membership or persisting an index.
            LOG.warning("Ambiguous VEP source IDs. Skipping raw cache indexing")
            if hits:
                parsed = _full_vep(config, work, variants, carriers)
            elif carriers is not None:
                _link_sources(carriers, variants, sources)
            return _annotate(db, config, parsed, include_funcvep=False)
        prepared = _annotate(db, config, parsed, include_funcvep=False)
        fresh = _group_raw(prepared, sources, positions)
        del prepared, parsed, subset, sources, positions
    result = _combine(cache, keys, hits, fresh)
    if result is None:
        LOG.warning("Conflicting normalized annotations. Repeating full VEP selection")
        selected = _full_vep(config, work, variants, carriers)
        return _annotate(db, config, selected, include_funcvep=False)
    if carriers is not None:
        # Before _combine drops aliases, hit groups and fresh groups both use
        # positional indexes into variants. Retain every source for each target.
        originals = variants["id"].to_numpy()
        carriers.link(
            (target, originals[index])
            for group in (*hits, fresh)
            if not group.empty
            for index, target in zip(group.index, group["id"], strict=True)
        )
    return result


def prepare_chunk(
    db: duckdb.DuckDBPyConnection,
    config: RunConfig,
    work: Path,
    cache: EvidenceCache | None,
    namespaces: tuple[str, str, str],
    source: pd.DataFrame,
    *,
    carriers=None,
) -> pd.DataFrame:
    """Prepare a single input chunk. A genomic region may have no eligible transcripts."""
    if source.empty:
        return source
    if config.input_mode == "prepared":
        # User-supplied subsets must never establish raw group completeness.
        frame = source
        refresh = config.reload_funcvep
    elif cache is None:
        selected = (
            _full_vep(config, work, source, carriers)
            if config.input_mode == "variants"
            else source
        )
        frame = _annotate(db, config, selected, include_funcvep=True)
        refresh = False
    else:
        base, local, raw = namespaces
        if base != cache.base:
            raise ValueError("Cache and preparation namespaces disagree")
        if config.input_mode == "variants":
            frame = _cached_raw(db, config, work, cache, raw, source, carriers)
        else:
            frame = _cached_vcf(db, config, cache, local, source)
        if frame.empty:
            return frame
        # Every row has already been finalized, either just now or before saving.
        position = frame.columns.get_loc("phylop")
        frame.insert(position, "funcvep_score", None)
        frame.insert(position + 1, "funcvep_model", FUNCVEP_SCORE_COLUMNS[config.predictor])
        refresh = True
    frame.index = pd.RangeIndex(len(frame))
    frame["__row_index"] = frame.index
    if refresh:
        frame = attach_funcvep(
            db, frame, config.predictor, chunk_size=config.annotation_chunk_size
        )
    return frame


def prepare(
    db: duckdb.DuckDBPyConnection,
    config: RunConfig,
    work: Path,
    cache: EvidenceCache | None,
    namespaces: tuple[str, str, str],
) -> pd.DataFrame:
    """Compatibility API for callers requesting a single in-memory DataFrame."""
    if config.input_mode == "prepared":
        source = read_prepared_table(
            config.input_path, config.predictor, reload_funcvep=config.reload_funcvep
        )
    elif config.input_mode == "variants":
        source = read_variant_list(config.input_path)
        if cache is not None:
            source = (
                source.drop_duplicates("id", keep="first")
                .assign(_rank=lambda df: df["CHROM"].map(CHROMOSOME_ORDER))
                .sort_values(["_rank", "POS", "input_order"], kind="stable")
                .drop(columns="_rank")
            )
    else:
        source = parse_vep_vcf(config.input_path)
    frame = prepare_chunk(db, config, work, cache, namespaces, source)
    if frame.empty:
        raise ValueError("No protein-coding transcript annotations found")
    return frame
