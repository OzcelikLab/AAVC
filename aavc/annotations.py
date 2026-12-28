"""Transcript annotation via the four read-only DuckDB reference views.

Request keys are unique before every scan. Only hits cross the DuckDB/Pandas
boundary. We deliberately resolve duplicates *after* selecting requested
variants and *before* broadcasting results back to transcript rows.
"""

from __future__ import annotations

import logging
import re

import duckdb
import numpy as np
import pandas as pd

from . import pangolin
from .variants import (
    CHROMOSOME_ORDER,
    FUNCVEP_SCORE_COLUMNS,
    genomic_id,
    normalize_chromosome,
    normalize_funcvep_model,
    normalize_gene_id,
    parse_variant_string,
)

LOG = logging.getLogger(__name__)
_REQUEST = "_aavc_requested"
_POSITION = ["CHROM", "POS"]
_PHYLOP = {"phylop": ("phylop", "phyloP100way", "phyloP100way_vertebrate")}
_GNOMAD = {
    "grpmax": ("grpmax", "fafmax_faf95_max", "popmax", "faf95_popmax"),
    "nhomalt": ("nhomalt", "hom_ac", "total_hom_ac", "homozygote_count"),
}


def _canonical(name: str) -> str:
    return re.sub("[^a-z0-9]", "", name.lower())


class _Columns:
    """Resolve aliases in legacy priority order, quoting physical SQL names."""

    def __init__(self, db: duckdb.DuckDBPyConnection, source: str):
        # Source names are internal constants, never CLI values.
        self.source = source
        schema = db.execute(f'DESCRIBE SELECT * FROM "{source}"').fetchall()
        self.types = {}
        self.names = {}
        for name, dtype, *_ in schema:
            quoted = '"' + name.replace('"', '""') + '"'
            self.names[_canonical(name)] = quoted
            self.types[quoted] = dtype

    def find(self, *aliases: str, required: bool = True) -> str | None:
        for alias in aliases:
            if _canonical(alias) in self.names:
                return self.names[_canonical(alias)]
        if required:
            raise ValueError(f"{self.source} needs one of {aliases}, found {list(self.types)}")
        return None


def _by_id(source, column, projection, ids):
    # Normalize compact identifiers in the scan, without a Python UDF or an
    # expensive regular expression on every row. Validate compact syntax on
    # the *requested* IDs, which are already in genomic_id format.
    wanted = ids[ids.map(parse_variant_string).notna()].to_frame()
    sql = rf"""
        WITH strings AS NOT MATERIALIZED (
            SELECT {projection}, upper({column}::VARCHAR) AS _value
            FROM "{source}"
        ), raw AS NOT MATERIALIZED (
            SELECT *, CASE WHEN contains(_value, ':') OR contains(_value, ' ')
                             OR contains(_value, chr(9)) OR contains(_value, chr(10))
                             OR contains(_value, chr(13))
                       THEN replace(trim(_value, ' ' || chr(9) || chr(10) || chr(13)), ':', '-')
                       ELSE _value END AS _id
            FROM strings
        ), unprefixed AS NOT MATERIALIZED (
            SELECT *, CASE WHEN starts_with(_id, 'CHR') THEN _id[4:] ELSE _id END AS _short
            FROM raw
        ), normalized AS NOT MATERIALIZED (
            SELECT *, CASE WHEN starts_with(_short, 'M-') THEN 'MT' || _short[2:]
                           ELSE _short END AS _full
            FROM unprefixed
        )
        SELECT * EXCLUDE (_value, _id, _short, _full) FROM normalized
        JOIN {_REQUEST} AS wanted
            ON wanted.id = CASE WHEN contains(_full, '-0')
               THEN regexp_replace(_full, '^([0-9XYMT]+)-0+([0-9]+)-', '\1-\2-')
               ELSE _full END
    """
    return sql, wanted, []


def _by_position(cols, projection, frame):
    # Restrict by integer positions first. This keeps expensive chromosome and
    # allele transformations off most of the tens of millions of source rows.
    position_only = cols.source == "phylop"
    chrom = cols.find("CHROM", "#CHROM", "chr", "chromosome")
    pos = cols.find("POS", "position")
    fields = [*_POSITION]
    alleles = ""
    matches = ""
    if not position_only:
        fields.extend(["REF", "ALT", "id"])
        ref = cols.find("REF", "reference")
        alt = cols.find("ALT", "alternate")
        alleles = f", {ref} AS _ref, {alt} AS _alt"
        matches = "AND upper(_ref::VARCHAR) = w.REF AND upper(_alt::VARCHAR) = w.ALT"

    wanted = frame[fields].drop_duplicates(_POSITION if position_only else ["id"]).copy()
    if not position_only:
        wanted["REF"] = wanted["REF"].astype(str).str.upper()
        wanted["ALT"] = wanted["ALT"].astype(str).str.upper()

    # Keep an integer predicate directly on native POS parquet columns for
    # row-group pruning. For legacy text overrides, avoid rounding fractions.
    dtype = cols.types[pos]
    coordinate = (
        pos if dtype.endswith("INT") or dtype == "INTEGER" else f"try_cast({pos} AS DOUBLE)"
    )
    bounds = [int(wanted.POS.min()), int(wanted.POS.max())] if len(wanted) else []
    sql = f"""
        WITH raw AS NOT MATERIALIZED (
            SELECT {projection}, {chrom} AS _chrom, {coordinate} AS _pos {alleles}
            FROM "{cols.source}"
            WHERE {coordinate} BETWEEN ? AND ?
        ), hits AS NOT MATERIALIZED (
            SELECT *, upper(trim(_chrom::VARCHAR, ' ' || chr(9) || chr(10) || chr(13))) AS _chr FROM raw
            SEMI JOIN (SELECT DISTINCT POS FROM {_REQUEST}) ON _pos = POS
        ), normalized AS NOT MATERIALIZED (
            SELECT *, CASE WHEN starts_with(_chr, 'CHR') THEN _chr[4:] ELSE _chr END AS _contig
            FROM hits
        )
        SELECT * EXCLUDE (_chrom, _pos, _chr, _contig) FROM normalized
        JOIN {_REQUEST} w ON _pos = w.POS
            AND CASE WHEN _contig = 'M' THEN 'MT' ELSE _contig END = w.CHROM
            {matches}
    """
    return sql, wanted, bounds


def _fetch(db, sql, wanted, params, chunk_size):
    """Stream hits in vector-sized batches, scanning each reference only once."""
    if chunk_size < 1:
        raise ValueError("chunk_size must be positive")
    vectors = max(1, chunk_size // duckdb.__standard_vector_size__)
    db.register(_REQUEST, wanted)
    try:
        cursor = db.execute(sql, params)
        pieces = []
        while True:
            batch = cursor.fetch_df_chunk(vectors)
            if batch.empty:
                if not pieces:
                    return batch
                return pd.concat(pieces, ignore_index=True) if len(pieces) > 1 else pieces[0]
            pieces.append(batch)
    finally:
        db.unregister(_REQUEST)


def _collapse(hits, keys, values, source):
    duplicated = hits.duplicated(keys, keep=False)
    if not duplicated.any():
        return hits
    grouped = hits.loc[duplicated].groupby(keys, dropna=False)[values].nunique(dropna=True)
    conflicts = grouped.gt(1).any(axis=1)
    if conflicts.any():
        examples = list(grouped.index[conflicts][:5])
        raise ValueError(
            f"{source} contains conflicting duplicate values for key(s) {keys}; examples: {examples}"
        )
    # An initial NULL followed by one valid value is not a conflict. It
    # remains NULL, so neither SQL min() nor Pandas first() is appropriate.
    return hits.drop_duplicates(keys, keep="first")


def _join(db, frame, source, aliases, chunk_size):
    cols = _Columns(db, source)
    keys = _POSITION.copy() if source == "phylop" else ["id"]
    values = list(aliases)
    projections = [f'{cols.find(*names)} AS "{out}"' for out, names in aliases.items()]
    if source == "funcvep":
        gene = cols.find("ensg", "ensg_id", "gene_id", "Gene", required=False)
        if gene:
            projections.append(f"{gene} AS ensg_id")
            keys.append("ensg_id")
    projections.append("row_number() OVER () AS _ordinal")
    projection = ", ".join(projections)
    id_col = (
        None if source == "phylop" else cols.find("ID", "variant_id", "variant", required=False)
    )
    if id_col:
        query, wanted, params = _by_id(source, id_col, projection, frame.id.drop_duplicates())
    else:
        query, wanted, params = _by_position(cols, projection, frame)
    hits = None
    if not wanted.empty:
        # Hash joins may reorder matches. Sort only the candidate rows.
        query = f"SELECT {', '.join(keys + values)} FROM ({query}) ORDER BY _ordinal"
        hits = _fetch(db, query, wanted, params, chunk_size)
    if hits is None or hits.empty:
        # Legacy empty lookups yield object-typed missing scores. There is
        # no need to allocate a hash table or merge on the no-hit path.
        for value in values:
            dtype = "float64" if source == "gnomad" else "object"
            frame[value] = pd.Series(index=frame.index, dtype=dtype)
        LOG.info("%s matched no records", source)
        return
    if "ensg_id" in keys:
        hits["ensg_id"] = hits["ensg_id"].map(normalize_gene_id)
    for value in values:
        hits[value] = pd.to_numeric(hits[value], errors="coerce")
    hits = _collapse(hits, keys, values, source)
    matched = frame[keys].merge(hits, on=keys, how="left", sort=False, validate="many_to_one")
    for value in values:
        frame[value] = matched[value].array
    LOG.info("%s matched %s distinct keys for %s transcripts", source, len(hits), len(frame))


def _pangolin_hits(db, wanted, chunk_size):
    """Prune coordinate-sorted row groups without transforming Parquet columns."""
    filters, params = [], []
    chroms = wanted.CHROM.unique().tolist()
    if len(chroms) < len(CHROMOSOME_ORDER):
        filters.append(f"p.CHROM IN ({', '.join('?' for _ in chroms)})")
        params.extend(chroms)
    # Sparse panels can span entire chromosomes. Bound the parameter count
    # for cohort runs and leave exact matching to the hash join.
    if len(wanted) <= 256:
        positions = wanted.POS.unique().tolist()
        filters.append(f"p.POS IN ({', '.join('?' for _ in positions)})")
        params.extend(positions)
    else:
        filters.append("p.POS BETWEEN ? AND ?")
        params.extend((int(wanted.POS.min()), int(wanted.POS.max())))
    sql = f"""
        SELECT w.*, {", ".join("p." + col for col in pangolin.COMPONENTS)}
        FROM pangolin p
        JOIN {_REQUEST} w ON p.POS = w.POS AND p.CHROM = w.CHROM
            AND p.REF = w.REF AND p.ALT = w.ALT AND p.ensg_id = w.ensg_id
        WHERE {" AND ".join(filters)}
    """
    return _fetch(db, sql, wanted, params, chunk_size)


def join_pangolin(
    db: duckdb.DuckDBPyConnection, frame: pd.DataFrame, chunk_size: int = 1_000_000
) -> pd.DataFrame:
    """Add scores in place for each CHROM, POS, REF, ALT and ensg_id, then return frame.

    The input ID, if any, need not be unique. Only the normalized genomic
    alleles and gene identify a match. Other columns and row order stay intact.
    """
    keys = ["CHROM", "POS", "REF", "ALT", "ensg_id"]
    requests = frame[keys].copy()
    requests["CHROM"] = requests.CHROM.map(normalize_chromosome)
    requests["POS"] = pd.to_numeric(requests.POS, errors="raise")
    requests["REF"] = requests.REF.str.upper()
    requests["ALT"] = requests.ALT.str.upper()
    requests["ensg_id"] = requests["ensg_id"].map(normalize_gene_id)
    bases = list("ACGT")
    wanted = requests.loc[
        requests.ensg_id.notna()
        & requests.REF.isin(bases)
        & requests.ALT.isin(bases)
        & requests.REF.ne(requests.ALT)
        & requests.POS.between(1, np.iinfo(np.int32).max)
        & requests.POS.mod(1).eq(0)
    ].drop_duplicates()
    hits = None
    if not wanted.empty:
        wanted["POS"] = wanted.POS.astype("int32")
        hits = _pangolin_hits(db, wanted, chunk_size)
    if hits is None or hits.empty:
        frame["pangolin"] = float("nan")
        for column, (_, _, dtype) in pangolin.COMPONENTS.items():
            frame[column] = pd.Series(index=frame.index, dtype=dtype)
        LOG.info("pangolin matched no records")
        return frame

    pangolin.validate_components(hits)
    hits = _collapse(hits, keys, list(pangolin.COMPONENTS), "pangolin")
    hits["pangolin"] = pangolin.maximum(hits)
    matched = requests.merge(hits, on=keys, how="left", sort=False, validate="many_to_one")
    for column in pangolin.COLUMNS:
        frame[column] = matched[column].array
    LOG.info("pangolin matched %s distinct keys for %s transcripts", len(hits), len(frame))
    return frame


def _scores(db, frame, model, chunk_size, *, reload):
    missense = frame["effect"].fillna("").str.contains("missense", case=False)
    if reload and not missense.any():
        frame["funcvep_score"] = float("nan")
    else:
        _join(db, frame, "funcvep", {"funcvep_score": (model,)}, chunk_size)
        frame.loc[~missense, "funcvep_score"] = pd.NA
    frame["funcvep_model"] = model


def attach_funcvep(
    db: duckdb.DuckDBPyConnection,
    frame: pd.DataFrame,
    predictor: str,
    *,
    chunk_size: int = 1_000_000,
) -> pd.DataFrame:
    """Replace cached scores with the selected model, keeping transcript order."""
    result = frame.copy()
    model = FUNCVEP_SCORE_COLUMNS[normalize_funcvep_model(predictor)]
    _scores(db, result, model, chunk_size, reload=True)
    return result


def annotate(
    db: duckdb.DuckDBPyConnection,
    frame: pd.DataFrame,
    predictor: str,
    *,
    include_funcvep: bool = True,
    allow_missing_frequency: bool = False,
    chunk_size: int = 1_000_000,
) -> pd.DataFrame:
    """Add evidence to normalized transcript rows without changing their cardinality."""
    result = frame.reset_index(drop=True)
    result["id"] = list(map(genomic_id, result.CHROM, result.POS, result.REF, result.ALT))
    model = FUNCVEP_SCORE_COLUMNS[normalize_funcvep_model(predictor)]
    if include_funcvep:
        _scores(db, result, model, chunk_size, reload=False)
    else:
        result["funcvep_score"] = None
        result["funcvep_model"] = model

    _join(db, result, "phylop", _PHYLOP, chunk_size)
    join_pangolin(db, result, chunk_size)
    try:
        _join(db, result, "gnomad", _GNOMAD, chunk_size)
    except duckdb.CatalogException as exc:
        # A broken view (e.g. missing dependency) must fail, even when
        # absence of the entire source was explicitly permitted.
        if any(name.lower() == "gnomad" for (name,) in db.execute("SHOW TABLES").fetchall()):
            raise
        if not allow_missing_frequency:
            raise FileNotFoundError(
                "gnomAD source is missing. Supply --gnomad-path or explicitly use --allow-missing-frequency."
            ) from exc
        LOG.warning("No gnomAD source supplied. Setting population frequencies to zero.")
        result["grpmax"], result["nhomalt"] = 0.0, 0
    else:
        result["grpmax"] = result["grpmax"].fillna(0.0)
        result["nhomalt"] = result["nhomalt"].fillna(0).astype(int)
    return result
