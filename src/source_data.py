"""Read the local USPTO grant and relation tables."""

from contextlib import closing

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from . import FIRST_GRANT_YEAR, LAST_GRANT_YEAR


RELATION_BATCH_ROWS = 1_000_000
MAX_DENSE_ID_RANGE = 32_000_000

SCHEMAS = {
    "patents": {
        "patent_id": ("patent_id",),
        "patent_type": ("patent_type",),
    },
    "dates": {
        "patent_id": ("patent_id",),
        "grant_date": ("patent_date", "grant_date", "issue_date"),
        "filing_date": ("filing_date", "application_date", "app_date"),
    },
    "inventors": {
        "patent_id": ("patent_id",),
        "inventor_id": ("inventor_id", "inventor_key"),
        "inventor_sequence": ("inventor_sequence", "inventor_seq", "sequence"),
    },
    "cpc": {
        "patent_id": ("patent_id",),
        "cpc_subclass": ("cpc_subclass", "cpc_subclass_id", "subclass_symbol",
                         "subclass", "subclass_id", "cpc_symbol", "cpc_group",
                         "cpc_group_id", "cpc_code"),
        "cpc_sequence": ("cpc_sequence", "cpc_seq", "sequence"),
    },
    "claims": {
        "patent_id": ("patent_id",),
        "num_claims": ("num_claims",),
    },
}

OPTIONAL = {"patent_type", "filing_date", "inventor_sequence", "cpc_sequence"}


def _selected_columns(available, path, schema):
    selected = {}
    for target, candidates in SCHEMAS[schema].items():
        name = next((candidate for candidate in candidates if candidate in available), None)
        if name is not None:
            selected[name] = target
        elif target not in OPTIONAL:
            raise ValueError(f"{path.name} is missing {target}; accepted names: {candidates}.")
    return selected


def _projected_frames(path, schema, batch_rows=None):
    if not path.is_file():
        raise FileNotFoundError(f"Missing USPTO input: {path}")
    if path.suffix.lower() == ".parquet":
        with pq.ParquetFile(path) as source:
            selected = _selected_columns(source.schema_arrow.names, path, schema)
            read_args = {"columns": list(selected), "use_threads": pa.cpu_count() > 1}
            if batch_rows is None or source.metadata.num_rows == 0:
                tables = (source.read(**read_args),)
            else:
                tables = source.iter_batches(batch_size=batch_rows, **read_args)
            for table in tables:
                yield table.to_pandas(types_mapper=pd.ArrowDtype, ignore_metadata=True,
                                      use_threads=False).rename(columns=selected)
        return

    if not path.name.lower().endswith((".tsv", ".tsv.zip", ".tsv.gz")):
        raise ValueError(f"Expected Parquet or a single TSV, TSV.ZIP, TSV.GZ: {path}")
    options = {"sep": "\t", "encoding": "utf-8-sig", "compression": "infer"}
    available = pd.read_csv(path, nrows=0, **options).columns
    selected = _selected_columns(available, path, schema)
    reader = pd.read_csv(path, usecols=list(selected), dtype="string[pyarrow]",
                         chunksize=batch_rows, **options)
    if batch_rows is None:
        yield reader.rename(columns=selected)
    else:
        with reader:
            for frame in reader:
                yield frame.rename(columns=selected)


def _read_projected(path, schema):
    with closing(_projected_frames(path, schema)) as frames:
        return next(frames)


def _integers(values, *, positive=False):
    minimum = 1 if positive else 0
    dtype = values.dtype
    if isinstance(dtype, pd.ArrowDtype) and pa.types.is_integer(dtype.pyarrow_dtype):
        arrow = values.array.__arrow_array__()
        bounds = pc.min_max(arrow).as_py()
        if bounds["min"] is None or (
            bounds["min"] >= minimum and bounds["max"] <= np.iinfo(np.int64).max
        ):
            return values.astype("int64[pyarrow]")

    number = pd.to_numeric(values, errors="coerce", dtype_backend="pyarrow")
    valid = number.notna() & number.ge(minimum)
    if pd.api.types.is_unsigned_integer_dtype(number.dtype):
        valid &= number.le(np.iinfo(np.int64).max)
    elif not pd.api.types.is_integer_dtype(number.dtype):
        valid &= number.lt(float(2**63)) & number.eq(np.floor(number))
    return number.where(valid).astype("int64[pyarrow]")


def _dates(values):
    """Return timezone-naive calendar dates, preserving the source's local day."""
    dtype = values.dtype
    if isinstance(dtype, pd.ArrowDtype):
        field_type = dtype.pyarrow_dtype
        if pa.types.is_timestamp(field_type) and field_type.tz is not None:
            native = pd.DatetimeTZDtype(unit=field_type.unit, tz=field_type.tz)
            values = values.astype(native)
        elif pa.types.is_timestamp(field_type) or pa.types.is_date(field_type):
            values = values.astype("datetime64[us]")

    if pd.api.types.is_integer_dtype(values.dtype):
        return pd.to_datetime(values.astype("string"), format="%Y%m%d", errors="coerce")
    if not pd.api.types.is_datetime64_any_dtype(values.dtype):
        text = values.astype("string")
        try:
            values = pd.to_datetime(text, format="mixed", errors="coerce")
        except ValueError:
            # Mixed text offsets cannot share a single timezone-aware dtype.
            calendar_days = {
                value: pd.to_datetime(value, format="mixed", errors="coerce").date()
                for value in text.dropna().unique()
            }
            values = pd.to_datetime(text.map(calendar_days), errors="coerce")
    if isinstance(values.dtype, pd.DatetimeTZDtype):
        values = values.dt.tz_localize(None)
    return values.dt.normalize()


def _utility_ids(path):
    parts = []
    for patents in _projected_frames(path, "patents", RELATION_BATCH_ROWS):
        ids = patents["patent_id"]
        if "patent_type" in patents:
            kinds = patents["patent_type"].astype("string[pyarrow]").str.strip().str.lower()
            keep = kinds.eq("utility").fillna(False)
            if not keep.all():
                ids = ids.loc[keep]
        parts.append(_integers(ids, positive=True))
    identifiers = pd.concat(parts, ignore_index=True)
    if identifiers.empty or identifiers.isna().any() or identifiers.duplicated().any():
        raise ValueError(f"Expected unique positive integer Utility patent IDs in {path}.")
    return identifiers


def load_patents(path, utility_path):
    """Return dated U.S. Utility grants inside the inclusive study interval."""
    utility = _utility_ids(utility_path)
    start = pd.Timestamp(FIRST_GRANT_YEAR, 1, 1)
    end = pd.Timestamp(LAST_GRANT_YEAR, 12, 31)
    matched_ids, parts = [], []
    for dates in _matched_relations(path, "dates", utility):
        matched_ids.append(dates["patent_id"])
        grant = _dates(dates["grant_date"])
        in_interval = grant.between(start, end)
        if not in_interval.all():
            dates = dates.loc[in_interval]
            grant = grant.loc[in_interval]
        grant_year = grant.dt.year.astype(np.int16)
        if "filing_date" in dates:
            filing = _dates(dates["filing_date"])
            filing_year = filing.dt.year
            filing_year = filing_year.where(filing.le(grant) & (grant_year - filing_year).le(50))
        else:
            filing_year = pd.Series(pd.NA, index=dates.index, dtype="Int16")
        parts.append(pd.DataFrame({
            "patent_id": dates["patent_id"],
            "grant_year": grant_year,
            "filing_year": filing_year.astype("Int16"),
            "is_focal": True,
        }))

    # Keep the duplicate check over all matching records, including out-of-period grants.
    if pd.concat(matched_ids, ignore_index=True).duplicated().any():
        raise ValueError(f"Expected one date record per Utility patent in {path}.")
    grants = pd.concat(parts, ignore_index=True)
    if not {FIRST_GRANT_YEAR, LAST_GRANT_YEAR}.issubset(set(grants["grant_year"].unique())):
        raise ValueError(f"Expected Utility grants in both {FIRST_GRANT_YEAR} and {LAST_GRANT_YEAR}: {path}")
    return grants


def load_inventors(path, patent_ids):
    parts = []
    for data in _matched_relations(path, "inventors", patent_ids):
        data["inventor_id"] = _integers(data["inventor_id"], positive=True)
        valid = data["inventor_id"].notna()
        if not valid.all():
            data = data.loc[valid]
        if "inventor_sequence" in data:
            data["inventor_sequence"] = _integers(data["inventor_sequence"])
        parts.append(data)
    return pd.concat(parts, ignore_index=True)


def iter_cpc(path, patent_ids):
    """Yield normalized CPC assignments without retaining earlier batches."""
    for data in _matched_relations(path, "cpc", patent_ids):
        data["cpc_subclass"] = _cpc_symbols(data["cpc_subclass"])
        valid = data["cpc_subclass"].notna()
        if not valid.all():
            data = data.loc[valid]
        if "cpc_sequence" in data:
            data["cpc_sequence"] = _integers(data["cpc_sequence"])
        yield data


def load_cpc(path, patent_ids):
    return pd.concat(iter_cpc(path, patent_ids), ignore_index=True)


def _cpc_symbols(values):
    # Normalizing the small dictionary avoids scanning the same text repeatedly.
    values = values.astype("string[pyarrow]")
    if values.empty:
        return values
    raw = values.array.__arrow_array__()
    codes = pc.dictionary_encode(raw.chunk(0) if raw.num_chunks == 1 else raw.combine_chunks())
    original = pd.Series(codes.dictionary, dtype="string[pyarrow]")
    labels = original.str.strip().str.upper().str.slice(0, 4)
    labels = labels.where(labels.str.fullmatch(r"[A-HY][0-9]{2}[A-Z]", na=False))
    if labels.equals(original):
        return values
    symbols = pc.take(labels.array.__arrow_array__(), codes.indices)
    return pd.Series(symbols, index=values.index, dtype="string[pyarrow]")


def _id_membership(patent_ids):
    values = patent_ids.to_numpy(dtype=np.int64)
    if len(values):
        lowest, highest = int(values.min()), int(values.max())
        span = highest - lowest + 1
        if span <= min(MAX_DENSE_ID_RANGE, 4 * len(values)):
            present = np.zeros(span, dtype=bool)
            present[values - lowest] = True
            if np.count_nonzero(present) == len(values):
                def contains(keys):
                    inside = (keys >= lowest) & (keys <= highest)
                    if inside.all():
                        return present[keys - lowest]
                    inside[inside] = present[keys[inside] - lowest]
                    return inside

                return contains
    index = pd.Index(values)
    return lambda keys: index.get_indexer(keys) >= 0


def _matched_relations(path, schema, patent_ids):
    contains = _id_membership(patent_ids)
    for data in _projected_frames(path, schema, RELATION_BATCH_ROWS):
        data["patent_id"] = _integers(data["patent_id"], positive=True)
        keys = data["patent_id"].to_numpy(dtype=np.int64, na_value=-1)
        matches = contains(keys)
        yield data if matches.all() else data.loc[matches]


def load_claims(path, patent_ids):
    data = _read_projected(path, "claims")
    data["patent_id"] = _integers(data["patent_id"], positive=True)
    data = data.loc[data["patent_id"].isin(patent_ids)].copy()
    if data["patent_id"].duplicated().any():
        raise ValueError(f"Expected one claim count per Utility patent in {path}.")
    data["num_claims"] = _integers(data["num_claims"])
    return data
