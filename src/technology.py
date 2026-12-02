"""Grant-time CPC pair novelty on calendar years preceding the focal grant year."""

from __future__ import annotations

import operator
from functools import lru_cache
from string import ascii_uppercase

import numpy as np
import pandas as pd


CPC_LABELS = pd.Index([
    f"{section}{number:02d}{letter}"
    for section in "ABCDEFGHY"
    for number in range(100)
    for letter in ascii_uppercase
])
CODE_SPACE = 1 << 16
ASSIGNMENT_BATCH_SIZE = 1_000_000
PAIR_BATCH_SIZE = 1_000_000
DENSE_PAIR_CAPACITY = 20_000_000
UNSEEN = np.iinfo(np.int16).min


def _update_primary(block, rows, focal_positions, codes, primary, best_sequence):
    """Take the minimum (sequence, subclass) among assignments seen so far."""
    focal = focal_positions >= 0
    if not focal.any():
        return
    targets = focal_positions[focal]
    subclasses = codes[focal]
    if "cpc_sequence" not in block:
        unmatched = np.isinf(best_sequence[targets])
        np.minimum.at(primary, targets[unmatched], subclasses[unmatched])
        return
    sequence = pd.to_numeric(
        block["cpc_sequence"].iloc[rows[focal]], errors="coerce",
    ).astype("Float64").to_numpy(dtype=float, copy=True, na_value=np.inf)
    sequence[~np.isfinite(sequence) | (sequence < 0)] = np.inf
    previous = best_sequence[targets]
    np.minimum.at(best_sequence, targets, sequence)
    minimum = sequence == best_sequence[targets]
    primary[targets[minimum & (sequence < previous)]] = len(CPC_LABELS)
    np.minimum.at(primary, targets[minimum], subclasses[minimum])


def _assignment_blocks(cpc):
    frames = (cpc,) if isinstance(cpc, pd.DataFrame) else cpc
    for frame in frames:
        for start in range(0, len(frame), ASSIGNMENT_BATCH_SIZE):
            yield frame.iloc[start:start + ASSIGNMENT_BATCH_SIZE]


def _partition_assignments(patent_ids, patent_year, cpc, first_year, last_year, focal_position, primary):
    """Store only compact patent positions and subclasses by grant year."""
    annual = [[] for _ in range(first_year, last_year + 1)]
    best_sequence = np.full(len(primary), np.inf)
    year_boundaries = np.arange(first_year, last_year + 2)
    seen_codes = np.zeros(len(CPC_LABELS), dtype=bool)

    for block in _assignment_blocks(cpc):
        patent_rows = patent_ids.get_indexer(block["patent_id"])
        year = patent_year[patent_rows]
        raw_codes, raw_labels = pd.factorize(block["cpc_subclass"])
        recode = np.full(len(raw_labels) + 1, -1, dtype=np.int16)
        recode[:-1] = CPC_LABELS.get_indexer(raw_labels)
        code = recode[raw_codes]
        rows = np.flatnonzero(
            (patent_rows >= 0) & (code >= 0) & (year >= first_year) & (year <= last_year)
        )
        if not len(rows):
            continue
        patent_rows = patent_rows[rows].astype(np.uint32)
        code = code[rows]
        seen_codes[code] = True
        _update_primary(block, rows, focal_position[patent_rows], code, primary, best_sequence)

        cohort = year[rows]
        repeated = (patent_rows[1:] == patent_rows[:-1]) & (code[1:] == code[:-1])
        if repeated.any():
            keep = np.r_[True, ~repeated]
            patent_rows, code, cohort = patent_rows[keep], code[keep], cohort[keep]
        if (cohort[1:] < cohort[:-1]).any():
            order = np.argsort(cohort, kind="stable")
            patent_rows, code, cohort = patent_rows[order], code[order], cohort[order]
        boundaries = np.searchsorted(cohort, year_boundaries)
        for index in np.flatnonzero(np.diff(boundaries)):
            part = slice(boundaries[index], boundaries[index + 1])
            annual[index].append((patent_rows[part].copy(), code[part].copy()))

    compact_codes = np.full(len(CPC_LABELS), -1, dtype=np.int32)
    compact_codes[seen_codes] = np.arange(seen_codes.sum(), dtype=np.int32)
    return annual, compact_codes, int(seen_codes.sum())


def _distinct_codes(parts, compact_codes):
    """Deduplicate one year's assignments and give the CPC span for each patent."""
    assignments = np.empty(sum(len(rows) for rows, _ in parts), dtype=np.uint64)
    start = 0
    for rows, codes in parts:
        stop = start + len(rows)
        packed = assignments[start:stop]
        # Only the active cohort needs the 64-bit key used for its exact sort.
        packed[:] = rows
        packed *= CODE_SPACE
        packed += codes.view(np.uint16)
        start = stop
    parts.clear()
    assignments.sort()
    unique = assignments[np.r_[True, assignments[1:] != assignments[:-1]]]
    patent_rows = (unique // CODE_SPACE).astype(np.int32)
    codes = compact_codes[(unique % CODE_SPACE).astype(np.int16)]
    starts = np.r_[0, np.flatnonzero(patent_rows[1:] != patent_rows[:-1]) + 1]
    return patent_rows[starts], starts, np.diff(starts, append=len(patent_rows)), codes


class _PairHistory:
    """Read frozen pair histories and mark each cohort for one end-of-year update."""

    def __init__(self, capacity):
        self.dense = capacity <= DENSE_PAIR_CAPACITY
        if self.dense:
            self.years = np.full(capacity, UNSEEN, dtype=np.int16)
            self.current = np.zeros(capacity, dtype=bool)
        else:
            self.keys = np.empty(0, dtype=np.int32)
            self.years = np.empty(0, dtype=np.int16)
            self.pending = []

    def latest(self, pairs):
        if self.dense:
            return self.years[pairs]
        previous = np.full(pairs.shape, UNSEEN, dtype=np.int16)
        if len(self.keys):
            indexes = np.minimum(np.searchsorted(self.keys, pairs), len(self.keys) - 1)
            present = self.keys[indexes] == pairs
            previous[present] = self.years[indexes[present]]
        return previous

    def mark(self, pairs):
        if self.dense:
            self.current[pairs] = True
        else:
            self.pending.append(np.unique(pairs))

    def end_year(self, year, keep_from):
        if self.dense:
            self.years[self.current] = year
            self.current.fill(False)
            return
        current = np.unique(np.concatenate(self.pending)) if self.pending else self.keys[:0]
        self.pending.clear()
        retained = self.years >= keep_from
        keys = self.keys[retained]
        history = np.union1d(keys, current)
        years = np.empty(len(history), dtype=np.int16)
        years[np.searchsorted(history, keys)] = self.years[retained]
        years[np.searchsorted(history, current)] = year
        self.keys, self.years = history, years


@lru_cache(maxsize=64)
def _small_pair_indices(width):
    return np.triu_indices(width, k=1)


def _pair_index_batches(width, limit):
    """Cap pair generation even when one patent alone exceeds the batch limit."""
    size = width * (width - 1) // 2
    if size <= limit:
        yield _small_pair_indices(width) if width <= 64 else np.triu_indices(width, k=1)
        return
    columns = np.arange(width, dtype=np.int64)
    offsets = columns * (columns - 1) // 2
    for start in range(0, size, limit):
        ranks = np.arange(start, min(size, start + limit), dtype=np.int64)
        right = np.searchsorted(offsets, ranks, side="right") - 1
        yield ranks - offsets[right], right


def _score_cohort(starts, counts, codes, output, pair_offsets, history, mature_windows,
                  new_pair_counts, year, max_source_codes, update_history):
    eligible = counts >= 2
    if max_source_codes is not None:
        eligible &= counts <= max_source_codes
    if not update_history:
        eligible &= output >= 0
    rows = np.flatnonzero(eligible)
    groups = rows[np.argsort(counts[rows], kind="stable")]
    widths = counts[groups]
    boundaries = np.r_[0, np.flatnonzero(widths[1:] != widths[:-1]) + 1, len(groups)]
    for start, end in zip(boundaries[:-1], boundaries[1:]):
        if start == end:
            continue
        width = int(widths[start])
        size = width * (width - 1) // 2
        row_batch = max(1, PAIR_BATCH_SIZE // size)
        for first in range(start, end, row_batch):
            batch = groups[first:min(end, first + row_batch)]
            focal = output[batch] >= 0
            targets = output[batch][focal]
            members = codes[starts[batch, None] + np.arange(width)]
            for window in mature_windows:
                new_pair_counts[window][targets] = 0
            for left, right in _pair_index_batches(width, max(1, PAIR_BATCH_SIZE // len(batch))):
                pairs = members[:, left] + pair_offsets[members[:, right]]
                if mature_windows and len(targets):
                    previous = history.latest(pairs if focal.all() else pairs[focal])
                    for window in mature_windows:
                        new_pair_counts[window][targets] += (previous < year - window).sum(axis=1, dtype=np.int32)
                if update_history:
                    history.mark(pairs)


def build_technology(patents, cpc, history_years, max_source_codes=40):
    """Measure new CPC-subclass pair share against the specified historical window."""
    history_years = operator.index(history_years)
    return build_technology_windows(patents, cpc, (history_years,), max_source_codes)[history_years]


def build_technology_windows(patents, cpc, windows, max_source_codes=40):
    """Measure novel CPC-pair share for each requested window in one grant-year pass.

    Each reference window is [grant_year-window, grant_year). The reference
    covers all supplied grants with CPC assignments, independent of focal
    inclusion. Same-year grants never enter one another's history. A complete
    window requires valid assignments in the focal and all reference years.
    CPC assignments may be a DataFrame or an iterator of normalized frames.

    A focal patent with no CPC code has a zero count and missing primary CPC.
    Pair outcomes require a complete history and at least two distinct valid
    subclasses. If specified, the cap excludes entire oversize patents from
    the pair history and leaves their outcome missing. Missing or invalid
    sequences rank last, and subclass order breaks ties.
    """
    windows = tuple(dict.fromkeys(operator.index(value) for value in windows))
    if not windows or min(windows) < 1:
        raise ValueError("windows must contain positive integers")
    if max_source_codes is not None:
        max_source_codes = operator.index(max_source_codes)
        if max_source_codes < 2:
            raise ValueError("max_source_codes must be at least 2 or None")

    patent_ids = pd.Index(patents["patent_id"])
    if not patent_ids.is_unique or patent_ids.hasnans:
        raise ValueError("patents must have nonmissing, unique patent_id values")
    patent_year = patents["grant_year"].to_numpy(dtype=np.int16, na_value=-1)
    eligible = patent_year > 0
    focal = patents["is_focal"].to_numpy(dtype=bool, na_value=False) & eligible
    focal_patents = np.flatnonzero(focal)
    focal_count = len(focal_patents)
    if focal_count == 0:
        raise ValueError("No focal patents have an observed grant year")

    focal_years = patent_year[focal_patents]
    first_year = max(int(patent_year[eligible].min()), int(focal_years.min()) - max(windows))
    last_year = int(focal_years.max())
    focal_position = np.full(len(patents), -1, dtype=np.int32)
    focal_position[focal_patents] = np.arange(focal_count, dtype=np.int32)
    primary = np.full(focal_count, len(CPC_LABELS), dtype=np.int16)
    annual, compact_codes, label_count = _partition_assignments(
        patent_ids, patent_year, cpc, first_year, last_year, focal_position, primary,
    )
    ordinal = np.arange(label_count, dtype=np.int32)
    pair_offsets = ordinal * (ordinal - 1) // 2
    history = _PairHistory(label_count * (label_count - 1) // 2)
    code_counts = np.zeros(focal_count, dtype=np.int16)
    new_pair_counts = {w: np.full(focal_count, -1, dtype=np.int32) for w in windows}
    calendar_complete = {w: np.zeros(last_year + 1, dtype=bool) for w in windows}
    latest_uncovered_year = first_year - 1

    for year, parts in enumerate(annual, start=first_year):
        if not parts:
            latest_uncovered_year = year
            continue
        mature_windows = [w for w in windows if latest_uncovered_year < year - w]
        for window in mature_windows:
            calendar_complete[window][year] = True

        unique_patents, starts, counts, codes = _distinct_codes(parts, compact_codes)
        output_positions = focal_position[unique_patents]
        is_focal = output_positions >= 0
        code_counts[output_positions[is_focal]] = counts[is_focal]

        update_history = year < last_year
        if update_history or mature_windows:
            _score_cohort(starts, counts, codes, output_positions, pair_offsets, history,
                          mature_windows, new_pair_counts, year, max_source_codes, update_history)
        if update_history:
            history.end_year(year, keep_from=year + 1 - max(windows))

    primary_labels = np.full(focal_count, None, dtype=object)
    has_primary = primary < len(CPC_LABELS)
    primary_labels[has_primary] = CPC_LABELS.take(primary[has_primary]).to_numpy()
    distinct_width = code_counts.astype(np.int32)
    pair_counts = distinct_width * (distinct_width - 1) // 2
    shared = pd.DataFrame({
        "patent_id": patent_ids.take(focal_patents),
        "primary_cpc": pd.array(primary_labels, dtype="string"),
        "cpc_count": code_counts,
        "cpc_pair_count": pair_counts,
    }, copy=False)
    results = {}
    for window, new_counts in new_pair_counts.items():
        defined = new_counts >= 0
        shares = np.full(focal_count, np.nan)
        np.divide(new_counts, pair_counts, out=shares, where=defined)
        any_new = pd.array(new_counts > 0, dtype="Int8")
        any_new[~defined] = pd.NA
        results[window] = shared.assign(
            technology_history_complete=calendar_complete[window][focal_years],
            new_cpc_pair_share=shares,
            any_new_cpc_pair=any_new,
        )
    return results
