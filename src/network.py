"""Build rolling inventor 1-skeletons and observed 2-simplices from grant teams."""

from __future__ import annotations

from math import comb
from numbers import Integral

import numpy as np
import pandas as pd


FACE_BATCH_SIZE = 1_000_000
MAX_DENSE_INVENTOR_RANGE = 25_000_000
WIDE_TRIPLE = np.dtype([("pair", np.uint64), ("last", np.uint32)])


def _edge_key(first, second, bits):
    return (first.astype(np.uint64) << bits) | second.astype(np.uint64)


def _triple_key(first, second, third, bits):
    pair = _edge_key(first, second, bits)
    if 3 * bits <= 64:
        return (pair << bits) | third.astype(np.uint64)
    keys = np.empty(np.broadcast_shapes(pair.shape, third.shape), dtype=WIDE_TRIPLE)
    keys["pair"] = pair
    keys["last"] = third
    return keys


def _inventor_teams(patents, inventors):
    """Sort patent–inventor relations once while retaining the first listed sequence."""
    matched = inventors["inventor_id"].notna() & inventors["patent_id"].isin(patents.index)
    matched = matched.to_numpy(dtype=bool)
    if not matched.any():
        raise ValueError("No observed inventor IDs match the input grants.")
    patent_ids = inventors["patent_id"].to_numpy(dtype=np.int64, na_value=0)
    inventor_ids = inventors["inventor_id"].to_numpy(dtype=np.int64, na_value=0)
    selected = None
    if not matched.all():
        selected = np.flatnonzero(matched)
        patent_ids, inventor_ids = patent_ids[selected], inventor_ids[selected]
    order = np.lexsort((inventor_ids, patent_ids))
    patent_ids, inventor_ids = patent_ids[order], inventor_ids[order]
    source_rows = order if selected is None else selected[order]
    starts_patent = np.r_[True, patent_ids[1:] != patent_ids[:-1]]
    retain = starts_patent | np.r_[True, inventor_ids[1:] != inventor_ids[:-1]]
    sequences = inventors.get("inventor_sequence")
    if sequences is not None and not retain.all():
        # Only duplicate relations need a sequence comparison during sorting.
        repeated = ~retain | np.r_[~retain[1:], False]
        repeated_rows = source_rows[repeated]
        keys = ["patent_id", "inventor_id", "inventor_sequence"]
        duplicates = pd.DataFrame({
            "patent_id": patent_ids[repeated],
            "inventor_id": inventor_ids[repeated],
            "inventor_sequence": sequences.iloc[repeated_rows].array,
            "source_row": repeated_rows,
        })
        best = duplicates.sort_values(keys, na_position="last").drop_duplicates(keys[:2])
        source_rows[repeated & retain] = best["source_row"].to_numpy(dtype=np.int64)
    boundaries = np.flatnonzero(starts_patent[retain])
    teams = patents.loc[patent_ids[starts_patent]]
    ids = inventor_ids[retain]
    return ids, source_rows[retain], boundaries, np.diff(boundaries, append=len(ids)), teams


def _target_keys(focal_teams):
    """Assign dense ranks to people, edges and triples requested by focal patents."""
    people, member_codes = np.unique(focal_teams, return_inverse=True)
    bits = int(len(people)).bit_length()
    if bits > 32:
        raise ValueError("The number of distinct focal inventors exceeds the supported integer key range.")
    member_codes = member_codes.reshape(focal_teams.shape).astype(np.uint32) + 1
    first, second, third = member_codes.T
    edge_keys = np.column_stack(
        [_edge_key(first, second, bits), _edge_key(first, third, bits), _edge_key(second, third, bits)]
    )
    edges, edge_codes = np.unique(edge_keys.ravel(), return_inverse=True)
    edge_codes = edge_codes.reshape(-1, 3)
    triple_prefix = np.zeros(len(edges), dtype=bool)
    triple_prefix[edge_codes[:, 0]] = True
    triples, triple_codes = np.unique(_triple_key(first, second, third, bits), return_inverse=True)
    return people, edges, triples, triple_prefix, member_codes - 1, edge_codes, triple_codes, bits


def _project_sources(ids, people, boundaries):
    """Keep only requested inventor vertices while preserving full source team sizes."""
    first, last = int(ids.min()), int(ids.max())
    span = last - first + 1
    codes = np.zeros(len(ids), dtype=np.uint32)
    if span <= min(MAX_DENSE_INVENTOR_RANGE, 6 * len(people)):
        lookup = np.zeros(span, dtype=np.uint32)
        lookup[people - first] = np.arange(1, len(people) + 1, dtype=np.uint32)
        for start in range(0, len(ids), FACE_BATCH_SIZE):
            part = slice(start, start + FACE_BATCH_SIZE)
            codes[part] = lookup[ids[part] - first]
    else:
        for start in range(0, len(ids), FACE_BATCH_SIZE):
            part = slice(start, start + FACE_BATCH_SIZE)
            positions = np.searchsorted(people, ids[part])
            matching = (positions < len(people)) & (people[positions.clip(max=len(people) - 1)] == ids[part])
            batch = codes[part]
            batch[matching] = positions[matching].astype(np.uint32) + 1
    known = codes != 0
    sizes = np.add.reduceat(known, boundaries, dtype=np.int32)
    starts = np.cumsum(sizes, dtype=np.int64) - sizes
    return codes[known], starts, sizes


def _matched_positions(target, keys):
    positions = np.searchsorted(target, keys)
    np.minimum(positions, len(target) - 1, out=positions)
    return positions, target[positions] == keys


def _count_faces(members, starts, size, edges, triples, prefix, bits, edge_counts, triple_counts):
    """Probe target pairs once and expand triples only from matching prefixes."""
    left, right = np.triu_indices(size, k=1)
    rows_per_batch = max(1, FACE_BATCH_SIZE // max(len(left), comb(size, 3)))
    for start in range(0, len(starts), rows_per_batch):
        offsets = starts[start : start + rows_per_batch, None]
        first = members[offsets + left]
        second = members[offsets + right]
        pair_keys = _edge_key(first, second, bits)
        position, match = _matched_positions(edges, pair_keys)
        np.add.at(edge_counts, position[match], 1)
        if size < 3:
            continue
        rows, columns = np.nonzero(match & prefix[position] & (right < size - 1))
        middle = right[columns]
        for at in np.unique(middle):
            chosen = middle == at
            row, column = rows[chosen], columns[chosen]
            last = members[offsets[row] + np.arange(at + 1, size)]
            keys = _triple_key(first[row, column, None], second[row, column, None], last, bits)
            triple_pos, triple_match = _matched_positions(triples, keys)
            np.add.at(triple_counts, triple_pos[triple_match], 1)


def _annual_index(source, original_size, members, starts, sizes, people, edges, triples, prefix, bits, caps):
    """Count annual events, keeping each team-cap increment separate."""
    people_counts = np.zeros(len(people), dtype=np.uint32)
    has_targets = source[sizes[source] > 0]
    counts = [
        (np.zeros(len(edges), dtype=np.uint32), np.zeros(len(triples), dtype=np.uint32))
        for _ in caps
    ]
    for size in np.unique(sizes[has_targets]):
        groups = has_targets[sizes[has_targets] == size]
        # Count all grants for inventor experience, including grants with larger teams.
        group_starts = starts[groups]
        rows_per_batch = max(1, FACE_BATCH_SIZE // size)
        vertex_offsets = np.arange(size)
        for start in range(0, len(groups), rows_per_batch):
            offsets = group_starts[start : start + rows_per_batch]
            codes = members[offsets[:, None] + vertex_offsets]
            np.add.at(people_counts, codes.ravel() - 1, 1)
        if size < 2:
            continue
        cap_levels = np.searchsorted(caps, original_size[groups])
        for level, (edge_counts, triple_counts) in enumerate(counts):
            cap_starts = group_starts[cap_levels == level]
            if len(cap_starts):
                _count_faces(members, cap_starts, size, edges, triples, prefix, bits,
                             edge_counts, triple_counts)
    return people_counts, counts


def _allocate_metrics(windows, count):
    return {
        f"{name}_w{window}": np.full(count, fill, dtype=dtype)
        for window in windows
        for name, dtype, fill in (
            ("all_pairs", np.bool_, False),
            ("open_triangle", np.bool_, False),
            ("history_complete", np.bool_, False),
            ("triple_count", np.int64, 0),
            ("pair_min", np.int64, 0),
            ("pair_mid", np.int64, 0),
            ("pair_max", np.int64, 0),
            ("recency_min", np.float32, np.nan),
            ("recency_mid", np.float32, np.nan),
            ("recency_max", np.float32, np.nan),
            ("experience_mean", np.float64, np.nan),
            ("experience_min", np.int64, 0),
        )
    }


def _score_year(metrics, focal, year, windows, annual, member_codes, pair_codes, triple_codes, cap_level):
    member_index, edge_index, triple_index = member_codes[focal], pair_codes[focal], triple_codes[focal]
    experience = np.zeros(member_index.shape, dtype=np.int64)
    pair_strength = np.zeros(edge_index.shape, dtype=np.int64)
    pair_age = np.zeros(edge_index.shape, dtype=np.int32)
    triple_strength = np.zeros(len(focal), dtype=np.int64)
    years_observed = 0
    for age in range(1, max(windows) + 1):
        previous = annual.get(year - age)
        if previous is not None:
            years_observed += 1
            people_counts, face_counts = previous
            experience += people_counts[member_index]
            edge_counts, triple_counts = face_counts[0]
            counts = edge_counts[edge_index]
            triples = triple_counts[triple_index]
            for edge_delta, triple_delta in face_counts[1 : cap_level + 1]:
                counts += edge_delta[edge_index]
                triples += triple_delta[triple_index]
            pair_age[(pair_age == 0) & (counts > 0)] = age
            pair_strength += counts
            triple_strength += triples
        if age not in windows:
            continue
        pair_order = np.sort(pair_strength, axis=1)
        all_pairs = pair_order[:, 0] > 0
        recency = np.sort(pair_age, axis=1).astype(np.float32)
        recency[~all_pairs] = np.nan
        if np.any((triple_strength > 0) & ~all_pairs):
            raise RuntimeError("A historical triple is missing one of its historical pair faces.")
        values = {
            "all_pairs": all_pairs,
            "open_triangle": all_pairs & (triple_strength == 0),
            "history_complete": years_observed == age,
            "triple_count": triple_strength,
            "pair_min": pair_order[:, 0],
            "pair_mid": pair_order[:, 1],
            "pair_max": pair_order[:, 2],
            "recency_min": recency[:, 0],
            "recency_mid": recency[:, 1],
            "recency_max": recency[:, 2],
            "experience_mean": experience.mean(axis=1),
            "experience_min": experience.min(axis=1),
        }
        for name, value in values.items():
            metrics[f"{name}_w{age}"][focal] = value


def _check_settings(windows, max_source_team, focal_clock):
    windows = tuple(sorted(set(windows)))
    if not windows or any(not isinstance(w, Integral) or isinstance(w, bool) or w < 1 for w in windows):
        raise ValueError("windows must contain positive integer years.")
    if not isinstance(max_source_team, Integral) or max_source_team < 3:
        raise ValueError("max_source_team must be an integer of at least 3.")
    if focal_clock not in {"grant_year", "filing_year"}:
        raise ValueError("focal_clock must be 'grant_year' or 'filing_year'.")
    return windows


def _build_variants(patents, inventors, variants):
    patent_fields = ["patent_id", "grant_year", "is_focal"]
    if any(clock == "filing_year" for _, clock, _, _ in variants):
        patent_fields.append("filing_year")
    metadata = patents.loc[patents["grant_year"].notna(), patent_fields]
    metadata = metadata.set_index("patent_id", verify_integrity=True)
    if metadata.index.hasnans:
        raise ValueError("Patent identifiers cannot be missing.")
    ids, source_rows, boundaries, original_size, teams = _inventor_teams(metadata, inventors)
    focus = np.flatnonzero(teams["is_focal"].fillna(False).to_numpy(dtype=bool) & (original_size == 3))
    if not len(focus):
        raise ValueError("No focal grant has three distinct inventor IDs.")
    member_rows = boundaries[focus, None] + np.arange(3)
    focal_teams = ids[member_rows]
    people, edges, triples, prefix, member_codes, edge_codes, triple_codes, bits = _target_keys(focal_teams)
    members, starts, sizes = _project_sources(ids, people, boundaries)

    first_inventor = pd.arrays.IntegerArray(np.zeros(len(focus), dtype=np.int64),
                                           np.ones(len(focus), dtype=bool))
    if "inventor_sequence" in inventors:
        sequence = pd.to_numeric(
            inventors["inventor_sequence"].iloc[source_rows[member_rows.ravel()]], errors="coerce"
        ).to_numpy(dtype=np.float64, na_value=np.nan, copy=True).reshape(member_rows.shape)
        sequence[~np.isfinite(sequence) | (sequence < 0)] = np.inf
        first = sequence.argmin(axis=1)
        known = np.isfinite(sequence.min(axis=1))
        first_inventor[known] = focal_teams[np.flatnonzero(known), first[known]]
    focal_metadata = teams.iloc[focus]
    patent_ids = focal_metadata.index.to_numpy(dtype=np.int64)
    keys = {"patent_id": patent_ids, "first_inventor": first_inventor, "team_key": triple_codes + 1}
    clocks = {}
    metrics = {}
    for name, field, windows, cap in variants:
        if name == "prefiling":
            potential = focal_metadata["grant_year"].gt(0) & focal_metadata[field].notna()
            if not potential.any():
                continue
        clock = focal_metadata[field].to_numpy(dtype=np.int32, na_value=-1)
        eligible = clock > 0
        if not eligible.any():
            raise ValueError(f"No focal three-inventor grant has a usable {field}.")
        clocks[name] = clock, eligible, windows, cap
        metrics[name] = _allocate_metrics(windows, len(clock))
    del ids, source_rows, boundaries, focus, member_rows, focal_teams, focal_metadata

    source_year = teams["grant_year"].to_numpy(dtype=np.int32)
    source_order = np.argsort(source_year, kind="stable")
    sorted_year = source_year[source_order]
    breaks = np.r_[0, np.flatnonzero(sorted_year[1:] != sorted_year[:-1]) + 1]
    years = sorted_year[breaks]
    source_by_year = dict(zip(years, np.split(source_order, breaks[1:])))
    caps = tuple(sorted({cap for _, _, _, cap in clocks.values()}))
    annual = {}
    first_year = min(int(clock[eligible].min()) - max(windows)
                     for clock, eligible, windows, _ in clocks.values())
    last_year = max(int(clock.max()) for clock, _, _, _ in clocks.values())
    max_window = max(max(windows) for _, _, windows, _ in clocks.values())
    for year in range(first_year, last_year + 1):
        for name, (clock, _, windows, cap) in clocks.items():
            focal = np.flatnonzero(clock == year)
            if len(focal) and year > 0:
                _score_year(metrics[name], focal, year, windows, annual, member_codes, edge_codes,
                            triple_codes, caps.index(cap))
        annual.pop(year - max_window, None)
        if year == last_year:
            break
        source = source_by_year.get(year)
        if source is not None:
            annual[year] = _annual_index(source, original_size, members, starts, sizes, people,
                                         edges, triples, prefix, bits, caps)

    result = {}
    for name, (_, eligible, _, _) in clocks.items():
        columns = keys | metrics[name]
        if not eligible.all():
            columns = {key: values[eligible] for key, values in columns.items()}
        elif result:
            columns = {key: values.copy() for key, values in keys.items()} | metrics[name]
        result[name] = pd.DataFrame(columns, copy=False)
    return result


def build_network(patents, inventors, windows, max_source_team=15, focal_clock="grant_year"):
    """Return rolling historical network features for each focal three-inventor grant.

    Source patents contribute each distinct pair and triple face once. A triple
    from a team of four or more is a historical face when the source team is at
    or below the cap. The source cap is applied before dropping vertices outside
    focal teams. Inventor prior grant counts include teams of every size.

    Windows include complete calendar years on the source grant clock, through
    the year before the focal clock. For each pair, age is focal clock year
    minus its most recent grant year in the window. Pair strengths and ages are
    sorted separately. All three age columns are missing when any pair is
    unobserved. A history flag is true when each required year contains at
    least one grant with an observed inventor. Counts in windows marked
    incomplete summarize only the years represented in the supplied tables.

    Patent and inventor identifiers must be integer-valued. Output team keys are
    ranks of distinct inventor triples in this focal set. First inventor is the
    confirmed inventor at the lowest observed sequence, with ID breaking ties.
    Rows without a valid focal clock are omitted.
    """
    windows = _check_settings(windows, max_source_team, focal_clock)
    return _build_variants(patents, inventors, [("network", focal_clock, windows, max_source_team)])["network"]


def build_network_variants(patents, inventors, windows, max_source_team=15, larger_team_cap=None):
    """Share one source history across the main, prefiling, and larger-cap specifications."""
    windows = _check_settings(windows, max_source_team, "grant_year")
    variants = [("main", "grant_year", windows, max_source_team)]
    if "filing_year" in patents:
        variants.append(("prefiling", "filing_year", (5,), max_source_team))
    if larger_team_cap is not None:
        _check_settings((5,), larger_team_cap, "grant_year")
        if larger_team_cap <= max_source_team:
            raise ValueError("The sensitivity cap must be greater than the main cap.")
        variants.append(("larger_team_cap", "grant_year", (5,), larger_team_cap))
    return _build_variants(patents, inventors, variants)
