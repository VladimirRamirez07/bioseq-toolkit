"""Statistics over DNA sequences.

Per-sequence measures (length, base composition, GC content, N count) and a
summary over a set of sequences (count, total/min/max/mean length, N50, overall
GC, total Ns). GC content is computed over the A/C/G/T bases only, so unknown
bases (N) do not distort it.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

from bioseq.fasta import Record


def base_counts(sequence: str) -> dict[str, int]:
    """Count A, C, G, T and N (case-insensitive); anything else goes to 'other'."""
    counts = {base: 0 for base in "ACGTN"}
    other = 0
    for char in sequence.upper():
        if char in counts:
            counts[char] += 1
        else:
            other += 1
    counts["other"] = other
    return counts


def gc_content(sequence: str) -> float:
    """Fraction of G and C among the A/C/G/T bases (0.0 if there are none)."""
    counts = base_counts(sequence)
    gc = counts["G"] + counts["C"]
    acgt = counts["A"] + counts["C"] + counts["G"] + counts["T"]
    return gc / acgt if acgt else 0.0


def n_count(sequence: str) -> int:
    """Number of unknown (N) bases."""
    return base_counts(sequence)["N"]


def n50(lengths: Iterable[int]) -> int:
    """N50: the length L such that sequences of length >= L cover half the total."""
    ordered = sorted((length for length in lengths if length > 0), reverse=True)
    if not ordered:
        return 0
    half = sum(ordered) / 2
    cumulative = 0
    for length in ordered:
        cumulative += length
        if cumulative >= half:
            return length
    return ordered[-1]


@dataclass
class SequenceStats:
    """Statistics for a single sequence."""

    id: str
    length: int
    gc_content: float
    n_count: int
    base_counts: dict[str, int]


@dataclass
class SummaryStats:
    """Aggregate statistics over a set of sequences."""

    count: int
    total_length: int
    min_length: int
    max_length: int
    mean_length: float
    n50: int
    gc_content: float
    total_n: int


def sequence_stats(record: Record) -> SequenceStats:
    """Compute per-sequence statistics for one record."""
    counts = base_counts(record.sequence)
    return SequenceStats(
        id=record.id,
        length=len(record.sequence),
        gc_content=gc_content(record.sequence),
        n_count=counts["N"],
        base_counts=counts,
    )


def summarize(records: list[Record]) -> SummaryStats:
    """Aggregate statistics over a set of records."""
    if not records:
        return SummaryStats(0, 0, 0, 0, 0.0, 0, 0.0, 0)

    lengths = [len(record.sequence) for record in records]
    total = sum(lengths)

    aggregate = {base: 0 for base in "ACGTN"}
    aggregate["other"] = 0
    for record in records:
        for base, value in base_counts(record.sequence).items():
            aggregate[base] += value

    gc = aggregate["G"] + aggregate["C"]
    acgt = aggregate["A"] + aggregate["C"] + aggregate["G"] + aggregate["T"]
    overall_gc = gc / acgt if acgt else 0.0

    return SummaryStats(
        count=len(records),
        total_length=total,
        min_length=min(lengths),
        max_length=max(lengths),
        mean_length=total / len(records),
        n50=n50(lengths),
        gc_content=overall_gc,
        total_n=aggregate["N"],
    )
