"""Cleaning and normalizing FASTA records.

Cleaning uppercases sequences and strips stray whitespace, drops (or keeps and
flags) records whose sequence is empty or contains invalid bases, and removes
exact duplicate sequences. It returns the cleaned records together with a
:class:`CleanReport` of exactly what changed, so nothing happens silently.
"""

from __future__ import annotations

from dataclasses import dataclass

from bioseq.constants import is_valid_sequence
from bioseq.fasta import Record


@dataclass
class CleanReport:
    """A summary of what cleaning changed."""

    input_count: int
    output_count: int
    normalized: int
    dropped_invalid: int
    removed_duplicates: int


def normalize_sequence(sequence: str) -> str:
    """Remove all whitespace and uppercase the sequence."""
    return "".join(sequence.split()).upper()


def is_clean(sequence: str) -> bool:
    """True if the sequence is non-empty and contains only valid bases."""
    return bool(sequence) and is_valid_sequence(sequence)


def clean_records(
    records: list[Record], drop_invalid: bool = True, dedupe: bool = True
) -> tuple[list[Record], CleanReport]:
    """Normalize records, optionally dropping invalid ones and deduplicating.

    Returns the cleaned records and a report. When ``drop_invalid`` is False,
    invalid records are kept (still normalized) rather than removed.
    """
    normalized = 0
    dropped_invalid = 0
    removed_duplicates = 0
    seen: set[str] = set()
    output: list[Record] = []

    for record in records:
        new_sequence = normalize_sequence(record.sequence)
        if new_sequence != record.sequence:
            normalized += 1

        if not is_clean(new_sequence):
            if drop_invalid:
                dropped_invalid += 1
                continue

        if dedupe and new_sequence in seen:
            removed_duplicates += 1
            continue
        seen.add(new_sequence)
        output.append(Record(record.id, record.description, new_sequence))

    report = CleanReport(
        input_count=len(records),
        output_count=len(output),
        normalized=normalized,
        dropped_invalid=dropped_invalid,
        removed_duplicates=removed_duplicates,
    )
    return output, report
