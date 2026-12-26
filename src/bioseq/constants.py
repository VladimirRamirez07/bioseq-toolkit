"""Nucleotide alphabets and basic sequence operations.

The toolkit works with DNA sequences over the standard bases plus ``N`` for an
unknown base. These helpers are the foundation the parser and statistics build
on, so they validate their input and fail loudly on anything unexpected.
"""

from __future__ import annotations

#: The four standard DNA bases.
DNA_BASES = frozenset("ACGT")

#: Bases accepted in input sequences (standard bases plus the unknown base N).
VALID_BASES = frozenset("ACGTN")

#: Watson-Crick complement of each accepted base.
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}


def is_valid_sequence(sequence: str, bases: frozenset[str] = VALID_BASES) -> bool:
    """True if every character of the (case-insensitive) sequence is an accepted base."""
    return all(base in bases for base in sequence.upper())


def complement(sequence: str) -> str:
    """Return the complement of a DNA sequence (uppercased). Raises on invalid bases."""
    upper = sequence.upper()
    try:
        return "".join(COMPLEMENT[base] for base in upper)
    except KeyError as error:
        raise ValueError(f"invalid base in sequence: {error.args[0]!r}") from None


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return complement(sequence)[::-1]
