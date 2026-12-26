"""Reading and classifying genetic variants from a CSV table.

A variant row has at least ``chrom``, ``pos``, ``ref`` and ``alt`` columns; any
other columns (such as allele counts or frequencies) are kept in ``info`` for
later statistics. The parser validates each row and raises :class:`VariantError`
with a row number on bad data. Variants are classified as SNP, insertion,
deletion or MNV, and SNPs further as transitions or transversions.
"""

from __future__ import annotations

import csv
import io
from dataclasses import dataclass, field

from bioseq.constants import is_valid_sequence

REQUIRED_COLUMNS = ("chrom", "pos", "ref", "alt")

#: The two transition substitutions (purine<->purine, pyrimidine<->pyrimidine).
TRANSITIONS = (frozenset("AG"), frozenset("CT"))


class VariantError(ValueError):
    """Raised when a variant table is malformed."""


@dataclass
class Variant:
    """A single variant call."""

    chrom: str
    pos: int
    ref: str
    alt: str
    info: dict[str, str] = field(default_factory=dict)


def parse_variants(text: str, delimiter: str = ",") -> list[Variant]:
    """Parse a CSV variant table, validating each row."""
    if text.startswith("\ufeff"):
        text = text[1:]
    reader = csv.DictReader(io.StringIO(text), delimiter=delimiter)
    if reader.fieldnames is None:
        return []

    normalized = {name.lower().strip(): name for name in reader.fieldnames}
    missing = [column for column in REQUIRED_COLUMNS if column not in normalized]
    if missing:
        raise VariantError(f"missing required columns: {', '.join(missing)}")

    variants: list[Variant] = []
    for row_number, row in enumerate(reader, start=2):
        chrom = (row[normalized["chrom"]] or "").strip()
        pos_raw = (row[normalized["pos"]] or "").strip()
        ref = (row[normalized["ref"]] or "").strip().upper()
        alt = (row[normalized["alt"]] or "").strip().upper()

        if not chrom:
            raise VariantError(f"row {row_number}: empty chrom")
        try:
            pos = int(pos_raw)
        except ValueError:
            raise VariantError(
                f"row {row_number}: position {pos_raw!r} is not an integer"
            ) from None
        if pos <= 0:
            raise VariantError(f"row {row_number}: position must be positive, got {pos}")
        if not ref or not is_valid_sequence(ref):
            raise VariantError(f"row {row_number}: invalid ref allele {ref!r}")
        if not alt or not is_valid_sequence(alt):
            raise VariantError(f"row {row_number}: invalid alt allele {alt!r}")

        info = {
            name.lower().strip(): (row[name] or "").strip()
            for name in reader.fieldnames
            if name.lower().strip() not in REQUIRED_COLUMNS
        }
        variants.append(Variant(chrom=chrom, pos=pos, ref=ref, alt=alt, info=info))

    return variants


def read_variants(path: str, delimiter: str = ",") -> list[Variant]:
    """Read and parse a variant table from a CSV file (tolerates a UTF-8 BOM)."""
    with open(path, encoding="utf-8-sig") as handle:
        return parse_variants(handle.read(), delimiter=delimiter)


def variant_type(variant: Variant) -> str:
    """Classify a variant as 'snp', 'insertion', 'deletion' or 'mnv'."""
    ref_len, alt_len = len(variant.ref), len(variant.alt)
    if ref_len == 1 and alt_len == 1:
        return "snp"
    if alt_len > ref_len:
        return "insertion"
    if ref_len > alt_len:
        return "deletion"
    return "mnv"


def substitution_class(variant: Variant) -> str | None:
    """For a SNP, return 'transition' or 'transversion'; otherwise None."""
    if variant_type(variant) != "snp":
        return None
    ref, alt = variant.ref, variant.alt
    if ref == alt:
        return None
    return "transition" if frozenset((ref, alt)) in TRANSITIONS else "transversion"
