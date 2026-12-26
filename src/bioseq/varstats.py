"""Statistics over a set of variants.

Counts by variant type, the transition/transversion (Ti/Tv) ratio over SNPs, and
allele frequencies. A frequency is read from an ``af`` column when present, or
computed from ``ac``/``an`` (allele count over allele number); variants without
either are simply left out of the frequency statistics.
"""

from __future__ import annotations

from dataclasses import dataclass

from bioseq.variants import Variant, substitution_class, variant_type


def type_counts(variants: list[Variant]) -> dict[str, int]:
    """Count variants by type (snp, insertion, deletion, mnv)."""
    counts = {"snp": 0, "insertion": 0, "deletion": 0, "mnv": 0}
    for variant in variants:
        counts[variant_type(variant)] += 1
    return counts


def titv(variants: list[Variant]) -> tuple[int, int, float | None]:
    """Return (transitions, transversions, Ti/Tv ratio) over SNPs.

    The ratio is None when there are no transversions (division undefined).
    """
    transitions = 0
    transversions = 0
    for variant in variants:
        kind = substitution_class(variant)
        if kind == "transition":
            transitions += 1
        elif kind == "transversion":
            transversions += 1
    ratio = transitions / transversions if transversions else None
    return transitions, transversions, ratio


def allele_frequency(variant: Variant) -> float | None:
    """Allele frequency from an 'af' field, or 'ac'/'an'; None if unavailable."""
    info = variant.info
    if info.get("af"):
        try:
            return float(info["af"])
        except ValueError:
            return None
    if info.get("ac") and info.get("an"):
        try:
            ac = float(info["ac"])
            an = float(info["an"])
        except ValueError:
            return None
        return ac / an if an else None
    return None


@dataclass
class VariantSummary:
    """Aggregate statistics over a set of variants."""

    total: int
    type_counts: dict[str, int]
    transitions: int
    transversions: int
    titv_ratio: float | None
    variants_with_frequency: int
    mean_allele_frequency: float | None


def summarize_variants(variants: list[Variant]) -> VariantSummary:
    """Aggregate variant statistics."""
    transitions, transversions, ratio = titv(variants)
    frequencies = [
        frequency for variant in variants if (frequency := allele_frequency(variant)) is not None
    ]
    mean = sum(frequencies) / len(frequencies) if frequencies else None
    return VariantSummary(
        total=len(variants),
        type_counts=type_counts(variants),
        transitions=transitions,
        transversions=transversions,
        titv_ratio=ratio,
        variants_with_frequency=len(frequencies),
        mean_allele_frequency=mean,
    )
