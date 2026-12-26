import pytest

from bioseq.variants import Variant
from bioseq.varstats import (
    allele_frequency,
    summarize_variants,
    titv,
    type_counts,
)


def _snp(ref, alt, **info):
    return Variant("c", 1, ref, alt, info)


def test_type_counts() -> None:
    variants = [
        Variant("c", 1, "A", "G"),
        Variant("c", 2, "A", "ATG"),
        Variant("c", 3, "AT", "A"),
        Variant("c", 4, "AT", "GC"),
        Variant("c", 5, "C", "T"),
    ]
    counts = type_counts(variants)
    assert counts == {"snp": 2, "insertion": 1, "deletion": 1, "mnv": 1}


def test_titv() -> None:
    variants = [_snp("A", "G"), _snp("C", "T"), _snp("A", "C")]  # 2 Ti, 1 Tv
    transitions, transversions, ratio = titv(variants)
    assert transitions == 2
    assert transversions == 1
    assert ratio == pytest.approx(2.0)


def test_titv_no_transversions() -> None:
    _, transversions, ratio = titv([_snp("A", "G")])
    assert transversions == 0
    assert ratio is None


def test_allele_frequency_from_af() -> None:
    assert allele_frequency(_snp("A", "G", af="0.3")) == pytest.approx(0.3)


def test_allele_frequency_from_ac_an() -> None:
    assert allele_frequency(_snp("A", "G", ac="2", an="8")) == pytest.approx(0.25)


def test_allele_frequency_missing() -> None:
    assert allele_frequency(_snp("A", "G")) is None
    assert allele_frequency(_snp("A", "G", af="bad")) is None
    assert allele_frequency(_snp("A", "G", ac="2", an="0")) is None


def test_summarize_variants() -> None:
    variants = [
        _snp("A", "G", af="0.2"),
        _snp("C", "T", af="0.4"),
        _snp("A", "C"),
        Variant("c", 9, "AT", "A"),
    ]
    summary = summarize_variants(variants)
    assert summary.total == 4
    assert summary.type_counts["snp"] == 3
    assert summary.type_counts["deletion"] == 1
    assert summary.transitions == 2
    assert summary.transversions == 1
    assert summary.titv_ratio == pytest.approx(2.0)
    assert summary.variants_with_frequency == 2
    assert summary.mean_allele_frequency == pytest.approx(0.3)


def test_summarize_empty() -> None:
    summary = summarize_variants([])
    assert summary.total == 0
    assert summary.titv_ratio is None
    assert summary.mean_allele_frequency is None
