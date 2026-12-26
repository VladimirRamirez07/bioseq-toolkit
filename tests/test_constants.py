import pytest

from bioseq.constants import (
    DNA_BASES,
    VALID_BASES,
    complement,
    is_valid_sequence,
    reverse_complement,
)


def test_alphabets() -> None:
    assert DNA_BASES == set("ACGT")
    assert "N" in VALID_BASES and "N" not in DNA_BASES


def test_is_valid_sequence() -> None:
    assert is_valid_sequence("acgtN")
    assert is_valid_sequence("ACGT", bases=DNA_BASES)
    assert not is_valid_sequence("ACGTX")
    assert not is_valid_sequence("ACGTN", bases=DNA_BASES)


def test_complement_and_reverse_complement() -> None:
    assert complement("ACGT") == "TGCA"
    assert complement("acgtn") == "TGCAN"
    assert reverse_complement("ACGT") == "ACGT"
    assert reverse_complement("AAAC") == "GTTT"


def test_complement_rejects_invalid_base() -> None:
    with pytest.raises(ValueError):
        complement("ACGTX")
