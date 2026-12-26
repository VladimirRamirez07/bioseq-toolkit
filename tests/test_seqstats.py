import pytest

from bioseq.fasta import Record
from bioseq.seqstats import (
    base_counts,
    gc_content,
    n50,
    n_count,
    sequence_stats,
    summarize,
)


def test_base_counts() -> None:
    counts = base_counts("AACGTNx")
    assert counts["A"] == 2
    assert counts["C"] == 1
    assert counts["G"] == 1
    assert counts["T"] == 1
    assert counts["N"] == 1
    assert counts["other"] == 1


def test_gc_content() -> None:
    assert gc_content("GGCC") == pytest.approx(1.0)
    assert gc_content("ATAT") == pytest.approx(0.0)
    assert gc_content("ACGT") == pytest.approx(0.5)
    assert gc_content("") == 0.0
    # N is excluded from the denominator
    assert gc_content("GCN") == pytest.approx(1.0)


def test_n_count() -> None:
    assert n_count("ACGTNNN") == 3
    assert n_count("ACGT") == 0


def test_n50() -> None:
    # lengths 6,5,4,3,2 -> total 20, half 10; cumulative 6,11 >= 10 -> 5
    assert n50([2, 3, 4, 5, 6]) == 5
    assert n50([]) == 0
    assert n50([0, 0]) == 0
    assert n50([10]) == 10


def test_sequence_stats() -> None:
    stats = sequence_stats(Record("s", "", "ACGTN"))
    assert stats.id == "s"
    assert stats.length == 5
    assert stats.n_count == 1
    assert stats.gc_content == pytest.approx(0.5)


def test_summarize() -> None:
    records = [
        Record("a", "", "ACGT"),  # len 4, gc 2
        Record("b", "", "GGGGCCCC"),  # len 8, gc 8
        Record("c", "", "ATN"),  # len 3, gc 0, n 1
    ]
    summary = summarize(records)
    assert summary.count == 3
    assert summary.total_length == 15
    assert summary.min_length == 3
    assert summary.max_length == 8
    assert summary.mean_length == pytest.approx(5.0)
    assert summary.total_n == 1
    # overall gc: (2+8+0) gc over (4+8+2) acgt = 10/14
    assert summary.gc_content == pytest.approx(10 / 14)


def test_summarize_empty() -> None:
    summary = summarize([])
    assert summary.count == 0
    assert summary.n50 == 0
    assert summary.gc_content == 0.0
