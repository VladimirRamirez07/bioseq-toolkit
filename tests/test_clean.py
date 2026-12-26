from bioseq.clean import CleanReport, clean_records, is_clean, normalize_sequence
from bioseq.fasta import Record


def test_normalize_sequence() -> None:
    assert normalize_sequence("ac gt\n") == "ACGT"
    assert normalize_sequence("  AcGt  ") == "ACGT"


def test_is_clean() -> None:
    assert is_clean("ACGTN")
    assert not is_clean("")
    assert not is_clean("ACGTX")


def test_clean_uppercases_and_counts() -> None:
    records = [Record("a", "", "acgt"), Record("b", "", "ACGT TTTT")]
    cleaned, report = clean_records(records)
    assert cleaned[0].sequence == "ACGT"
    assert cleaned[1].sequence == "ACGTTTTT"
    assert report.normalized == 2


def test_drop_invalid() -> None:
    records = [Record("a", "", "ACGT"), Record("bad", "", "ACGTX"), Record("empty", "", "")]
    cleaned, report = clean_records(records, drop_invalid=True)
    assert [r.id for r in cleaned] == ["a"]
    assert report.dropped_invalid == 2


def test_keep_invalid_when_not_dropping() -> None:
    records = [Record("a", "", "ACGT"), Record("bad", "", "ACGTX")]
    cleaned, report = clean_records(records, drop_invalid=False)
    assert [r.id for r in cleaned] == ["a", "bad"]
    assert report.dropped_invalid == 0


def test_dedupe_identical_sequences() -> None:
    records = [Record("a", "", "ACGT"), Record("b", "", "acgt"), Record("c", "", "TTTT")]
    cleaned, report = clean_records(records)
    assert [r.id for r in cleaned] == ["a", "c"]
    assert report.removed_duplicates == 1


def test_report_counts() -> None:
    records = [
        Record("a", "", "acgt"),
        Record("b", "", "ACGT"),
        Record("bad", "", "ZZZ"),
    ]
    cleaned, report = clean_records(records)
    assert report == CleanReport(
        input_count=3,
        output_count=1,
        normalized=1,
        dropped_invalid=1,
        removed_duplicates=1,
    )
