import pytest

from bioseq.fasta import FastaError, Record, format_fasta, parse_fasta, read_fasta, write_fasta


def test_parse_single_record() -> None:
    records = parse_fasta(">seq1 a description here\nACGT\n")
    assert len(records) == 1
    assert records[0].id == "seq1"
    assert records[0].description == "a description here"
    assert records[0].sequence == "ACGT"


def test_parse_multiline_sequence_is_concatenated() -> None:
    records = parse_fasta(">s\nACGT\nTTTT\nGG\n")
    assert records[0].sequence == "ACGTTTTTGG"


def test_parse_multiple_records_and_blank_lines() -> None:
    text = ">a\nAAAA\n\n>b desc\nCCCC\nGGGG\n"
    records = parse_fasta(text)
    assert [r.id for r in records] == ["a", "b"]
    assert records[1].sequence == "CCCCGGGG"


def test_header_without_description() -> None:
    records = parse_fasta(">only_id\nACGT\n")
    assert records[0].id == "only_id"
    assert records[0].description == ""
    assert records[0].header == "only_id"


def test_empty_input_returns_no_records() -> None:
    assert parse_fasta("") == []
    assert parse_fasta("\n\n") == []


def test_error_on_sequence_before_header() -> None:
    with pytest.raises(FastaError):
        parse_fasta("ACGT\n>s\nACGT\n")


def test_error_on_empty_header() -> None:
    with pytest.raises(FastaError):
        parse_fasta(">\nACGT\n")


def test_error_on_record_without_sequence() -> None:
    with pytest.raises(FastaError):
        parse_fasta(">a\n>b\nACGT\n")


def test_format_wraps_lines() -> None:
    record = Record("s", "", "ACGTACGTAC")
    out = format_fasta([record], line_width=4)
    assert out == ">s\nACGT\nACGT\nAC\n"


def test_round_trip() -> None:
    records = [Record("a", "first", "ACGTACGT"), Record("b", "", "TTTT")]
    reparsed = parse_fasta(format_fasta(records, line_width=3))
    assert reparsed == records


def test_file_io_round_trip(tmp_path) -> None:
    records = [Record("x", "d", "ACGTN"), Record("y", "", "GGGG")]
    path = tmp_path / "seqs.fasta"
    write_fasta(records, str(path))
    assert read_fasta(str(path)) == records


def test_parse_tolerates_utf8_bom() -> None:
    records = parse_fasta("\ufeff>s\nACGT\n")
    assert records[0].id == "s"
    assert records[0].sequence == "ACGT"
