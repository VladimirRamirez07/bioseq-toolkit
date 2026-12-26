import json

from bioseq.fasta import Record
from bioseq.report import (
    sequence_report,
    to_json,
    to_markdown,
    variant_report,
)
from bioseq.variants import Variant


def _records():
    return [Record("a", "", "ACGT"), Record("b", "", "GGGGCCCC"), Record("c", "", "ATN")]


def _variants():
    return [
        Variant("c", 1, "A", "G", {"af": "0.2"}),
        Variant("c", 2, "A", "C"),
        Variant("c", 3, "AT", "A"),
    ]


def test_sequence_report_structure() -> None:
    data = sequence_report(_records())
    assert data["kind"] == "sequences"
    assert data["summary"]["count"] == 3
    assert len(data["sequences"]) == 3
    assert data["sequences"][0]["id"] == "a"


def test_variant_report_structure() -> None:
    data = variant_report(_variants())
    assert data["kind"] == "variants"
    assert data["summary"]["total"] == 3
    assert data["summary"]["type_counts"]["snp"] == 2


def test_to_json_is_valid_and_reproducible() -> None:
    data = sequence_report(_records())
    first = to_json(data)
    second = to_json(sequence_report(_records()))
    assert first == second  # deterministic, no timestamps
    parsed = json.loads(first)
    assert parsed["summary"]["count"] == 3


def test_markdown_sequences() -> None:
    md = to_markdown(sequence_report(_records()))
    assert md.startswith("# Sequence report")
    assert "| Sequences | 3 |" in md
    assert "| a | 4 |" in md.replace("  ", " ") or "| a |" in md


def test_markdown_variants() -> None:
    md = to_markdown(variant_report(_variants()))
    assert "# Variant report" in md
    assert "Ti/Tv ratio" in md
    assert "| SNP | 2 |" in md


def test_markdown_unknown_kind() -> None:
    import pytest

    with pytest.raises(ValueError):
        to_markdown({"kind": "nope"})
