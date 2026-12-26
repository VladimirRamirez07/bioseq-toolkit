import json

from bioseq.cli import build_parser, main

FASTA = ">a desc\nACGT\n>b\nGGGGCCCC\n>c\nATN\n"
VARIANTS = "chrom,pos,ref,alt,af\nchr1,1,A,G,0.2\nchr1,2,A,C,0.4\nchr1,3,AT,A,0.1\n"


def _fasta(tmp_path):
    path = tmp_path / "seqs.fasta"
    path.write_text(FASTA, encoding="utf-8")
    return str(path)


def _variants(tmp_path):
    path = tmp_path / "vars.csv"
    path.write_text(VARIANTS, encoding="utf-8")
    return str(path)


def test_stats_fasta_text(tmp_path, capsys) -> None:
    assert main(["stats", _fasta(tmp_path)]) == 0
    assert "3 sequences" in capsys.readouterr().out


def test_stats_variants_text(tmp_path, capsys) -> None:
    assert main(["stats", _variants(tmp_path)]) == 0
    assert "variants" in capsys.readouterr().out


def test_stats_json_to_file(tmp_path) -> None:
    out = tmp_path / "stats.json"
    assert main(["stats", _fasta(tmp_path), "--format", "json", "--output", str(out)]) == 0
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["summary"]["count"] == 3


def test_report_markdown(tmp_path) -> None:
    out = tmp_path / "report.md"
    assert main(["report", _fasta(tmp_path), "--output", str(out)]) == 0
    assert out.read_text(encoding="utf-8").startswith("# Sequence report")


def test_clean(tmp_path) -> None:
    src = tmp_path / "in.fasta"
    src.write_text(">a\nacgt\n>b\nACGT\n>bad\nZZZ\n", encoding="utf-8")
    out = tmp_path / "clean.fasta"
    assert main(["clean", str(src), "--output", str(out)]) == 0
    text = out.read_text(encoding="utf-8")
    assert "ACGT" in text and "ZZZ" not in text


def test_type_inference_override(tmp_path, capsys) -> None:
    path = tmp_path / "data.txt"
    path.write_text(FASTA, encoding="utf-8")
    assert main(["stats", str(path), "--type", "fasta"]) == 0
    assert "sequences" in capsys.readouterr().out


def test_malformed_input_returns_error(tmp_path, capsys) -> None:
    bad = tmp_path / "bad.fasta"
    bad.write_text("ACGT\n", encoding="utf-8")  # sequence before header
    assert main(["stats", str(bad)]) == 1
    assert "error:" in capsys.readouterr().out


def test_no_command_prints_help(capsys) -> None:
    assert main([]) == 0
    assert "bioseq" in capsys.readouterr().out


def test_parser_subcommands() -> None:
    parser = build_parser()
    assert parser.parse_args(["stats", "x.fasta"]).command == "stats"
    assert parser.parse_args(["clean", "x.fasta", "--output", "o.fasta"]).command == "clean"
