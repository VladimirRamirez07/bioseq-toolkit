"""Command-line interface: stats, clean and report over FASTA/variant files.

    bioseq stats input.fasta
    bioseq stats variants.csv --format json --output stats.json
    bioseq clean input.fasta --output clean.fasta
    bioseq report input.fasta --format markdown --output report.md

The input kind (fasta or variants) is inferred from the file extension and can be
set explicitly with --type. Malformed input fails with a clear message and a
non-zero exit code.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence

from bioseq.clean import clean_records
from bioseq.fasta import FastaError, read_fasta, write_fasta
from bioseq.report import sequence_report, to_json, to_markdown, variant_report
from bioseq.variants import VariantError, read_variants

FASTA_EXTENSIONS = (".fasta", ".fa", ".fna")
VARIANT_EXTENSIONS = (".csv", ".tsv")


def _detect_kind(path: str, explicit: str | None) -> str:
    if explicit:
        return explicit
    lower = path.lower()
    if lower.endswith(FASTA_EXTENSIONS):
        return "fasta"
    if lower.endswith(VARIANT_EXTENSIONS):
        return "variants"
    raise ValueError(f"cannot infer type of {path!r}; pass --type fasta|variants")


def _resolve_delimiter(delimiter: str) -> str:
    return "\t" if delimiter == "\\t" else delimiter


def _build_report(path: str, kind: str, delimiter: str) -> dict:
    if kind == "fasta":
        return sequence_report(read_fasta(path))
    return variant_report(read_variants(path, delimiter=_resolve_delimiter(delimiter)))


def _text_summary(data: dict) -> str:
    s = data["summary"]
    if data["kind"] == "sequences":
        return (
            f"{s['count']} sequences, total length {s['total_length']}, "
            f"N50 {s['n50']}, GC {s['gc_content']}, total N {s['total_n']}\n"
        )
    return (
        f"{s['total']} variants ({s['type_counts']['snp']} SNPs), "
        f"Ti/Tv {s['titv_ratio']}, mean allele frequency {s['mean_allele_frequency']}\n"
    )


def _render(data: dict, fmt: str) -> str:
    if fmt == "json":
        return to_json(data)
    if fmt == "markdown":
        return to_markdown(data)
    return _text_summary(data)


def _write_or_print(content: str, output: str | None) -> None:
    if output:
        with open(output, "w", encoding="utf-8") as handle:
            handle.write(content)
        print(f"Wrote {output}")
    else:
        print(content, end="")


def _stats(args: argparse.Namespace) -> int:
    kind = _detect_kind(args.input, args.type)
    data = _build_report(args.input, kind, args.delimiter)
    _write_or_print(_render(data, args.format), args.output)
    return 0


def _report(args: argparse.Namespace) -> int:
    kind = _detect_kind(args.input, args.type)
    data = _build_report(args.input, kind, args.delimiter)
    content = to_json(data) if args.format == "json" else to_markdown(data)
    with open(args.output, "w", encoding="utf-8") as handle:
        handle.write(content)
    print(f"Wrote {args.format} report to {args.output}")
    return 0


def _clean(args: argparse.Namespace) -> int:
    records = read_fasta(args.input)
    cleaned, report = clean_records(
        records, drop_invalid=not args.keep_invalid, dedupe=not args.no_dedupe
    )
    write_fasta(cleaned, args.output)
    print(
        f"Cleaned {report.input_count} -> {report.output_count} records "
        f"(normalized {report.normalized}, dropped {report.dropped_invalid}, "
        f"removed {report.removed_duplicates} duplicates). Wrote {args.output}"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="bioseq", description="FASTA/variant toolkit.")
    sub = parser.add_subparsers(dest="command")

    common = {"type": (("--type",), {"choices": ["fasta", "variants"], "default": None})}

    s = sub.add_parser("stats", help="print statistics for a FASTA or variant file")
    s.add_argument("input")
    s.add_argument(*common["type"][0], **common["type"][1])
    s.add_argument("--format", choices=["text", "json", "markdown"], default="text")
    s.add_argument("--delimiter", default=",", help="CSV delimiter for variant files")
    s.add_argument("--output", default=None)

    r = sub.add_parser("report", help="write a JSON or Markdown report")
    r.add_argument("input")
    r.add_argument(*common["type"][0], **common["type"][1])
    r.add_argument("--format", choices=["json", "markdown"], default="markdown")
    r.add_argument("--delimiter", default=",")
    r.add_argument("--output", required=True)

    c = sub.add_parser("clean", help="normalize and clean a FASTA file")
    c.add_argument("input")
    c.add_argument("--output", required=True)
    c.add_argument(
        "--keep-invalid", action="store_true", help="keep invalid records instead of dropping"
    )
    c.add_argument("--no-dedupe", action="store_true", help="do not remove duplicate sequences")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        return 0
    handlers = {"stats": _stats, "report": _report, "clean": _clean}
    try:
        return handlers[args.command](args)
    except (FastaError, VariantError, ValueError) as error:
        print(f"error: {error}", flush=True)
        return 1
    except (FileNotFoundError, OSError) as error:
        print(f"error: {error}", flush=True)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
