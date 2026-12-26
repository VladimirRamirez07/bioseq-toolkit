"""Reading and writing FASTA files.

A FASTA record is a header line beginning with ``>`` (an id, then an optional
description) followed by one or more sequence lines. The parser concatenates
multi-line sequences, ignores blank lines, and raises :class:`FastaError` with a
line number on malformed input instead of silently producing garbage.
"""

from __future__ import annotations

from dataclasses import dataclass


class FastaError(ValueError):
    """Raised when FASTA input is malformed."""


@dataclass
class Record:
    """A single FASTA record."""

    id: str
    description: str
    sequence: str

    @property
    def header(self) -> str:
        """The full header line text (without the leading ``>``)."""
        return f"{self.id} {self.description}".strip()


def parse_fasta(text: str) -> list[Record]:
    """Parse FASTA text into records, raising FastaError on malformed input."""
    if text.startswith("\ufeff"):
        text = text[1:]
    records: list[Record] = []
    current_id: str | None = None
    current_description = ""
    sequence_parts: list[str] = []
    header_line = 0

    def flush() -> None:
        nonlocal current_id
        if current_id is None:
            return
        sequence = "".join(sequence_parts)
        if not sequence:
            raise FastaError(f"line {header_line}: record {current_id!r} has no sequence")
        records.append(Record(current_id, current_description, sequence))

    for line_no, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            if not header:
                raise FastaError(f"line {line_no}: empty header")
            parts = header.split(None, 1)
            current_id = parts[0]
            current_description = parts[1] if len(parts) > 1 else ""
            sequence_parts = []
            header_line = line_no
        else:
            if current_id is None:
                raise FastaError(f"line {line_no}: sequence data before any header")
            sequence_parts.append(line)

    flush()
    return records


def format_fasta(records: list[Record], line_width: int = 60) -> str:
    """Render records as FASTA text, wrapping sequence lines at ``line_width``."""
    if line_width < 1:
        raise ValueError("line_width must be at least 1")
    lines: list[str] = []
    for record in records:
        lines.append(f">{record.header}")
        sequence = record.sequence
        for start in range(0, len(sequence), line_width):
            lines.append(sequence[start : start + line_width])
    return "\n".join(lines) + "\n" if lines else ""


def read_fasta(path: str) -> list[Record]:
    """Read and parse a FASTA file (tolerates a UTF-8 BOM)."""
    with open(path, encoding="utf-8-sig") as handle:
        return parse_fasta(handle.read())


def write_fasta(records: list[Record], path: str, line_width: int = 60) -> None:
    """Write records to a FASTA file."""
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(format_fasta(records, line_width=line_width))
