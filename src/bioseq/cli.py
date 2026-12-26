"""Command-line interface (expanded in later phases)."""

from __future__ import annotations

from collections.abc import Sequence


def main(argv: Sequence[str] | None = None) -> int:
    print(
        "bioseq-toolkit ready. Use the stats, clean and report commands (coming in later phases)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
