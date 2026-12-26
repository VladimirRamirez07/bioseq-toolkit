# bioseq-toolkit

A command-line toolkit, written from scratch in pure Python, to clean FASTA/CSV
files, compute sequence and variant statistics, and generate reproducible
reports. Built with a clean software development lifecycle: tested increments,
continuous integration and a documented roadmap.

The emphasis is on robust data handling: parsers that validate their input and
fail with clear errors on malformed files, deterministic statistics, and
reports that are byte-for-byte reproducible from the same input.

## Status

Phase 0 - Foundation. Tooling (pytest, ruff), project structure, the nucleotide
alphabet and basic sequence operations, and CI are in place. No third-party
runtime dependencies.

## Requirements

- Python 3.10 or newer (no runtime dependencies)

## Getting started

    pip install -e ".[dev]"
    python -m bioseq

Development tasks:

    pytest               # run the test suite
    ruff check .         # lint
    ruff format .        # format

## Roadmap

See `docs/ROADMAP.md`.

## License

MIT. See `LICENSE`.
