# Roadmap

The toolkit is built in small, verifiable phases. Each phase ends with passing
tests and a commit; feature phases are developed on their own branch and merged
through a pull request. There are no third-party runtime dependencies.

- [x] Phase 0 - Foundation: tooling (pytest, ruff), project layout, nucleotide
      alphabet and sequence operations, and CI.
- [ ] Phase 1 - FASTA parsing: read and write FASTA records (id, description,
      sequence), handling multi-line sequences and malformed input with clear errors.
- [ ] Phase 2 - Sequence statistics: length, base composition, GC content, N
      count, and N50 over a set of sequences.
- [ ] Phase 3 - Variant data: parse and validate a simple variant table (CSV),
      classifying SNPs and indels and transitions vs transversions.
- [ ] Phase 4 - Variant statistics: counts by type, transition/transversion
      ratio, and allele frequencies.
- [ ] Phase 5 - Cleaning: normalize and validate FASTA input, drop or flag bad
      records, and report what changed.
- [ ] Phase 6 - Reports: reproducible Markdown and JSON reports from the statistics.
- [x] Phase 7 - Polish: CLI (stats / clean / report), documentation and examples.
