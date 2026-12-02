# Changes from upstream

Modified on 2026-11-29 from upstream commit
`239e71e15bd7ef7203279f7bac295256520271f0`.

- Python orchestrates all primary stages; Rust handles read processing,
  transcript calculations, interval indexes and compatibility ordering.
- Parallel discovery, annotation, frame checking and ranking share a stage CPU
  budget, bounded caches and isolated candidate scratch directories.
- Source-based discovery and annotation default to `cap3`.
- A shared Docker image supports both assemblers and defaults to CAP3.
  It builds the locked Rust extension and pinned vendored fermi-lite, and
  inherits CAP3/BLAT dependencies from a pinned upstream image.
- The image embeds all reference resources except genome FASTA sequences;
  the FASTA is an external read-only mount. A helper stages a sanitized named
  build context and records resource checksums in REFERENCE_MANIFEST.json.
- Optional homology and common-mapping annotations remain score-neutral.
- Regression fixtures, build/test CI and full-sample comparison notes are added.
- Inherited external deployment workflows are replaced with build/test CI.

Legacy Perl utilities are retained. Upstream license and notices are unchanged.

The CAP3-default repository was renamed `cicero-rs` on 2026-12-01.
