# Pysam scan alternative

Run the existing workflow with `--scan-backend pysam -n 8`. The selected default
is the [Rust scan kernel](rust-scanner.md). Install `src/python/requirements.txt` in the Python 3
environment used by the wrapper. The updated Dockerfile includes these packages.

```bash
Cicero.sh -b sample.bam -g GRCh38_no_alt -r /reference -o results \
  -j sample.junctions.tab.shifted.tab -n 8 --scan-backend pysam
```

The backend replaces BAM preprocessing only. It writes the existing `.cover`
and `.gene_info.txt` schemas; assembly, mapping, annotation, and ranking continue
through the existing pipeline. A read-only, coordinate-sorted indexed BAM and
matching indexed FASTA are required. Standalone validation is also available:

```bash
python3 src/scripts/scan_bam.py --backend pysam --bam sample.bam \
  --genome-config configured.genome.txt --output fresh-scan-output \
  --read-length 126 --workers 8 --cluster 10
```

The standalone output directory must not contain existing scan results. Genome
configuration paths must already be resolved, as in the wrapper-generated
configuration files. `--region chr1:1-1000000 --no-genes` supports region-level
validation. `--window` controls read-ownership shard size (default 5 Mb), not
clustering boundaries.

## Performance changes

* Ordinary reads are rejected using native end-clip accessors before CIGAR tuple
  expansion. Each candidate's alignment validation runs once and is shared by
  both clipped ends. Complete all-match MD strings with compatible CIGARs use
  an equivalent fast path; spliced/mismatching cases keep the legacy validation
  calculation.
* Large legacy scan intervals are divided into smaller read-ownership windows.
  Raw evidence is combined across all windows in each original interval before
  clustering. Reads spanning windows are assigned exactly once; no fixed overlap
  margin limits long splice alignments.
* Retained cluster positions share batched indexed coverage queries. Positive and
  negative strand depth are calculated using alignment-span endpoints. The
  implementation avoids one BAM query per retained site.
* Gene counting uses batches of genomic intervals. A single BAM query plus sorted
  alignment start/end arrays provides counts for a batch. Gene-count batches run
  in the same bounded worker pool as scan windows, avoiding a single long final
  gene-counting job.
* Every worker opens its own BAM/FASTA handles and uses one decompression thread.
  `-n` bounds the worker process count; it does not create N-by-N threads.

The legacy scan already removes clusters with fewer than two supporting reads
before its coverage pass. This port keeps that policy. It does not import new
region/pseudogene/gene-pair exclusions or change the adaptive assembly cutoff.

## Compatibility

Coverage is the number of alignment spans overlapping a position, including
spliced reference skips and the legacy treatment of duplicates/secondary/QC-fail
reads. It is not pysam's default pileup or base coverage. Gene counting separately
excludes duplicate and unmapped records, matching CICERO. Missing BAM qualities retain the legacy interpretation of the 255 sentinel.
Legacy 1-based positions,
soft-clip quality threshold arithmetic, greedy cluster centers/ties, short
splice-anchor correction, and MD/padded-alignment quirks are preserved. The old
samtools treatment of `=`/`X` in alignment ends is preserved as well.

Cover rows are written in deterministic strand/position order; compare row sets
with the Perl output, which uses hash iteration order. Gene-count row order and
cutoff formatting follow the existing gene model. Existing excluded chromosomes
and intervals are used, and candidate discovery still uses the whole reference
for later BLAT mapping.

Gene-group definitions and legacy mRNA lengths are now parsed by the Python
`cicero.models.GeneModel` implementation. No Perl adapter is called during the
scan/count stage. The remaining CICERO stages still require Perl dependencies.

## Verification

The scanner regression tests require pysam and the existing CICERO Perl runtime:

```bash
python3 -B -m unittest discover -s test -p 'test_pysam_scan.py' -v
```

Tests compare the actual Perl and Python outputs on synthetic BAMs containing
spliced reads, mismatch/MD cases, indels, quality and SAM flag cases, and window
boundaries. They also compare batched gene counts and reject missing BAM indexes.
Real-BAM validation compares each complete `.cover` row set and every gene-count
row against a frozen Perl baseline. This is an equivalence/performance test, not
an independent validation of fusion truth.
