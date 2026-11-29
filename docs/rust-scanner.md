# Rust scan kernel

CICERO now selects `--scan-backend rust`. Python manages gene models, worker
scheduling, clustering and output; a PyO3 extension using rust-htslib performs
BAM evidence extraction, clip-quality/MD validation, strand-specific span depth,
and batched gene counting. Discovery and postprocessing also default to the Python/Rust runtime in this repository.

```bash
Cicero.sh -b sample.bam -g GRCh38_no_alt -r /reference -o results \
  -j sample.junctions.tab.shifted.tab -n 8 --scan-backend rust
```

The Dockerfile builds the extension in a separate stage. See the README for
the shared image build helper and bundled reference resources. For a local
installation, first install a Rust toolchain, C compiler, libclang, pkg-config
and zlib development headers, then run:

```bash
python3 -m pip install -r src/python/requirements.txt
python3 -m pip install ./src/rust
```

The extension supports CPython 3.8 or newer and uses Rust 1.93 in the container
build. Its dependencies are pinned in `src/rust/Cargo.lock`; the Rust scan library
is rust-htslib 1.0.1. Install the extension into the interpreter used by `python3`.

To run the scan without the remaining workflow:

```bash
python3 src/scripts/scan_bam.py --backend rust --bam sample.bam \
  --genome-config configured.genome.txt --output fresh-scan-output \
  --read-length 126 --workers 8 --cluster 10
```

`--scan-backend pysam` and `--scan-backend perl` remain explicit alternatives in
the wrapper. The standalone scanner accepts `--backend pysam` for comparison.

Each worker owns a BAM reader and FASTA reader. Rust reuses its BAM record buffer,
rejects ordinary unclipped reads early, and returns aggregated evidence per shard
rather than crossing the Python boundary once per read. The existing bounded
process pool supplies parallelism, with no additional BAM decompression threads.
Scan windows are merged within their original logical intervals before clustering.

The implementation preserves CICERO's support thresholds, greedy clustering,
MD/padded-alignment behavior, missing-quality handling and historical alignment
ends. Span coverage includes introns, duplicates, secondary and QC-failed reads;
gene counting excludes duplicates and unmapped reads. The FusionCatcher shielding
BED files and banned gene-pair list are not used as new masks or exclusion rules.

The native regression suite compares the Rust CLI to the legacy Perl scanner
and to pysam on synthetic reads, both clip ends, indels, splicing, quality and
SAM flag cases, and window boundaries. Run it in the packaged runtime with:

```bash
python3 -B -m unittest discover -s test -p 'test_*scan.py' -v
```

Full-BAM performance and evidence comparisons are recorded separately under the
workspace's `benchmark_support` directory. Scan equivalence does not independently
establish whether a reported fusion is biologically true.
