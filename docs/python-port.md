# Python/Rust runtime migration

Python orchestrates the scan and the new postprocessing stages. Rust handles BAM
read processing, transcript coordinate/translation calculations and interval or
breakpoint indexes. CAP3 and BLAT remain external native executables. The main
workflow has Python/Rust backends for every analysis stage. Legacy Perl backends
and standalone utilities remain available; cleanup of the complete package is
unfinished.

## Selecting the runtime

This repository selects Rust scanning, Python discovery and Python/Rust
postprocessing by default. The assembler default is `cap3` in both the
wrapper and standalone Python stages. See the [README](../README.md) for a
complete Docker invocation and [benchmarks](benchmarks.md) for completed
full-sample comparisons. Explicit backend flags retain compatibility modes.

`--threads` is the total CPU budget for each sequential stage. Annotation and
assembly reserve one slot for the shared BLAT genome server. Annotation groups
nearby candidates, processes groups independently, and merges results in input
order before sample-wide selection. Frame workers share prepared transcript
resources and cached sequence alignments; ranking merges parallel scoring
results before encounter-ordered duplicate selection and stable sorting.

## Discovery and assembly

`--discovery-backend python` selects the Python controller and Rust extraction,
coverage and interval kernels. CAP3 still builds contigs, and BLAT maps them.
The controller preserves known-breakpoint exceptions, the existing expression
and intergenic-depth rules, and the original minimum-support settings. Workers
reuse loaded gene models, BAM readers and byte-limited evidence caches across
chunks, then merge raw events with the legacy version-sort/tie-break keys.

For prepared coverage and gene-count outputs, discovery can run independently:

```bash
python3 src/scripts/discover.py \
  --bam sample.bam --output results/CICERO_DATADIR/sample --sample sample \
  --gene-info results/CICERO_DATADIR/sample/sample.gene_info.txt \
  --read-length 126 --genome-config genome.config.txt \
  --app-config configs/app/cicero.config.txt --threads 8 --temp-dir /scratch
```

The configured gfServer must already be running for standalone discovery.
`--prepare-only` writes the selected sites/chunks without assembling them.
`--seed-files sample.1.SC sample.2.SC` reuses prepared chunks and does not require
`--gene-info`. Output guards require a fresh location or explicit `--force`.
`discovery.metrics.json` records preparation, assembly and internal-merge wall,
user and system CPU times, plus per-chunk evidence hashes and tool/cache counters.

Rust scanning writes coverage in a deterministic coordinate order. The same
selected sites can therefore be partitioned into different chunks from an old
Perl run, whose coverage used hash iteration order. Combined raw events are
sorted before downstream selection. Within contig mapping, the order that can
change duplicate selection reproduces the frozen Perl 5.10 hash protocol in Rust.

## Cache and scratch settings

`--cache-bytes 536870912` supplies a 512 MiB total worker-cache budget per Python
stage. This is a cache budget, not a limit on total process or container memory.
Frame transcript and protein-alignment caches also persist on disk alongside
the outputs. Transcript-cache identity includes reference resources; alignment
identity includes sequences, parameters and the BLAT executable fingerprint.

`--temp-dir /scratch` puts candidate FASTAs, CAP3 sidecars and temporary frame
cache databases under that directory. Successful temporary work is removed;
failed annotation work is copied to the output directory for inspection.
The same option also routes legacy discovery/annotation temporary work there.
For Docker, a dedicated tmpfs mount is an option, for example
`--tmpfs /scratch:rw,size=2g`, together with the CICERO option
`--temp-dir /scratch`. Its memory use contributes to the container limit.
Temporary CAP3 files are adjacent to its input FASTA, so setting only `TMPDIR`
for the CAP3 process is insufficient.

`--limit-transcript-cache` and `--cache-whole-chrom` configure the legacy Perl
frame checker. They do not configure the Python/Rust byte-based cache.

## Running saved discovery outputs

The standalone controller accepts a directory containing `unfiltered.fusion.txt`,
`unfiltered.internal.txt`, coverage files and the sample gene-count table:

```bash
python3 src/scripts/postprocess.py \
  --bam sample.bam --data-dir results/CICERO_DATADIR/sample \
  --sample sample --read-length 126 \
  --genome-config genome.config.txt --app-config configs/app/cicero.config.txt \
  --threads 8 --temp-dir /scratch
```

The genome configuration must point to the reference resources and an already
running gfServer. `Cicero.sh` manages that server for a complete workflow.
`--from-stage` and `--through-stage` accept `annotation`, `frame` and `ranking`.
The controller writes `postprocess.metrics.json`, recording wall, user and system
CPU times separately by stage, plus cgroup CPU deltas when available. Aggregate
CPU seconds can exceed wall seconds when workers run concurrently. Genome-server
initialization is separate from these stage times.

## Compatibility checks

All 64 regression tests pass, including real hybrid-assembler routing/fallback
checks and actual-tool discovery/annotation with
one/four workers, the real multi-contig ordering regression and the NCF1B
alternate-alignment anchor regression. The bundled
complete native workflow matches all six raw/annotated/frame/ranked tables and
traps show no Perl or GNU parallel invocation.

The scan matches saved Perl coverage and gene-count evidence on the real BAM.
The parallel frame engine matches all fields and row order for 2,803 saved
candidates. Ranking matches both complete saved Perl reports (104 and 87 calls),
with one or eight workers. Full annotation quantification has passed an actual
CAP3/BLAT integration test and the complete saved support-two real-BAM run:
2780 fusion rows, 23 internal rows, all 2803 frame rows and all 104 ranked calls
match Perl exactly, including order. That eight-CPU postprocessing invocation
took 41m39s, plus 3m31s BLAT startup, on the local benchmark setup. This excludes
scan and discovery/assembly. Full support-three postprocessing and broader
samples remain to be measured. These checks cover the regular CICERO
workflow rather than every standalone legacy debugging or alignment mode.

No FusionCatcher shielding BED files or banned gene-pair lists are added as scan
masks or exclusion rules. Existing CICERO policies are preserved.
Homology/common-mapping fields remain optional, score-neutral annotations.

## Experimental hybrid assembly

The assembler default in this repository is `cap3`. Hybrid applies to Python discovery and
annotation; BLAT read-to-contig support counting, frame checks and ranking remain
the same. Example:

```bash
Cicero.sh --threads 2 --discovery-backend python --postprocess-backend python \
  --assembler hybrid --fermi-min-reads 300 --fermi-min-support 10 \
  -b sample.bam -g GRCh38_no_alt -r /reference -o /results
```

Bundles below 300 FASTA records, candidates below ten supporting split reads,
and candidates with unknown support retain CAP3. Larger supported bundles use
single-threaded `fml-asm -l 25 -c 2,2 -O -e -1`. Empty fermi-lite output falls
back to CAP3. Process failures and malformed assembler output stop the stage.
Install fermi-lite before selecting this mode; the shared Docker image includes it. Both repositories vendor the pinned
source for the common image build.

Discovery supplies selected soft-clip counts; annotation uses the smaller known
positive support count at its candidate endpoints. These rules select an
assembler, and do not discard candidates or raise the scan's support threshold.
Single-threaded assembler jobs run within the stage worker budget.

Hybrid decisions are recorded next to scratch FASTAs as `.assembly.json` files;
successful scratch is normally removed. Persistent discovery/annotation group
metrics retain CAP3/fermi invocation and empty-output fallback counts. The
postprocessing configuration records the assembly policy. Fermi-lite provides
no ACE membership: this interface returns `None` for membership, and both Python
stages use contigs directly; annotation measures support by BLAT read alignment.

For standalone Python stage commands, set `CICERO_ASSEMBLER=hybrid`,
`CICERO_FERMI_MIN_READS=300` and `CICERO_FERMI_MIN_SUPPORT=10`. Full-sample hybrid
accuracy and runtime are still experimental. Passing one known fusion does not
establish sensitivity across weak fusions or complex bundles.
