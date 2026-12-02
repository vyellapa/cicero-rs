# CICERO-RS

A Python/Rust derivative of [St. Jude CICERO](https://github.com/stjude/CICERO).
Python orchestrates every primary analysis stage; Rust handles read processing,
transcript calculations and indexed lookups. CAP3 and BLAT remain external tools.
Legacy Perl utilities and explicit backend options remain for compatibility.

**This repository defaults to `cap3` for source-based use. One shared
Docker image supports both `--assembler cap3` and `--assembler hybrid`; its
default is CAP3.** Both repositories include the shared-image build recipe.

Hybrid uses CAP3 for small bundles and candidates with weak or unknown support.
Bundles with at least 300 reads and ten supporting split reads use tuned,
single-threaded fermi-lite. Empty fermi-lite output falls back to CAP3; failed
or malformed assembler output stops the stage. `--assembler cap3` uses CAP3
for every candidate in discovery and annotation.

## Workflow

This diagram describes the Python/Rust workflow in **CAP3 mode**. Discovery
and annotation both assemble read bundles; annotation can reassemble a candidate
before measuring its final read support.

```mermaid
flowchart TD
    Input["Inputs<br/>Coordinate-sorted BAM and BAI<br/>Reference resources and external genome FASTA"]
    Control["Python orchestration<br/>Shared CPU budget, caches and scratch"]
    Scan["Scan: Rust and rust-htslib<br/>Collect soft clips, coverage and gene counts"]
    Prepare["Prepare candidates: Python and Rust<br/>Cluster supported sites and create work chunks"]
    Discovery["Parallel discovery<br/>Rust read extraction and CAP3 assembly<br/>BLAT maps assembled contigs"]
    Merge["Merge discovery outputs<br/>Raw fusion and internal-event candidates"]
    Annotation["Parallel annotation<br/>Reuse cached reads and coverage; CAP3 reassembly<br/>BLAT quantifies read support"]
    Global["Merge annotation groups<br/>Sample-wide recurrence checks"]
    Frame["Parallel frame checking: Python and Rust<br/>Transcript and CDS maps; cached sequences<br/>Exact anchors first, BLAT for unresolved alignments"]
    Rank["Filter and rank: Python and Rust<br/>Indexed lookups and parallel scoring<br/>Global duplicate selection and stable ranking"]
    Output["final_fusions.txt<br/>Breakpoints, read support, frame, score and rating"]

    Input --> Control --> Scan --> Prepare --> Discovery
    Discovery --> Merge --> Annotation --> Global --> Frame --> Rank --> Output
```

CAP3 is used for every assembly in this mode. Rust performs read processing,
transcript calculations and indexed lookups; Python schedules workers and merges
results. CAP3 and BLAT run as external executables within the CPU budget.

## Build the shared image

Supply the downloaded CICERO reference root containing `Homo_sapiens/`:

```bash
python3 tools/build_image.py --reference-root /absolute/path/to/reference --tag cicero:local
docker run --rm cicero:local -h
```

The builder stages the reference bundle in a temporary build context and
excludes genome FASTA sequences beneath `FASTA/`. It includes every other
resource: the BLAT 2bit genome, gene/transcript annotations, fusion lists,
chromosome lengths, FASTA indexes and dictionaries. Resources are embedded at
`/opt/cicero/reference`; they are external build inputs and are not committed
to Git. `REFERENCE_MANIFEST.json` in the image records included files and SHA256
checksums, plus omitted FASTA paths and sizes. The current GRCh38 bundle includes
19 resources (about 846 MB) and omits the 3.14 GB genome FASTA.

Docker builds the locked Rust extension and the vendored fermi-lite source,
and inherits CAP3/BLAT dependencies from a pinned upstream image. No workspace
benchmark image or precompiled native library is needed. Builds target Linux/amd64.

## Run either mode

Supply a coordinate-sorted BAM and its `.bam.bai`. Mount **only the matching
genome FASTA** at the path below; its index is already embedded. Use a fresh
output directory for each run.

```bash
mkdir -p results-cap3
touch results-cap3/no_junctions.tab
docker run --rm --platform linux/amd64 --network none \
  --cpus 6 --memory 12g --tmpfs /scratch:rw,size=1g \
  -v "$PWD/inputs:/inputs:ro" \
  -v "/absolute/path/to/GRCh38_no_alt.fa:/opt/cicero/reference/Homo_sapiens/GRCh38_no_alt/FASTA/GRCh38_no_alt.fa:ro" \
  -v "$PWD/results-cap3:/results" \
  cicero:local --assembler cap3 \
  -b /inputs/sample.bam -o /results --threads 6 --temp-dir /scratch \
  --cache-bytes 536870912 -no-optimize -s 2 -t 1 -c 10 \
  -j /results/no_junctions.tab
```

For hybrid, use the **same image** with `--assembler hybrid`, and change the
host output directory to a fresh `results-hybrid` directory containing an empty
`no_junctions.tab`. No reference-resource mount or separate image is needed.
The common entrypoint supplies `-g GRCh38_no_alt -r /opt/cicero/reference` and
the native backend flags. Explicit options can override those defaults.

The empty junction file runs without RNApeg evidence, matching the benchmarks.
Supply actual RNApeg junction evidence when available. `-no-optimize -s 2`
keeps the two-read support setting; inherited optimize mode otherwise sets
support to three. `--threads` is the stage CPU budget; tmpfs counts against
container RAM. The cache setting limits evidence caches, not total memory.

The final report is `results-cap3/CICERO_DATADIR/sample/final_fusions.txt`.
Native discovery and postprocessing metrics record wall, user and system CPU
times. User/system seconds may exceed wall time across parallel workers.

## Validation

The shared image passes all 64 regression tests and the complete bundled
TCF3–PBX1 workflow in both modes with only an external FASTA mount.
See [packaging validation](VALIDATION.json) and [completed full-sample comparisons](docs/benchmarks.md) for timings,
resource limits, original-Perl concordance and known hybrid differences.
Hybrid thresholds remain provisional. No FusionCatcher shielding BEDs or
banned-pair exclusion lists were added; existing CICERO policies remain.
Homology/common-mapping annotations are optional and score-neutral.

```bash
docker run --rm --network none --entrypoint /bin/bash \
  -v "$PWD:/work:ro" -w /work \
  -e PYTHONPATH=/work/src/python:/opt/cicero/src/python \
  cicero:local -c "python3 -B -m unittest discover -s test -p 'test_*.py' -v"
```

Run the bundled upstream BAM in this repository's mode with:

```bash
bash test/run_test.sh /absolute/path/to/GRCh38_no_alt.fa cicero:local
```

CI builds `docker build --target runtime -t cicero-test .` to run the regression
suite without the reference bundle. The final bundled image is built using the
Python helper above. Small upstream/synthetic fixtures are included; full BAMs,
reference build inputs, generated outputs and compiled libraries stay out of Git.

For source installation, see [Python/Rust runtime details](docs/python-port.md)
and [Rust build instructions](docs/rust-scanner.md). Install CAP3, BLAT (`blat`,
`gfServer`, `gfClient`), samtools and GNU/Linux shell tools. Source-based hybrid
also needs `fml-asm`, built with `make -C vendor/fermi-lite` and added to `PATH`.

## Upstream and license

Upstream history, copyright notices and [LICENSE](LICENSE) are preserved.
CICERO uses its Modified Apache License for Academic Research Use Only;
vendored fermi-lite retains its MIT license. See [changes](CHANGES.md),
[provenance](PROVENANCE.json) and the [upstream README](docs/upstream-readme.md).

## Push

`main` contains a local commit. Add your new empty remote and push:

```bash
git remote add origin <YOUR_REPOSITORY_URL>
git push -u origin main
```
