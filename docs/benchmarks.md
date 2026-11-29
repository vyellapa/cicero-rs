# Completed full-sample comparisons

These runs used the Python/Rust core frozen in `PROVENANCE.json`, CAP3/BLAT,
support threshold 2, clustering distance 10, no RNApeg evidence, a 512 MiB
stage cache and 1 GiB scratch tmpfs. Hybrid used a 300-read bundle threshold
and ten supporting split reads. Both native methods used **6 CPUs / 12 GiB**.
Times include genome-server startup and the full BAM-to-report workflow.

| Sample | Python/Rust CAP3 | Python/Rust hybrid | Hybrid wall-time reduction |
|---|---:|---:|---:|
| SJLGG033979_D1 | 1h 22m 58s | 1h 12m 33s | 12.6% |
| SJNBL034404_D1 | 55m 51s | 51m 34s | 7.7% |

These are separate single runs, not cache-controlled repeated benchmarks.
The original Perl baselines used different CPU limits: 2 CPUs / 6 GiB for
SJLGG033979_D1 (11h 28m 27s), and 8 CPUs / 12 GiB for SJNBL034404_D1
(5h 13m 18s). Those baseline times do not isolate the effect of the port.

| Sample | Original unique events | CAP3 exact matches | Hybrid exact matches | Hybrid-only |
|---|---:|---:|---:|---:|
| SJLGG033979_D1 | 242 | 242 | 240 | 1 LQ |
| SJNBL034404_D1 | 103 | 103 | 103 | 1 LQ |

All 38 and 11 unique HQ events respectively were retained by both native
methods. HQ scores and read support matched the original results.
SJLGG033979_D1 hybrid omitted two original LQ events, added one LQ event,
and changed the contig, frame/effect annotation and score of one retained
RT event (GACAT2–MTCL1). SJNBL034404_D1 hybrid added an LQ ANKRD28-to-unannotated
event with no support/frame/score changes to retained calls.

The SJLGG033979_D1 CAP3 final report is byte-identical to original Perl.
The SJNBL034404_D1 CAP3 final report differs only in the sample-name column
because the original BAM used the alias `sample`; all other fields and row
order match. Not every intermediate table is byte-identical.

The native regression suite passed 64 tests before repository packaging,
including actual CAP3/BLAT integration and hybrid routing/fallback tests.
The bundled upstream TCF3–PBX1 test BAM was also exercised with hybrid in
discovery and annotation. Regression checks use small included fixtures;
the two full BAMs and the reference bundle are external inputs.

Concordance measures agreement with CICERO, not sensitivity or specificity
against independent truth. Hybrid is experimental and the thresholds are
provisional. No broad weak-fusion sensitivity claim follows from these runs.

## Repository/container packaging checks (2026-11-29)

The shared image built successfully with all 19 non-FASTA reference resources.
All embedded resource checksums passed; the genome FASTA is absent. The image
passed all 64 regression tests. Full bundled TCF3–PBX1 workflows passed in both
CAP3 and hybrid modes, mounting only the external genome FASTA and sample inputs.
The hybrid positive check lowers its bundle threshold to 50 to exercise fermi-lite
in discovery and annotation; the production default remains 300. Both modes
recovered the HQ in-frame fusion. See `../VALIDATION.json` for details.
