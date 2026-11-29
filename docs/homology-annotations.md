# Optional homology annotations

These annotations do not change scores, ratings, ordering, deduplication, or
exclusion rules. Without inputs the ranked output format is unchanged. With
inputs six columns are appended to `final_fusions.txt` and its standard copies.

## Inputs

All files are tab-delimited, with optional headers as shown, and optional blank
lines or `#` comments. Use one gene identifier per field.

* Pair relationships: `geneA`, `geneB`, `relationship`. Allowed relationships are
  `paralog` and `parent_pseudogene`. Pair order is ignored. Multiple relationships
  may describe one pair. This is a curated reference, not inferred from counts.
* Common-mapping counts: `geneA`, `geneB`, `count` (nonnegative integer).
  Headerless three-column FusionCatcher common-mapping files can be imported.
  These must describe this sample, not another sample or a reference cohort.
  Missing pairs are `NA`, not zero: thresholded FusionCatcher lists cannot prove
  zero common mappings. Explicit zero counts are preserved. Conflicting duplicate
  counts are rejected; identical/reversed entries are counted once.
* Optional ID map: `gene_id`, `gene_symbol`. Map Ensembl IDs or aliases in evidence
  files to the symbols in CICERO. Exact mappings only; versions are not stripped.
  Identifiers, annotation release, and genome build must agree across inputs.

Example pair file:

```text
geneA	geneB	relationship
GENE1	GENE2	paralog
GENE3	GENE4	parent_pseudogene
```

## Run

```bash
perl src/scripts/rank_SVs.pl -i annotated.all.txt.frame.tab \
  -genome GRCh38_no_alt -l 150 -o final_fusions.homology.txt \
  --homology-pairs pairs.tsv --common-mapping-counts sample.counts.tsv \
  --homology-gene-map ensembl_to_symbols.tsv
```

For the standard `Cicero.sh` / `cicero_filter.sh` workflow, export
`CICERO_HOMOLOGY_PAIRS`, `CICERO_COMMON_MAPPING_COUNTS`, and optionally
`CICERO_HOMOLOGY_GENE_MAP` with the paths. Reference pair/map paths may instead
be configured using `HOMOLOGY_PAIRS` and `HOMOLOGY_GENE_MAP` in the genome
configuration. Command-line paths override configuration. Counts are deliberately
not a genome configuration setting. Container runs need these files mounted and
these environment variables passed into the container.

## Build counts without FusionCatcher

```bash
python3 src/scripts/build_common_mapping_evidence.py \
  --read-gene-mappings sample.read_genes.tsv \
  --candidates annotated.all.txt.frame.tab --output sample.counts.tsv
```

The mapping table has columns `read_id` and `gene_id`, sorted lexicographically
by read ID (`LC_ALL=C`). Each row represents an independent whole-read alignment
to a gene; include alternative mappings, collapsing transcripts to gene symbols
before generating this table, or supply `--gene-map ids.tsv` to the builder. Use distinct read-end IDs such as `read0001/1`
and `read0001/2`. Multiple alignments of one read end to the same gene count once.
A pair gets a count when the **same read end** can map independently to either
gene, not when mates map to different genes or a split read spans their junction.
Do not derive this table from chimeric/supplementary segments alone. A BAM with
only primary genome alignments does not contain sufficient evidence: generate
whole-read transcriptome multimappings or use existing FusionCatcher counts.
The builder uses the provided alignments; it does not run an aligner or choose
alignment-quality thresholds. Explicit zeros mean no shared read ends in this
supplied mapping set, not proof that the genes lack homology.

## Output and evaluation

* `homology_labels`: sorted relationships; `none` means no relationship in the
  supplied reference, `NA` means no relationship reference was supplied.
* `homology_pairs`: matched normalized gene pairs.
* `common_mapping_reads`: maximum pair count across alternative gene assignments
  in CICERO's comma/pipe-separated gene fields. This is not their sum.
* `common_mapping_pairs`: each assessed pair and its count (`GENE1:GENE2=3`).
* `homology_source`, `common_mapping_source`: input paths for provenance.

Same-gene events (including ITDs) have no between-gene evidence. These annotations
are gene-pair evidence, not breakpoint-specific validation or proof of an artifact.
Keep inputs and versions alongside results.

For evaluation, rerun ranking on the same frame table and references with and
without the optional inputs. Compare all original columns and row order; they
must be identical. Review labels/counts against independently validated fusions
and normal samples; report sensitivity and false positives separately for
canonical fusions, homologous partners, ITDs, and noncanonical events before
introducing any score penalty or exclusion threshold. No performance gain is
claimed by this annotation-only implementation.

## Verification

Run `python3 -B -m unittest discover -s test -p 'test_homology_annotations.py' -v`
from the repository root. Tests cover count deduplication, ID mapping, alternative
gene assignments, missing versus zero counts, malformed inputs, and ranking
regression on the bundled frame table plus synthetic event categories. Ranking
tests stub only unused transitive BioPerl imports; they do not exercise BAM access,
alignment, or assembly. Synthetic labels assigned to fixture genes are test data,
not biological claims. Biological sensitivity/specificity evaluation still needs
real relationship references, sample multimappings, and independent truth labels.
