#!/bin/bash
# Encapsulates the multiple steps that filtering and annotating Cicero 
# output has become
# 
# Parameters: 
# DATA_DIR  Location of the data files from cicero 
# CASE_BAM  Name of the sample to run on 
# GENOME    Genome of the sample being run

# Show usage information if no parameters were sent
if [ "$#" -lt 3 ]; then about.sh $0; exit 1; fi

DATA_DIR=$1
CASE_BAM=$2
GENOME=$3

cat $DATA_DIR/$CASE_BAM/annotated.fusion.txt $DATA_DIR/$CASE_BAM/annotated.internal.txt > $DATA_DIR/$CASE_BAM/annotated.all.txt
frame_args=()
if [ -n "${CICERO_TRANSCRIPT_CACHE_LIMIT:-}" ]; then
    frame_args+=(-limit-transcript-cache "$CICERO_TRANSCRIPT_CACHE_LIMIT")
fi
if [ -n "${CICERO_CACHE_WHOLE_CHROM:-}" ]; then
    frame_args+=(-cache-whole-chrom "$CICERO_CACHE_WHOLE_CHROM")
fi
if [ -n "${CICERO_CHROM_CACHE_LIMIT:-}" ]; then
    frame_args+=(-limit-chrom-cache "$CICERO_CHROM_CACHE_LIMIT")
fi
sv_inframe.pl -genome "$GENOME" -single "$DATA_DIR/$CASE_BAM/annotated.all.txt" -fq "${frame_args[@]}"
bam="$DATA_DIR/$CASE_BAM/$CASE_BAM.bam"
LEN=`getReadLength.sh $bam`
# Optional annotation inputs; arrays preserve spaces in paths.
homology_args=()
if [ -n "${CICERO_HOMOLOGY_PAIRS:-}" ]; then
    homology_args+=(--homology-pairs "$CICERO_HOMOLOGY_PAIRS")
fi
if [ -n "${CICERO_COMMON_MAPPING_COUNTS:-}" ]; then
    homology_args+=(--common-mapping-counts "$CICERO_COMMON_MAPPING_COUNTS")
fi
if [ -n "${CICERO_HOMOLOGY_GENE_MAP:-}" ]; then
    homology_args+=(--homology-gene-map "$CICERO_HOMOLOGY_GENE_MAP")
fi
rank_SVs.pl -i $DATA_DIR/$CASE_BAM/annotated.all.txt.frame.tab -genome $GENOME -l $LEN "${homology_args[@]}"
head -n 1 $DATA_DIR/$CASE_BAM/final_fusions.txt > $DATA_DIR/$CASE_BAM/final_internal.txt
