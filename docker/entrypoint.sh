#!/usr/bin/env bash
set -euo pipefail
reference=/opt/cicero/reference
genome=GRCh38_no_alt
help=0
args=("$@")
for ((i=0; i<${#args[@]}; i++)); do
    case "${args[$i]}" in
        -r) reference=${args[$((i+1))]:-} ;;
        -g) genome=${args[$((i+1))]:-} ;;
        -h) help=1 ;;
    esac
done
if [ "$help" -eq 1 ]; then
    echo 'Shared CICERO image: --assembler cap3 (default) or --assembler hybrid.'
    echo 'Reference resources: /opt/cicero/reference; mount the matching genome FASTA.'
else
    fasta="$reference/Homo_sapiens/$genome/FASTA/$genome.fa"
    if [ ! -r "$fasta" ]; then
        echo "Genome FASTA is external. Mount the matching file read-only at: $fasta" >&2
        exit 2
    fi
fi
exec /opt/cicero/src/bin/Cicero.sh \
    --scan-backend rust --discovery-backend python --postprocess-backend python \
    --assembler "${CICERO_ASSEMBLER:-cap3}" -g "$genome" -r "$reference" "$@"
