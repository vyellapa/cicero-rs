#!/usr/bin/env bash
# Run the bundled upstream fusion fixture through this repository's image.
set -euo pipefail
if [ "$#" -lt 1 ] || [ "$#" -gt 3 ]; then
    echo "Usage: bash test/run_test.sh GENOME_FASTA [IMAGE] [OUTPUT_DIR]" >&2
    exit 2
fi
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
fasta_dir=$(cd "$(dirname "$1")" && pwd)
fasta="$fasta_dir/$(basename "$1")"
if [ ! -f "$fasta" ]; then
    echo "Genome FASTA does not exist: $fasta" >&2
    exit 2
fi
image=${2:-cicero:local}
output=${3:-"$script_dir/results"}
if [ -e "$output" ]; then
    echo "Use a fresh output directory: $output" >&2
    exit 1
fi
mkdir -p "$output"
output=$(cd "$output" && pwd)
docker run --rm --platform linux/amd64 --network none --cpus 2 --memory 6g \
    --tmpfs /scratch:rw,size=1g \
    -v "$fasta:/opt/cicero/reference/Homo_sapiens/GRCh38_no_alt/FASTA/GRCh38_no_alt.fa:ro" \
    -v "$script_dir/data/input:/inputs:ro" \
    -v "$output:/results" "$image" --assembler cap3 \
    -b /inputs/test.bam -o /results \
    --threads 2 --temp-dir /scratch -no-optimize -s 2 -t 1 -c 10 \
    -j /inputs/test.bam.junctions.tab.shifted.tab
