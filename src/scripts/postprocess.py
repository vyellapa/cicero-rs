#!/usr/bin/env python3
"""Run CICERO annotation, frame checking and ranking with Python and Rust.

Inputs are the discovery stage's unfiltered tables, coverage and gene counts.
Annotation requires the configured gfServer to be running; CAP3 and BLAT remain
native executables. --threads is the total budget for each sequential stage.
"""
import argparse
import json
import os
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
from cicero.postprocess import run, STAGES
from cicero.resources import available_threads


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bam', required=True)
    parser.add_argument('--data-dir', required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--read-length', type=int, required=True)
    parser.add_argument('--genome-config', required=True)
    parser.add_argument('--app-config')
    parser.add_argument('--gene-info')
    parser.add_argument('--junctions')
    parser.add_argument('--threads', type=int, default=available_threads())
    parser.add_argument('--cache-bytes', type=int, default=512 * 1024 * 1024)
    parser.add_argument('--cache-dir')
    parser.add_argument('--temp-dir')
    parser.add_argument('--group-distance', type=int, default=500)
    parser.add_argument('--group-size', type=int, default=32)
    parser.add_argument('--cluster', type=int, default=10)
    parser.add_argument('--unpaired', action='store_true')
    parser.add_argument('--all', action='store_true')
    parser.add_argument('--dna', action='store_true')
    parser.add_argument('--keep-temp', action='store_true')
    parser.add_argument('--force', action='store_true')
    parser.add_argument('--blat-min-score', type=int, default=20)
    parser.add_argument('--min-ratio', type=float, default=.01)
    parser.add_argument('--homology-pairs', default=os.environ.get('CICERO_HOMOLOGY_PAIRS'))
    parser.add_argument('--common-mapping-counts', default=os.environ.get('CICERO_COMMON_MAPPING_COUNTS'))
    parser.add_argument('--homology-gene-map', default=os.environ.get('CICERO_HOMOLOGY_GENE_MAP'))
    parser.add_argument('--from-stage', choices=STAGES, default='annotation')
    parser.add_argument('--through-stage', choices=STAGES, default='ranking')
    args = parser.parse_args()
    if args.read_length <= 0:
        parser.error('Read length must be positive')
    print(json.dumps(run(args), indent=2))


if __name__ == '__main__':
    main()
