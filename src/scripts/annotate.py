#!/usr/bin/env python3
"""Annotate CICERO candidates with Python orchestration and Rust BAM evidence."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
from cicero.annotation_pipeline import run
from cicero.resources import available_threads


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bam', '-i', required=True)
    parser.add_argument('--genome-config', required=True)
    parser.add_argument('--app-config')
    parser.add_argument('--input', help='Raw SV table; defaults to unfiltered file in output directory')
    parser.add_argument('--output', '-o', required=True)
    parser.add_argument('--gene-info', '-f', required=True)
    parser.add_argument('--sample', '-s', required=True)
    parser.add_argument('--read-length', '-l', required=True, type=int)
    parser.add_argument('--junctions', '-j')
    parser.add_argument('--threads', type=int, default=available_threads())
    parser.add_argument('--cache-bytes', type=int, default=512 * 1024 * 1024)
    parser.add_argument('--temp-dir', help='Scratch root, optionally a Linux tmpfs mount')
    parser.add_argument('--group-distance', type=int, default=500)
    parser.add_argument('--group-size', type=int, default=32)
    parser.add_argument('--cluster', '-c', type=int, default=10)
    parser.add_argument('--unpaired', action='store_true')
    parser.add_argument('--internal', action='store_true')
    parser.add_argument('--all', action='store_true')
    parser.add_argument('--dna', action='store_true')
    parser.add_argument('--keep-temp', action='store_true')
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    if args.read_length < 1 or args.cluster < 1:
        parser.error('Read length and cluster shift must be positive')
    print(json.dumps(run(args), indent=2))


if __name__ == '__main__':
    main()
