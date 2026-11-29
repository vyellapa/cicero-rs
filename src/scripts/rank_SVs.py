#!/usr/bin/env python3
"""CICERO filtering/ranking with parallel scoring and native duplicate indexes."""
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
from cicero.ranking import run
from cicero.resources import available_threads


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', '-i', required=True)
    parser.add_argument('--output', '-o')
    parser.add_argument('--genome-config', required=True)
    parser.add_argument('--read-length', '-l', required=True, type=int)
    parser.add_argument('--min-ratio', '-mr', type=float, default=.01)
    parser.add_argument('--threads', type=int, default=available_threads())
    parser.add_argument('--homology-pairs')
    parser.add_argument('--common-mapping-counts')
    parser.add_argument('--homology-gene-map')
    args = parser.parse_args()
    if args.read_length <= 0 or args.min_ratio < 0:
        parser.error('Read length must be positive and minimum ratio nonnegative')
    print(json.dumps(run(args), indent=2))


if __name__ == '__main__':
    main()
