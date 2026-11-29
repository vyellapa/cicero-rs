#!/usr/bin/env python3
"""Parallel Python/Rust CICERO frame checker (compatibility validation in progress)."""
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
from cicero.frame_pipeline import run
from cicero.resources import available_threads


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', '-i', required=True)
    parser.add_argument('--output', '-o')
    parser.add_argument('--genome-config', required=True)
    parser.add_argument('--threads', type=int, default=available_threads())
    parser.add_argument('--cache-bytes', type=int, default=512 * 1024 * 1024)
    parser.add_argument('--cache-dir')
    parser.add_argument('--temp-dir')
    parser.add_argument('--blat-min-score', type=int, default=20)
    parser.add_argument('--force', action='store_true')
    print(json.dumps(run(parser.parse_args()), indent=2))


if __name__ == '__main__':
    main()
