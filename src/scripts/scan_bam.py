#!/usr/bin/env python3
"""CICERO scanner; writes legacy .cover and .gene_info.txt files."""
import argparse
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))


def main():
    from cicero.resources import available_threads
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('rust', 'pysam'), default='rust',
                        help='BAM evidence kernel (default: rust)')
    parser.add_argument('--bam', required=True)
    parser.add_argument('--genome-config', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--read-length', required=True, type=int)
    parser.add_argument('--workers', '--threads', dest='workers', type=int, default=available_threads())
    parser.add_argument('--window', type=int, default=5000000, help='Read-ownership shard size; clustering still spans original intervals')
    parser.add_argument('--cluster', type=int, default=10)
    parser.add_argument('--min-clip', type=int, default=3)
    parser.add_argument('--disable-excludes', action='store_true')
    parser.add_argument('--unpaired', action='store_true')
    parser.add_argument('--prefix')
    parser.add_argument('--region', help='Optional legacy 1-based interval chr:start-end for validation')
    parser.add_argument('--no-genes', action='store_true')
    parser.add_argument('--joblog')
    parser.add_argument('--command-manifest')
    parser.add_argument('--gene-bridge', type=Path, default=Path(__file__).resolve().with_name('export_scan_genes.pl'))
    args = parser.parse_args()
    try:
        from cicero_scan.pipeline import run
        run(args)
    except ImportError as error:
        parser.exit(1, 'Scan dependency missing: {}. Install src/python/requirements.txt and src/rust (or select --backend pysam).\n'.format(error))
    except (OSError, ValueError, RuntimeError) as error:
        parser.exit(1, str(error) + '\n')


if __name__ == '__main__':
    main()
