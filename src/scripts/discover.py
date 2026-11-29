#!/usr/bin/env python3
"""Prepare candidates, assemble reads and discover CICERO fusion/internal events."""
import argparse
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'python'))
from cicero.discovery import prepare,run
from cicero.resources import available_threads


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bam')
    parser.add_argument('--output',required=True)
    parser.add_argument('--sample',required=True)
    parser.add_argument('--genome-config',required=True)
    parser.add_argument('--app-config')
    parser.add_argument('--gene-info')
    parser.add_argument('--seed-files', nargs='+', help='Reuse prepared SC files instead of preparing candidates')
    parser.add_argument('--read-length',required=True,type=int)
    parser.add_argument('--minimum-support',default=2,type=int)
    parser.add_argument('--assembly-minimum-support',default=2,type=int)
    parser.add_argument('--minimum-clip',default=5,type=int)
    parser.add_argument('--minimum-hit',default=25,type=int)
    parser.add_argument('--maximum-hits',default=3,type=int)
    parser.add_argument('--minimum-fusion-distance',type=int)
    parser.add_argument('--min-ratio',default=.01,type=float)
    parser.add_argument('--split-every',default=250,type=int)
    parser.add_argument('--cluster',default=10,type=int)
    parser.add_argument('--threads',default=available_threads(),type=int)
    parser.add_argument('--cache-bytes',default=512*1024*1024,type=int)
    parser.add_argument('--temp-dir')
    parser.add_argument('--unpaired',action='store_true')
    parser.add_argument('--keep-duplicates',action='store_true')
    parser.add_argument('--keep-temp',action='store_true')
    parser.add_argument('--force',action='store_true')
    parser.add_argument('--prepare-only',action='store_true')
    args=parser.parse_args()
    if args.read_length<=20 or args.minimum_support<1 or args.assembly_minimum_support<1 or args.minimum_clip<1:
        parser.error('Read length must exceed 20; support and clip limits must be positive')
    if not args.seed_files and not args.gene_info:
        parser.error('--gene-info is required when preparing candidates')
    if args.prepare_only and args.seed_files:
        parser.error('--prepare-only and --seed-files cannot be combined')
    if args.prepare_only:
        chunks,metrics=prepare(args)
        print('Prepared %d discovery chunks' % len(chunks))
    else:
        if not args.bam:parser.error('--bam is required for discovery')
        metrics=run(args)
        print('Discovery completed in %.3f seconds' % metrics['wall_seconds'])


if __name__=='__main__':main()
