#!/usr/bin/env python3
"""Count distinct read ends aligned independently to both genes of a candidate pair."""
import argparse
import csv
import itertools
from collections import Counter


def rows(path, header):
    with open(path, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for fields in reader:
            if not fields or fields[0].startswith("#"):
                continue
            if fields == header:
                continue
            if len(fields) != len(header) or any(not v or v.strip() != v for v in fields):
                raise ValueError(f"{path}:{reader.line_num}: expected {header}")
            yield fields


def build(reads, candidates, output, gene_map=None):
    mapping = {}
    if gene_map:
        for gene, symbol in rows(gene_map, ["gene_id", "gene_symbol"]):
            if gene in mapping and mapping[gene] != symbol:
                raise ValueError(f"Conflicting mapping for {gene}")
            mapping[gene] = symbol
    def normalize(gene):
        return mapping.get(gene, gene)

    # Candidate pairs bound memory and provide explicit zeros for assessed pairs.
    pairs = set()
    with open(candidates, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not {"geneA", "geneB"}.issubset(reader.fieldnames):
            raise ValueError("Candidate table needs geneA and geneB columns")
        for row in reader:
            for a in row["geneA"].replace("|", ",").split(","):
                for b in row["geneB"].replace("|", ",").split(","):
                    a, b = normalize(a), normalize(b)
                    if a and b and a != b and "NA" not in (a, b):
                        pairs.add(tuple(sorted((a, b))))
    genes_of_interest = {gene for pair in pairs for gene in pair}
    counts = Counter()
    previous = None
    for read_id, group in itertools.groupby(rows(reads, ["read_id", "gene_id"]), key=lambda r: r[0]):
        if previous is not None and read_id <= previous:
            raise ValueError("Read mappings must be sorted lexicographically by read_id (LC_ALL=C)")
        previous = read_id
        genes = {normalize(gene) for _, gene in group if normalize(gene) in genes_of_interest}
        for pair in itertools.combinations(sorted(genes), 2):
            if pair in pairs:
                counts[pair] += 1
    # Validate all inputs before opening output.
    with open(output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["geneA", "geneB", "count"])
        for pair in sorted(pairs):
            writer.writerow([*pair, counts[pair]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--read-gene-mappings", required=True,
                        help="TSV: read_id, gene_id; sorted by read_id; use distinct /1 and /2 IDs")
    parser.add_argument("--candidates", required=True, help="CICERO TSV with geneA/geneB columns")
    parser.add_argument("--gene-map", help="Optional TSV: gene_id, gene_symbol")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    try:
        from pathlib import Path
        inputs = [args.read_gene_mappings, args.candidates] + ([args.gene_map] if args.gene_map else [])
        if Path(args.output).resolve() in {Path(p).resolve() for p in inputs}:
            raise ValueError("Output must differ from inputs")
        build(args.read_gene_mappings, args.candidates, args.output, args.gene_map)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
