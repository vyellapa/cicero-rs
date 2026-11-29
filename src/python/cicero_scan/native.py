"""One Rust BAM/FASTA reader per worker; return existing evidence structures."""
from cicero_rust_scan import Scanner, RUST_HTSLIB_VERSION


def collect(scanner, kind, chrom, payload, settings):
    if kind == 'scan':
        plus, minus = scanner.scan(chrom, *payload, settings['paired'], settings['min_clip'])
        return {'+': plus, '-': minus}
    if kind == 'depth':
        return scanner.depth(chrom, payload)
    if kind == 'genes':
        return scanner.genes(chrom, payload)
    raise ValueError(kind)
