"""Read validation, raw evidence, clustering, and span coverage.

Coordinates exposed by these functions are CICERO's legacy 1-based positions.
Coverage counts overlapping alignment spans, including reference skips, rather
than pileup bases. Default pileup filters would change CICERO's evidence.
"""
from bisect import bisect_left, bisect_right
import re


def legacy_end(read):
    # samtools 0.1.17 bam_calend consumes M/D/N only, excluding newer =/X ops.
    return read.reference_start + sum(n for op, n in (read.cigartuples or []) if op in (0, 2, 3))


def legacy_reference(read, fasta):
    """Reproduce Bio::DB::Bam::AlignWrapper::dna, including MD/splice quirks."""
    md = str(read.get_tag('MD')) if read.has_tag('MD') else ''
    if not md or md == '0':  # Perl treats the string '0' as false.
        return fasta.fetch(read.reference_name, read.reference_start, legacy_end(read))
    pieces = []
    query = read.query_sequence or ''
    offset = 0
    for op, length in read.cigartuples:
        if op == 0:  # BioPerl's MD reconstruction handles M, S, I only.
            pieces.append(query[offset:offset + length])
            offset += length
        elif op in (1, 4):
            offset += length
    sequence = ''.join(pieces)
    result, offset = [], 0
    for match in re.finditer(r'(\d+)|\^([gatcn]+)|([gatcn]+)', md, re.I):
        number, deletion, mismatch = match.groups()
        if number is not None:
            length = int(number)
            result.append(sequence[offset:offset + length])
            offset += length
        elif deletion:
            result.append(deletion)
        else:
            result.append(mismatch)
            offset += len(mismatch)
    return ''.join(result)


def alignment_valid(read, fasta, low_quality=20, min_identity=80):
    """Equivalent to the legacy padded-alignment validator without expanding gaps.

    In particular, preserve its leading-clip quality-index offset and the way its
    MD-derived reference interacts with N operations. Correcting those behaviors
    would be a separate change to the evidence definition.
    """
    # For complete all-match MD strings and M/I/S/H CIGARs, BioPerl builds
    # every compared reference base directly from the same query base. Its
    # identity check must pass, regardless of which qualities it considers.
    # Restrict the shortcut to complete MD lengths; truncated MD strings and
    # spliced/deleted/padded/new-style CIGARs retain the literal compatibility path.
    if read.has_tag('MD'):
        md = str(read.get_tag('MD'))
        cigar = read.cigartuples
        if (md.isdigit() and md != '0' and
                all(op in (0, 1, 4, 5) for op, _ in cigar) and
                int(md) == sum(length for op, length in cigar if op == 0)):
            return True
    dna = legacy_reference(read, fasta).upper()
    chunks, ref_offset = [], 0
    for op, length in read.cigartuples:
        if op in (1, 4):
            chunks.append('-' * length)
        elif op == 5:
            continue
        elif op == 6:
            chunks.append('*' * length)
        else:
            chunks.append(dna[ref_offset:ref_offset + length])
            ref_offset += length
    reference = ''.join(chunks)
    cigar = read.cigartuples
    first = cigar[0][1] if cigar[0][0] == 4 else 0
    stop = len(reference) - (cigar[-1][1] if cigar[-1][0] == 4 else 0)
    qualities = read.query_qualities
    query = (read.query_sequence or '').upper()
    column = query_offset = quality_offset = matches = aligned = 0
    for op, length in cigar:
        if op == 5:
            continue
        lo, hi = max(first, column), min(stop, column + length)
        if hi > lo:
            if op in (0, 7, 8):
                for i in range(lo, hi):
                    if quality_offset < len(query) and (qualities is None or qualities[quality_offset] >= low_quality):
                        q = query_offset + i - column
                        aligned += 1
                        matches += q < len(query) and reference[i:i + 1] == query[q:q + 1]
                    quality_offset += 1
            elif op in (1, 4, 6):
                quality_offset += hi - lo
        column += length
        if op in (0, 1, 4, 7, 8):
            query_offset += length
        if column >= stop:
            break
    return aligned - matches <= 1 if aligned < 20 else matches * 100 >= aligned * min_identity


def clip_quality_valid(qualities, length, left, low_quality=20, percent=80):
    if qualities is None:
        # BAM stores missing qualities as 255; old BioPerl exposes those values.
        return length > 0
    clip = qualities[:length] if left else qualities[-length:]
    # Legacy validator uses $#qual, not the number of quality scores.
    return sum(q >= low_quality for q in clip) * 100 > (length - 1) * percent


def collect_raw(bam, fasta, chrom, start, end, first_window=True,
                paired=True, min_clip=3, low_quality=20, percent=80):
    """Collect one shard; assign boundary-spanning reads by alignment start.

    The first shard owns reads starting before its logical interval. Clip sites
    themselves may be outside the fetched interval, just as in the Perl scanner.
    """
    raw = {'+': {}, '-': {}}
    for read in bam.fetch(chrom, max(0, start - 1), end):
        if not first_window and read.reference_start < start - 1:
            continue
        if (paired and read.next_reference_start == 0) or read.is_duplicate or read.reference_start < 0 or read.is_unmapped or not read.query_length:
            continue
        # C-level end-clip checks avoid allocating CIGAR tuples for ordinary reads.
        if read.query_alignment_start == 0 and read.query_alignment_end == read.query_length:
            continue
        cigar = read.cigartuples
        if not cigar or (cigar[0][0] != 4 and cigar[-1][0] != 4):
            continue
        # For improper pairs the legacy scan temporarily disables strand validation.
        mate_start_present = read.next_reference_start >= 0 and not read.mate_is_unmapped
        if paired and read.is_proper_pair and mate_start_present and read.next_reference_id != read.reference_id:
            continue
        sides = []
        if cigar[0][0] == 4 and clip_quality_valid(read.query_qualities, cigar[0][1], True, low_quality, percent):
            sides.append(('-', read.reference_start + 1, cigar[0][1]))
            if len(cigar) >= 4 and cigar[0][1] >= min_clip - 3 and cigar[1][0] == 0 and cigar[1][1] <= 5 and cigar[2][0] == 3:
                sides.append(('-', read.reference_start + 1 + cigar[1][1] + cigar[2][1], cigar[0][1] + cigar[1][1]))
        if cigar[-1][0] == 4 and clip_quality_valid(read.query_qualities, cigar[-1][1], False, low_quality, percent):
            sides.append(('+', legacy_end(read), cigar[-1][1]))
            if len(cigar) >= 4 and cigar[-1][1] >= min_clip - 3 and cigar[-2][0] == 0 and cigar[-2][1] <= 5 and cigar[-3][0] == 3:
                sides.append(('+', legacy_end(read) - cigar[-2][1] - cigar[-3][1], cigar[-1][1] + cigar[-2][1]))
        sides = [side for side in sides if side[2] >= min_clip]
        if not sides or not alignment_valid(read, fasta, low_quality):
            continue
        for direction, position, length in sides:
            evidence = raw[direction].setdefault(position, [0, 0, 0, 0, 0])
            evidence[0] += 1
            evidence[1] += length
            evidence[2 if not read.is_reverse else 3] += 1
            evidence[4] += length if length >= 20 else 0
    return raw


def merge_raw(destination, source):
    for direction, positions in source.items():
        target = destination[direction]
        for position, values in positions.items():
            existing = target.setdefault(position, [0] * 5)
            for i, value in enumerate(values):
                existing[i] += value


def cluster(raw, shift=10, minimum=2):
    """Preserve CICERO's greedy centers, tie breaks, and overlapping neighborhoods."""
    output = {'+': {}, '-': {}}
    for direction in ('+', '-'):
        positions = raw[direction]
        result = output[direction]
        for position in sorted(positions):
            if any(p in result for p in range(position - shift, position + shift + 1)):
                continue
            center, coverage = position, 0
            for p in range(position, position + shift + 1):
                if p in positions:
                    if positions[p][1] > positions[center][1]:
                        center = p
                    coverage += positions[p][1]
            if coverage < minimum:
                continue
            total = [0] * 5
            for p in range(center - shift, center + shift + 1):
                if p in positions:
                    for i, value in enumerate(positions[p]):
                        total[i] += value
            if total[0] >= minimum and total[4] >= 20:
                result[center] = total[:4]
    return output


def span_depths(bam, chrom, positions, max_gap=50000, max_span=5000000):
    """Batch indexed queries; count all overlapping spans separately by strand."""
    positions = sorted(set(positions))
    groups = []
    for position in positions:
        if not groups or position - groups[-1][-1] > max_gap or position - groups[-1][0] > max_span:
            groups.append([])
        groups[-1].append(position)
    output = {}
    for sites in groups:
        plus, minus = [0] * (len(sites) + 1), [0] * (len(sites) + 1)
        for read in bam.fetch(chrom, max(0, sites[0] - 1), sites[-1]):
            if read.reference_start < 0 or read.reference_end is None:
                continue
            lo = bisect_left(sites, read.reference_start + 1)
            hi = bisect_right(sites, legacy_end(read))
            if lo < hi:
                changes = minus if read.is_reverse else plus
                changes[lo] += 1
                changes[hi] -= 1
        p = n = 0
        for i, site in enumerate(sites):
            p += plus[i]
            n += minus[i]
            output[site] = (p, n)
    return output


def gene_counts(bam, chrom, genes):
    """One BAM query for a batch; retain legacy duplicate/unmapped filtering."""
    starts, ends = [], []
    for read in bam.fetch(chrom, max(0, min(g[1] for g in genes) - 1), max(g[2] for g in genes)):
        if not (read.flag & (0x400 | 0x4)):
            starts.append(read.reference_start + 1)
            ends.append(legacy_end(read))
    starts.sort()
    ends.sort()
    return [(index, bisect_right(starts, end) - bisect_left(ends, start)) for index, start, end in genes]
