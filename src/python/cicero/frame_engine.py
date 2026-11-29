"""Candidate-local frame evaluation using native transcripts and lazy BLAT.

The frame encounter order matches the frozen Perl 5.10.1 seed-zero baseline.
Global selection/ranking is deliberately outside this worker-local evaluator.
"""
from collections import defaultdict
from io import StringIO
import re
from .alignments import PSL, results

FRAME_ORDER = (0, 2, 1)
FRAME_COLUMNS = ('sv_any_inframe sv_any_inframe_canonical sv_inframe sv_refseqA sv_refseqA_codon '
                 'sv_refseqA_exon sv_refseqA_anchor_type sv_refseqB sv_refseqB_codon sv_refseqB_exon '
                 'sv_refseqB_anchor_type sv_posB_adjusted sv_AA sv_desc sv_processing_exception sv_general_info '
                 'sv_refseqA_coding_base_number sv_refseqB_coding_base_number sv_refseqB_last_coding_base_number '
                 'sv_refseqA_AA_index sv_refseqB_AA_index sv_refseqA_contig_index sv_refseqB_contig_index '
                 'sv_interstitial_AA sv_frame_index').split()


def string(value):
    return '' if value is None else str(value)


def truth(value):
    return value is not None and value not in ('', '0', 0, False)


class AnnotationField:
    def __init__(self):
        self.entries = {}

    def add(self, key, value=None):
        if isinstance(value, (tuple, list)):
            value = ','.join(map(string, value))
        entry = key if value is None else key + '=' + string(value)
        self.entries[entry] = None

    def render(self):
        return ';'.join(self.entries)


def protein_hits(text):
    return results(PSL.parse(line) for line in text.splitlines() if line.split('\t', 1)[0].isdigit())


def usable_hsps(hsps):
    usable, problems = [], set()
    for h in hsps:
        if h.strand != 1:
            raise ValueError('Protein BLAT hit is not on the positive strand')
        length = h.qend - h.qstart + 1
        bad = False
        if h.gaps / length > .04:
            problems.add('too_many_gaps')
            bad = True
        if (length - h.matches) / length > .04:
            problems.add('too_many_mismatches')
            bad = True
        if h.matches < 10:
            problems.add('insufficient_identity')
            bad = True
        if not bad:
            usable.append(h)
    return usable, problems


class FrameEngine:
    def __init__(self, repository, alignments):
        self.repository, self.alignments = repository, alignments

    @staticmethod
    def limit(record, position, feature):
        minimum, maximum = record.exons[0][0] + 1, record.exons[-1][1]
        return 10 if feature == 'coding' else maximum - minimum if minimum <= position <= maximum else 1000

    def mappings(self, row, end, accession, general, trouble):
        output = []
        for record, native in self.repository.get(accession, row['chr' + end]):
            if native.status <= 0:
                trouble.add('gene%s_CDS_mapping_exception' % end, '%s:%s' % (accession, native.status))
                if native.status != -2:
                    continue
            if row['ort' + end] != record.strand:
                general.add('gene%s_transcript_strand_disagree' % end, record.accession)
            direction = (1 if record.strand == '+' else -1) * (1 if end == 'B' else -1)
            position = int(row['pos' + end])
            found = native.seek(position, direction, self.limit(record, position, row['feature' + end]))
            if found is not None:
                output.append((record, native, *found))
            elif record.exons[0][0] + 1 <= position <= record.exons[-1][1] and native.entry_at(position) is None:
                general.add('gene%s_intronic' % end, accession)
        if len(output) > 1:
            raise ValueError('Breakpoint touches more than one mapping for ' + accession)
        return output

    def match_a(self, row, accession, upstream, general, trouble):
        protein = self.repository.protein(accession)
        if not protein:
            trouble.add('geneA_no_refseq_AA_possibly_suppressed', accession)
            return '', '', '', None
        index = protein.find(upstream)
        if index != -1:
            return index + 1 + len(upstream), 1, 'perfect', len(upstream)
        if len(upstream) < 10:
            trouble.add('upstream_AA_too_short_to_anchor_to_geneA')
        for i in range(len(upstream) - 10, -1, -1):
            fragment = upstream[i:i + 10]
            found = protein.find(fragment)
            if found == -1:
                continue
            if protein.find(fragment, found + 1) != -1:
                general.add('ERROR_geneA_ambiguous_tuple_anchor', accession)
            else:
                return found + 11, 1, 'tuple', i + 10
        aligned = protein_hits(self.alignments.align({'contig_upstream': upstream}, {'geneA_AA': protein}))
        if not aligned:
            return '', 0, '', None
        hits = aligned[0][1]
        hsps, problems = usable_hsps([h for _, group in hits for h in group])
        exceptions = []
        if len(hits) > 1:
            exceptions.append('multiple_hits')
        if len(hsps) > 1:
            exceptions.append('multiple_hsp')
        if exceptions:
            trouble.add('ERROR_geneA_blat_exception', exceptions)
            return '', '', '', None
        if hsps:
            return hsps[0].tstart, 1, 'blat', hsps[0].qend
        trouble.add('ERROR_geneA_inframe_failed_but_has_blat_hit', accession)
        if problems:
            trouble.add('geneA_blat_issues', sorted(problems))
        return '', '', '', None

    def add_exons(self, row, pair):
        for end in ('A', 'B'):
            lower = end.lower()
            accession = pair['gene_' + lower + '_nm']
            for record, native in self.repository.get(accession, row['chr' + end]):
                if native.status <= 0 and native.status != -2:
                    continue
                direction = (1 if record.strand == '+' else -1) * (1 if end == 'B' else -1)
                found = native.seek(int(row['pos' + end]), direction, record.exons[-1][1] - record.exons[0][0] - 1)
                pair['gene_' + lower + '_exon_count'] = len(record.exons)
                pair['gene_' + lower + '_exon_number'] = found[1].exon_number if found else -1
        a, b = pair['gene_a_nm'], pair['gene_b_nm']
        pair['inframe_desc'] = '%s:%s[1,%d]-%s:%s[%d,%d]' % (
            self.repository.protein_genes.get(a) or a, a, pair.get('gene_a_exon_number', 0),
            self.repository.protein_genes.get(b) or b, b, pair.get('gene_b_exon_number', 0), pair.get('gene_b_exon_count', 0))

    def patch_bases(self, row):
        for end in ('A', 'B'):
            bases, last = [], []
            for accession in row['sv_refseq' + end].split(','):
                candidates = []
                if accession:
                    for record, native in self.repository.get(accession, row['chr' + end]):
                        if native.status <= 0 or record.strand != row['ort' + end]:
                            continue
                        position = int(row['pos' + end])
                        found = native.nearest_entry(position, self.limit(record, position, row['feature' + end]))
                        if found:
                            entry = found[1]
                            if not native.last_coding_base_number:
                                raise ValueError('No last coding base for ' + accession)
                            candidates.append((abs(position - entry.ref_base_num), entry.coding_base_number, native.last_coding_base_number))
                best = min(candidates, key=lambda x: x[0]) if candidates else (0, '', '')
                bases.append(string(best[1]) if best[1] else '')
                last.append(string(best[2]) if best[2] else '')
            row['sv_refseq%s_coding_base_number' % end] = ','.join(bases)
            row['sv_refseq%s_last_coding_base_number' % end] = ','.join(last)

    def salvage(self, row, end, accessions):
        if accessions or row['feature' + end] != 'intergenic':
            return False
        candidates = defaultdict(list)
        from .frame_resources import chromosome_key
        for ordinal in self.repository.by_gene.get(row['gene' + end], ()):
            record = self.repository.records[ordinal]
            if chromosome_key(record.chrom) != chromosome_key(row['chr' + end]):
                continue
            position = int(row['pos' + end])
            distance = record.tx_start - position if position < record.tx_start else position - record.tx_end
            candidates[distance].append(record.accession)
        if not candidates:
            return False
        accessions.extend(candidates[min(candidates)])
        return True

    def evaluate(self, original):
        from cicero_rust_scan import translate
        row = dict(original)
        if row.get('sv_ort') != '>':
            for field in FRAME_COLUMNS:
                row.setdefault(field, '')
            row['sv_processing_exception'] = 'unhandled orientation ' + row.get('sv_ort', '')
            return row
        frames = {offset: translate(row['contig'], offset) for offset in FRAME_ORDER}
        mask_until = max(0, int((int(row['qposA']) - 10) / 3 - 1))
        masked = {'frame_offset_%d' % offset: 'X' * mask_until + frame[mask_until:] for offset, frame in frames.items()}
        general, trouble = AnnotationField(), AnnotationField()
        b_accessions = self.repository.overlaps(row['chrB'], int(row['posB']))
        if b_accessions:
            general.add('geneB_transcripts', b_accessions)
        else:
            trouble.add('geneB_no_transcripts')
        pairs, b_utr_matches = [], []
        for accession in b_accessions:
            mappings = self.mappings(row, 'B', accession, general, trouble)
            if not mappings:
                trouble.add('geneB_breakpoint_not_mapped_to_CDS', accession)
                continue
            record, native, codon_index, base = mappings[0]
            codon_number, final_position = base.codon_number, base.ref_base_num
            b_alignments, consumed, b_frames = None, set(), set()

            def get_alignments():
                nonlocal b_alignments
                if b_alignments is None:
                    text = self.alignments.align({accession: self.repository.protein(accession)}, masked)
                    aligned = protein_hits(text)
                    b_alignments = defaultdict(list)
                    if aligned:
                        for name, hsps in aligned[0][1]:
                            b_alignments[name].append(hsps)
                return b_alignments

            def search(offset, length=10):
                index, fragment, error, utr, utr3_fail = native.exact_anchor(frames[offset], codon_index, length)
                mode = False
                if index == -1 and not utr3_fail:
                    fid = 'frame_offset_%d' % offset
                    alignments = get_alignments()
                    if fid in alignments:
                        if len(alignments[fid]) > 1:
                            raise ValueError('Multiple protein BLAT target hits for ' + fid)
                        # A second (extended UTR) search sees an exhausted
                        # BioPerl HSP iterator in the compatibility reference.
                        hsps, problems = usable_hsps(alignments[fid][0] if fid not in consumed else [])
                        consumed.add(fid)
                        if len(hsps) > 1:
                            hsps = sorted(hsps, key=lambda h: -h.legacy_score)[:1]
                            general.add('geneB_multiple_blat_hits', accession)
                        if hsps:
                            mode = True
                            index = hsps[0].tstart - 1
                            fragment = frames[offset][index:index + 10]
                        elif problems:
                            trouble.add('geneB_blat_issues', sorted(problems))
                return index, fragment, error, utr, mode

            for offset in FRAME_ORDER:
                index, fragment, error, utr, mode = search(offset)
                extended = fragment
                if utr:
                    general.add('geneb_utr_codons', utr)
                    _, extended, _, _, _ = search(offset, 10 + abs(codon_number or 0) + 20)
                if error:
                    trouble.add(error, accession)
                    continue
                if index == -1:
                    continue
                b_frames.add(offset)
                if not mode:
                    if len(fragment) > 10:
                        general.add('geneB_expanded_tuple_required', fragment)
                    elif len(fragment) < 10:
                        general.add('geneB_truncated_tuple_required', fragment)
                frame = frames[offset]
                upstream, downstream = frame[:index], frame[index:]
                utr_call, last_codon = 0, None
                direction = 1 if record.strand == '+' else -1
                minimum, maximum = record.exons[0][0] + 1, record.exons[-1][1]
                for attempt in range(len(downstream)):
                    position = final_position + attempt * direction
                    if position < minimum or position > maximum:
                        break
                    entry = native.entry_at(position)
                    if entry is not None and entry[1].codon_number is not None:
                        number = entry[1].codon_number
                        if last_codon is not None and number < last_codon:
                            raise ValueError('Transcript codon direction changed')
                        last_codon = number
                        if entry[1].aa == 'M' and number == 1:
                            utr_call = 2
                            break
                if not utr_call:
                    downstream_index = frame.find(downstream)
                    if any(match.end() - 1 >= downstream_index - 1 for match in re.finditer(r'M[^*]{10,}', frame)):
                        utr_call = 3
                b_utr_matches.append(dict(gene_a_nm='', gene_a_codon_number='', gene_a_anchor_type='',
                    gene_b_nm=accession, gene_b_final_pos=final_position, gene_b_anchor_type='blat' if mode else 'tuple',
                    gene_b_codon_number=codon_number, inframe_call=utr_call))
                a_accessions = self.repository.overlaps(row['chrA'], int(row['posA']))
                if not a_accessions:
                    trouble.add('geneA_no_transcript_IDs_found')
                for a_accession in a_accessions:
                    number, call, anchor, a_end = self.match_a(row, a_accession, upstream, general, trouble)
                    if call == 1 and ('*' in upstream[a_end:] or (utr and '*' in fragment)):
                        call = 0
                        general.add('not_inframe_due_to_intermediate_stop_codon')
                    pair = dict(gene_b_nm=accession, gene_b_aa_downstream=fragment, gene_b_aa_downstream_extended=extended,
                        gene_b_final_pos=final_position, gene_b_anchor_type='blat' if mode else 'tuple', frame_id='frame_offset_%d' % offset,
                        index=index, gene_b_index=index, frame_raw=frame, frame_index=offset, frame_upstream=upstream,
                        gene_b_codon_number=codon_number, gene_b_coding_basenum=base.coding_base_number, gene_a_nm=a_accession)
                    self.add_exons(row, pair)
                    pair.update(inframe_call=call, gene_a_codon_number=number, gene_a_anchor_type=anchor)
                    if a_end is not None:
                        a_index = a_end - 1
                        pair.update(gene_a_index=a_index, interstitial_AA=frame[a_index + 1:index] if index > a_index else '',
                                    gene_a_contig_index=a_index * 3 + offset + 2, gene_b_contig_index=index * 3 + offset)
                    pairs.append(pair)
            if len(b_frames) > 1:
                trouble.add('ERROR_geneB_multiple_matching_frames', accession)
            elif not b_frames:
                if get_alignments():
                    trouble.add('geneB_anchor_fail_but_found_blat_hit', accession)
                else:
                    trouble.add('geneB_no_inframe_contig_found')
        evaluated = list(pairs)
        if not any(truth(p['inframe_call']) for p in pairs):
            evaluated.extend(b_utr_matches)
        seen = defaultdict(set)
        for pair in evaluated:
            a, b, call = pair.get('gene_a_nm'), pair.get('gene_b_nm'), pair.get('inframe_call')
            if a and b and call != '':
                seen[(a, b)].add(call)
        prune = {key for key, values in seen.items() if 0 in values and 1 in values}
        if prune:
            evaluated = [p for p in evaluated if p.get('gene_a_nm') and p.get('gene_b_nm') and
                         not ((p['gene_a_nm'], p['gene_b_nm']) in prune and p['inframe_call'] == 0)]
        self.report(row, evaluated, general, trouble)
        return row

    def report(self, row, evaluated, general, trouble):
        for key in FRAME_COLUMNS:
            row[key] = ''
        if evaluated:
            symbols = defaultdict(set)
            for pair in evaluated:
                call = pair['inframe_call']
                if call != '':
                    if row['sv_any_inframe'] == '':
                        row['sv_any_inframe'] = row['sv_any_inframe_canonical'] = 0
                    if truth(call):
                        row['sv_any_inframe'] = 1
                        if call == 1:
                            row['sv_any_inframe_canonical'] = 1
                        for end in (('a', 'b') if call == 1 else ('b',) if call == 2 else ()):
                            accession = pair['gene_' + end + '_nm']
                            records = self.repository.by_accession[accession]
                            if not records:
                                raise ValueError('No symbol for ' + accession)
                            symbols[end].add(self.repository.records[records[0]].symbol)
            for end, names in symbols.items():
                if len(names) == 1:
                    key = 'gene' + end.upper()
                    replacement = next(iter(names))
                    if row.get(key) and row[key] != replacement:
                        general.add('reannotated %s from %s to %s' % (key, row[key], replacement))
                        row[key] = replacement
            fields = dict(sv_AA='frame_raw', sv_refseqA='gene_a_nm', sv_refseqB='gene_b_nm',
                sv_refseqA_codon='gene_a_codon_number', sv_refseqB_codon='gene_b_codon_number',
                sv_refseqA_exon='gene_a_exon_number', sv_refseqB_exon='gene_b_exon_number',
                sv_refseqA_anchor_type='gene_a_anchor_type', sv_refseqB_anchor_type='gene_b_anchor_type',
                sv_inframe='inframe_call', sv_posB_adjusted='gene_b_final_pos', sv_refseqA_AA_index='gene_a_index',
                sv_refseqB_AA_index='gene_b_index', sv_interstitial_AA='interstitial_AA',
                sv_refseqA_contig_index='gene_a_contig_index', sv_refseqB_contig_index='gene_b_contig_index', sv_frame_index='frame_index')
            for field, key in fields.items():
                row[field] = ','.join(string(p.get(key)) for p in evaluated)
            row['sv_desc'] = ';'.join(p.get('inframe_desc', '') for p in evaluated)
        else:
            a = self.repository.overlaps(row['chrA'], int(row['posA']))
            b = self.repository.overlaps(row['chrB'], int(row['posB']))
            salvaged_a, salvaged_b = self.salvage(row, 'A', a), self.salvage(row, 'B', b)
            if bool(a) != bool(b):
                if not a: a.append('')
                if not b: b.append('')
            empty = [(x, y) for x in a for y in b]
            row['sv_refseqA'] = ','.join(x for x, _ in empty)
            row['sv_refseqB'] = ','.join(y for _, y in empty)
            for key in ('sv_inframe sv_AA sv_refseqA_codon sv_refseqB_codon sv_refseqA_exon sv_refseqB_exon '
                        'sv_refseqB_coding_base_number sv_refseqA_anchor_type sv_refseqB_anchor_type sv_posB_adjusted '
                        'sv_refseqA_AA_index sv_refseqB_AA_index sv_interstitial_AA sv_refseqA_contig_index '
                        'sv_refseqB_contig_index sv_frame_index').split():
                row[key] = ','.join('' for _ in empty)
            row['sv_desc'] = ';'.join('' for _ in empty)
            if salvaged_a or salvaged_b:
                row['sv_inframe'] = ','.join('0' for _ in empty)
        row['sv_general_info'] = general.render()
        row['sv_processing_exception'] = trouble.render()
        self.patch_bases(row)
