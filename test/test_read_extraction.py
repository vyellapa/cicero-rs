"""Actual Perl/Rust parity for assembly-read selection and deterministic sampling."""
from dataclasses import replace
import importlib.util
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parent))
import test_pysam_scan as fixtures
import pysam
from cicero.evidence import EvidenceStore, SelectionSettings


@unittest.skipUnless(importlib.util.find_spec('cicero_rust_scan'),'Rust extension not installed')
class ReadExtraction(fixtures.ScanEquivalence):
    def legacy_fasta(self,bam,fasta,site,settings,path):
        args=['perl',fixtures.ROOT/'test/support/legacy_selection.pl','--bam',bam,'--fasta',fasta,
              '--output',path,'--chrom','chr1','--site',site,'--clip',settings.clip,
              '--paired',int(settings.paired),'--rmdup',int(settings.remove_pcr_duplicates),
              '--mates',int(settings.include_mates),'--minimum',settings.minimum_clip_reads,
              '--length',settings.minimum_clip_length,'--shift',settings.clip_shift,
              '--gap',settings.gap_size,'--fix',int(settings.fix_short_splice),'--unmapped',settings.unmapped_cutoff]
        self.command(args)
        return path.read_text() if path.exists() else None

    def test_streaming_coverage_counts_match_legacy_span_policy(self):
        from cicero_rust_scan import EvidenceReader
        reader = EvidenceReader(str(self.bam))
        with pysam.AlignmentFile(str(self.bam), 'rb') as bam:
            for position in (100, 250, 301, 406, 545, 996, 1000, 2350, 2501, 3501):
                for limit in (None, 0, 50, 200):
                    def accepted(record):
                        end = record.reference_start + sum(n for op,n in record.cigartuples or [] if op in (0,2,3))
                        start = record.reference_start + 1
                        return bool(start and end) and (limit is None or abs(start-end) <= limit)
                    expected = sum(accepted(r) for r in bam.fetch('chr1',position-1,position))
                    self.assertEqual(reader.coverage_count('chr1',position,limit), expected, (position,limit))

    def test_read_selection_matches_legacy_across_clip_and_filter_cases(self):
        from cicero.extraction import ReadExtractor
        store=EvidenceStore(self.bam,cache_bytes=8*1024*1024)
        store.prefetch([('chr1',0,9000)])
        extractor=ReadExtractor(store,self.fasta)
        cases=[(100,-1),(250,1),(301,-1),(406,-1),(545,1),(650,1),(751,-1),
               (996,-1),(1000,-1),(2350,1),(2501,-1),(2753,1),(2901,-1),
               (3501,-1),(3701,-1),(3901,-1),(4101,-1),(4301,-1),(4501,-1),
               (4701,-1),(4901,-1),(5301,-1),(5601,-1),(5650,1),(5901,-1),
               (6201,-1),(6501,-1),(6801,-1),(7101,-1)]
        for index,(site,clip) in enumerate(cases):
            settings=SelectionSettings(clip,minimum_clip_reads=1,minimum_clip_length=3,
                                       remove_pcr_duplicates=bool(index%2),paired=bool(index%3),
                                       fix_short_splice=bool(index%2))
            expected=self.legacy_fasta(self.bam,self.fasta,site,settings,self.base/('selection-'+str(index)+'.fa'))
            actual=extractor.prepare('chr1',site,settings)
            self.assertEqual(expected,None if actual is None else actual.fasta,(site,settings))
        self.assertEqual(store.metrics()['bam_fetches'],1)

    def test_settings_do_not_reuse_incompatible_selected_fasta(self):
        from cicero.extraction import ReadExtractor
        store=EvidenceStore(self.bam)
        extractor=ReadExtractor(store,self.fasta)
        original=SelectionSettings(-1,minimum_clip_reads=1,minimum_clip_length=3)
        selected=extractor.prepare('chr1',100,original)
        deduplicated=extractor.prepare('chr1',100,replace(original,remove_pcr_duplicates=True))
        self.assertEqual(selected.soft_clip_count,2)
        self.assertEqual(deduplicated.soft_clip_count,1)
        self.assertIs(selected,extractor.prepare('chr1',100,original))
        self.assertIsNone(extractor.prepare('chr1',100,replace(original,minimum_clip_length=30)))

    def test_mates_unmapped_reads_and_long_junctions_match_perl(self):
        from cicero.extraction import ReadExtractor
        fasta=self.base/'extraction-reference.fa'
        fasta.write_text('>chr1\n'+'A'*100000+'\n')
        pysam.faidx(str(fasta))
        bam=self.base/'extraction-pairs.bam'
        records=[]
        def add(name,start,cigar,flag=99,mate=1500,quality=35,sequence=None,insert=575):
            r=pysam.AlignedSegment()
            r.query_name=name;r.reference_id=0;r.reference_start=start;r.flag=flag
            r.next_reference_id=0;r.next_reference_start=mate;r.template_length=insert
            r.cigartuples=cigar
            length=sum(n for op,n in cigar if op in (0,1,4,7,8)) if cigar else 75
            r.query_sequence=sequence or 'A'*length
            r.query_qualities=None if quality is None else [quality]*length
            r.set_tag('MD',str(sum(n for op,n in (cigar or []) if op==0)))
            records.append(r)
        add('paired',1000,[(4,25),(0,50)])
        add('shortClip',1000,[(4,3),(0,72)])
        add('paired',1500,[(0,75)],flag=147,mate=1000,insert=-575)
        add('unmapped',1100,None,flag=165,mate=1199)
        add('unmapped',1200,[(0,75)],flag=73,mate=1100)
        add('lowQualityUnmapped',1100,None,flag=165,mate=1199,quality=0)
        add('missingQualityUnmapped',1100,None,flag=165,mate=1199,quality=None)
        add('duplicateUnmapped',1100,None,flag=165|1024,mate=1199)
        add('qcUnmapped',1100,None,flag=165|512,mate=1199)
        add('garbageUnmapped',1100,None,flag=165,mate=1199,sequence='N'*5+'A'*70)
        add('junction',20000,[(0,50),(3,20000),(0,50)],mate=50000)
        add('junctionQC',20000,[(0,50),(3,20000),(0,50)],flag=99|512,mate=50000)
        add('leadingSkip',20000,[(3,20000),(0,50),(0,50)],mate=50000)
        records.sort(key=lambda r:r.reference_start)
        with pysam.AlignmentFile(str(bam),'wb',header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':100000}]}) as out:
            for r in records:out.write(r)
        pysam.index(str(bam))
        store=EvidenceStore(bam,cache_bytes=8*1024*1024)
        store.prefetch([('chr1',0,100000)])
        extractor=ReadExtractor(store,fasta)
        cases=[(1001,SelectionSettings(-1,minimum_clip_reads=1,minimum_clip_length=5)),
               (1001,SelectionSettings(-1,minimum_clip_reads=1,minimum_clip_length=5,include_mates=False)),
               (1001,SelectionSettings(-1,minimum_clip_reads=1,minimum_clip_length=5,unmapped_cutoff=0)),
               (20051,SelectionSettings(1,minimum_clip_reads=1,gap_size=20000)),
               (40051,SelectionSettings(-1,minimum_clip_reads=1,gap_size=20000)),
               (20001,SelectionSettings(1,minimum_clip_reads=1,gap_size=20000)),
               (40001,SelectionSettings(-1,minimum_clip_reads=1,gap_size=20000))]
        for i,(site,settings) in enumerate(cases):
            expected=self.legacy_fasta(bam,fasta,site,settings,self.base/('pairs-'+str(i)+'.fa'))
            result=extractor.prepare('chr1',site,settings)
            self.assertEqual(expected,None if result is None else result.fasta,(site,settings))
        self.assertEqual(store.metrics()['bam_fetches'],1)

    def test_large_read_sets_match_perl_sampling_and_output_order(self):
        from cicero.extraction import ReadExtractor
        bam=self.base/'sampling.bam'
        with pysam.AlignmentFile(str(self.bam),'rb') as original:
            header=original.header
        with pysam.AlignmentFile(str(bam),'wb',header=header) as output:
            for i in range(4000):
                read=pysam.AlignedSegment()
                read.query_name='sample'+str(i//3)
                read.reference_id=0;read.reference_start=99
                read.flag=(99 if i%2==0 else 147) | (512 if i%13==0 else 0)
                read.next_reference_id=0;read.next_reference_start=500
                read.cigartuples=[(4,25),(0,50)]
                read.query_sequence=('ACGTRYN'*11)[:75]
                read.query_qualities=[35]*75
                read.set_tag('MD','50')
                output.write(read)
        pysam.index(str(bam))
        settings=SelectionSettings(-1,minimum_clip_reads=1,minimum_clip_length=3)
        expected=self.legacy_fasta(bam,self.fasta,100,settings,self.base/'sampling-legacy.fa')
        result=ReadExtractor(EvidenceStore(bam),self.fasta).prepare('chr1',100,settings)
        self.assertEqual(expected,result.fasta)
        self.assertGreater(len(result.names),500)
        self.assertLess(len(result.names),2000)

if __name__=='__main__':unittest.main()
