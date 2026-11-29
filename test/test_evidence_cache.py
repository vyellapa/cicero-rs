"""Native cache parity, filter isolation, interval bounds and byte eviction."""
import importlib.util
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parent))
import test_pysam_scan as fixtures
import pysam
from cicero.evidence import EvidenceStore, ReadProfile, RAW_READS, LEGACY_DEPTH, LEGACY_GENE_COUNTS
from cicero_scan.core import gene_counts, span_depths


@unittest.skipUnless(importlib.util.find_spec('cicero_rust_scan'),'Rust extension not installed')
class EvidenceCache(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fixtures.ScanEquivalence.setUpClass()
        cls.fixture=fixtures.ScanEquivalence
    @classmethod
    def tearDownClass(cls):
        fixtures.ScanEquivalence.tearDownClass()

    def test_cached_subsets_preserve_bam_encounter_order_and_flags(self):
        f=self.fixture
        store=EvidenceStore(f.bam,cache_bytes=8*1024*1024)
        store.prefetch([('chr1',0,9000)])
        profiles=[RAW_READS,LEGACY_DEPTH,LEGACY_GENE_COUNTS,ReadProfile(require_flags=16),ReadProfile(min_mapq=61)]
        with pysam.AlignmentFile(str(f.bam),'rb') as bam:
            for profile in profiles:
                for start,end in [(0,1),(0,100),(90,100),(99,100),(100,200),(1900,2000),(5300,5301),(5800,6000),(7100,7200)]:
                    expected=[(r.query_name,r.flag,r.reference_start) for r in bam.fetch('chr1',start,end)
                              if not r.flag&profile.exclude_flags and r.flag&profile.require_flags==profile.require_flags
                              and r.mapping_quality>=profile.min_mapq]
                    actual=[(r.name,r.flag,r.start0) for r in store.reads('chr1',start,end,profile)]
                    self.assertEqual(expected,actual,(profile,start,end))
        self.assertEqual(store.metrics()['bam_fetches'],1)
        self.assertGreater(store.metrics()['filtered_views'],0)
        self.assertLessEqual(store.metrics()['cache_bytes'],store.metrics()['cache_limit'])

    def test_depth_and_gene_counts_keep_distinct_filter_profiles(self):
        f=self.fixture
        store=EvidenceStore(f.bam)
        store.prefetch([('chr1',0,9000)])
        positions=list(range(1,9001))
        intervals=[(i,s,s+99) for i,s in enumerate(range(1,9000,100))]
        with pysam.AlignmentFile(str(f.bam),'rb') as bam:
            expected=span_depths(bam,'chr1',positions)
            self.assertEqual(expected,store.depths('chr1',positions))
            self.assertEqual([n for i,n in gene_counts(bam,'chr1',intervals)],store.gene_counts('chr1',[(s,e) for _,s,e in intervals]))
        # Repeating after differently filtered requests must retain duplicates
        # and secondary/QC-failed reads in depth where legacy CICERO includes them.
        self.assertEqual(expected,store.depths('chr1',positions))
        self.assertEqual(store.metrics()['bam_fetches'],1)

    def test_eviction_and_oversized_entries_do_not_drop_reads(self):
        f=self.fixture
        no_cache=EvidenceStore(f.bam,cache_bytes=0)
        normal=EvidenceStore(f.bam,cache_bytes=12000)
        for store in (no_cache,normal):
            for start,end in [(0,500),(3000,4000),(0,9000),(0,500)]:
                with pysam.AlignmentFile(str(f.bam),'rb') as bam:
                    expected=[r.query_name for r in bam.fetch('chr1',start,end)]
                self.assertEqual(expected,[r.name for r in store.reads('chr1',start,end)])
                self.assertLessEqual(store.metrics()['cache_bytes'],store.metrics()['cache_limit'])
        self.assertGreater(no_cache.metrics()['oversized_entries'],0)

    def test_interval_index_preserves_input_order_and_endpoint_conventions(self):
        from cicero_rust_scan import IntervalIndex
        values=[(8,10,99),(1,5,17),(3,8,4)]
        closed=IntervalIndex(values,True)
        half=IntervalIndex(values,False)
        self.assertEqual(closed.query(8,8),[99,4])
        self.assertEqual(half.query(8,9),[99])
        self.assertEqual(half.query(8,8),[])
        self.assertEqual(closed.covering(3,5),[17,4])

    def test_rejects_queries_outside_native_window(self):
        from cicero_rust_scan import EvidenceReader
        window=EvidenceReader(str(self.fixture.bam)).window('chr1',100,200)
        with self.assertRaises(ValueError):window.records(90,110)
        with self.assertRaises(ValueError):window.span_index().depths([100])

if __name__=='__main__':unittest.main()
