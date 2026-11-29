"""Native coordinate maps versus independently expanded transcript bases."""
import importlib.util
import random
import unittest

@unittest.skipUnless(importlib.util.find_spec('cicero_rust_scan'),'Rust extension not installed')
class TranscriptMaps(unittest.TestCase):
    def test_maps_match_expanded_bases_on_both_strands(self):
        from cicero_rust_scan import TranscriptMap
        rng=random.Random(20261127)
        for example in range(80):
            exons=[];start=rng.randrange(20)
            for i in range(rng.randrange(1,10)):
                end=start+rng.randrange(1,30);exons.append((start,end));start=end+rng.randrange(1,50)
            cds_start=rng.randrange(exons[0][0],exons[-1][1])
            cds_end=rng.randrange(cds_start,exons[-1][1]+1)
            for strand in ('+','-'):
                tx=TranscriptMap(exons,cds_start,cds_end,strand)
                positions=[p for a,b in exons for p in range(a+1,b+1)]
                coding=[p for p in positions if cds_start<p<=cds_end]
                if strand=='-':positions.reverse();coding.reverse()
                self.assertEqual(len(positions),tx.length)
                self.assertEqual(len(coding),tx.coding_length)
                for i,p in enumerate(positions):self.assertEqual(i,tx.cdna_index(p));self.assertEqual(p,tx.cdna_position(i))
                for i,p in enumerate(coding):self.assertEqual(i,tx.cds_index(p));self.assertEqual(p,tx.cds_position(i))
                for p in range(0,exons[-1][1]+3):
                    self.assertEqual(None if p not in positions else positions.index(p),tx.cdna_index(p))
                    self.assertEqual(None if p not in coding else coding.index(p),tx.cds_index(p))
                    for coding_only,values in ((False,positions),(True,coding)):
                        candidates=[base for base in values if abs(base-p)<=20]
                        expected=None if not candidates else min(candidates,key=lambda base:(abs(base-p),-base))
                        actual=tx.nearest_base(p,20,coding_only)
                        self.assertEqual(expected,None if actual is None else actual[0])
                self.assertIsNone(tx.cdna_position(-1));self.assertIsNone(tx.cdna_position(tx.length))

    def test_legacy_feature_boundaries_and_utr_strands(self):
        from cicero_rust_scan import TranscriptMap
        plus=TranscriptMap([(100,150),(200,250)],120,230,'+')
        minus=TranscriptMap([(100,150),(200,250)],120,230,'-')
        for pos,feature in [(99,'intergenic'),(100,'intron'),(101,'5utr'),(120,'5utr'),
                            (121,'coding'),(150,'intron'),(175,'intron'),(200,'intron'),
                            (230,'coding'),(231,'3utr'),(250,'intron'),(251,'intergenic')]:
            self.assertEqual(feature,plus.feature_legacy(pos))
            expected={'5utr':'3utr','3utr':'5utr'}.get(feature,feature)
            self.assertEqual(expected,minus.feature_legacy(pos))
