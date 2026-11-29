"""Compare native breakpoint bins with encounter-ordered exhaustive searches."""
from collections import OrderedDict
import importlib.util
import random
import unittest

@unittest.skipUnless(importlib.util.find_spec('cicero_rust_scan'),'Rust extension not installed')
class NativeIndexes(unittest.TestCase):
    def test_breakpoint_bins_preserve_order_across_updates_deletes_and_swaps(self):
        from cicero_rust_scan import BreakpointIndex
        index=BreakpointIndex(10)
        rows=OrderedDict()
        rng=random.Random(20261127)
        for iteration in range(500):
            uid=rng.randrange(80)
            if rng.random()<.15:
                self.assertEqual(index.remove(uid),rows.pop(uid,None) is not None)
            else:
                row=(rng.choice(('chr1','chr2')),rng.randrange(-50,51),rng.choice(('chr1','chr2')),rng.randrange(-50,51))
                rows[uid]=row;index.insert(uid,*row)
            for swapped in (False,True):
                a,x,b,y=rng.choice(('chr1','chr2')),rng.randrange(-50,51),rng.choice(('chr1','chr2')),rng.randrange(-50,51)
                radius=rng.choice((0,1,10,25,200))
                expected=[]
                for key,(ra,rx,rb,ry) in rows.items():
                    direct=ra==a and rb==b and abs(rx-x)<radius and abs(ry-y)<radius
                    reverse=swapped and ra==b and rb==a and abs(rx-y)<radius and abs(ry-x)<radius
                    if direct or reverse:expected.append(key)
                self.assertEqual(expected,index.query(a,x,b,y,radius,swapped))
            self.assertEqual(len(rows),len(index))

    def test_strict_distance_and_reversed_duplicate_update(self):
        from cicero_rust_scan import BreakpointIndex
        index=BreakpointIndex(10)
        index.insert(7,'chr1',100,'chr2',200)
        self.assertEqual(index.query('chr1',110,'chr2',200),[])
        self.assertEqual(index.query('chr2',209,'chr1',100,10,True),[7])
        # Annotation's reversed-duplicate rule can replace the retained second
        # breakpoint; its spatial index must move while preserving encounter order.
        index.insert(7,'chr1',100,'chr2',209)
        self.assertEqual(index.query('chr1',100,'chr2',218),[7])
        self.assertEqual(index.query('chr1',100,'chr2',199),[])
