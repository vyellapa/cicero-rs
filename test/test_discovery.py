"""Actual Perl parity for seed selection, interval encounter order and chunking."""
import os
import json
import random
from pathlib import Path
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from cicero.discovery import prepare

ROOT=Path(__file__).resolve().parents[1]


class DiscoveryPreparation(unittest.TestCase):
    def test_gene_assignment_nearby_and_internal_policies_match_perl(self):
        from cicero.models import GeneModel
        from cicero.discovery import discovery_genes
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / 'genes.txt'
            path.write_text('A\tNM_A\tchr1\t+\t100\t800\t100\t800\t2\t100,500,\t300,800,\n'
                            'B\tNM_B\tchr1\t+\t900\t1600\t900\t1600\t1\t900,\t1600,\n'
                            'C\tNM_C\tchr1\t-\t1200\t1800\t1200\t1800\t1\t1200,\t1800,\n'
                            'D\tNM_D\tchr1\t+\t4000\t4100\t4000\t4100\t1\t4000,\t4100,\n'
                            'E\tNM_E\tchr2\t+\t300\t800\t300\t800\t1\t300,\t800,\n'
                            'F\tNM_F\tchr1\t+\t10000\t18000\t10000\t18000\t2\t10000,17000,\t10100,18000,\n')
            model = GeneModel(path)
            rng = random.Random(48)
            cases = []
            for i in range(120):
                ends = []
                for j in range(2):
                    start = rng.choice([100,300,750,950,1350,4200,6000,15000,29000]) + rng.randrange(-100,100)
                    end = start + rng.randrange(20,200)
                    ends.append(dict(tname=rng.choice(['chr1','chr1','chr2','chrM']),tstart=start,tend=end,
                                     tpos=rng.choice([start,end]),qstrand=rng.choice([-1,1])))
                cases.append(ends)
            env = dict(os.environ,PERL_HASH_SEED='0',PERL_PERTURB_KEYS='0')
            result = subprocess.run(['perl',str(ROOT/'test/support/legacy_discovery_genes.pl'),str(path),
                str(ROOT/'src/scripts/Cicero.pl')],input=json.dumps(cases),text=True,capture_output=True,env=env)
            self.assertEqual(result.returncode,0,result.stderr)
            expected = json.loads(result.stdout)
            actual = [discovery_genes(model,a,b,100000) for a,b in cases]
            self.assertEqual(expected,json.loads(json.dumps(actual)))

    def test_known_sites_excluded_overlaps_zero_depth_and_chunk_boundaries_match_perl(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)
            genome=root/'configs/genome/test.config.txt';genome.parent.mkdir(parents=True)
            excluded=root/'excluded.txt';excluded.write_text('X\n')
            known=root/'known.txt';known.write_text('chr\tpos\nchr1\t51\n')
            genome.write_text('EXCLUDED_GENES\t%s\nKNOWN_BREAKPOINTS\t%s\n'%(excluded,known))
            genes=('A\tchr1:1-100\t+\t100\t100\t2.0000\n'
                'X\tchr1:200-300\t+\t100\t100\t2\n'
                'LOW\tchr1:400-500\t+\t100\t100\t0.001\n'
                'ZERO\tchr1:600-700\t+\t100\t0\t2\n'
                'X\tchr1:800-1000\t+\t200\t100\t2\n'
                'B\tchr1:800-1000\t-\t200\t100\t2\n')
            rows=[('chr1',50,2),('chr1',51,1),('chr1',52,1),('chr1',250,9),('chr1',450,9),
                  ('chr1',650,5),('chr1',1100,5),('chr1',1200,4),('chr1',900,9),('chr2',50,8)]
            coverage=''.join('%s\t%d\t+\t%d\t2\t%d\t0\t10\t0\n'%(c,p,n,n) for c,p,n in rows)
            env=dict(os.environ,SJ_CONFIGS=str(genome.parent.parent))
            outputs=[]
            for backend in ('perl','python'):
                out=root/backend;out.mkdir()
                info=out/'sample.gene_info.txt';info.write_text(genes)
                (out/'sample.chr1.cover').write_text(coverage)
                if backend=='perl':
                    result=subprocess.run(['perl',str(ROOT/'src/scripts/prepareCiceroInput.pl'),'-o',str(out),
                        '-genome','test','-p','sample','-l','100','-s','4','-f',str(info)],env=env,capture_output=True,text=True)
                    self.assertEqual(result.returncode,0,result.stderr)
                else:
                    prepare(SimpleNamespace(output=out,sample='sample',genome_config=genome,gene_info=info,
                        read_length=100,minimum_support=2,min_ratio=.01,split_every=4,force=False))
                chunks=sorted(out.glob('sample.*.SC'))
                outputs.append([p.read_text() for p in chunks])
            self.assertEqual(outputs[0],outputs[1])
            self.assertEqual([len(text.splitlines()) for text in outputs[1]],[3,1])
            positions=[int(line.split()[1]) for text in outputs[1] for line in text.splitlines()]
            self.assertEqual(positions,[50,51,650,1100])


if __name__=='__main__':unittest.main()
