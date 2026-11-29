"""Preserve the Perl mapper's order-sensitive contig selection without Perl."""
from collections import Counter
from copy import deepcopy
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest
from cicero.alignments import read_fasta,read_psl,results
from cicero.mapping import Mapper

ROOT=Path(__file__).resolve().parents[1]


class LegacyContigOrder(unittest.TestCase):
    def test_native_hash_growth_and_copy_match_perl(self):
        from cicero_rust_scan import legacy_hash_order
        rng=random.Random(1091)
        cases=[]
        for n in [0,1,4,7,8,9,15,16,20,31,32,33,64,129,511]:
            for copies in (0,1,2):
                keys=['Contig%d'%i for i in range(1,n+1)]
                rng.shuffle(keys)
                if keys:keys+=rng.choices(keys,k=min(10,len(keys)))
                cases.append([keys,copies])
        source='use JSON::PP; my $x=decode_json(do{local $/;<STDIN>}); my @r; for my $case (@$x){my $h={}; for(@{$case->[0]}){$h->{$_}=1;} for(1..$case->[1]){my %copy=%$h; $h=\\%copy;} push @r,[keys %$h];} print encode_json(\\@r);'
        result=subprocess.run(['perl','-e',source],input=json.dumps(cases),text=True,capture_output=True,
            env=dict(os.environ,PERL_HASH_SEED='0',PERL_PERTURB_KEYS='0'))
        self.assertEqual(result.returncode,0,result.stderr)
        expected=json.loads(result.stdout)
        self.assertEqual(expected,[legacy_hash_order(keys,copies) for keys,copies in cases])

    def test_real_multi_contig_choice_matches_frozen_perl(self):
        fixture=ROOT/'test/data/discovery-order'
        contig=fixture/'contigs.fa'
        rows=results(read_psl(fixture/'contigs.fa.psl'))
        sequences=read_fasta(contig)
        lookup={}
        for path in fixture.glob('*.fa.psl'):
            query=Path(str(path)[:-4])
            lookup[(query.read_bytes(),query.name.startswith('overhang-'))]=results(read_psl(path))
        class Tools:
            def map(self,path,minimum_hit=25,overhang=False):
                return deepcopy(lookup[(Path(path).read_bytes(),overhang)])
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)/'contigs.fa';path.write_bytes(contig.read_bytes())
            actual=Mapper(Tools()).select(path,sequences,rows,'chr12',76056130,-1,126)
        got=Counter((sv['first_bp']['tname'],sv['first_bp']['tpos'],sv['second_bp']['tname'],
                     sv['second_bp']['tpos'],sv['junc_seq']) for sv in actual)
        expected=json.loads((fixture/'expected.json').read_text())
        wanted=Counter()
        for kind in ('fusion','internal'):
            for line in expected[kind]:
                f=line.split('\t');wanted[(f[8],int(f[5]),f[19],int(f[6]),f[17])]+=1
        self.assertEqual(wanted,got)
        fusion=[sv for sv in actual if sv['first_bp']['tname']!=sv['second_bp']['tname']]
        self.assertEqual([sv['contig_name'] for sv in fusion],['Contig4'])


if __name__=='__main__':unittest.main()
