"""Exercise the real pinned constructor, exported graph and external validator."""
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'experiments'))
from run_fastcds import parse_fast


class ParserTests(unittest.TestCase):
    def test_trace_and_solution(self):
        result=parse_fast('o 4 0.01 0 0\no 3 0.02 5 0\nc BENCHMARK_ALGORITHM_SECONDS 0.1\ns 3 0.02\nv 1 2 4 \n')
        self.assertEqual(result['local_cds'],[1,2,4])
        self.assertEqual(result['incumbents'][-1]['size'],3)

    def test_rejects_size_only_output(self):
        with self.assertRaisesRegex(RuntimeError,'missing'):
            parse_fast('s 3 0.02\n')

    def test_rejects_inconsistent_membership(self):
        with self.assertRaisesRegex(RuntimeError,'cardinality'):
            parse_fast('o 3 0.01\nc BENCHMARK_ALGORITHM_SECONDS 0.1\ns 3 0.01\nv 1 2\n')


class SolverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary=tempfile.TemporaryDirectory(prefix='fastcds-test-')
        cls.folder=Path(cls.temporary.name)
        subprocess.run([sys.executable,str(ROOT/'experiments/build_fastcds.py'),'--output-dir',str(cls.folder/'integration')],check=True,capture_output=True)
        cls.fast=cls.folder/'integration/fastCDS'
        cls.interop=cls.folder/'interop'
        subprocess.run(['c++','-O2','-std=c++17',str(ROOT/'src/cds_interop.cpp'),'-o',str(cls.interop)],check=True)
        cls.upstream=cls.folder/'upstream'
        subprocess.run(['c++','-O2','-std=c++17',str(ROOT/'third_party/FastCDS/fastCDS.cpp'),'-o',str(cls.upstream)],check=True,capture_output=True)

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def test_original_id_mapping(self):
        prefix=self.folder/'component'
        result=json.loads(subprocess.check_output([str(self.interop),'prepare',str(ROOT/'tests/fixtures/preprocessing.csv'),str(prefix)],text=True))
        self.assertEqual(result,{'vertices':3,'edges':3})
        self.assertEqual(Path(str(prefix)+'.map.txt').read_text(),'2\n5\n9\n')
        self.assertEqual(Path(str(prefix)+'.fast.txt').read_text(),'3 3\n1 2\n1 3\n2 3\n')

    def test_constructor_matches_unmodified_upstream(self):
        rng=random.Random(20261121)
        for trial in range(40):
            n=rng.randrange(3,25)
            edges={(rng.randrange(v),v) for v in range(1,n)}
            for u in range(n):
                for v in range(u+1,n):
                    if rng.random()<.15:edges.add((u,v))
            graph=self.folder/'random.csv'
            graph.write_text(''.join(f'{u+1},{v+1}\n' for u,v in sorted(edges)))
            prefix=self.folder/'random'
            subprocess.run([str(self.interop),'prepare',str(graph),str(prefix)],check=True,capture_output=True)
            command=['--seed='+str(trial),'--cutoff_time=10','--only_init=1','--show_CDS=1',str(prefix)+'.fast.txt']
            expected=subprocess.check_output([str(self.upstream),*command],text=True,timeout=10)
            actual=subprocess.check_output([str(self.fast),*command],text=True,timeout=10)
            result=parse_fast(actual)
            upstream_set=list(map(int,re.findall(r'^v\s+(.*)$',expected,re.M)[-1].split()))
            self.assertEqual(result['local_cds'],upstream_set)
            solution=self.folder/'random.set';solution.write_text(' '.join(map(str,result['local_cds'])))
            checked=json.loads(subprocess.check_output([str(self.interop),'validate',str(prefix)+'.csv',str(solution)],text=True))
            self.assertTrue(checked['valid'])

    def test_local_search_export_is_valid(self):
        prefix=self.folder/'example'
        subprocess.run([str(self.interop),'prepare',str(ROOT/'examples/example15.txt'),str(prefix)],check=True,capture_output=True)
        result=parse_fast(subprocess.check_output([str(self.fast),'--seed=1','--cutoff_time=0.05','--for_small_ins=1','--show_CDS=1',str(prefix)+'.fast.txt'],text=True,timeout=10))
        solution=self.folder/'example.set';solution.write_text(' '.join(map(str,result['local_cds'])))
        checked=json.loads(subprocess.check_output([str(self.interop),'validate',str(prefix)+'.csv',str(solution)],text=True))
        self.assertTrue(checked['valid'])
        self.assertLessEqual(result['best_seconds'],.05)
        self.assertEqual(result['size'],5)

    def test_validator_rejects_false_solution(self):
        solution=self.folder/'invalid.set';solution.write_text('1\n')
        result=subprocess.run([str(self.interop),'validate',str(ROOT/'examples/example15.txt'),str(solution)],capture_output=True)
        self.assertNotEqual(result.returncode,0)


if __name__=='__main__':
    unittest.main()
