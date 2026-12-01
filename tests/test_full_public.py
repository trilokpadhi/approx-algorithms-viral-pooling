import hashlib
from itertools import combinations
import json
from pathlib import Path
import tempfile
import unittest
from viral_pooling.benchmark import run_trial
from viral_pooling.design import validate_design
from viral_pooling.full_public import parse_all_source
from viral_pooling.sequence import read_fasta

ROOT=Path(__file__).resolve().parents[1]

class FullPublicTests(unittest.TestCase):
    def test_all_source_files_and_every_entry_preserved(self):
        folder=ROOT/'data/public_hcv_all'
        provenance=json.loads((folder/'provenance.json').read_text())
        meta=json.loads((folder/'samples.json').read_text())
        selected=read_fasta(folder/'aligned.fasta')
        self.assertEqual(len(provenance['files']),101)
        self.assertEqual(provenance['fasta_header_records'],1584)
        self.assertEqual(provenance['sequence_entries'],1586)
        self.assertEqual(len(meta['samples']),101)
        self.assertEqual(len(selected),1586)
        self.assertEqual({len(s) for s in selected.values()},{221})
        for source,sample in zip(provenance['files'],meta['samples']):
            path=folder/source['local_filename'];body=path.read_bytes()
            self.assertEqual(hashlib.sha256(body).hexdigest(),source['sha256'])
            self.assertEqual('md5:'+hashlib.md5(body).hexdigest(),source['md5'])
            rows=parse_all_source(path)
            self.assertEqual(len(rows),len(sample['haplotypes']))
            self.assertAlmostEqual(sum(sample['frequencies']),1)
            for key,(_,sequence,_) in zip(sample['haplotypes'],rows):
                self.assertEqual(selected[key].replace('-',''),sequence.replace('-','').upper())
        self.assertEqual(set(selected),{k for s in meta['samples'] for k in s['haplotypes']})

    def test_source_exceptions_are_explicit(self):
        raw=ROOT/'data/public_hcv_all/raw'
        for sample in ['27GR','34GR']:
            rows=parse_all_source(raw/f'{sample}.fasta')
            self.assertEqual(len(rows),1);self.assertEqual(rows[0][2],100)
        rows=parse_all_source(raw/'94GR.fasta')
        self.assertEqual(len(rows),12);self.assertAlmostEqual(rows[0][2],59.37)
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'unknown.fasta';p.write_text('ACTG')
            with self.assertRaises(ValueError):parse_all_source(p)

    def test_full_designs_are_feasible(self):
        data=json.loads((ROOT/'results/public_hcv_all/design.json').read_text())
        g={frozenset(e) for e in combinations(range(101),2)}
        self.assertEqual([r['capacity'] for r in data['cases']],[4,15,25,35])
        for row in data['cases']:
            pools=[frozenset(p) for p in row['pools']]
            validate_design(101,g,pools,row['capacity'])
            self.assertEqual(len(pools),row['pool_count'])
            self.assertGreaterEqual(len(pools),row['lower_bound'])
            self.assertEqual(sum(map(len,pools)),row['incidences'])

    def test_cached_design_does_not_change_trial_results(self):
        sequences={'a':'AAAA','b':'CCCC','c':'GGGG'}
        samples=[{'id':i,'haplotypes':[k],'frequencies':[1]} for i,k in enumerate(sequences)]
        first=run_trial(sequences,samples,seed=91,depth=3)
        reused=run_trial(sequences,samples,seed=91,depth=3,pool_design=first['pool_memberships'])
        for key in ['accuracy','recall','pool_memberships','confusion_matrix_true_rows_predicted_columns','observations']:
            self.assertEqual(first[key],reused[key])
