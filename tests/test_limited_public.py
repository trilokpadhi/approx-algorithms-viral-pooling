import json
from pathlib import Path
import unittest
from viral_pooling.limited_public import quotas
from viral_pooling.sequence import read_fasta

ROOT=Path(__file__).resolve().parents[1]

class LimitedPublicTests(unittest.TestCase):
    def test_capacity_allocation(self):
        self.assertEqual(quotas([1,1,1],3),[1,1,1])
        counts=[16,70,35,24,20,5,54,114]
        q=quotas(counts,300)
        self.assertEqual(sum(q),300)
        self.assertTrue(all(1<=a<=b for a,b in zip(q,counts)))
        with self.assertRaises(ValueError): quotas(counts,7)
        with self.assertRaises(ValueError): quotas(counts,339)

    def test_committed_subset_lineage(self):
        folder=ROOT/'data/public_hcv_300'
        metadata=json.loads((folder/'samples.json').read_text())
        source=read_fasta(ROOT/'data/public_hcv/aligned.fasta')
        selected=read_fasta(folder/'aligned.fasta')
        self.assertEqual(len(selected),300)
        ids=[k for sample in metadata['samples'] for k in sample['haplotypes']]
        self.assertEqual(len(ids),len(set(ids)))
        self.assertEqual(set(ids),set(selected))
        for k,s in selected.items():self.assertEqual(s.replace('-',''),source[k].replace('-',''))
        for sample in metadata['samples']:self.assertAlmostEqual(sum(sample['frequencies']),1)

    def test_presentation_metrics_match_new_results(self):
        result=json.loads((ROOT/'results/public_hcv_300/result.json').read_text())
        slides=json.loads((ROOT/'presentation/slides.json').read_text())
        title=f"Mean assignment accuracy is {100*result['aggregate']['accuracy']['mean']:.2f}%"
        found=[s for s in slides if s['title']==title]
        self.assertEqual(len(found),1)
        for row,trial in zip(found[0]['rows'],result['trials']):
            self.assertEqual(row[1],f"{trial['correct_assignments']}/1040")
