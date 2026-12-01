from fractions import Fraction
from itertools import combinations
import importlib.util
import math
import random
import unittest
from viral_pooling.design import compatibility,is_clique,validate_design,gpda
from viral_pooling.research_design import (complete_cliques,titer_cliques,region_oracle,
                                         structured_gpda,dual_certificate,lp_guided_design)

class ResearchDesignTests(unittest.TestCase):
    def test_exact_pair_and_entropy_oracles_against_all_feasible_pools(self):
        rng=random.Random(311)
        for _ in range(30):
            n=7;t=rng.choice([1,2,3,4]);titers=[rng.randrange(8) for _ in range(n)]
            g=compatibility(titers,2);regions=titer_cliques(titers,2)
            groups=[frozenset(v for v in range(n) if v%3==r) for r in range(3)]
            for criterion in ['pairs','entropy']:
                pool,value=region_oracle(groups,regions,t,criterion)
                def score(p):
                    total=0
                    for group in groups:
                        s=len(group);a=len(p&group)
                        if criterion=='pairs':total+=a*(s-a)
                        elif a not in (0,s):total+=s*math.log2(s)-a*math.log2(a)-(s-a)*math.log2(s-a)
                    return total
                optimum=max(score(frozenset(p)) for k in range(t+1) for p in combinations(range(n),k) if is_clique(p,g))
                self.assertAlmostEqual(value,optimum)
                self.assertTrue(is_clique(pool,g));self.assertLessEqual(len(pool),t)
                # Every feasible clique must be contained in a supplied region.
                self.assertTrue(all(any(set(p)<=c for c in regions) for k in range(1,n+1)
                                    for p in combinations(range(n),k) if is_clique(p,g)))

    def test_full_designs_on_complete_and_titer_graphs(self):
        for n in [0,1,8,20]:
            g=compatibility([i%8 for i in range(n)],2)
            for criterion in ['pairs','entropy']:
                pools,_=structured_gpda(n,g,4,titer_cliques([i%8 for i in range(n)],2),criterion)
                validate_design(n,g,pools,4)
        n=8;g={frozenset(e) for e in combinations(range(n),2)}
        for criterion in ['pairs','entropy']:
            self.assertEqual(len(structured_gpda(n,g,4,complete_cliques(n),criterion)[0]),4)

    def test_scaled_dual_is_feasible_for_every_small_candidate(self):
        n=6;t=3;rng=random.Random(412)
        dual=[rng.random() for _ in range(n+n*(n-1)//2)]
        cert=dual_certificate(n,t,dual)
        raw=[Fraction.from_float(x) for x in dual]
        degrees=raw[:n].copy()
        for y,(u,v) in zip(raw[n:],combinations(range(n),2)):degrees[u]+=y;degrees[v]+=y
        scale=max(Fraction(1),sum(sorted(degrees,reverse=True)[:t]))
        for k in range(1,t+1):
            for choice in combinations(range(n),k):
                p=set(choice)
                value=sum(raw[v] for v in p)+sum(y for y,(u,v) in zip(raw[n:],combinations(range(n),2)) if (u in p)!=(v in p))
                self.assertLessEqual(value/scale,1)
        self.assertEqual(Fraction(*cert['rational_lower_bound']),sum(raw)/scale)

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'optional research dependency')
    def test_lp_generation_retains_feasibility_and_incumbent(self):
        n=8;g={frozenset(e) for e in combinations(range(n),2)}
        base,_=gpda(n,g,3)
        pools,info=lp_guided_design(n,g,3,base,max_rounds=10,mip_seconds=2)
        validate_design(n,g,pools,3);self.assertLessEqual(len(pools),len(base))
        self.assertLessEqual(info['certificate']['full_family_lower_bound'],4)

    def test_matched_budget_preserves_source_multisets_across_designs(self):
        from viral_pooling.benchmark import run_trial
        seq={'a':'AAAA','a2':'AAAT','b':'CCCC','b2':'CCCT','c':'GGGG','c2':'GGGT'}
        samples=[{'id':i,'haplotypes':[k,k+'2'],'frequencies':[.7,.3]} for i,k in enumerate('abc')]
        left=run_trial(seq,samples,depth=3,pool_design=[{0,1},{1,2}],observation_budget=18,coupled_sampling=True)
        right=run_trial(seq,samples,depth=3,pool_design=[{0},{1},{2}],observation_budget=18,coupled_sampling=True)
        self.assertEqual(left['observations'],18);self.assertEqual(right['observations'],18)
        self.assertEqual(left['source_multiset_sha256'],right['source_multiset_sha256'])

    def test_signature_weight_capacity_bound(self):
        from viral_pooling.research_design import signature_lower_bound
        self.assertEqual(signature_lower_bound(0,4),0)
        self.assertEqual([signature_lower_bound(8,t) for t in [1,2,3,4]],[8,6,4,4])
        self.assertEqual([signature_lower_bound(101,t) for t in [4,15,25,35]],[41,14,10,8])

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'optional research dependency')
    def test_weighted_pricing_matches_requirement_score_and_retains_G(self):
        import numpy as np
        from viral_pooling.research_design import weighted_candidates
        n=7;t=3;g=compatibility([0,1,2,4,5,6,8],2)
        dual=np.array([random.Random(i).random() for i in range(n+n*(n-1)//2)])
        for pool,value in weighted_candidates(n,g,t,dual,seed=17):
            self.assertTrue(is_clique(pool,g));self.assertLessEqual(len(pool),t)
            direct=sum(dual[v] for v in pool)+sum(y for y,(u,v) in zip(dual[n:],combinations(range(n),2)) if (u in pool)!=(v in pool))
            self.assertAlmostEqual(value,direct)

    def test_saved_full_comparison_validity_and_matched_observation_budget(self):
        import hashlib,json
        from pathlib import Path
        root=Path(__file__).resolve().parents[1]
        folder=root/'results/research_comparison'
        design=json.loads((folder/'design_comparison.json').read_text())
        recovery=json.loads((folder/'recovery_comparison.json').read_text())
        self.assertEqual(len(design['cases']),7)
        self.assertEqual(design['protocol']['data_sha256'],hashlib.sha256((root/'data/public_hcv_all/aligned.fasta').read_bytes()).hexdigest())
        for case in design['cases']:
            g={frozenset(e) for e in case['edges']}
            if case['name'].startswith('titer_model'):
                self.assertEqual(g,compatibility(case['titers'],case['threshold']))
            for name,result in case['methods'].items():
                pools=[frozenset(p) for p in result['pools']]
                validate_design(case['n'],g,pools,case['capacity'])
                self.assertEqual(result['pool_count'],len(pools))
                self.assertGreaterEqual(len(pools),case['signature_weight_lower_bound'])
        self.assertTrue(recovery['all_source_multisets_matched'])
        hashes={}
        for result in recovery['methods'].values():
            self.assertEqual(len(result['trials']),3)
            for trial in result['trials']:
                self.assertEqual(trial['observations'],13840)
                self.assertEqual(trial['assigned_observations']+trial['unassigned'],13840)
                self.assertAlmostEqual(trial['recall'],trial['correct_assignments']/13840)
                expected=hashes.setdefault(trial['seed'],trial['source_multiset_sha256'])
                self.assertEqual(trial['source_multiset_sha256'],expected)
