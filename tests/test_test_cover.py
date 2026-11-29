import unittest
from itertools import combinations
from viral_pooling.test_cover import greedy_test_cover, requirements, mask_for, validate
from viral_pooling.design_comparison import optimal_eight_witness

class TestCoverTests(unittest.TestCase):
    def test_greedy_maximizes_full_remaining_requirement_gain(self):
        n,t=8,4
        pools,info=greedy_test_cover(n,t)
        universe=requirements(n)
        masks=[mask_for(p,universe) for k in range(1,t+1) for p in combinations(range(n),k)]
        remaining=(1<<len(universe))-1
        for pool,row in zip(pools,info['trace']):
            self.assertEqual(row['gain'],max((m&remaining).bit_count() for m in masks))
            remaining &= ~mask_for(pool,universe)
        self.assertEqual(remaining,0)
        self.assertEqual(info['candidate_count'],162)
        self.assertEqual(info['requirement_count'],36)

    def test_optimality_certificates_and_nonoptimal_greedy_case(self):
        for t,expected in [(1,8),(2,6),(3,4),(4,4)]:
            witness=optimal_eight_witness(t)
            validate(8,witness,t)
            self.assertEqual(len(witness),expected)
            # information + incidence lower bounds match every witness
            self.assertEqual(max((8).bit_length(),(8+t-1)//t,(16+t)//(t+1)),expected)
        self.assertEqual(len(greedy_test_cover(8,3)[0]),5)

    def test_missing_candidates_and_scalability_cap_fail_explicitly(self):
        with self.assertRaises(ValueError):greedy_test_cover(3,2,candidates=[{0,1}])
        with self.assertRaises(ValueError):greedy_test_cover(32,4,max_candidates=100)
        with self.assertRaises(ValueError):greedy_test_cover(3,2,candidates=[{3}])
        self.assertEqual(greedy_test_cover(0,1)[0],[])
        self.assertEqual(greedy_test_cover(1,1)[0],[frozenset({0})])
