"""Compare graph-free Test Cover and chapter GPDA on eight specimen IDs."""
import json
from itertools import combinations
from pathlib import Path
from time import perf_counter
from .design import gpda, validate_design
from .test_cover import greedy_test_cover, validate, lower_bound


def optimal_eight_witness(capacity):
    # Explicit feasible designs plus matching lower bounds certify optimum.
    if capacity == 1:
        return [frozenset([i]) for i in range(8)]
    if capacity == 2:
        return list(map(frozenset, [{0,6},{1,6},{2,7},{3,7},{4},{5}]))
    return list(map(frozenset, [{0,4,7},{1,4,5},{2,5,6},{3,6,7}]))


def main():
    n=8
    g={frozenset(e) for e in combinations(range(n),2)}
    rows=[]
    for capacity in (1,2,3,4):
        start=perf_counter(); pools,info=greedy_test_cover(n,capacity); elapsed=perf_counter()-start
        start=perf_counter(); chapter,trace=gpda(n,g,capacity); chapter_elapsed=perf_counter()-start
        witness=optimal_eight_witness(capacity)
        validate(n,witness,capacity)
        # mT >= 2n-m because at most m specimens can have weight-one signatures.
        lb=max(lower_bound(n,capacity),(2*n+capacity)//(capacity+1))
        assert len(witness)==lb
        validate_design(n,g,chapter,capacity)
        rows.append({'capacity':capacity,'candidate_count':info['candidate_count'],
                     'optimal_pool_count':lb,'optimality_certificate_pools':[sorted(p) for p in witness],
                     'graph_free':{'pools':[sorted(p) for p in pools], 'count':len(pools),
                                   'ratio_to_optimum':len(pools)/lb,'incidences':sum(map(len,pools)),
                                   'seconds':elapsed,**info},
                     'chapter_gpda':{'pools':[sorted(p) for p in chapter], 'count':len(chapter),
                                     'ratio_to_optimum':len(chapter)/lb,'incidences':sum(map(len,chapter)),
                                     'seconds':chapter_elapsed,'trace':trace},
                     'same_unordered_pool_family':set(pools)==set(chapter)})
    result={'specimens':8,'sequence_records':300,'source':'data/public_hcv_300',
            'model':'All nonempty subsets of size at most T allowed. No biological compatibility constraints. This is a restriction of the chapter model.',
            'guarantee':'Greedy Set Cover H_36 <= 1+ln(36), relative to the complete candidate family. Exact per-step maximization. No end-to-end GPDA guarantee claimed.',
            'recovery':'At T=4 both methods choose the same unordered pool family. Existing 71.77% mean recovery is from the original GPDA pool ordering, not a new independent comparison.',
            'capacities':rows}
    dest=Path('results/algorithm_comparison');dest.mkdir(parents=True,exist_ok=True)
    (dest/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps([{'T':r['capacity'],'candidates':r['candidate_count'],'OPT':r['optimal_pool_count'],
                       'greedy':r['graph_free']['count'],'chapter':r['chapter_gpda']['count']} for r in rows],indent=2))


if __name__=='__main__':main()
