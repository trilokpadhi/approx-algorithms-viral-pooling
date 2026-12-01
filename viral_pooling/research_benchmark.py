"""Full HCV design comparison; scenario graphs and assumptions are explicit."""
import argparse
import hashlib
from itertools import combinations
import json
from pathlib import Path
import platform
import random
import time
from .benchmark import load_dataset
from .design import gpda,compatibility,validate_design
from .research_design import complete_cliques,titer_cliques,structured_gpda,lp_guided_design,signature_lower_bound


def run(output,include_scenarios=True):
    import scipy
    records,samples=load_dataset(Path('data/public_hcv_all'),public=True)
    n=len(samples);output.mkdir(parents=True,exist_ok=True)
    scenarios=[{'name':'full_hcv_complete_assumed','kind':'public_specimen_IDs_assumed_compatibility',
                'g':{frozenset(e) for e in combinations(range(n),2)},'cliques':complete_cliques(n),
                'capacities':[4,15,25,35]}]
    if include_scenarios:
        for seed in [31,37,41]:
            rng=random.Random(seed);titers=[rng.randint(1,20) for _ in range(n)]
            scenarios.append({'name':f'titer_model_seed{seed}','kind':'simulated_metadata_on_public_specimen_IDs',
                              'g':compatibility(titers,4),'cliques':titer_cliques(titers,4),
                              'capacities':[15],'titers':titers,'threshold':4,'seed':seed})
    report={'protocol':{'specimen_files':n,'sequence_entries':len(records),'alignment_columns':len(next(iter(records.values()))),
                         'python':platform.python_version(),'scipy':scipy.__version__,
                         'baseline_design_sha256':hashlib.sha256(Path('viral_pooling/design.py').read_bytes()).hexdigest(),
                         'research_design_sha256':hashlib.sha256(Path('viral_pooling/research_design.py').read_bytes()).hexdigest(),
                         'baseline':'Existing chapter-based GPDA/OCBGRP, with documented executable interpretations and search bounds; not original author binary.',
                         'lp_round_limit':30,'restricted_mip_seconds':10,
                         'ranking':'Pool count primary; runtime, memberships and recovery secondary. Same G and T within each row.',
                         'data_sha256':hashlib.sha256(Path('data/public_hcv_all/aligned.fasta').read_bytes()).hexdigest()},'cases':[]}
    def save():(output/'design_comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    save()
    for scenario in scenarios:
        g=scenario['g'];regions=scenario['cliques']
        for t in scenario['capacities']:
            case={k:v for k,v in scenario.items() if k not in ['g','cliques','capacities']}
            case.update({'n':n,'capacity':t,'edges':[sorted(e) for e in sorted(g,key=lambda e:tuple(sorted(e)))],
                         'regions':[sorted(c) for c in regions],
                         'basic_lower_bound':max(n.bit_length(),(n+t-1)//t,(2*n+t)//(t+1)),
                         'signature_weight_lower_bound':signature_lower_bound(n,t),'methods':{}})
            def record(name,pools,info,seconds):
                validate_design(n,g,pools,t)
                case['methods'][name]={'pool_count':len(pools),'memberships':sum(map(len,pools)),
                                       'seconds':seconds,'pools':[sorted(p) for p in pools],
                                       'valid':True,'diagnostics':info}
                print(scenario['name'],t,name,len(pools),round(seconds,3),flush=True)
            start=time.perf_counter();base,info=gpda(n,g,t);base_seconds=time.perf_counter()-start
            record('chapter',base,{'trace':info},base_seconds)
            for name,criterion in [('structure','pairs'),('entropy','entropy')]:
                start=time.perf_counter();pools,info=structured_gpda(n,g,t,regions,criterion)
                record(name,pools,info,time.perf_counter()-start)
            start=time.perf_counter();pools,info=lp_guided_design(n,g,t,base)
            record('lp_guided',pools,info,base_seconds+time.perf_counter()-start)
            report['cases'].append(case);save()
    print('Completed',len(report['cases']),'matched design cases',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('results/research_comparison'))
    parser.add_argument('--main-only',action='store_true')
    args=parser.parse_args();run(args.output,not args.main_only)


if __name__=='__main__':main()
