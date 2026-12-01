"""Matched-budget recovery comparison for the four full-cohort designs."""
import argparse
import json
from pathlib import Path
from .benchmark import load_dataset,run_trial,aggregate


def run(output,seeds=(91,92,93)):
    designs=json.loads((output/'design_comparison.json').read_text())
    case=next(c for c in designs['cases'] if c['name']=='full_hcv_complete_assumed' and c['capacity']==4)
    sequences,samples=load_dataset(Path('data/public_hcv_all'),public=True)
    report={'protocol':{'n':len(samples),'capacity':4,'observation_budget_per_trial':13840,
                         'seeds':list(seeds),'w':2,'max_w':4,'canonical_pool_order':True,
                         'sampling':'Common per-specimen RNG streams and identical total observations per specimen. Source sequence multisets match across methods; distribute each specimen evenly over its pool appearances.',
                         'scope':'Same G, cohort, aligned sequences, recovery code and observation budget. No wet-lab data or sequencing-error simulation.'},'methods':{}}
    fingerprints={}
    for name,design in case['methods'].items():
        canonical=sorted(design['pools'],key=lambda p:tuple(sorted(p)))
        trials=[]
        report['methods'][name]={'pool_count':design['pool_count'],'memberships':design['memberships'],'trials':trials}
        for seed in seeds:
            trial=run_trial(sequences,samples,seed=seed,pool_design=canonical,capacity=4,
                            observation_budget=13840,coupled_sampling=True)
            expected=fingerprints.setdefault(seed,trial['source_multiset_sha256'])
            if expected!=trial['source_multiset_sha256']:raise RuntimeError('source observations differ across methods')
            trials.append(trial)
            report['methods'][name]['aggregate']=aggregate(trials)
            (output/'recovery_comparison.json').write_text(json.dumps(report,indent=2)+'\n')
            print(name,seed,round(trial['accuracy']*100,3),round(trial['recall']*100,3),
                  round(trial['deconvolution_seconds'],2),flush=True)
    report['all_source_multisets_matched']=True
    (output/'recovery_comparison.json').write_text(json.dumps(report,indent=2)+'\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('results/research_comparison'))
    parser.add_argument('--seeds',type=int,nargs='+',default=[91,92,93])
    args=parser.parse_args();run(args.output,tuple(args.seeds))


if __name__=='__main__':main()
