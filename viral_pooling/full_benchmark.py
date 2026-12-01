"""Evaluate all public HCV specimens; preserve the smaller historical runs."""
import argparse
import hashlib
from itertools import combinations
import json
from pathlib import Path
import time
from .benchmark import load_dataset,dataset_statistics,run_trial,aggregate
from .design import gpda,validate_design


def run(data,output,seeds=(91,92,93,94,95),depth=80):
    records,samples=load_dataset(data,public=True)
    n=len(samples)
    stats=dataset_statistics(records,samples)
    stats.update({'min_ungapped_length':min(len(s.replace('-','')) for s in records.values()),
                  'max_ungapped_length':max(len(s.replace('-','')) for s in records.values())})
    output.mkdir(parents=True,exist_ok=True)
    design_path=output/'design.json'
    if design_path.exists():
        designs=json.loads(design_path.read_text())
        if designs['specimens']!=n:raise ValueError('saved design specimen count mismatch')
    else:
        cases=[];g={frozenset(e) for e in combinations(range(n),2)}
        for t in [4,15,25,35]:
            start=time.perf_counter();pools,trace=gpda(n,g,t);elapsed=time.perf_counter()-start
            validate_design(n,g,pools,t)
            cases.append({'capacity':t,'pools':[sorted(p) for p in pools],'pool_count':len(pools),
                          'incidences':sum(map(len,pools)),'seconds':elapsed,'trace':trace,
                          'distinct_nonzero_signatures':True,
                          'lower_bound':max(n.bit_length(),(n+t-1)//t,(2*n+t)//(t+1))})
        designs={'specimens':n,'compatibility':'Complete graph assumed. No specimen-level titers or epidemiological exclusions supplied.',
                 'algorithm':'Chapter GPDA with existing tabu implementation and default bounds','cases':cases}
        design_path.write_text(json.dumps(designs,indent=2)+'\n')
    selected=next(c for c in designs['cases'] if c['capacity']==4)
    trials=[]
    result={'dataset':str(data.name),'statistics':stats,
            'alignment_sha256':hashlib.sha256((data/'aligned.fasta').read_bytes()).hexdigest(),
            'protocol':{'algorithm':'Chapter GPDA plus PD/GI/kGEM','T':4,'initial_w':2,'max_w':4,
                        'depth_per_specimen_per_pool':depth,'seeds':list(seeds),
                        'compatibility':'All pairs assumed compatible; not a measured mixing recommendation.',
                        'pooled_observations':'Independent simulated draws from source frequency estimates.',
                        'design_reused_across_seeds':True},
            'design':selected,'trials':trials}
    def save():
        result['completed_replicates']=len(trials)
        result['planned_replicates']=len(seeds)
        if trials:result['aggregate']=aggregate(trials)
        (output/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    save()
    for seed in seeds:
        trial=run_trial(records,samples,seed=seed,depth=depth,pool_design=selected['pools'],capacity=4)
        trials.append(trial);save()
        print(json.dumps({'seed':seed,'accuracy':trial['accuracy'],'seconds':trial['deconvolution_seconds'],
                          'observations':trial['observations'],'empty_samples':len(trial['deconvolution']['empty_samples'])}),flush=True)
    print(json.dumps({'statistics':stats,'aggregate':result['aggregate']},indent=2),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('data/public_hcv_all'))
    parser.add_argument('--output',type=Path,default=Path('results/public_hcv_all'))
    parser.add_argument('--depth',type=int,default=80)
    parser.add_argument('--seeds',type=int,nargs='+',default=[91,92,93,94,95])
    args=parser.parse_args();run(args.data,args.output,tuple(args.seeds),args.depth)


if __name__=='__main__':main()
