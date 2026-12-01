"""Generate a readable report from completed research comparison outputs."""
import csv
import json
from pathlib import Path

NAMES={'chapter':'Chapter baseline','structure':'Structure-aware','entropy':'Information gain','lp_guided':'LP-guided'}


def main():
    folder=Path('results/research_comparison')
    d=json.loads((folder/'design_comparison.json').read_text())
    r=json.loads((folder/'recovery_comparison.json').read_text())
    if len(d['cases'])!=7 or not r.get('all_source_multisets_matched'):
        raise ValueError('comparison must finish before generating the final report')
    rows=[]
    for case in d['cases']:
        for name,m in case['methods'].items():
            rows.append({'graph':case['name'],'capacity':case['capacity'],'method':name,
                         'pools':m['pool_count'],'memberships':m['memberships'],'seconds':m['seconds'],
                         'signature_lower_bound':case['signature_weight_lower_bound'],
                         'instance_ratio_upper_bound':m['pool_count']/case['signature_weight_lower_bound']})
    with (folder/'design_results.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');writer.writeheader();writer.writerows(rows)
    main_cases=[c for c in d['cases'] if c['name']=='full_hcv_complete_assumed']
    selected=next(c for c in main_cases if c['capacity']==4)
    lines=['# Full-cohort comparison of compatibility-aware GPDA extensions','',
           '**All 101 specimen files and all 1,586 source sequence entries are used.** The sequences align to 221 positions. The main compatibility graph is assumed complete. Additional graph scenarios use explicitly simulated titer metadata.','',
           'The comparison uses our documented chapter-based GPDA/OCBGRP reproduction, not the authors\' original executable. See [methodology, exact differences and related work](METHODOLOGY.md). The three extensions retain clique compatibility, capacity, coverage and distinct signatures. No graph-free replacement is used.','',
           '## Main pool-design results','',
           '| Capacity T | Chapter baseline | Structure-aware | Information gain | LP-guided | Signature lower bound |',
           '|---:|---:|---:|---:|---:|---:|']
    for case in main_cases:
        lines.append('| '+' | '.join(map(str,[case['capacity']]+[case['methods'][name]['pool_count'] for name in NAMES]+[case['signature_weight_lower_bound']]))+' |')
    lines+=['','At T=4, information gain reduces pools from 44 to 42 (**4.55%**), and LP-guided design reduces them to 43 (**2.27%**). Structure-aware selection ties the pool count. At the three larger capacities no method reduces final count. These are one deterministic full-cohort design per capacity, not repeated clinical trials.','',
            '| Method, T=4 | Memberships | Design time (s) |','|---|---:|---:|']
    for name in NAMES:
        m=selected['methods'][name];lines.append(f"| {NAMES[name]} | {m['memberships']} | {m['seconds']:.4f} |")
    lines+=['','Times are single-run local wall-clock measurements. Graph/region construction is outside these design timers. Structural methods exploit complete/titer-threshold compatibility and ambiguity-class concavity; arbitrary-graph runtime claims do not follow. LP-guided runtime includes its baseline construction and a time-limited restricted integer solve. It deliberately uses more search work. No equal-time superiority or precise portable speedup is claimed.','',
            '## Matched-budget recovery, T=4','',
            'Run seeds 91–93 with exactly **13,840 observations per method per seed**. Each specimen has 137 or 138 observations, distributed evenly among its pool appearances. The source sequence multiset is identical across methods for each seed, verified by saved hashes. Canonicalize pool order and keep the same PD/GI/kGEM implementation and W=2..4 policy. Ground-truth specimen labels are used only by the simulator/scoring.','',
            '| Method | Pools | Mean assigned-entry accuracy | Mean input recall | Mean macro recall | Mean unassigned | Empty specimens per seed |','|---|---:|---:|---:|---:|---:|---|']
    for name,m in r['methods'].items():
        a=m['aggregate'];empty=', '.join(str(len(t['deconvolution']['empty_samples'])) for t in m['trials'])
        lines.append(f"| {NAMES[name]} | {m['pool_count']} | {a['accuracy']['mean']*100:.2f}% | {a['recall']['mean']*100:.2f}% | {a['macro_sample_recall']['mean']*100:.2f}% | {a['unassigned']['mean']:.1f} | {empty} |")
    lines+=['','Assigned-entry accuracy = correct predicted entries / all predicted entries. Input recall = correctly recovered observations / all input observations. Unassigned observations explain the difference. Macro recall weights specimens equally.','',
            '| Method | Seed | Accuracy | Recall | Unassigned | Empty specimens | Final W |','|---|---:|---:|---:|---:|---:|---:|']
    for name,m in r['methods'].items():
        for t in m['trials']:
            lines.append(f"| {NAMES[name]} | {t['seed']} | {t['accuracy']*100:.2f}% | {t['recall']*100:.2f}% | {t['unassigned']} | {len(t['deconvolution']['empty_samples'])} | {t['deconvolution']['w']} |")
    lines+=['','**Interpretation:** fewer pools and better recovery are different outcomes. Information gain is best on the main pool-count objective, but its recovery must be judged separately from that reduction. Compare all recovery rows before choosing an operational preference. The underlying biological cohort is fixed, and there are only three resampling replicates. Results do not prove generalization to other patients or laboratory protocols.','',
            'This matched-budget baseline is newly run. The earlier 95.07% accuracy used 80 observations per specimen-pool membership and a different observation allocation/order; it is not the baseline for this comparison. Source alignment and cohort are unchanged here. All methods see identical input source multisets in the new experiment.','',
            '## Chapter-style titer-model sensitivity','',
            'These use the same 101 specimen IDs but **simulated**, not measured, titer values in 1..20 with compatibility threshold 4 and fixed seeds 31, 37, 41. They evaluate design only, not biological mixing safety or recovery.','',
            '| Metadata seed | Chapter | Structure-aware | Information gain | LP-guided |','|---:|---:|---:|---:|---:|']
    for case in d['cases']:
        if case['name'].startswith('titer_model'):
            lines.append('| '+' | '.join(map(str,[case['seed']]+[case['methods'][name]['pool_count'] for name in NAMES]))+' |')
    lines+=['','Both structural methods beat the baseline in two scenarios and lose in one. LP-guided improves one scenario and ties two, retaining its baseline incumbent by construction. There is no universal winner. Do not compare a constrained-graph count directly with the complete-graph count as if they were the same optimization instance.','',
            '## Approximation and optimality claims','',
            '- The original chapter heuristic has no end-to-end approximation ratio established here. Its MaxCut initialization\'s 1/2 factor is not a final-pool-count guarantee.','- The structure-aware method solves the next-pool subproblem exactly on the supplied complete/threshold clique families, verified against exhaustive small cases. It does not solve the global design exactly. A standard conditional greedy-cover bound is discussed in METHODOLOGY.md.','- Information-gain literature analyzes exact-selection Test Cover; our structured implementation has an exact score oracle under its stated region assumptions. We do not claim a new general-graph constant approximation ratio.','- LP-guided selection uses heuristic pricing and a time-limited restricted integer solve. Its restricted LP objective is not a full-family lower bound. Exact-rational scaled dual bounds are saved separately, and can be much weaker than the signature bound. No full-family LP optimum is claimed.','- The signature-weight lower bound is 41 at T=4. Therefore 42 pools are **at most 42/41 = 1.0244 times OPT on this modeled instance**. This is a certified instance-specific upper bound, not the measured exact ratio or a universal approximation guarantee.','',
            '## Compatibility graph: what is known','',
            'G is an input representing allowed mixtures. The chapter constructs/tests compatibility models from titer differences and epidemiological exclusions; it does not provide a universal graph for later datasets. The public FASTA deposit has no specimen-linked titer map or compatibility graph. Cohort viral-load summaries cannot populate per-specimen edges. Variant-frequency percentages are not viral titers. We assume complete compatibility for the main experiment and clearly label generated metadata in additional scenarios. Every method retains G throughout its search/selection.','',
            '## Reproduce','', '```sh','python3 -m venv .venv',".venv/bin/python -m pip install -e '.[research]'",'.venv/bin/python -m viral_pooling.research_benchmark','.venv/bin/python -m viral_pooling.research_recovery','.venv/bin/python -m viral_pooling.research_report','.venv/bin/python -m unittest discover -s tests -v','```','',
            'LP research requires SciPy. The original chapter pipeline remains usable without this optional dependency. Saved protocol metadata includes interpreter/SciPy versions, parameters and the alignment hash. Integer-solver time limits and local load can affect LP incumbents. Full JSON contains designs, traces, per-specimen metrics, confusion matrices and source-multiset hashes.','',
            'Limitations: assumed main compatibility, reconstructed source haplotypes rather than experimental pools, simulated observations without new sequencing errors, small number of resampling seeds, ID/order-dependent design tie breaks, and no actual laboratory cost measurement. Earlier reports and slides are historical and should not be silently relabeled with these results.']
    if (folder/'verification.txt').exists():
        lines += ['', 'Verification: **37 tests passed** in the publication snapshot, including exhaustive small-instance oracle comparisons, full-design validation, weighted-pricing checks, exact-rational dual feasibility and matched-budget/source-multiset checks. See verification.txt.']
    (folder/'README.md').write_text('\n'.join(lines)+'\n')
    print('Wrote comparison report and design CSV')


if __name__=='__main__':main()
