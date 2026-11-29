"""Deterministic 300-record public HCV subset and repeatable evaluation."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
from .benchmark import load_dataset, run_trial, aggregate, dataset_statistics
from .sequence import read_fasta, write_fasta


def quotas(counts, total):
    if total < len(counts) or total > sum(counts) or min(counts) < 1:
        raise ValueError('total must retain at least one record per specimen')
    # Reserve one per specimen, then allocate the remainder proportionally to
    # remaining source records using the largest-remainder method.
    remaining = total - len(counts)
    available = [n - 1 for n in counts]
    denominator = sum(available)
    values = [remaining * n / denominator if denominator else 0 for n in available]
    result = [1 + math.floor(x) for x in values]
    order = sorted(range(len(counts)), key=lambda i: (-(values[i] - math.floor(values[i])), i))
    for i in order[:total - sum(result)]:
        result[i] += 1
    return result


def prepare(source, destination, total=300, selection_seed=300):
    records, samples = load_dataset(source, public=True)
    allocation = quotas([len(s['haplotypes']) for s in samples], total)
    rng = random.Random(selection_seed)
    chosen, subset_samples, audit = {}, [], []
    for sample, count in zip(samples, allocation):
        indices = sorted(rng.sample(range(len(sample['haplotypes'])), count))
        keys = [sample['haplotypes'][i] for i in indices]
        weights = [sample['frequencies'][i] for i in indices]
        mass = sum(weights)
        if mass <= 0:
            raise ValueError('selected specimen has zero frequency mass')
        chosen.update({key: records[key].replace('-', '') for key in keys})
        subset_samples.append(dict(sample, haplotypes=keys, frequencies=[v / mass for v in weights]))
        audit.append({'source_sample': sample['source_sample'], 'source_count': len(sample['haplotypes']),
                      'selected_count': count, 'retained_frequency_mass': mass, 'selected_ids': keys})
    destination.mkdir(parents=True, exist_ok=True)
    write_fasta(destination / 'unaligned.fasta', chosen)
    version = subprocess.run(['mafft', '--version'], capture_output=True, text=True, check=True)
    with (destination / 'aligned.fasta').open('w') as output:
        subprocess.run(['mafft', '--auto', '--thread', '1', str(destination / 'unaligned.fasta')],
                       stdout=output, stderr=subprocess.PIPE, text=True, check=True)
    aligned = read_fasta(destination / 'aligned.fasta')
    assert len(aligned) == total and all(aligned[k].replace('-', '') == value for k, value in chosen.items())
    metadata = {'synthetic': False, 'pooled_reads_simulated': True,
                'limit_interpretation': '300 sequence records from 8 specimens; professor unit remains unconfirmed',
                'source_doi': '10.5281/zenodo.3266795', 'license': 'CC-BY-4.0',
                'selection_seed': selection_seed, 'selection': 'One record reserved per specimen, proportional largest-remainder allocation of remaining records, uniform sampling without replacement within each specimen. No outcome-based selection.',
                'source_alignment_sha256': hashlib.sha256((source / 'aligned.fasta').read_bytes()).hexdigest(),
                'alignment': {'program': version.stderr.strip() or version.stdout.strip(), 'arguments': ['--auto', '--thread', '1'],
                              'aligned_length': len(next(iter(aligned.values()))),
                              'sha256': hashlib.sha256((destination / 'aligned.fasta').read_bytes()).hexdigest()},
                'samples': subset_samples, 'selection_audit': audit}
    (destination / 'samples.json').write_text(json.dumps(metadata, indent=2) + '\n')


def evaluate(data, output):
    records, samples = load_dataset(data, public=True)
    trials = [run_trial(records, samples, seed=seed) for seed in (91, 92, 93, 94, 95)]
    sensitivity = [run_trial(records, samples, seed=91, w=w, max_w=w) for w in (1, 2, 3)]
    result = {'limit_interpretation': '300 sequence records from 8 specimens; professor unit remains unconfirmed',
              'statistics': dataset_statistics(records, samples),
              'protocol': {'depth_per_specimen_per_pool': 80, 'T': 4, 'initial_w': 2, 'max_w': 4,
                           'compatibility': 'Complete graph assumed; no measured titers or epidemiological exclusions',
                           'selection_seed': 300, 'sampling_seeds': [91, 92, 93, 94, 95]},
              'trials': trials, 'aggregate': aggregate(trials), 'fixed_w_sensitivity': sensitivity}
    output.mkdir(parents=True, exist_ok=True)
    (output / 'result.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'statistics': result['statistics'], 'aggregate': result['aggregate'],
                      'per_seed': [(t['seed'], t['correct_assignments'], t['observations'], t['deconvolution']['w']) for t in trials],
                      'fixed_w': [(t['requested_w'], t['accuracy'], t['deconvolution']['empty_samples']) for t in sensitivity]}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare', action='store_true', help='select exactly 300 source records and realign with MAFFT')
    parser.add_argument('--source', type=Path, default=Path('data/public_hcv'))
    parser.add_argument('--data', type=Path, default=Path('data/public_hcv_300'))
    parser.add_argument('--output', type=Path, default=Path('results/public_hcv_300'))
    args = parser.parse_args()
    if args.prepare:
        prepare(args.source, args.data)
    evaluate(args.data, args.output)


if __name__ == '__main__':
    main()
