import argparse, glob, json, inspect, sys
from collections import defaultdict
from statistics import mean
import yaml
import matplotlib.pyplot as plt
import numpy as np
from pdockq_solo import compute_metrics

def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)

metrics_names = ['pdockq', 'res_pairs']

p = argparse.ArgumentParser()
p.add_argument('mask_index', type=int, choices=[0,1])
p.add_argument('dir')
p.add_argument('--config', default='configs/pipeline.yaml')
p.add_argument('--save', '-s', help='Save computed metrics to JSON')
p.add_argument('--load', '-l', help='Load metrics from JSON and skip computing')
p.add_argument('--ranges', '-r', help='Ranges TXT with >ACCESSION and start end lines')
args = p.parse_args()

cfg = load_config(args.config)
sc = cfg['scoring']
masks = [
    ("_full_data_", "_model_", ".cif", sc['af3_pae_cutoff'], sc['af3_dist_cutoff']),
    ("_scores_", "_relaxed_", ".pdb", sc['af2_pae_cutoff'], sc['af2_dist_cutoff'])
]
chain_a_range = [cfg['target']['scoring_start'], cfg['target']['scoring_end']]
min_res_pairs = sc['min_res_pairs']

mask_json, mask_model, mask_format, pae_cutoff, dist_cutoff = masks[args.mask_index]
base_is_acc = bool(args.ranges)

def parse_ranges(fn):
    if not fn: return {}
    d=defaultdict(list)
    cur=None
    for line in open(fn):
        s=line.strip()
        if not s: continue
        if s.startswith('>'):
            cur=s[1:].strip().lower()
        else:
            if cur:
                parts=s.split()
                if len(parts)>=2:
                    d[cur].append((int(parts[0]), int(parts[1])))
    return d

ranges = parse_ranges(args.ranges)

def try_compute(scorefn, pdb_guess, region=None):
    kws = {'scorefn': scorefn, 'pdbfn': pdb_guess, 'pae_cutoff': pae_cutoff, 'dist_cutoff': dist_cutoff}
    if region is None:
        return compute_metrics(scorefn, pdb_guess, pae_cutoff, dist_cutoff)
    return compute_metrics(scorefn, pdb_guess, pae_cutoff, dist_cutoff, {'A': chain_a_range, 'B':[region[0],region[1]]})

if args.load:
    data = json.load(open(args.load))
    res_metrics = [(item['metrics']['pdockq'], item['id']) for item in data if item['metrics']['res_pairs'] >= min_res_pairs]
    id_map = {item['id']: item['metrics'] for item in data}
else:
    groups = defaultdict(list)
    score_glob = f"{args.dir}/*/*{mask_json}*.json"
    for scorefn in glob.glob(score_glob):
        base = scorefn.rsplit(mask_json, 1)[0].lower()
        pdb_guess = scorefn.replace(mask_json, mask_model).rsplit(".json",1)[0] + mask_format
        try:
            _ = open(scorefn)
        except Exception:
            continue
        print(pdb_guess, scorefn)
        if ranges:
            matched = [acc for acc in ranges.keys() if acc in base]
            if not matched:
                try:
                    metrics = try_compute(scorefn, pdb_guess, None)['A-B']
                    groups[base].append(metrics)
                except Exception:
                    pass
            else:
                for acc in matched:
                    for region in ranges[acc]:
                        try:
                            metrics = try_compute(scorefn, pdb_guess, region)['A-B']
                        except Exception:
                            continue
                        groups[acc].append(metrics)

            print(base, metrics)
        else:
            try:
                metrics = try_compute(scorefn, pdb_guess, None)['A-B']
            except Exception as e:
                continue
            groups[base].append(metrics)

    res_metrics = []
    id_map = {}
    for key, vals in groups.items():
        if not vals: continue
        best = {}
        for metric in metrics_names:
            mvals = [v.get(metric, 0) for v in vals]
            best[metric] = (min(mvals) if metric == 'ipae' else max(mvals))
        if best['res_pairs'] < min_res_pairs:
            continue
        id_map[key] = best
        res_metrics.append((best['pdockq'], key))

    if args.save:
        out = [{'id':k, 'metrics':v} for k,v in id_map.items()]
        json.dump(out, open(args.save, 'w'), indent=2)

res_metrics.sort()
for score, acc in res_metrics[::-1]:
    print(acc, score)
