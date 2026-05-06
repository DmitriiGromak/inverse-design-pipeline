import argparse, glob, json, inspect, sys
from collections import defaultdict
from statistics import mean
import yaml
import matplotlib.pyplot as plt
import numpy as np
from metrics import compute_metrics

def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)

metrics_names = ['ipsae', 'pdockq', 'pdockq2', 'iptm']
thresholds = {
    'iplddt': [80, 85],
    'ipae': [5, 3],
    'ipsae': [0.3, 0.5],
    'pdockq': [0.23, 0.5],
    'pdockq2': [0.23, 0.5],
    'iptm': [0.6, 0.6]
}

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
    res_metrics = [item['metrics'] for item in data]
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
            print(matched)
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
        else:
            try:
                metrics = try_compute(scorefn, pdb_guess, None)['A-B']
            except Exception as e:
                continue
            print(base, metrics)
            groups[base].append(metrics)

    res_metrics = []
    id_map = {}
    for key, vals in groups.items():
        if not vals: continue
        best = {}
        for metric in metrics_names:
            mvals = [v.get(metric, 0) for v in vals]
            best[metric] = (min(mvals) if metric == 'ipae' else max(mvals))
        id_map[key] = best
        res_metrics.append(best)

    if args.save:
        out = [{'id':k, 'metrics':v} for k,v in id_map.items()]
        json.dump(out, open(args.save, 'w'), indent=2)

def check_metrics(best_metrics, ind):
    for metric, val in best_metrics.items():
        if metric == 'pdockq':
            continue
        if metric == 'ipae':
            if val > thresholds[metric][ind]: return False
        else:
            if val < thresholds[metric][ind]: return False
    return True

base_list = set()
top_list = set()
all_list = set()
for key, best_metrics in id_map.items():
    if not ranges:
        acc = key.split('/')[3 - args.mask_index].split('_')[1 - args.mask_index]
    else:
        acc = key
    all_list.add(acc)
    if check_metrics(best_metrics, 0): base_list.add(acc)
    if check_metrics(best_metrics, 1): top_list.add(acc)

print(f"Total entries: {len(all_list)}  base_count:{len(base_list)} top_count:{len(top_list)}")
with open("base.txt", "w") as f:
    for acc in base_list:
        f.write(acc + '\n')

with open("top.txt", "w") as f:
    for acc in top_list:
        f.write(acc + '\n')

def make_plot(vals, name):
    orig = vals[:]
    vals = sorted(vals)
    if name == 'ipae':
        prefs = list(range(1, len(vals)+1)); x_mult=0.9; ha='right'
    else:
        prefs = list(range(len(vals), 0, -1)); x_mult = 1.005 if name=='iplddt' else 1.05; ha='left'
    plt.figure()
    if name == 'ipae': plt.gca().invert_xaxis()
    plt.plot(vals, prefs)
    plt.xscale('log'); plt.yscale('log')
    plt.xlabel("Threshold"); plt.ylabel("Number")
    plt.title(f"Number of the designs which pass threshold by metric {name}")
    for thresh in thresholds.get(name, []):
        plt.axvline(thresh, linestyle='--', color='r')
        if name == 'ipae':
            y = int(np.sum(np.array(orig) <= thresh))
        else:
            y = int(np.sum(np.array(orig) >= thresh))
        plt.plot(thresh, y, 'o')
        plt.text(thresh * x_mult, y, f'{y}', va='bottom', ha=ha)
    plt.savefig(name + '.png', dpi=300)
    plt.show()

for metric in metrics_names:
    vals = [r[metric] for r in res_metrics]
    if vals:
        make_plot(vals, metric)
