import os
import glob
import re
import argparse
import yaml
import pandas as pd
import numpy as np

expected_cols = ["design","n","mpnn","plddt","i_ptm","i_pae","rmsd","seq"]
res_metrics = []

def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)

def normalize_minmax(arr):
    arr = np.array(arr, dtype=float)
    mn = np.nanmin(arr)
    mx = np.nanmax(arr)
    if np.isclose(mx, mn):
        return np.full_like(arr, 0.5, dtype=float)
    return (arr - mn) / (mx - mn)

def clean_seq(s):
    return re.sub(r'[^A-Za-z]', '', str(s)).upper()

def find_csv_files(root):
    pattern = os.path.join(root, "**", "*.csv")
    return sorted(glob.glob(pattern, recursive=True))

def try_read_csv(path):
    try:
        df = pd.read_csv(path)
        return df
    except Exception:
        try:
            df = pd.read_csv(path, header=None)
            if df.shape[1] >= len(expected_cols):
                df.columns = expected_cols[:df.shape[1]]
            return df
        except Exception:
            return None

def extract_binders_from_df(df, target_seq_clean, thresholds):
    rows = []
    if df is None or df.shape[0] == 0:
        return rows

    for idx, row in df.iterrows():
        seq_field = None
        if "seq" in df.columns:
            seq_field = row.get("seq", None)
        if seq_field is None or pd.isna(seq_field):
            seq_field = row.iloc[-1]

        if not isinstance(seq_field, str):
            continue
        if "/" not in seq_field:
            continue

        left, right = seq_field.split("/", 1)
        left_clean = clean_seq(left)
        if target_seq_clean not in left_clean:
            continue

        binder_raw = right.strip()
        binder = clean_seq(binder_raw)
        if binder == "":
            continue

        def get_numeric(col):
            try:
                if col in df.columns:
                    v = row.get(col)
                    return float(v) if (not pd.isna(v)) else np.nan
            except Exception:
                pass
            return np.nan

        res_metrics.append({
            'plddt': get_numeric('plddt') * 100,
            'ipae': get_numeric('i_pae'),
            'rmsd': min(get_numeric('rmsd'), 10)
        })

        for metric in thresholds.keys():
            if not thresholds[metric](get_numeric(metric)):
                break
        else:
            rows.append(binder)
    return rows

parser = argparse.ArgumentParser(description="Recursive binder extractor + filter")
parser.add_argument("--config", default="configs/pipeline.yaml", help="Path to YAML config")
parser.add_argument("--root", default=".", help="Root folder to search for CSVs")
parser.add_argument("--out_fasta", default="filtered_binders.fasta", help="Output FASTA of top binders")
parser.add_argument("--target", default=None, help="Target sequence (left of '/') to match exactly")
args = parser.parse_args()

cfg = load_config(args.config)
target_seq = args.target if args.target is not None else cfg["target"]["sequence"]
min_plddt = cfg["filtering"]["min_plddt"]
max_ipae = cfg["filtering"]["max_ipae"]
max_rmsd = cfg["filtering"]["max_rmsd"]

thresholds = {
    "plddt": lambda x: x >= min_plddt,
    "i_pae": lambda x: x <= max_ipae,
    "rmsd": lambda x: x <= max_rmsd
}

target_clean = clean_seq(target_seq)
csv_files = find_csv_files(args.root)
if not csv_files:
    print(f"No CSV files found under {args.root}. Exiting.")

print(f"Found {len(csv_files)} CSV files under {args.root}. Parsing...")

all_rows = []
for p in csv_files:
    df = try_read_csv(p)
    extracted = extract_binders_from_df(df, target_clean, thresholds)
    if extracted:
        all_rows.extend(extracted)

all_rows = list(set(all_rows))
with open(args.out_fasta, "w") as fh:
    for i in range(len(all_rows)):
        fh.write(f">design_{i}\n{all_rows[i]}\n")

import matplotlib.pyplot as plt

metrics_names = ['plddt', 'ipae', 'rmsd']

plot_thresholds = {
    'plddt': [min_plddt * 100],
    'ipae': [max_ipae],
    'rmsd': [max_rmsd, 2]
}

def make_plot(vals, name):
    orig_vals = vals[:]
    vals.sort()
    if name in ['ipae', 'rmsd']:
        prefs = list(range(1, len(vals) + 1))
        x_mult = 0.9
        ha = 'right'
    else:
        prefs = list(range(len(vals), 0, -1))
        if name == 'plddt':
            x_mult = 1.005
        else:
            x_mult = 1.05
        ha = 'left'
    plt.figure()
    if name in ['ipae', 'rmsd']:
        plt.gca().invert_xaxis()
    plt.plot(vals, prefs)
    plt.xscale('log')
    plt.yscale('log')
    plt.xlabel("Threshold")
    plt.ylabel("Number")
    plt.title(f"Number of the designs which pass threshold by metric {name}")
    for thresh in plot_thresholds.get(name, []):
        plt.axvline(thresh, linestyle='--', color='r')
        if name in ['ipae', 'rmsd']:
            y = np.sum(np.array(orig_vals) <= thresh)
        else:
            y = np.sum(np.array(orig_vals) >= thresh)
        plt.plot(thresh, y, 'o', color='g')
        plt.text(thresh * x_mult, y, f'{int(y)}', va='bottom', ha=ha, color='blue')
    plt.savefig(name, dpi=300)
    plt.show()

for metric in metrics_names:
    vals = [res[metric] for res in res_metrics]
    make_plot(vals, metric)
