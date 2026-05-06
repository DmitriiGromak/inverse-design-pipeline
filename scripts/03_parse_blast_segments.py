import os
import re
import argparse
import yaml
import requests

def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)

def fetch_uniprot_seq(accession):
    url = f"https://www.uniprot.org/uniprotkb/{accession}.fasta"
    response = requests.get(url)
    if response.status_code == 200:
        fasta_text = response.text
        seq_lines = fasta_text.split('\n')[1:]
        sequence = ''.join(seq_lines).replace('\n', '')
        return sequence
    else:
        print(f"Failed to fetch {accession}, skipping.")
        return None

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="configs/pipeline.yaml")
parser.add_argument("--input_dir", default="data/blast_results")
parser.add_argument("--out_dir", default="data/af_inputs_short_no_pref")
parser.add_argument("--regions_file", default="data/matched_regions.txt")
args = parser.parse_args()

cfg = load_config(args.config)
ADAR1_ACC = cfg["target"]["uniprot_accession"]
ADAR1_SEQ = fetch_uniprot_seq(ADAR1_ACC)

ZALPHA_START = cfg["target"]["domain_start"]
ZALPHA_END = cfg["target"]["domain_end"]
ZALPHA_SEQ = ADAR1_SEQ[ZALPHA_START-1:ZALPHA_END] if ADAR1_SEQ else ''
MAX_EVALUE = float(cfg["blast"]["max_evalue"])

files = [f for f in os.listdir(args.input_dir) if f.endswith('.txt') and 'ncbiblast' in f]

hit_dict = []

for file in files:
    with open(os.path.join(args.input_dir, file), 'r') as f:
        lines = f.readlines()
    i = 0
    start = False
    while i < len(lines):
        line = lines[i]
        if 'Sequences producing significant alignments:' in line:
            start = True
            i += 1
            continue
        if start and line.strip():
            acc_match = re.search(r'>SP:(\S+)', line)
            if acc_match:
                acc = acc_match.group(1)
                e = None
                j = i + 1
                while j < len(lines) and 'Lambda' not in lines[j] and not lines[j].startswith('>'):
                    while 'Expect' not in lines[j]:
                        j += 1
                    e_match = re.search(r'Expect = ([\d.eE-]+)', lines[j])
                    if e_match:
                        e_str = e_match.group(1)
                        try:
                            e = float(e_str)
                        except ValueError:
                            e = 1e9
                            pass

                    curr_start = 1e9
                    seq = ""
                    curr_end = 0
                    j += 1
                    while j < len(lines) and 'Lambda' not in lines[j] and not lines[j].startswith('>') and not ('Expect' in lines[j]):
                        if lines[j].startswith('Sbjct'):
                            parts = re.split(r'\s+', lines[j].strip())
                            if len(parts) >= 4:
                                curr_start = min(int(parts[1]), curr_start)
                                seq = seq + parts[2].replace('-', '')
                                curr_end = max(int(parts[3]), curr_end)
                        j += 1

                    hit_dict.append((e, acc, curr_start, curr_end, seq))
                i = j - 1
        i += 1

sorted_hits = sorted(hit_dict)

if not os.path.exists(args.out_dir):
    os.mkdir(args.out_dir)
i = 0
with open(args.regions_file, 'w') as mr:
    for e, acc, start, end, region_seq in sorted_hits:
        if e > MAX_EVALUE:
            break
        mr.write(f">{acc}\n")
        mr.write(f"{start} {end}\n")
        combined_seq = ZALPHA_SEQ + ':' + region_seq
        wrapped_seq = '\n'.join(combined_seq[j:j+60] for j in range(0, len(combined_seq), 60))
        content = f">{acc}_{start}_{end}\n{wrapped_seq}\n"
        file_path = os.path.join(args.out_dir, f'{acc}_{start}_{end}.fasta')
        with open(file_path, 'w') as f:
            f.write(content)
        i += 1

print("Directories created and domain-specific FASTA files written successfully.")
