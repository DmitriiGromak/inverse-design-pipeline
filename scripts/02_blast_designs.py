import os
import re
import time
import argparse
import yaml
import requests
from pathlib import Path
from requests.exceptions import HTTPError

EBI_BASE = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"

def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)

def read_fasta(path):
    recs = []
    name = None
    seqbuf = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(seqbuf)))
                name = line[1:].strip()
                seqbuf = []
            else:
                seqbuf.append(line.strip())

    if name is not None:
        recs.append((name, "".join(seqbuf)))
    return recs

def submit_blast(seq, email, program="blastp", database="uniprotkb_swissprot"):
    seq_clean = re.sub(r'[^A-Za-z]', '', seq).upper()
    if len(seq_clean) < 1:
        raise ValueError("Query empty after cleaning!")

    url = EBI_BASE + "/run"
    data = {
        "sequence": seq_clean,
        "program": program,
        "database": database,
        "stype": "protein",
        "email": email
    }
    headers = {
        "User-Agent": f"motif2Zalpha-pipeline/1.0 ({email})",
        "From": email,
        "Accept": "*/*"
    }
    r = requests.post(url, data=data, headers=headers, timeout=60)
    try:
        r.raise_for_status()
    except HTTPError:
        print("EBI submission failed:", r.status_code)
        print("Server message:\n", r.text)
        raise
    jobid = r.text.strip()
    return jobid

def get_status(jobid):
    url = f"{EBI_BASE}/status/{jobid}"
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    return r.text.strip()

def get_result_types(jobid):
    url = f"{EBI_BASE}/resulttypes/{jobid}"
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    return r.json()

def fetch_result(jobid, result_id):
    url = f"{EBI_BASE}/result/{jobid}/{result_id}"
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    return r.text

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="configs/pipeline.yaml")
    parser.add_argument("--fasta", default="data/binders/top_binders.fasta")
    parser.add_argument("--out_dir", default="data/blast_results")
    args = parser.parse_args()

    cfg = load_config(args.config)
    blast_cfg = cfg["blast"]
    email = os.environ["EBI_EMAIL"]
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if not Path(args.fasta).exists():
        print("Error: top_binders.fasta not found. Run the ranking/extract step first.")
        return

    queries = read_fasta(args.fasta)
    if not queries:
        print("No queries found in", args.fasta)
        return

    for qi,(qname,qseq) in enumerate(queries, start=1):
        print(f"\n[{qi}/{len(queries)}] Processing query {qname} (len {len(qseq)})...")

        print("  Submitting remote BLAST job...")
        try:
            jobid = submit_blast(
                qseq,
                email=email,
                program=blast_cfg["program"],
                database=blast_cfg["database"]
            )
        except Exception as e:
            print("  Submission failed:", e)
            continue
        print("  jobid:", jobid)
        status = get_status(jobid)
        while status not in ("FINISHED", "ERROR", "FAILURE"):
            print("   status:", status, "- sleeping", blast_cfg["poll_interval"], "s")
            time.sleep(blast_cfg["poll_interval"])
            status = get_status(jobid)
        print("   final status:", status)
        if status != "FINISHED":
            print("   job did not finish successfully; skipping.")
            continue

        try:
            rtypes = get_result_types(jobid)
            chosen_id = None
            for r in rtypes:
                ident = r.get("identifier","").lower()
                if "out" in ident or "plain" in ident or "text" in ident:
                    chosen_id = r.get("identifier")
                    break
            if chosen_id is None:
                chosen_id = rtypes[0].get("identifier")
        except Exception:
            chosen_id = "out"

        print("  fetching result type:", chosen_id)
        try:
            result_text = fetch_result(jobid, chosen_id)
        except Exception as e:
            print("  failed to fetch result text:", e)
            continue

        outfile = out_dir / f"{qname}__{jobid}.{chosen_id}.txt"
        outfile.write_text(result_text)
        print("  saved raw result to", outfile)

        time.sleep(blast_cfg["sleep_between_submissions"])

    print("Raw BLAST outputs are in:", out_dir)

if __name__ == "__main__":
    main()
