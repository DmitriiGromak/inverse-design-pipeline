import csv
import os
import re
import requests
import sys

def fetch_uniprot_seq(accession):
    url = f"https://www.uniprot.org/uniprotkb/{accession}.fasta"
    response = requests.get(url)
    if response.status_code == 200:
        fasta_text = response.text
        seq_lines = fasta_text.split('\n')[1:]
        sequence = ''.join(seq_lines).replace('\n', '')
        return sequence
    else:
        raise ValueError(f"Failed to fetch sequence for {accession}")

with open(sys.argv[1].replace("txt", "fasta"), "w") as fasta_file, open(sys.argv[1], "r") as inp_file:
    for l in inp_file.readlines():
        if l[0] == '[':
            break
        accession = l.strip()
        sequence = fetch_uniprot_seq(accession)
        fasta_file.write(f">{accession}\n{sequence}\n")