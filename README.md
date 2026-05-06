# Zα Interactome Inverse-Design Pipeline

[![bioRxiv](https://img.shields.io/badge/bioRxiv-2026.07.08.737312-b31b1b.svg)](https://doi.org/10.64898/2026.07.08.737312)
[![Zenodo](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.21229987-blue.svg)](https://doi.org/10.5281/zenodo.21229987)

Official computational pipeline accompanying our preprint, **[The YTHDC1 glutamate-rich domain docks to the ADAR1 Zα Domain, linking the N⁶-methyladenosine modification of pre-mRNAs to dsRNA editing](https://doi.org/10.64898/2026.07.08.737312)**, for mapping the ADAR1 Zα domain interactome using de novo binder design (RFdiffusion + ProteinMPNN), AlphaFold2/AF3/Boltz interface scoring, Swiss-Prot BLAST mapping, and AMBER molecular dynamics simulations.

## Repository Structure

```text
.
├── configs/
│   └── pipeline.yaml                  # Shared target sequence, residue ranges, and cutoffs
├── external/
│   └── RFdiffusion/                   # Git submodule -> DmitriiGromak/RFdiffusion
├── rfdiffusion_mod/
│   ├── README.md                      # Summary of custom C2'-alignment potential (Batches 3–4)
│   └── zalpha_c2prime_potential.patch # Unified diff against upstream RFdiffusion
├── scripts/
│   ├── 01_filter_binders.py           # Filter RFdiffusion/ProteinMPNN CSVs -> FASTA & curves
│   ├── 02_blast_designs.py            # Submit top binders to EMBL-EBI NCBI BLAST
│   ├── 03_parse_blast_segments.py     # Parse E <= 1e-5 hits -> matched_regions.txt & AF inputs
│   ├── 04_prepare_fastas.py           # Fetch full-length UniProt FASTAs from accession list
│   ├── 05_score_and_plot.py           # Compute ipLDDT/iPAE/ipSAE/pDockQ/pDockQ2/ipTM
│   ├── 06_rank_pdockq.py              # Rank complexes by pDockQ with contact-pair filtering
│   ├── metrics.py                     # Core interface metrics library
│   └── pdockq_solo.py                 # Lightweight pDockQ calculation
├── md_protocols/
│   ├── README.md                      # AMBER simulation protocol overview
│   ├── binary/                        # Binary complex MD input files
│   └── ternary/                       # Ternary complex MD input files
├── environment.yml
├── CITATION.cff
└── .gitignore
```

## Installation

Clone the repository with the RFdiffusion submodule:

```bash
git clone --recursive https://github.com/DmitriiGromak/inverse-design-pipeline
cd inverse-design-pipeline
# Option 1: Conda
conda env create -f environment.yml
conda activate inverse-design

# Option 2: pip
pip install -r requirements.txt
```

## Data Availability

Synthetic binder sequences, ColabFold/AF3/Boltz predictions, and intermediate outputs are archived on Zenodo:
[https://doi.org/10.5281/zenodo.21229987](https://doi.org/10.5281/zenodo.21229987)

Place downloaded data under `data/` (ignored by git) before running the analysis scripts.

## Pipeline Overview

1. **Backbone & Sequence Generation**: Run RFdiffusion (see `rfdiffusion_mod/README.md` for Batches 3–4 custom C2′-alignment potential) followed by ProteinMPNN (8 sequences per backbone).
2. **Filter De Novo Binders**:
   ```bash
   python scripts/01_filter_binders.py --root data/rfdiffusion_csvs --out_fasta data/binders/top_binders.fasta
   ```
3. **BLAST Against Swiss-Prot**:
   ```bash
   export EBI_EMAIL="your_email@example.com"
   python scripts/02_blast_designs.py
   ```
4. **Extract Matched Human Segments**:
   ```bash
   python scripts/03_parse_blast_segments.py
   ```
5. **Score & Plot Complex Predictions**:
   ```bash
   python scripts/05_score_and_plot.py 0 data/af3_predictions --ranges data/matched_regions.txt --save results/af3_metrics.json
   python scripts/06_rank_pdockq.py 0 data/af3_predictions --ranges data/matched_regions.txt --save results/pdockq.json
   ```
6. **Molecular Dynamics**: Run AMBER protocols in `md_protocols/binary/` and `md_protocols/ternary/` (see `md_protocols/README.md`).

## Citation

If you use this pipeline or the custom RFdiffusion potential in your work, please cite:

```bibtex
@article{gromak2026ythdc1,
  title   = {The YTHDC1 glutamate-rich domain docks to the ADAR1 Z{$\alpha$} Domain, linking the N{$^6$}-methyladenosine modification of pre-mRNAs to dsRNA editing},
  author  = {Gromak, Dmitry and Shaytan, Alexey K. and Herbert, Alan and Poptsova, Maria},
  journal = {bioRxiv},
  year    = {2026},
  month   = {jul},
  doi     = {10.64898/2026.07.08.737312},
  url     = {[https://doi.org/10.64898/2026.07.08.737312](https://doi.org/10.64898/2026.07.08.737312)}
}
```
