# Genome-resolved *Prevotella* ecotype partitioning reprograms ruminal fermentation and hepatic lipid metabolism

Reproducible Python analysis, statistical modelling, causal mediation, publication figure generation, and automated quality-assurance scripts supporting the manuscript:

> **Genome-resolved *Prevotella* ecotype partitioning reprograms ruminal fermentation and hepatic lipid metabolism**

---

## Study Overview

Using a graded live *Saccharomyces cerevisiae* dietary perturbation across **45 matched growing Hu sheep lambs** (`CON`, `SC100` [100 g/t], `SC300` [300 g/t]; *n* = 15/group), we integrated:

- **Postprandial rumen pH trajectories** (0, 3, and 6 h post-feeding; animal-clustered Gaussian GEE) and terminal VFA / nutrient digestibility profiles
- **Genome-resolved rumen metagenomics** (DNBSEQ-T7, 2 × 150 bp; mapped to 12,000 dereplicated prokaryotic MAGs), including phylogenetic MAG placement, intra-genus *Prevotella* ecotype pangenomics (219 active MAGs; Ecotype I vs. Ecotype II across 36 genomic features), and 67-subunit metabolic pathway reconstruction
- **Circulating serum lipid and bile-acid biochemistry** (TBA, TC, TG, NEFA, FAS, BHBA) and carcass fat deposition traits
- **Matched hepatic transcriptomics** (Illumina NovaSeq X Plus, 2 × 150 bp; 15,371 expressed genes), including preranked KEGG GSEA, targeted 33-gene hepatic lipid-panel FDR analysis, multivariate Mantel coupling, and 5,000-bootstrap counterfactual causal mediation along the rumen–serum–liver continuum

---

## Repository Structure

```text
.
├── metadata/
│   └── sample_metadata.csv                   # Harmonized 45-lamb experimental metadata (CON / SC100 / SC300)
├── scripts/
│   ├── analysis/
│   │   ├── run_planB_analysis.py             # Core 45-lamb MAG, CAZyme/KEGG, Mantel & tripartite analyses
│   │   ├── run_species_deepening.py          # Species-level functional carrier partitioning
│   │   └── run_paper1_highlevel_upgrades.py  # Prevotella ecotype pangenomics, 33-gene panel FDR & bootstrap mediation
│   ├── figures/
│   │   ├── build_upgraded_suite.py           # Main Figures 1, 2, 4, 6 & upgraded panels
│   │   ├── plot_planB_figures.py             # Phylogenetic MAG ecotypes (Fig. 3), metabolic & tripartite panels
│   │   ├── build_fig5_reference_style.py     # 67-subunit genome-resolved metabolic pathway map
│   │   ├── build_sup_fig_s2_and_tables.py    # Supplementary Figure S2 & supplementary summary tables
│   │   ├── build_fig_s5_ecotype_mediation.py # Supplementary Figure S5 (Prevotella ecotypes & causal mediation)
│   │   └── build_graphical_abstract_vector.py# Pure-vector Graphical Abstract (PDF/PNG)
│   └── qa/
│       └── qa_submission_package.py          # Automated cross-check QA for figures, tables & manuscript citations
├── requirements.txt                          # Exact tested Python dependencies
├── LICENSE                                   # MIT License
└── .gitignore
```

---

## Python Environment Setup

Scripts were developed and verified on **Python 3.14.5** (compatible with Python ≥ 3.10).

```bash
python -m venv .venv
# Linux / macOS:
source .venv/bin/activate
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1

pip install --upgrade pip
pip install -r requirements.txt
```

---

## Reproduction Order

> **Note:** Update the local input/output directory constants at the top of each script to point to your downloaded processed data matrices before execution.

1. **Core multi-omics statistical & functional analyses**
   ```bash
   python scripts/analysis/run_planB_analysis.py
   python scripts/analysis/run_species_deepening.py
   python scripts/analysis/run_paper1_highlevel_upgrades.py
   ```
2. **Publication figures (Figures 1–7, Supplementary Figures S1–S5) & pure-vector Graphical Abstract**
   ```bash
   python scripts/figures/build_upgraded_suite.py
   python scripts/figures/plot_planB_figures.py
   python scripts/figures/build_fig5_reference_style.py
   python scripts/figures/build_sup_fig_s2_and_tables.py
   python scripts/figures/build_fig_s5_ecotype_mediation.py
   python scripts/figures/build_graphical_abstract_vector.py
   ```
3. **Automated quality assurance**
   ```bash
   python scripts/qa/qa_submission_package.py
   ```

---

## Data Availability

- **NCBI BioProject / SRA**: `PRJNA1577769` (45 matched rumen metagenomes [DNBSEQ-T7, 2 × 150 bp] and 45 matched liver RNA-seq libraries [Illumina NovaSeq X Plus, 2 × 150 bp]; accession to be updated upon release).
- **National Genomics Data Center (NGDC)**: Metagenomic data under `PRJCA071744`; liver transcriptomic data under `PRJCA071746`.
- **Sample Metadata**: Provided in [`metadata/sample_metadata.csv`](metadata/sample_metadata.csv).

---

## License

This project is released under the **MIT License** — see [`LICENSE`](LICENSE) for details.
