# Benchmarking HNSCC Genetic Loss-of-Function Proliferation Claims Against Genome-Wide CRISPR Screens

Reproducible analysis and figure-generation archive for:

> *Literature-scale benchmarking of genetic loss-of-function proliferation claims against genome-wide CRISPR screens in oral and head and neck squamous cell carcinoma.*

## Repository Structure

- `run_all.sh` and `scripts/`: End-to-end preprocessing, entity normalization, extraction validation, CRISPR/RNAi alignment, hypergeometric multi-reagent simulation, and R figure-generation pipeline (`00`–`20`).
- `data/`: Frozen 23 November 2026 bibliographic/entity snapshot, structured perturbation–phenotype records (`extracted_records.jsonl` and `reextraction_250.jsonl`), and blinded dual-investigator curation records (`data/curation/`).

## Software Requirements

- Python 3.13.5:
  ```bash
  pip install pandas==2.3.3 numpy==2.5.4 scipy==1.18.1 statsmodels==0.15.0 scikit-learn==1.9.1 pyarrow==26.0.0 openpyxl==3.1.5
  ```
- R 4.5.0 with `ggplot2` (4.0.3), `cowplot` (1.2.0), `ggrepel` (0.9.8), and `jsonlite`.

## Reproducing All Results, Tables, and Figures

1. Download external public screening, clinical, and nomenclature datasets (DepMap 24Q4, DEMETER2 v6, Chai et al. 2020, TCGA-HNSC, HGNC):
   ```bash
   bash scripts/00_download.sh
   ```
2. Execute the complete analysis and figure pipeline:
   ```bash
   bash run_all.sh
   ```
   Outputs are written to `results/` (normalized datasets, statistical summaries, and `results/supplementary_tables/`), `logs/`, and `figures/`.
