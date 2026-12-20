# Lupus Nephritis (LN) Wnt/β-Catenin lncRNA Analysis Pipeline

Reproducible Python analysis and verification repository accompanying the manuscript evaluating whole-blood *LINC00899*, *LINC00261*, *WSPAR* (*lncTCF7*), and *WNT1* expression in active lupus nephritis (LN).

**Authors:** Pourya Alizadeh, Habib MotieGhader, and Mehrdad Pashazadeh  
**Affiliations:** Department of Biology, Tabriz Branch, Islamic Azad University, Tabriz, Iran; Infectious Diseases Research Center & Department of Laboratory Sciences and Microbiology, Tabriz Medical Sciences Branch, Islamic Azad University, Tabriz, Iran.

## Pipeline Overview

| Script | Scope | Key Outputs |
|---|---|---|
| `01_qpcr_stats_and_roc.py` | 80-sample qRT-PCR (`n = 40` LN vs. `n = 40` HC; `n = 35` HC complete-case for *LINC00261*), raw *GAPDH* Ct & run-order sub-block audits, partial Spearman correlations (`df = 37`), multivariable logistic regression, and 1,000-iteration stratified Harrell bootstrap (`seed = 42`). | `out_table2_diff_expr.csv`, `out_table3_roc_bootstrap.csv`, `out_supp_s4_raw_ct_audit.csv`, `out_supp_s5_correlations.csv`, Supplementary Figs. S1–S2 |
| `02_hpa_immune_deconvolution.py` | Revised Human Protein Atlas (HPA) v23.0 blood immune-cell expression mapping (18 flow-sorted subsets + `total PBMC`) with guarded Ensembl fallback and sample-metadata validation (`rna_immune_cell_samples.tsv`). | `out_hpa_v23_blood_deconvolution.csv`, `out_hpa_v23_all_subsets_matrix.csv`, `fig_hpa_deconvolution.png` |
| `03_geo_gse65391_analysis.py` | GEO `GSE65391` (`GPL10558`, whole blood, ~924 profiles) LN vs. Non-renal SLE differential expression with unblocked and longitudinal subject-level deduplication sensitivity analyses. | `out_gse65391_summary.csv`, `fig_gse65391_comparison.png` |
| `04_geo_gse232381_rnaseq.py` | GEO `GSE232381` (`GPL24676`, PBMC bulk RNA-seq, `n = 25` samples) target extraction and EBSeq `PPEE`/`PPDE` audit. | `out_gse232381_summary.csv`, audit report |
| `05_geo_gse234249_gse102547.py` | Part A: `GSE234249` (`GPL26963`, whole blood, `n = 3` vs. `n = 3`; theoretical min two-sided exact MWU *P* = 0.10). Part B: `GSE102547` (`GPL21572`, plasma; 61,184 probes checked, 0 detected). | `out_gse234249_stats.csv`, `fig_gse234249_expression.png`, `out_gse102547_platform_audit.csv` |
| `06_verify_manuscript_numbers.py` | Automated audit comparing generated CSV outputs against verified manuscript benchmarks (`[MATCH]` for `abs(diff) <= 0.005`, `[MISMATCH]` for `> 0.005`, `[MISSING]` for absent files/fields). | `results/out_verification_report.csv` |

### Critical Bug Fix Note (`02_hpa_immune_deconvolution.py`)
Earlier exploratory drafts mapped *WSPAR* (`lncTCF7`) to `ENSG00000251201` / alias `WNT5A-AS1`, which erroneously points to *TMED7-TICAM2*. Both identifiers were removed from the *WSPAR* query, and `06_verify_manuscript_numbers.py` includes an explicit regression guard verifying their absence.

## Directory Structure

```text
ln-wnt-lncrna-pipeline/
├── 01_qpcr_stats_and_roc.py
├── 02_hpa_immune_deconvolution.py
├── 03_geo_gse65391_analysis.py
├── 04_geo_gse232381_rnaseq.py
├── 05_geo_gse234249_gse102547.py
├── 06_verify_manuscript_numbers.py
├── run_all.py
├── requirements.txt
├── README.md
├── LICENSE
├── data/        # Place input Excel / GEO / HPA files here (see Data Inputs)
├── results/     # Generated CSV outputs and out_verification_report.csv
└── figures/     # Optional archive directory for 300-DPI PNG figures
```

## Installation (Windows PowerShell)

All commands below are single-line Windows PowerShell commands (PowerShell 5.1 and 7 compatible; no Linux `\` line continuations).

```powershell
python --version
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
New-Item -ItemType Directory -Force -Path data, results, figures | Out-Null
$env:PYTHONUTF8 = "1"
```

After verifying your run, freeze exact installed versions for long-term archival:

```powershell
python -m pip freeze | Set-Content -Encoding utf8 requirements-lock.txt
```

## Running the Pipeline (Windows PowerShell)

Preview all commands without executing:

```powershell
python run_all.py --dry-run
```

Run the full pipeline sequentially (Steps `01` through `06`):

```powershell
python run_all.py
```

Skip large GEO download steps or run selected steps only:

```powershell
python run_all.py --skip 03 04
python run_all.py --only 02 06
python run_all.py --continue-on-error
```

Run individual scripts directly:

```powershell
python 01_qpcr_stats_and_roc.py
python 02_hpa_immune_deconvolution.py
python 03_geo_gse65391_analysis.py
python 04_geo_gse232381_rnaseq.py
python 05_geo_gse234249_gse102547.py
python 06_verify_manuscript_numbers.py --results-dir . --data-dir data --tol 0.005
python 06_verify_manuscript_numbers.py --results-dir results --tol 0.005 --strict
```

## Input Data Sources & Download Notes

1. **In-house qRT-PCR dataset (`01`)**: `Supplementary_Table_S6_Complete_80Sample_Dataset_v4.xlsx` (sheet: `"Supplementary Table S6"`, 80 samples: `n = 40` LN, `n = 40` HC; `Ctrl36`–`Ctrl40` undetected for *LINC00261*). Obtain from the manuscript Supplementary Information Excel file.
2. **Human Protein Atlas v23.0 (`02`)**: Blood immune-cell transcriptomics (`rna_immune_cell.tsv.zip` and `rna_immune_cell_samples.tsv`) from the Human Protein Atlas portal (`https://www.proteinatlas.org`).
3. **NCBI GEO accessions (`03`–`05`)**: Download series matrices, platform annotations, or supplementary processed tables from NCBI Gene Expression Omnibus under the accessions below (note that `03` includes automatic FTP download with local file fallback):
   - `GSE65391` (`GPL10558`, Illumina HumanHT-12 V4.0, whole blood, ~924 profiles)
   - `GSE232381` (`GPL24676`, Illumina NovaSeq 6000, PBMC bulk RNA-seq, `n = 25`; verified local table: `Final_RNAseq_Comparison_GSE232381.csv`)
   - `GSE234249` (`GPL26963`, Agilent-085982 Arraystar Human LncRNA V5, whole blood, `n = 3` vs. `n = 3`)
   - `GSE102547` (`GPL21572`, Arraystar Human LncRNA Microarray V3.0, cell-free plasma, 61,184 probes)

## Verified Benchmark Summary (`06_verify_manuscript_numbers.py`)

- **HPA v23.0 (real verified output)**: *LINC00261*, *LINC00899*, and *WSPAR* are `Not profiled/indexed in HPA v23.0 blood dataset` (`0/18` sorted subsets). *WNT1* (`ENSG00000125084`) is profiled in `18/18` sorted subsets (mean = `0.8778`, median = `0.0`, SD = `1.5090`, `total PBMC` = `0.5`), with 8 non-zero subsets: `MAIT T-cell` (`5.1`), `gdT-cell` (`3.1`), `memory CD8 T-cell` (`2.9`), `naive CD8 T-cell` (`2.1`), `memory CD4 T-cell` (`2.0`), `naive CD4 T-cell` (`0.3`), `T-reg` (`0.2`), and `memory B-cell` (`0.1`).
- **`GSE65391` (`GPL10558`, unblocked LN vs. Non-renal SLE)**: *LINC00261* (`ILMN_3268403`, Log2FC = `-0.1273`, *P* = `0.0172`); *WNT1* (`ILMN_1814443`, Log2FC = `-0.0034`, *P* = `0.1517`).
- **`GSE232381` (`GPL24676`, `Final_RNAseq_Comparison_GSE232381.csv`)**: *LINC00899* (TPM median `0.20` [`0.13`–`0.26`], FC = `0.721108`, Log2FC = `-0.471714`, `PPEE = 0.964797`, `PPDE = 0.035203`, **NOT significant**); *LINC00261* and *WSPAR* are all-zero; *WNT1* is absent.
- **`GSE234249` (`GPL26963`, `n = 3` vs. `n = 3`, min exact two-sided MWU *P* = `0.10`)**: *WNT1* (`6` probes, Log2FC = `0.0634`, *P* = `0.70`), *LINC00261* (`3` probes, Log2FC = `0.0853`, *P* = `0.70`), *LINC00899* (`1` probe, Log2FC = `-0.2719`, *P* = `0.20`), *WSPAR* (`5` probes, Log2FC = `-0.0296`, *P* = `0.40`).
- **`GSE102547` (`GPL21572`, plasma)**: `61,184` probes checked and `0` detected for all four targets.

## Code Availability & Archival Citation

The analysis code is released under the MIT License (`LICENSE`). Prior to manuscript acceptance, replace the placeholders below with your live GitHub release URL and Zenodo archival DOI:

- **GitHub Repository:** `https://github.com/<USERNAME>/<REPO_NAME>` `[PLACEHOLDER]`
- **Zenodo Archive DOI:** `https://doi.org/10.5281/zenodo.XXXXXXX` `[PLACEHOLDER]`

```text
Alizadeh, P., MotieGhader, H. & Pashazadeh, M. Reproducible analysis code for:
Expression of Wnt/beta-catenin-related transcripts LINC00899, LINC00261, WSPAR,
and WNT1 in peripheral whole blood of patients with lupus nephritis (Version v1.0.0).
Zenodo. [https://doi.org/10.5281/zenodo.XXXXXXX](https://doi.org/10.5281/zenodo.XXXXXXX) (2026).
```

## License

This project is licensed under the MIT License. See the `LICENSE` file for details.