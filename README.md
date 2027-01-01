# Proliferative and Hormone Receptor-Low Transcriptional State of High-Grade Endometrioid Endometrial Carcinoma

Achmad Shidiq and Pupun Lufianti.

## Summary

Analysis code (R and Python) and processed result tables for the manuscript 'Proliferative and Hormone Receptor-Low Transcriptional State of High-Grade Endometrioid Endometrial Carcinoma'. Raw data are public (GDC, cBioPortal, GEO, PDC); see the Availability of Data and Materials section. The scripts have been updated to use portable paths, as described below.

This exploratory study compares grade 3 with grade 1–2 endometrioid endometrial carcinoma, with discovery in TCGA copy-number-low tumours (the TCGA counterpart of no specific molecular profile, NSMP). The analysis identified 690 differentially expressed genes. Grade 3 tumours showed a proliferative programme and lower estrogen- and progesterone-receptor expression. The repository also contains protein-level analyses, a four-cohort meta-analysis, survival analyses and tests of whether marker panels can enrich for NSMP-type tumours.

## Data sources

All source data are public and de-identified.

| Data | Source |
|---|---|
| TCGA-UCEC clinical data, PanCancer Atlas subtypes and RSEM expression | [cBioPortal: Uterine Corpus Endometrial Carcinoma, TCGA PanCancer Atlas](https://www.cbioportal.org/study/summary?id=ucec_tcga_pan_can_atlas_2018) (study `ucec_tcga_pan_can_atlas_2018`) |
| TCGA-UCEC RNA-seq counts (STAR) and FIGO stage | [GDC: TCGA-UCEC](https://portal.gdc.cancer.gov/projects/TCGA-UCEC) |
| GSE17025 microarray cohort (79 stage I tumours) | [GEO GSE17025](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17025) |
| expO microarray cohort (82 tumours) | [GEO GSE2109](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2109) |
| GSE24537 microarray cohort (11 grade 3 and 11 grade 1 tumours) | [GEO GSE24537](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE24537) |
| GSE115810, reported in the manuscript but not pooled | [GEO GSE115810](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115810) |
| CPTAC-3 RNA-seq, mutations and copy-number segments | [GDC: CPTAC-3](https://portal.gdc.cancer.gov/projects/CPTAC-3) |
| CPTAC-3 proteome | [PDC000125](https://pdc.cancer.gov/pdc/study/PDC000125) |
| CPTAC-3 phosphoproteome | [PDC000126](https://pdc.cancer.gov/pdc/study/PDC000126) |

Gene sets (`MSigDB_Hallmark_2020`, `PanglaoDB_Augmented_2021`, `Azimuth_Cell_Types_2021`) are retrieved through GSEApy. RefSeq protein accessions are mapped through NCBI E-utilities.

## Repository structure

- `code/`: R and Python analysis and plotting scripts.
- `tables/`: manuscript tables and processed tables used for downstream analyses and figures.
- `results/`: full differential-expression and meta-analysis results, plus immunohistochemistry candidate genes.

### Code

| Script | Purpose |
|---|---|
| `code/run_deseq2.R` | Primary DESeq2 analysis with apeglm shrinkage for TCGA and CPTAC-3. |
| `code/run_limma.R` | limma differential expression for GSE17025 and expO, with default and trend-robust settings. |
| `code/stroma_ssgsea.py` | Computes single-sample GSEA stromal scores, compares them with other stromal estimates and the ESTIMATE score. |
| `code/export_models.py` | Exports count matrices and metadata for sensitivity models (outliers, tissue site, stroma, genomic exclusions, CPTAC-3 alternatives). |
| `code/run_models.R` | Runs the exported sensitivity models with DESeq2 and apeglm. |
| `code/compare_models.py` | Compares sensitivity models with the main results and with PyDESeq2 results; writes the sensitivity table. |
| `code/cohorts_common.py` | Shared functions that load TCGA, CPTAC-3 and GSE17025 and calculate proliferation, estrogen-response and signature scores. |
| `code/hormone_ifn.py` | Tests associations between grade and hormone-receptor, interferon and immune measures. |
| `code/tcga_allsubtypes.py` | Retrieves TCGA RSEM data from cBioPortal and estimates grade effects within molecular subtypes. |
| `code/meta4.py` | Four-cohort weighted Stouffer meta-analysis and pre-ranked Hallmark GSEA. |
| `code/etv5.py` | Compares `ETV5` and `DHRS2` by grade across cohorts, including expO. |
| `code/trend_panel.py` | Tests ordinal trends across grades and cross-cohort performance of marker panels. |
| `code/protein_analysis.py` | Analyses CPTAC-3 protein abundance, protein–RNA correlation and tumour–normal differences. |
| `code/phospho_analysis.py` | Analyses CPTAC-3 phosphosites, including protein-normalised values. |
| `code/cptac_surv.py` | Builds CPTAC-3 survival endpoints and analyses `DHRS2` survival associations. |
| `code/clin1.py` | Fits prognostic Cox models within NSMP-type tumours in TCGA and CPTAC-3. |
| `code/clin2.py` | Retrieves marker expression from cBioPortal and evaluates logistic-regression panels for enriching TCGA copy-number-low tumours. |
| `code/clin2b.py` | Applies the TCGA marker panels to CPTAC-3 RNA and protein data. |
| `code/final_part1b.py` | Earlier version of Figures 2 and 3 (discovery volcano and pathway plots; validation across cohorts). |
| `code/final_part2.py` | Calculates cohort scores, grade effects and pooled forest-plot data; draws the earlier Figure 4. |
| `code/final_part3.py` | Draws the earlier study-design figure and protein/phosphoprotein figure; writes protein effects. |
| `code/final_part4.py` | Builds manuscript Tables 1–3. |
| `code/fig1_v3.py` | Draws the study-design diagram (Figure 1). |
| `code/fig23_new.py` | Draws the revised Figures 2 and 3. |
| `code/fig4_new.py` | Draws the revised forest plot (Figure 4). |
| `code/fig5_new.py` | Draws the revised protein and phosphoprotein plot (Figure 5). |
| `code/supp_figs.py` | Draws supplementary Figures S1–S5. |
| `code/ga.py` | Draws the graphical abstract. |

### Tables and results

| File | Contents |
|---|---|
| `tables/Table1_cohorts.csv` | Cohort descriptions. |
| `tables/Table2_validation_summary.csv` | Replication and classification performance by cohort. |
| `tables/Table3_meta_analysis_genes.csv` | Top and key genes from the four-cohort meta-analysis. |
| `tables/scores_*.csv` | Per-sample expression scores for TCGA CN-low, CPTAC-3 non-CN-high, GSE17025, expO and GSE24537. |
| `tables/forest_effects.csv`, `tables/forest_pooled.csv` | Grade effects by cohort and pooled random-effects estimates. |
| `tables/hallmark_NES_all_cohorts.csv` | Hallmark normalised enrichment scores and FDR values. |
| `tables/gene_concordance_R_signature.csv` | Concordance of discovery genes in validation cohorts. |
| `tables/sensitivity_models_R.csv` | Summary of sensitivity models. |
| `tables/protein_effects_allendometrioid.csv` | Protein-level grade effects in CPTAC-3. |
| `tables/clin1_analysis_data.csv`, `tables/clin1_prognosis_within_nsmp.csv` | Per-patient data and results for prognostic analyses. |
| `tables/clin2_tcga_expression.csv` | TCGA marker expression and clinical annotations. |
| `tables/clin2_nsmp_proxy_tcga.csv`, `tables/clin2_nsmp_proxy_cptac.csv` | Performance of marker panels for enriching NSMP-type tumours. |
| `results/R_deseq2_tcga_stage.csv`, `results/R_deseq2_cptac_A.csv` | DESeq2 results for TCGA and CPTAC-3. |
| `results/deg_final_R_stage.csv` | Final annotated TCGA differential-expression results. |
| `results/meta_analysis4_genes.csv`, `results/meta_analysis4_hallmark_gsea.csv` | Gene-level meta-analysis and Hallmark GSEA of the meta-analysis. |
| `results/ihc_candidate_table.csv` | Candidate genes for immunohistochemistry. |

## Software

The manuscript reports R 4.6.1 and Python 3.12.

| Software | Version | Use |
|---|---|---|
| R | 4.6.1 | Differential expression |
| DESeq2 | 1.54.2 | Primary differential expression; adjusted P < 0.05 and absolute shrunken log2 fold change > 0.58 |
| apeglm | not recorded | Log2 fold-change shrinkage |
| limma | not recorded | Microarray differential expression |
| Python | 3.12 | Remaining analyses and figures |
| PyDESeq2 | 0.7.0 | Original exploratory analyses; the deposited scripts compare against its output but do not themselves run PyDESeq2 |
| numpy, pandas, scipy, statsmodels, matplotlib, scikit-learn, lifelines, gseapy | not recorded | Statistics, survival analysis, classification, enrichment and plotting |

Install the libraries with:

```bash
pip install -r requirements.txt
```

```r
install.packages("BiocManager")
BiocManager::install(c("DESeq2", "apeglm", "limma"))
sessionInfo()   # record the versions of your own environment
```

Several revised figure scripts use the Arial font. Figure 1 falls back to DejaVu Sans if Arial is unavailable.

## Reproducing the analyses

**Scope.** This is a deposit of the analysis scripts and processed results, not a complete end-to-end pipeline. The initial download and preparation of raw data, the PyDESeq2 runs, and some intermediate analyses are not included. The full deposited analyses therefore require those prepared intermediate files.

### Prepare the working directory

Run all commands from the repository root. The scripts read and write a working directory, `data/` by default:

- Scripts with a `DATA_DIR` variable near the top use `DATA_DIR = "data"`. Change it to use another directory.
- The other analysis scripts take the working directory as their first command-line argument.
- `etv5.py`, `final_part2.py` and `trend_panel.py` import `cohorts_common.py` from the same `code/` directory.

The working directory keeps the original layout: `tables_final/` corresponds to this repository's `tables/`, and the files in `results/` are stored at the top level of `data/`.

```bash
mkdir -p data/tables_final data/figures data/figures_final data/pdc data/geo data/geo2 data/estimate supp
cp tables/* data/tables_final/
cp results/* data/
```

Add the prepared inputs listed in each script, for example `R_tcga_counts.csv`, `R_tcga_meta.csv`, `R_cptac_counts.csv`, `R_cptac_meta.csv`, `gene_names.csv`, `clinical.csv`, `geo/`, `geo2/` and `pdc/`. Some scripts use intermediate files under different names (for example, `meta4.py` and, by default, `cohorts_common.py` read `deg_final_stage.csv`, whereas `final_part2.py` uses `deg_final_R_stage.csv`). Preserve this distinction or check which input is appropriate before substituting a file. Rerunning scripts overwrites files in `data/`.

An Internet connection is needed for cBioPortal, NCBI and GSEApy gene-set downloads.

### Order of execution

The order below is inferred from the inputs and outputs of the scripts.

```bash
# 1. Primary differential expression
Rscript code/run_deseq2.R data
Rscript code/run_limma.R data

# 2. Stromal scores and sensitivity analyses
python code/stroma_ssgsea.py data
python code/export_models.py data
Rscript code/run_models.R data
python code/compare_models.py data

# 3. Subtype, meta-analysis and additional transcriptomic analyses
python code/tcga_allsubtypes.py data
python code/meta4.py data
python code/hormone_ifn.py data
python code/etv5.py data
python code/trend_panel.py data

# 4. Protein and phosphoprotein analyses
python code/protein_analysis.py data
python code/phospho_analysis.py data

# 5. Scores, forest-plot data and summary tables
python code/final_part1b.py data
python code/final_part2.py data
python code/final_part3.py data
python code/final_part4.py data

# 6. Survival and clinical analyses
python code/cptac_surv.py data
python code/clin1.py
python code/clin2.py
python code/clin2b.py

# 7. Revised figures, supplementary figures and graphical abstract
python code/fig1_v3.py
python code/fig23_new.py
python code/fig4_new.py
python code/fig5_new.py
python code/supp_figs.py
python code/ga.py
```

Earlier figures are written to `data/figures_final/`. Revised figures are written to the current directory, and supplementary figures to `supp/`.

Figure 1 can be drawn directly with `python code/fig1_v3.py`. Figure 4 can be drawn directly from the deposited tables with `python code/fig4_new.py`, after copying `tables/` to `data/tables_final/`.

## Citation

Manuscript under review at Current Molecular Medicine.

Shidiq A, Lufianti P. Proliferative and Hormone Receptor-Low Transcriptional State of High-Grade Endometrioid Endometrial Carcinoma. Version 1.0.0. See also [CITATION.cff](CITATION.cff).

## License

- Code: [MIT License](LICENSE).
- Processed tables and results (`tables/` and `results/`): [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
- The original source data and third-party gene sets remain subject to the terms of their providers. Please acknowledge TCGA, CPTAC, GDC, cBioPortal, GEO and PDC as appropriate.
