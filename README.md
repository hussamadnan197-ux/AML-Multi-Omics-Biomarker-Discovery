# AML Biomarker Discovery from TCGA-LAML

Survival analysis of somatic mutations in acute myeloid leukemia (AML) using the real
TCGA-LAML PanCancer Atlas cohort (cBioPortal, `laml_tcga_pan_can_atlas_2018`).

**Author:** Husam Faed Adnan ([@hussamadnan197-ux](https://github.com/hussamadnan197-ux)) · BSc Biology · Genomic Data Science Specialization (Johns Hopkins University, Coursera)

**Key findings**
- TP53 mutation is the strongest single prognostic marker (HR 3.6, FDR 0.0003).
- Expression and methylation recapitulate known AML biology (NPM1 → HOX signature; IDH → hypermethylation; DNMT3A → hypomethylation), which supports the processing pipeline.
- A cross-validated LASSO-Cox model combining mutations and expression reaches a modest C-index of 0.61, so the signal is real but weak in this small cohort.

**Status:** mutations, RNA-Seq and DNA methylation analysed · all scripts run end-to-end on the real TCGA-LAML data.

## Data
| Item | Value |
|---|---|
| Patients | 200 (109 male, 91 female) |
| With overall-survival time | 186 (120 deaths, 66 censored) |
| Mutation data | whole-exome somatic mutations, protein-altering variants only |
| RNA-Seq | 173 patients with batch-normalised RSEM; ~3.7k all-NA genes removed, negatives clipped at 0, log2(x+1), 3,000 most variable genes analysed |
| DNA methylation | HM27/HM450 merged beta values, 22,601 probes, 191 patients; probes with >20% missing removed; promoter probes (TSS200, TSS1500, 1stExon, 5'UTR) averaged per gene |
| Not available | Age at diagnosis is empty in the downloaded clinical file, so age is not used |

## Methods
- Patient is "mutated" for a gene if it has ≥1 protein-altering mutation (silent, intronic, UTR and flank variants excluded).
- Kaplan–Meier curves and log-rank tests for overall survival.
- Univariate Cox regression per gene (adjusted for sex), Benjamini–Hochberg FDR. Only genes mutated in ≥8 patients (and wild-type in ≥8) were tested: 19 genes.
- Multivariable Cox model: sex + FLT3, NPM1, DNMT3A, TP53, RUNX1, IDH1, IDH2. Proportional-hazards assumption checked (Schoenfeld-based test).
- Expression: Mann–Whitney U test between mutated and wild-type patients (BH FDR), and a median-split log-rank survival screen per gene (BH FDR).
- Methylation: promoter methylation vs expression (Spearman, BH FDR); differential methylation by IDH1/IDH2 and DNMT3A mutation (Mann–Whitney, BH FDR); median-split survival screen on gene-level promoter methylation.
- Risk model: LASSO-Cox (scikit-survival) on 17 recurrent mutations and the 300 most variable genes, 161 patients with both survival and RNA-Seq. Performance is the Harrell C-index from **nested cross-validation** (3 × repeated 5-fold; LASSO strength chosen by an inner 3-fold CV on training data only).
- Python: pandas, scipy, matplotlib, lifelines, scikit-survival.

## Results
| Gene | Mutated (n) | HR (univariate, 95% CI) | FDR |
|---|---|---|---|
| **TP53** | 14 | 3.60 (2.02–6.43) | 0.0003 |
| DNMT3A | 46 | 1.78 (1.19–2.66) | 0.0502 (raw log-rank p = 0.004; not significant after FDR) |
| NPM1 | 54 | 1.42 (0.97–2.09) | 0.47 |
| FLT3 | 52 | 1.31 (0.87–1.96) | 0.53 |

- **TP53 mutation is strongly associated with shorter survival** (log-rank p = 6×10⁻⁶), consistent with the literature.
- In the multivariable model (unadjusted p-values) TP53 (HR 5.04), RUNX1 (HR 2.12, p = 0.018) and DNMT3A (HR 1.67, p = 0.022) were associated with worse survival. Concordance index 0.64 (fitted on all data, not cross-validated).
- FLT3 and NPM1 were not significant on their own in this cohort.

![KM key genes](results/figures/km_key_genes.png)
![Forest plot](results/figures/cox_forest_plot.png)

### Expression (RNA-Seq)
- **NPM1-mutated vs wild-type** (48 vs 125 patients): 1,524 of 3,000 genes differ at FDR < 0.05. The strongest up-regulated genes include **HOXA/HOXB cluster genes, PBX3, WNT7B**, the known NPM1-mutant AML expression signature, which supports the data processing.
- **TP53-mutated vs wild-type** (13 vs 160): 1,087 genes at FDR < 0.05 (small group, interpret with caution).
- **Expression–survival screen** (median split): 38 genes at FDR < 0.05 (top: PLA2G4A). These are exploratory candidates only, not validated biomarkers.

![NPM1 volcano](results/figures/volcano_NPM1.png)

### DNA methylation and multi-omics integration
- **Promoter methylation vs expression:** 9,032 genes tested, 1,694 significant at FDR < 0.05, of which **1,477 are negative** (higher methylation, lower expression) and 217 positive. Strongest negative examples include GTSF1, LGALS3BP and CD34.
- **IDH1/IDH2-mutated** (35 vs 156 patients): 6,289 probes differ at FDR < 0.05, **96% hypermethylated**, in line with the known IDH-mutant hypermethylator phenotype.
- **DNMT3A-mutated** (48 vs 143 patients): 4,416 probes differ at FDR < 0.05, **95% hypomethylated**, in line with loss of DNMT3A activity.
- **Methylation–survival screen:** 14 of 12,105 gene promoters at FDR < 0.05 (exploratory, e.g. ZNF365).

![Methylation vs expression](results/figures/methylation_expression_correlation.png)
![Differential methylation](results/figures/differential_methylation.png)

### Prognostic risk model (LASSO-Cox, nested cross-validation)
| Features | C-index (mean ± SD over 15 outer folds) |
|---|---|
| Mutations only (17) | 0.569 ± 0.068 |
| Expression only (300) | 0.591 ± 0.048 |
| **Mutations + expression** | **0.613 ± 0.062** |

- Combining omics gives a small gain over either alone; all values are modest (0.5 = chance).
- Split at the median, the out-of-fold risk scores separate survival curves (log-rank p = 0.0005). The scores come from different fold models and are pooled, so this p-value is optimistic and the C-index is the more reliable number.
- The final model on all patients keeps 13 features, led by TP53 mutation. Selected genes (e.g. IRX1, NDST3, IGFBP5, DOCK1, IL1R2) are hypotheses only.

![Risk model KM](results/figures/risk_model_km.png)
![Selected features](results/figures/risk_model_coefficients.png)

Full tables are in `results/tables/`.

## Limitations
- Expression screening used a median split and no multivariable adjustment, so candidate genes need validation.
- Exploratory analysis of a single small cohort (186 patients); no independent validation yet.
- The risk model is small (161 patients, 103 deaths), has no age term, and the 300 genes were chosen by variance on all patients (unsupervised, but not inside the CV loop). It has not been validated on an independent cohort.
- Several gene groups are small (e.g. TP53 n = 14), so confidence intervals are wide.
- No age or treatment adjustment (age not available in the file; treatment not recorded).
- The IDH2 term shows a possible proportional-hazards violation (p = 0.018).
- Methylation probes mapped to several genes (e.g. `EWSR1;RHBDD3`) are kept as combined labels; the survival screen on methylation is exploratory.
- Mutations were not stratified by variant type (e.g. FLT3-ITD vs. point mutations).

## Reproduce
```bash
pip install -r requirements.txt
# see data/raw/README.md, then put data_clinical_patient.txt, data_clinical_sample.txt, data_mutations.txt
# (plus data_mrna_seq_v2_rsem.txt and data_methylation_hm27_hm450_merged.txt) in data/raw/  -- see scripts/data_acquisition.py
python scripts/data_acquisition.py
python scripts/clinical_analysis.py
python scripts/survival_analysis.py
python scripts/expression_analysis.py NPM1     # requires the RSEM file
python scripts/methylation_analysis.py         # requires the methylation and RSEM files (takes ~3 min)
python scripts/risk_model.py                   # LASSO-Cox with nested CV (takes <1 min)
```

## Roadmap
- Pathway enrichment (GO/KEGG)
- Validation of the risk model on an independent cohort (e.g. BeatAML) and adding age
- Variant-level stratification (e.g. FLT3-ITD)

## Acknowledgements
Parts of the code were written with the help of an AI assistant (Claude, Anthropic). The data sources, analysis design and interpretation were reviewed by the author.

## Data source and license
TCGA data via cBioPortal; see Ley et al., *NEJM* 2013. Code under the MIT License.
