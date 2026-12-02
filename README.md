# Lubrication-Associated Stable Biomarker Discovery (6-model version)

Knee OA synovium RNA-seq (GSE283079; 36 OA / 5 non-OA). **Not a new algorithm**: a stability-oriented framework combining
multi-model selection frequency, threshold-sensitivity analysis, nested-CV leakage control, independent-cohort validation and
exploratory lubrication-gene association. Do not describe it as a new algorithm and do not claim lubrication impairment was shown (only "lubrication-associated").

## Run
```
pip install -r requirements.txt
python run_all.py          # whole pipeline (~40 min on 2 cores; steps 03 and 08 are the slow ones)
```
Or step by step: `python 01_preprocess.py` ... `python 10_figures.py`. All parameters live in `config.py`.

| Step | File | Output (results/) |
|---|---|---|
| 1 | 01_preprocess.py | counts_filtered.csv, log_cpm.csv, labels.csv, libsize.csv |
| 2 | 02_deg.py | deseq2_results.csv, deg_genes.csv, figures/volcano.png |
| 3 | 03_stable_biomarkers.py | stability_freq_6models.csv, multi_model_stability.csv, **stable_biomarkers.csv**, model_auc_6models.csv (resumable; `--force` recomputes) |
| 4 | 04_threshold_sensitivity.py | threshold_sensitivity_counts.csv, gene_robustness_top40.csv, 5- vs 6-model comparison |
| 5 | 05_lubrication_association.py | lubrication_association.csv, lis_exploratory.csv |
| 6 | 06_pathway.py | coexpressed_genes.csv (genes co-expressed with the core genes in OA samples), pathway_coexpression.csv, pathway_deg_up.csv, figures/pathway_plot.png. **Enrichment needs internet**; offline it writes coexpressed_symbols.txt and deg_up_symbols.txt to paste into the Enrichr website |
| 7 | 07_external_validation.py | external_validation.csv, external_per_gene.csv |
| 8 | 08_nested_cv.py | nested_cv_auc.csv, nested_panel_gene_frequency.csv |
| 9 | 09_marker_score_association.py | marker_score_association.csv, marker_scores.csv |
| 10 | 10_figures.py | figures/*.png |

## Methods in one paragraph
Genes with >=10 counts in >=5 samples are kept (18,126); log2(CPM+1). The 2,000 highest-variance genes (label-free) enter selection.
Six models (LASSO, Elastic Net, SVM-RFE, Random Forest, Gradient Boosting, Boruta) are fitted on the same 50 training sets
(5-fold x 10 repeats). f(g,m) = fraction of training sets in which model m selects gene g; a gene is *stable* for m if f >= 0.5
(sensitivity: 0.4, 0.6, 0.7). *Consensus* = stable in >= 4 of 6 models (3/6 also reported); *core* = stable in all 6.
Ribosomal (RPL/RPS/MRPL/MRPS) and hyphenated fusion genes are excluded from consensus sets.
Boruta is RF-based (own light implementation: 100 iterations, shadow 90th percentile, BH-corrected binomial test) and therefore
**not an independent model family**; say so in the report.
Nested CV re-runs the whole selection inside each outer training fold (lighter settings: 4 inner splits, 50 Boruta iterations).
External validation uses four scaling strategies (train scaler / within-set z / rank / parameter-free signature) with 2,000-sample bootstrap CIs.
Lubrication association uses partial Spearman correlation adjusted for log library size with BH-FDR; "replicated" = FDR<0.05 in all samples
and nominal p<0.05 with the same sign in OA-only samples. Marker scores are mean z-scores of marker genes (not deconvolution). The lubrication imbalance score
(enzyme - production) is exploratory and not validated.

## Caveats
Only 5 non-OA samples: AUCs are optimistic and wide-interval; external cohorts differ in platform/tissue (GSE114007 is cartilage).
DEG counts can differ slightly between pydeseq2 versions.
