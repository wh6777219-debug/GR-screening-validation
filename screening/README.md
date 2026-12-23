# Glucocorticoid receptor screening results

Use Python 3.10 or later and run the following command from this directory.

```sh
python -B verify_screen.py
```

The script reads the 14 UTF-8 CSV files in this directory and prints the results. It uses the standard library, requires no network connection and leaves the files unchanged. A mismatch raises an error. Numeric comparisons use absolute and relative tolerances of 1e-10.

These checks start with saved predictions, counts, rank assignments and docking scores. Training models, deduplicating the libraries, assigning chemical scaffolds, searching evidence databases and generating docking poses require the underlying research inputs and software. The files omit molecular structures, chemical names, database record identifiers and the original search records.

## Input fields

**qsar_predictions.csv** has one row for each of 2,830 modeled structures. The split identifies 2,264 training and 566 fixed test observations. The scaffold_group code preserves the Bemis–Murcko grouping. A training row has an outer_fold from 1 to 5 and an out-of-fold prediction. A test row has a held-out prediction. Observed and predicted activity use the structure-level pChEMBL/pActivity scale. For test rows, max_tanimoto is the maximum similarity to a training structure. The in_domain flag is true at or above the saved domain_threshold. Blank fields are inapplicable.

**library_counts.csv** groups structures by source, overlap with the modeling set, whether predicted activity reached 7, similarity interval and domain membership. Binary flags use 1 for yes and 0 for no. The merged rows describe the deduplicated union of the libraries. Analyze them separately from the individual libraries. The four similarity codes denote values below 0.30, from 0.30 to below 0.50, from 0.50 to below 0.70, and at least 0.70. The domain threshold is approximately 0.691.

**screening_ranks.csv** contains the 125 distinct compounds in the union of the two top-100 lists. The ranking fields qsar2692 and initial2692 refer to the shared pool of 2,692 eligible compounds. Within the 100 selected by consensus, qsar100, baseline100 and consensus100 give the QSAR, equal-weight baseline and final ranks. Blank ranks indicate exclusion from the fixed set. Lower ranks indicate higher priority. The candidate flag identifies the selected nonsteroidal candidate. The scaffold codes are local to this file. The sterane flag denotes a match to the predefined core. The nonoverlap flag indicates absence from both modeling splits.

The evidence field distinguishes a direct binding assay record, a mechanistic annotation alone and no qualifying evidence identified in the review. A direct record takes precedence over an annotation. A binding assay record may include a negative result. Coverage quantifies evidence availability. The screening lists were checked in different batches as described in Methods S3.

**docking_scores.csv** contains three refined search scores in kcal/mol per compound and receptor structure. The consensus100 rank links these records to the fixed list.

## Results checked

| Manuscript location | Reference CSV files | Calculation |
| --- | --- | --- |
| Table 1 and Figure 4 | table1_performance.csv, fig4_domain_metrics.csv | Count unique scaffold groups, pool out-of-fold predictions and compute R², RMSE, MAE and test correlations. Spearman correlations use average ranks for ties. |
| Figures S2 and S3 | figs_s2_s3_folds.csv | Compute the ensemble RMSE by fold. Check the arithmetic mean of the five saved RMSE values for every model. |
| Tables S3b and S11 | table_s3b_overlap.csv, table_s11_strata.csv | Sum library counts by overlap and threshold. Recompute fixed test errors by similarity interval and applicability domain. |
| Table 2, Tables S3a and S3c, Figure 5A | table2_s3a_s3c_counts.csv, fig5a_coverage.csv | Count structures, scaffolds, sources and evidence by list size. Exclude modeling overlaps after selection, without replacing them. For Tables S3d and S3e the script checks counts only. |
| Figure 5B and Table S12 | fig5b_changes.csv, table_s12_ranking.csv | Compare stages for the fixed 100 compounds. Rank gain equals QSAR rank minus consensus rank. |
| Figure S8 | fig_s8_medians.csv | Compare each three-search median with the candidate median for the same receptor. The tie count includes the candidate. |

## Data sources

The activity values are the aggregated responses used in the frozen model evaluation described in Methods S1. Methods S2 and S3 describe the screening libraries and evidence sources. The study used DrugBank, ZINC15, ChEMBL, KEGG DRUG and other sources cited in the manuscript. Consult the original providers for access to their records and applicable reuse conditions. [ChEMBL](https://www.ebi.ac.uk/chembl/) provides its data under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). See [Zdrazil et al., 2024](https://doi.org/10.1093/nar/gkad1004). The study authors computed the predictions, ranking statistics and docking summaries.


The ChEMBL-derived activity data in qsar_predictions.csv are shared under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The processing steps include aggregation at structure level, coding the scaffold groups and removing molecular identifiers. The original data are from ChEMBL, EMBL-EBI.
