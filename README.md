# TCGA-KIRC: proteomic subgroups and survival

**Cristian Arias Ramírez, MD, MSc | Clinical data science and renal oncology**

This research asks whether proteomic subgroup membership in clear-cell renal cell carcinoma is associated with overall survival after accounting for clinicopathologic covariates. The initial descriptive multi-omics analysis is retained; this revision adds a corrected, adjusted survival analysis and outcome-blind cluster robustness checks.

![Hazard ratio audit](results/revision/survival_forest.png)

## Verified findings

| Analysis | Result |
| --- | --- |
| Matched cohort | 475 patients with RNA/RPPA profiles, 165 overall-survival events; original protein clusters 86 and 389. |
| Data correction | The prior clinical-stage field was coded Not Applicable for all 475. Pathologic AJCC stages I–IV are available for 472; use the correct field. Seven records lack valid stage or grade, leaving 468 patients and 163 events. |
| Unadjusted | Smaller protein cluster vs larger: HR 1.49 (95% CI 1.02–2.18), all 475. |
| Multivariable Cox | Age, sex, pathologic AJCC stage and histologic grade adjusted HR 1.70 (95% CI 1.15–2.52), p=0.0079. Global proportional hazards test p=0.0027. |
| Stratified sensitivity | Stratifying baseline hazards jointly by stage and grade, adjusting age/sex: HR 1.71 (95% CI 1.15–2.55), p=0.0082. Global PH p=0.607; cluster PH p=0.204. |
| Incremental association | Clinical model apparent C-index 0.764; adding protein cluster 0.767 (Δ 0.0036). Likelihood-ratio p=0.0117. Minimal apparent discrimination gain, not external prediction validation. |
| Stability | Recreated original k-means labels (ARI=1.00); five- and ten-PC sensitivities ARI 0.80 and 0.94. Across 100 80%-patient subsamples, median ARI 0.75 (5th–95th percentiles 0.54–0.96). |

The smaller cluster has an adjusted survival association in the same cohort. The global PH violation in the ordinary model motivates the stratified sensitivity; the cluster association persisted. This is not a clinically validated prognostic classifier, and the small apparent discrimination gain cautions against a predictive claim.

## Multi-omics context

Historical RPPA and RNA-seq differential tables and concordance analyses remain exploratory characterizations of the outcome-blind protein clusters. RPPA features used to define the clusters are not an independent confirmation of cluster biology. RNA concordance is within the same people, not external validation. Do not infer mechanism, causal effect or actionable treatment selection from these comparisons.

## Reproduce

[Methods](revision/METHODS.md) · [Data provenance](https://gdc.cancer.gov/about-data/publications/PanCan-Clinical-2018)

    Rscript revision/survival_audit.R data/processed/kirc_clinical_clean.tsv results/clustering/rppa_pca_clusters.tsv data/processed/kirc_matched_rppa.tsv
    python tests/verify_revision.py

- [Hazard ratios](results/revision/cluster_hazard_ratios.tsv)
- [Proportional hazards checks](results/revision/proportional_hazards.tsv) and [stratified model](results/revision/stratified_ph.tsv)
- [Clinical-model comparison](results/revision/summary.tsv)
- [Cluster sensitivity](results/revision/cluster_pc_sensitivity.tsv) and [resampling](results/revision/cluster_stability_summary.tsv)

## Limitations

Retrospective single dataset, selection into matched multi-omics, associations conditioned on available covariates, complete-case analysis, no independent external cohort, no prospective treatment data, and no validated patient-level model. The new tables contain aggregate results; no new individual records are distributed. The public TCGA-derived historical inputs remain linked to their source.

[Research portfolio](https://github.com/broncox456) · [ORCID](https://orcid.org/0009-0009-7503-222X)
