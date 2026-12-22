# Figure and table manifest

Panels for the seven main figures, with their existing source files. Every path was checked to exist on branch
`claude/gallant-maxwell-5sb5vo`. Each figure directory also holds a `.pdf` and a `.caption.md` beside the `.png`.
Assembly is a layout task: no panel below requires new analysis unless marked **NEW**.

Two panels are marked NEW and are listed in `MANUSCRIPT.md` §6 as outstanding work.

## Figure 1. Framework, data and statistical hierarchy

| Panel | Source |
|---|---|
| a Workflow | `nar/10_completeness/figures/Fig1a_workflow_schematic.png` |
| b Network proximity | `nar/10_completeness/figures/Fig1b_network_proximity_schematic.png` |
| c Data map of all 57 analyses | `nar/10_completeness/figures/Fig1c_data_map_all_sets.png` |
| d Pre-specified arm flow | `nar/09_registered_test/figures/fig1_preregistration_flow.png` |
| e Statistical hierarchy | `nar/12_audit/tables/` statistical-hierarchy table; layout only |

## Figure 2. Exact reproduction and cohort composition

| Panel | Source |
|---|---|
| a Colorectal, authors' inputs | `nar/02_organoid_only/COAD_vandewetering/figures/Fig2a_Fig2d_Fig4e_SuppFig17_panels_COAD_authors_FLUOROURACIL.png` |
| b Bladder, published source data | `nar/02_organoid_only/BLCA_lee2018/paper/figures/BLCA_CISPLATIN_full.png`; `nar/02_organoid_only/BLCA_lee2018/extras/figures/S_BLCA_paper_biomarker_KM.png` |
| c FOLFOX split | `nar/02_organoid_only/COAD_vandewetering/figures/Fig2d_regimen_split_5FU_vs_FOLFOX.png` |
| d Same pipeline, current data | `nar/02_organoid_only/COAD_vandewetering/figures/Fig2a_Fig2d_Fig4e_SuppFig17_panels_COAD_FLUOROURACIL.png` |
| e Decomposition of the 2019-to-current change | `nar/13_gaps_bio/figures/G2_decomposition_colon_5FU.png` |

Panels a, b and d are currently rendered far above journal page size (up to 17 × 31 in) and must be re-rendered at
publication dimensions; the audit records this as issue I04.

## Figure 3. Generalisation across 57 analyses

| Panel | Source |
|---|---|
| a Forest of all 57 | `nar/05_A3_B1/figures/A3_Fig1_master_forest.png` |
| b Treated versus untreated against the permutation null | `nar/14_gaps_stats/figures/G9_permutation_null.png`; quantile plot `nar/05_A3_B1/figures/A3_Fig2_QQ_expected_by_chance.png` |
| c Interaction forest | `nar/05_A3_B1/figures/A3_Fig4_interaction_forest.png` |
| d Power against events | `nar/05_A3_B1/figures/A3_Fig5_power_vs_events.png` |

## Figure 4. Pooled estimate and frozen signatures in independent cohorts

| Panel | Source |
|---|---|
| a Meta-analysis forest with prediction interval | `nar/14_gaps_stats/figures/G10_meta_forest.png` |
| b Signature-by-cohort heatmap | `nar/05_A3_B1/figures/B1_Fig7_heatmap_signature_by_cohort.png` |
| c Colorectal external forest | `nar/05_A3_B1/figures/B1_Fig1_forest_colorectal.png` |
| d Survival curves, largest external cohort | `nar/05_A3_B1/figures/B1_Fig5_KM_main_cohorts.png` |

## Figure 5. What the biomarkers measure

| Panel | Source |
|---|---|
| a Pathway versus BH3-mimetics in three screens | `nar/08_depmap/figures/fig4_bh3_mimetics_and_crispr.png` |
| b Pathway versus every drug screened | `nar/08_depmap/figures/fig3_drug_specificity_and_bladder.png` |
| c Added value beyond BCL2, BCL2L1, MCL1 and proliferation | `nar/13_gaps_bio/figures/G7_bh3_beyond_simple_markers.png` |
| d Same test in the 19 colorectal organoids, with dose range | `nar/13_gaps_bio/figures/G3_bh3_vs_bh3_mimetics_organoids.png` |
| e ERCC2 concordance | `nar/02_organoid_only/BLCA_lee2018/extras/figures/S_BLCA_ERCC2_concordance.png` |
| f BRAF V600E separation | `nar/02_organoid_only/COAD_vandewetering/figures/Fig5a_cetuximab_BRAF_V600E.png` |
| g Isogenic pairs | `nar/08_depmap/figures/S7_isogenic_pairs.png` |

Panels e and f need the random-pathway null and mutation-burden adjustment noted in `MANUSCRIPT.md` §6 (**NEW**).

## Figure 6. Pre-specified test

| Panel | Source |
|---|---|
| a Frozen hypothesis derivation | `nar/08_depmap/figures/fig5_anchor_stage0_frozen_hypotheses.png` |
| b Stage 1 interaction forest | `nar/09_registered_test/figures/fig2_stage1_pooled_interaction_forest.png` |
| c Random-signature null | `nar/09_registered_test/figures/fig4_random_signature_null.png` |
| d External cohort forest | `nar/09_registered_test/figures/fig7_external_cohort_forest.png` |
| e Summary heatmap | `nar/09_registered_test/figures/fig8_summary_heatmap.png` |

## Figure 7. Can better models rescue transfer?

| Panel | Source |
|---|---|
| a Benchmark across the three tasks | `nar/07_B3_models/figures/B3_main_figure.png`; heatmap `B3_benchmark_heatmap.png` |
| b Per-pair concordance against random pathway sets | `nar/07_B3_models/figures/B3_random_pathway_sets.png`; task bars `B3_task_bars.png` |
| c Learning curves | `nar/07_B3_models/figures/B3_learning_curves.png` |
| d Joint model with paired bootstrap intervals | `nar/14_gaps_stats/figures/G16_joint_model_bootstrap.png`; `nar/03_organoid_plus_patient/figures/forest_cross_cancer.png` |
| e Alignment with and without | `nar/07_B3_models/figures/B3_alignment_with_without.png` |

## Supplementary figures

S1 PCA of models against tumours · S2 network neighbourhoods · S3 coefficients across learners · S4 cross-test
specificity matrix · S5 multi-pathway models · S6–S7 centrality and deep-learning replicas · S8–S9 targets and
neighbourhoods · S10 pathway size against P · S11 feature-set comparison · S12 isogenic pairs in other cancers ·
S13 mutation concordance across sets · S14 bootstrap recount · S15 cell-line-trained models · S16 proximity heatmap ·
S17 inner validation split · S18 cut-off sensitivity · S19 per-set forests · S20 adjusted against unadjusted Cox ·
S21 external forests by cancer · S22 mechanism controls · S23 pre-specified test extras · S24 joint models per cancer ·
S25 scoring-method agreement (`nar/14_gaps_stats/figures/G18_score_agreement.png`) and treated-versus-untreated
baseline table (`G12_baseline_treated_vs_untreated.png`).

Full paths for S1–S24 are in `nar/11_review/STORY_ASSESSMENT.md` §7, which this manifest supersedes only for the main
figures.

## Supplementary tables

| Table | Source |
|---|---|
| T1 Checklist of all 77 original items | `nar/10_completeness/completeness.tsv`; `nar/00_checklist/checklist.tsv` |
| T2 Master table of the 57 analyses | `nar/05_A3_B1/tables/A3_master_results.tsv` |
| T3 External tests and frozen signatures | `nar/05_A3_B1/tables/B1_external_results.tsv`, `B1_frozen_signatures.tsv` |
| T4 Clinical balance by predicted group | `nar/02_organoid_only/tables/SuppTable1_clinical_features_by_predicted_group.tsv` |
| T5 Treated against untreated baseline per cohort | `nar/14_gaps_stats/tables/G12_baseline_treated_vs_untreated.tsv` |
| T6 Model benchmark, all pairs and families | `nar/07_B3_models/tables/benchmark_long.tsv`, `benchmark_model_summary.tsv` |
| T7 Frozen hypotheses and hash; analysis plan | `nar/08_depmap/tables/frozen_hypotheses.tsv`, `.sha256`; `nar/09_registered_test/ANALYSIS_PLAN.md` |
| T8 Pre-specified test results and power | `nar/09_registered_test/tables/stage1_primary.tsv`, `stage1_sensitivity.tsv`, `stage1_power.tsv`, `stage2_controlled.tsv` |
| T9 Meta-analysis and equivalence bounds | `nar/14_gaps_stats/tables/G10_random_effects_meta.tsv`, `G10_per_analysis_equivalence.tsv` |
| T10 Power targets and label audit | `robust/revamp_audit/out/power_targets.tsv`, `regimen_confounding.tsv` |
| T11 Data versions, merged | each folder's `tables/data_versions.tsv`; merge outstanding |
