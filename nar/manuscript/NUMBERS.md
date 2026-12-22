# Numbers used in the manuscript, with their source

Every value quoted in `MANUSCRIPT.md` appears below with the file it was read from. Where the audit in
`nar/12_audit/` reconciled two versions of a number, the authoritative value is used and the superseded one is noted.
Paths are relative to the repository root. The authoritative list is `nar/12_audit/tables/MASTER_NUMBERS.tsv`.

## Section 3.1 Reproduction

| Value in manuscript | Source |
|---|---|
| Colorectal, authors' inputs: n = 114, 8 deaths, log-rank P = 0.0144 | `nar/02_organoid_only/tables/cross_set_summary.tsv` |
| Untreated n = 298, P = 0.1605 | same |
| Continuous score HR 1.52 per SD (0.94–2.46) | `nar/13_gaps_bio/tables/G2_decomposition_colon_5FU.tsv`, step 0 |
| Bladder: 30 proximal pathways, reported pathway rank 2, P = 0.031, HR 2.66 (1.06–6.69) | `nar/02_organoid_only/REPORT_BLCA_OV_LUAD_OTHER.md` §3.1 |
| Bladder rank-1 pathway: n = 79, 20 deaths, P = 0.0435; untreated n = 288, P = 0.929 | `nar/02_organoid_only/BLCA_OV_LUAD_OTHER/SUMMARY/tables/cross_set_summary.tsv` |
| Paper reported n = 77 treated / 294 untreated | ibid.; stated as a difference, not reconciled (patient list not public) |
| 77 original items all reproduced or explained | `nar/10_completeness/COMPLETENESS.md`; `nar/00_checklist/PAPER_CHECKLIST.md` |
| ERCC2 concordance P = 0.0030 (original data), 0.00055 (current) | `nar/02_organoid_only/REPORT_BLCA_OV_LUAD_OTHER.md` §3.4 |
| BRAF V600E P = 0.031 (original), 0.00072 (current) | `nar/02_organoid_only/COAD_vandewetering/tables/Fig5a_cetuximab_BRAF_V600E.tsv`. **Audit G11:** 0.00072 is TCGA-COAD only, matching the original design, and is the value to quote; 0.00048 in `nar/10_completeness` pools COAD and READ |
| Isogenic pairs: colorectal P = 0.0085, bladder P = 0.00022 | `nar/08_depmap/figures/S7_isogenic_pairs`; `nar/02_organoid_only/BLCA_lee2018/extras/` |

## Section 3.2 Decomposition and regimen

All decomposition values: `nar/13_gaps_bio/tables/G2_decomposition_colon_5FU.tsv`, figure
`nar/13_gaps_bio/figures/G2_decomposition_colon_5FU.png`.

| Value | Row of that table |
|---|---|
| Current data: n = 129, 25 deaths, P = 0.866, re-selected pathway = purine ribonucleoside monophosphate biosynthesis | cumulative step 7. **Audit I11:** the earlier `robust/` value of 0.62 is superseded and was corrected in `docs/PROJECT_SUMMARY.md` |
| Frozen pathway, authors' patient scores restored: P = 0.005 | "authors' patient NES" |
| Frozen pathway, authors' organoid scores restored: P = 0.620 | "authors' organoid NES" |
| Frozen pathway, authors' survival restored: P = 0.774 | "authors' 2019 survival" |
| Current patient scores into 2019 setup: frozen P = 0.512 | single-swap table |
| Authors' scores with current survival: P = 0.002 | single-swap table, "TCGA-CDR survival" |
| Current follow-up capped at 2019 freeze: P = 0.014 | single-swap table |
| Organoid scores alone: re-selected pathway P = 0.396, frozen 0.014 | cumulative step 2 |
| 94 of 114 patients also received oxaliplatin | `nar/02_organoid_only/tables/regimen_split_5FU_FOLFOX.tsv` |
| Current data by regimen: HR 1.22 with oxaliplatin, 1.50 without (n = 23); interaction 0.88 (0.33–2.31), P = 0.789 | `nar/13_gaps_bio/tables/G5_folfox_patients.tsv` |
| External cohort without oxaliplatin: RFS HR 0.96 (0.70–1.31), n = 126 | ibid., GSE39582 panel |
| Label equals partner drug's label in 99% of shared regimens | `docs/revamp/AUDIT_AND_POWER.md` §1.2 |

## Section 3.3 Generalisation

| Value | Source |
|---|---|
| 7 of 57 treated P < 0.05; permutation null mean 2.87, 95th pct 6, P = 0.030; binomial 0.023 | `nar/14_gaps_stats/tables/G9_permutation_null_summary.tsv`; `nar/05_A3_B1/tables/A3_expected_by_chance.tsv` |
| 4 of 7 in expected direction; smallest BH q = 0.063; original result q = 0.27 | `nar/05_A3_B1/tables/A3_master_results.tsv` |
| 6 of 11 patient clusters with a nominal hit, 2.34 expected, P = 0.012 | `nar/14_gaps_stats/tables/G9_permutation_null_summary.tsv` |
| Untreated 12 of 57, expected 2.96, permutation P = 0.0006 | ibid. **Note:** the binomial value of 0.00002 in `nar/05_A3_B1` assumes independence and overstates the excess (audit I08); the permutation value is quoted |
| Interaction 5 of 57, 3 of 5 wrong direction, smallest q = 0.36 | `nar/05_A3_B1/tables/A3_master_results.tsv` |
| Adjusted Cox: direction kept in 42 of 49; 27 of 49 under-supported; 20 of 22 adequately supported keep direction | `nar/05_A3_B1/tables/A3_adjusted_cox_epv.tsv` |
| Untreated colorectal: median age 60 vs 73, stage III–IV 84% vs 23%, MSI-H 6% vs 19% | `nar/14_gaps_stats/tables/G12_baseline_treated_vs_untreated.tsv` |
| Pooled HR 0.96 (0.90–1.03), tau² 0.006, I² 20%, PI 0.81–1.15, one-sided upper 1.02 | `nar/14_gaps_stats/tables/G10_random_effects_meta.tsv` |
| One per cluster: 0.88 (0.72–1.07), upper 1.03; class upper limits 1.07–1.15 | ibid. |
| Median 17 deaths; median minimal detectable HR 3.9; 2 of 57 with 80% power for HR 1.5 | `nar/05_A3_B1/tables/A3_master_results.tsv` |
| Original analysis: power 0.09, type M 4.2, type S 6% | `nar/05_A3_B1/tables/A3_winners_curse.tsv` |
| External: 196 tests, 14 treated P < 0.05 (9.8 expected), 10 expected direction, 5 of 114 interactions, 10 beat random-signature null, 1 BH survivor | `nar/05_A3_B1/tables/B1_summary_counts.tsv`. Counts are post-audit (I01, I02); the pre-fix counts were 17 and 13 |
| Rectal survivor: HR 1.92 per SD, q = 0.002, no comparator arm | `nar/05_A3_B1/tables/B1_external_results.tsv` |
| Reported pathway externally: RFS HR 0.95 (0.72–1.25), n = 138 | ibid., post-audit definition |

## Section 3.4 Model benchmark

All values: `nar/07_B3_models/tables/benchmark_model_summary.tsv`, `cellline_cv_summary.tsv`,
`random_sets_vs_paper_pathway.tsv`, `alignment_with_vs_without.tsv`, `learning_curve_lab_models.tsv`.

| Value | Note |
|---|---|
| Lab-model Spearman: 0.072 published pathway, 0.261 fine-tuned fingerprint network, 0.220 gradient boosting, 0.214 random forest | mean over 46 pairs |
| Cell-blind 0.452, drug-blind 0.558 for gradient boosting; 0.023 cell-blind for the published pathway | |
| Patient concordance 0.464–0.528 for all models; random sets 0.499 | |
| 55% of random pathway sets match or beat the published pathway in patients | `random_sets_vs_paper_pathway.tsv` |
| Alignment changes mean concordance by −0.027 to +0.015, all non-significant | `alignment_with_vs_without.tsv` |
| Joint minus patient-only: 0 of 20 intervals above zero; joint minus organoid-only: 6 of 20; smallest lab weight chosen in 55 of 61 fits | `nar/14_gaps_stats` G16 tables; `nar/03_organoid_plus_patient/tables/summary_main.tsv` |

## Section 3.5 Pre-specified test

All values: `nar/09_registered_test/tables/stage1_primary.tsv`, `stage2_controlled.tsv`, `stage1_power.tsv`.

| Value | Source row |
|---|---|
| 0 of 7 drugs pass; all Holm P = 1.0 | stage1_primary |
| Gemcitabine 1.12 (0.94–1.32), P = 0.199, null P = 0.070 | stage1_primary |
| Paclitaxel 1.00 (0.89–1.13); 5-fluorouracil 0.93 (0.76–1.13) | stage1_primary |
| Oxaliplatin external 1.63 (1.00–2.64), one-sided P = 0.024, Holm 0.386, 30% power | stage2_controlled |
| Intervals exclude interaction effects above ~1.13–1.32 for three drugs | stage1_primary + stage1_power |
| Hypothesis file SHA-256 `a0bdd620…`, committed in `cf0e585` (2026-11-17 13:05:11 UTC) before the results commit `44d7246` (13:22:00 UTC); plan committed with the results | `nar/08_depmap/tables/frozen_hypotheses.sha256`; `nar/09_registered_test/ANALYSIS_PLAN.md`; audit I16 |

## Section 3.6 Mechanism

All values: `nar/08_depmap/tables/A_g_bh3_vs_bh3_mimetics.tsv`, `nar/13_gaps_bio/tables/G7_regression_added_value.tsv`,
`G3_bh3_vs_drugs_organoids.tsv`, `G3_response_range_organoids.tsv`.

| Value | Source |
|---|---|
| Navitoclax rho −0.206 (n = 926), −0.202 (961), −0.211 (772); ABT-737 −0.246, −0.238; q < 0.001 | A_g table |
| 5-fluorouracil ranks 203/378, 204/286, 409/460, 1179/1442 among screened drugs | `nar/08_depmap/REPORT.md` §e, g |
| Partial correlation −0.12 to −0.19 after adjustment; rank 1 of 672; no random set as strong | G7 table |
| Venetoclax and WEHI-539 consistent; obatoclax not | G7 table |
| Colorectal lines: no 5-fluorouracil association in any screen | `nar/08_depmap/tables/A_b_bh3_vs_5fu_colon.tsv`. **Audit I10:** the claim that every colorectal interval crosses zero is false for PRISM (rho +0.405, 0.030–0.681); the manuscript avoids that claim |
| 19 organoids: navitoclax rho 0.05 (−0.44 to 0.51), P = 0.850; screened to 2 µM; AUC 0.944–0.996; 19 of 19 above top dose | G3 tables |

## Section 3.7 What does transfer

| Value | Source |
|---|---|
| Breast: 13 of 13 cohorts, 3,511 patients, mean AUC 0.752 (0.728–0.775) | `robust/results/train_combined/part1_response_leave_one_cohort_out.tsv` |
| 8 of 15 further cohorts, mean 0.682 | `nar/18_other_cohorts/tables/part1_v2.tsv` |
| Subgroups 0.670 / 0.728 / 0.720; receptor status alone 0.693; proliferation alone 0.646; residualised 0.721 | `nar/20_breast_pathways/tables/subgroup_auc_pooled.tsv`, `proliferation_tests.tsv` |
| Every model family ≥ 0.734; best 0.764 | `nar/19_model_benchmark/tables/breast_loco_all_models.tsv` |
| ~100 pathways needed; random sets of 100–200 reach 0.730–0.743 | `nar/20_breast_pathways/tables/auc_vs_k.tsv` |
| No individual added agent identified in randomised comparisons | `nar/18_other_cohorts/tables/part2_v2.tsv`; `nar/POSITIVE_RESULTS/BORDERLINE.md` |
| Lung untreated HR 1.36 per SD (1.29–1.44), n = 2,938; adjuvant interaction 1.02, P = 0.95 | `nar/17_lung/tables/lung_untreated_prognosis.tsv`, `lung_adjuvant_interaction.tsv` |

## Values deliberately not used

- The HER2 trial arm differences (P = 0.025, 0.039): direction was not pre-specified and the effect runs opposite to a
  drug-specific interpretation (`nar/POSITIVE_RESULTS/BORDERLINE.md`).
- Immunotherapy response areas under the curve in lung: unstable across model variants and training pools (ibid.).
- Any result from the carboplatin line of work: the frozen score failed in ovarian cancer and in two further datasets
  (`robust/results/combination/carboplatin_third_test.tsv`).
- The STORM sorafenib cohort: the deposited data are confounded with outcome, since random signatures reach the same
  discrimination (`robust/ATLAS.md`).
