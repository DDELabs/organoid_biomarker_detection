# Organoid-derived network biomarkers of chemotherapy response: exact reproduction, failure to generalise across 57 analyses, and a pre-specified patient test

**Running title:** Re-evaluating organoid drug biomarkers

**Target journal:** NAR Cancer (standard article)

**Status:** Draft 1, assembled 2026-12-22. Every number is copied from an audited source table; the source path is
given in `NUMBERS.md`, which pairs each value in this draft with its file. Values that the audit in `nar/12_audit/`
declared authoritative are used in preference to any other version in the repository.

---

## Abstract

Patient-derived organoids are widely used to discover drug-response biomarkers, but few such biomarkers have been
tested outside the study that found them. We re-evaluated a published network-based machine-learning framework that
links organoid drug response to patient survival through drug-proximal Reactome pathways. Using the original authors'
inputs, the colorectal 5-fluorouracil result reproduced exactly (114 treated patients, 8 deaths, log-rank P = 0.014),
as did the bladder cisplatin pathway (P = 0.031) and its concordance with ERCC2 mutation (P = 0.003). We then applied
the same pipeline to 57 lab-model–drug–cohort analyses spanning seven cancer types and 11 organoid, xenograft and
cell-line sets, and to 196 tests in 21 external cohort settings. Seven of 57 analyses reached P < 0.05 against 2.87
expected under a dependence-aware permutation null (P = 0.030), only four pointed in the predicted direction, and none
survived false-discovery control. The same pathway splits separated untreated patients more often (12 of 57,
permutation P = 0.0006), indicating prognostic rather than drug-specific signal; a random-effects meta-analysis across
the 57 analyses gave a pooled hazard ratio of 0.96 per standard deviation (95% CI 0.90–1.03) and excluded an average
effect above 1.02. The median analysis had 17 deaths and could detect only hazard ratios above 3.9. In the original
cohort, 94 of 114 patients recorded as receiving 5-fluorouracil also received oxaliplatin. Decomposing the change
between the 2019 and current data releases isolated patient-side expression scoring as the cause: with the reported
pathway held fixed, restoring the authors' 2019 patient scores returned P = 0.005, whereas restoring their organoid
scores returned P = 0.620. Across about 800–960 cell lines in three independent screens, the reported colorectal
pathway tracked sensitivity to the BCL-2/BCL-X_L inhibitors navitoclax and ABT-737 (rho −0.20 to −0.25, q < 0.001) but
not to 5-fluorouracil, and it remained the top-ranked pathway of 672 after adjustment for BCL2, BCL2L1, MCL1 and
proliferation, identifying it as a marker of apoptotic priming. A pre-specified pan-cancer test of 35
cell-line-derived pathway hypotheses for seven drugs found no drug-specific interaction (paclitaxel hazard ratio 1.00,
95% CI 0.89–1.13). Benchmarking 17 model families across 46 lab-model–drug pairs improved prediction within lab models
and cell lines but not in patients, where every model lay between 0.464 and 0.528 in concordance. Organoid-derived
pathway biomarkers capture real biology, but establishing clinical value requires drug-specific comparator arms and
several hundred events; we provide code, frozen hypotheses and power tables to support such tests.

**Keywords:** organoids; drug-response biomarkers; reproducibility; network proximity; pathway signatures; statistical
power

---

## Graphical abstract

**Not generated, by design.** This manuscript reports measured results, so every display item must be drawn from the
project's own result tables. The repository already contains 354 figures and 910 tables built from those data, and
the figure plan below assembles the main figures from them. An illustrative schematic generated from a text prompt
would not be traceable to a source table and has therefore been left out; if the journal requests a graphical
abstract, panel (a) of Figure 1 plus the summary scorecard of Figure 7 can be laid out as one, which is a layout task
rather than new analysis.

---

## 1. Introduction

Patient-derived organoids reproduce much of the histology, genetics and drug sensitivity of the tumours they come
from, and they have become a standard tool for pre-clinical drug testing. Their appeal rests on a simple promise: a
tumour grown outside the patient can be exposed to many drugs at once, and what kills the organoid should also help
the patient. Functional versions of that promise have held up reasonably well. Prospective studies in colorectal and
gastrointestinal cancer have shown that organoid response predicts clinical response for some agents, and a 2026
meta-analysis of 411 patient–model pairs reported about 70% concordance between organoid or xenograft response and
the matched patient's outcome.

A second, more ambitious use of organoids is to learn a transcriptomic biomarker from them. Here the organoid screen
is not the assay applied to the patient; instead it trains a model whose features are measured in the patient's own
tumour. Kong and colleagues combined three ingredients into such a framework: drug-target proximity on a
protein–protein interaction network to shortlist candidate pathways, single-sample pathway activity scores in a panel
of organoids to train a regularised model of drug sensitivity, and the single most heavily weighted pathway as a
biomarker evaluated by splitting treated patients at its median. Applied to colorectal organoids and
5-fluorouracil-treated patients from The Cancer Genome Atlas, the framework identified activation of BH3-only
proteins, which separated survival with a log-rank P of 0.014; applied to bladder organoids and cisplatin, it
identified an amino-acid synthesis and interconversion pathway with P = 0.01. The appeal of this design is that it
yields a mechanistic hypothesis alongside a prediction, and that the biomarker can in principle be read from any
tumour transcriptome.

Transcriptomic biomarkers learned in one small cohort frequently fail to replicate, and the reasons are well
catalogued: random gene signatures associate with outcome in breast cancer at rates far above chance, small studies
with few events exaggerate the effects they detect, and treatment records in observational cohorts confound the drug
of interest with its regimen partners. None of this is specific to organoids, but organoid-trained models are exposed
to all three at once, because the training set is typically 15 to 50 models and the test set is typically a few dozen
treated patients with a recorded drug. Whether the organoid-to-patient transfer survives these pressures has not, to
our knowledge, been examined systematically. A PubMed search found no study that re-tests either reported biomarker
in patients, and the two later papers from the originating group moved to other prediction tasks.

We therefore set out to answer three questions. First, does the published framework reproduce on its own inputs, and
if the headline result changes on current data, which input is responsible? Second, does the framework generalise
when the same pipeline, unchanged, is applied to every cancer type, drug and lab-model set for which public data
permit a test, and to independent cohorts? Third, if the transfer fails, what does the organoid signal actually
measure, and what study design would be needed to test such hypotheses properly? We answer the first question by
exact reproduction and by a one-factor-at-a-time decomposition, the second by 57 organoid-only analyses, 196 external
tests, a dependence-aware permutation null, a random-effects meta-analysis and a model benchmark, and the third by
cell-line mechanism analyses and a pre-specified pan-cancer test of frozen hypotheses.

---

## 2. Materials and methods

### 2.1 Reproduction of the original framework

The published code was ported to Python 3 with no change to its logic, and the port was verified against the original
outputs. Network proximity was recomputed on STRING edges above the published confidence cut-off using the
closest-distance z-score of Menche and colleagues, and pathway activity was computed by single-sample gene set
enrichment analysis over Reactome. Two input states were maintained throughout. The *authors' setup* uses the
deposited 2019 enrichment scores, drug records, organoid response file and survival table. The *current setup* uses
the present Genomic Data Commons STAR FPKM-UQ expression release scored through the same pipeline, the current drug
record parser, the curated organoid response table and TCGA-CDR survival. Patients were considered treated with a
drug when the Biospecimen Core Resource clinical drug file recorded that drug; patients with no drug record form the
comparison group referred to as untreated, which is not a randomised control arm.

To attribute the change between the two states, each input was substituted singly in both directions, and the
substitutions were also applied cumulatively. Each step was evaluated twice: once allowing the model to re-select its
top-ranked pathway, and once with the originally reported pathway frozen.

### 2.2 The 57-analysis generalisation survey

The unchanged pipeline was applied to every combination of lab-model set, drug and TCGA cohort with at least 15
treated patients, giving 57 analyses across seven cancer types and 11 pre-clinical sets comprising organoids,
patient-derived xenografts and, where no organoid screen existed for the drug, cell lines used as a declared
substitute. For each analysis we recorded the treated-patient log-rank P for the median split, the hazard ratio per
standard deviation of the continuous score, the same quantities in untreated patients, the score-by-treatment
interaction, a Cox model adjusted for age, sex, stage, tumour purity, microsatellite status and regimen partners, a
whole-pipeline permutation of the organoid response, and a random-pathway bootstrap. All 114 stored log-rank P values
were reproduced exactly from saved coefficients before any further analysis.

Multiplicity was handled in three ways. Benjamini-Hochberg and Holm corrections were applied across the family of 57.
Because analyses share patients, survival times and event indicators were additionally shuffled jointly within each
patient pool 5,000 times, with analyses that share patients receiving the same shuffle, and the null distribution of
the count of P < 0.05 was recorded. Finally, effects were pooled by restricted maximum likelihood random-effects
meta-analysis of the signed log hazard ratio, with Hartung-Knapp-Sidik-Jonkman confidence intervals and a prediction
interval; equivalence bounds were read from the one-sided 95% upper limit. Power and the minimal detectable hazard
ratio at 80% power were computed by Schoenfeld's formula, and type S and type M errors were computed following Gelman
and Carlin.

### 2.3 External validation of frozen signatures

Fifteen distinct signatures, each as the rank-1 pathway alone and as the top-ten-pathway model with its saved
coefficients, were applied unchanged to 21 cohort, endpoint and comparison settings, giving 196 primary tests.
Patients were scored with within-sample rank scores, which are invariant to expression units and platform, and each
pathway was standardised within cohort. Every test was accompanied by a null built from 1,000 random signatures of
the same size. Treated-group definitions were harmonised across analyses after audit, so that one definition of the
treated group is used per cohort.

### 2.4 Mechanism analyses in cell lines and organoids

Pathway scores were correlated with drug sensitivity in GDSC1, GDSC2, CTRPv2 and PRISM with cancer lineage removed,
and the added value of the pathway beyond BCL2, BCL2L1, MCL1 expression and an E2F proliferation score was assessed
by nested regression, with the pathway's rank among all 672 Reactome pathways and a null of random gene sets of
matched size. The same correlations were computed inside the 19 colorectal organoids of the original training panel,
for which navitoclax and obatoclax were screened.

### 2.5 Pre-specified test of frozen hypotheses

Thirty-five pathway hypotheses, five for each of seven drugs, were derived from cell-line and dependency data without
using any patient outcome, written to a file with its SHA-256 hash, and committed to the public repository before any
patient outcome was opened. The analysis code verifies the hash at every run and stops if it differs. Stage 1 tested
the score-by-drug interaction on progression-free interval in pan-cancer TCGA with time-varying exposure, stratified
by cancer type and adjusted for purity, with Holm correction across the seven primary tests and a random-signature
null. Stage 2 applied the same frozen scores to 17 controlled external tests in 13 cohorts, one-sided at 0.025. We
describe this as a pre-specified, internally time-stamped plan rather than a registration: the hypothesis file and
its hash were committed before the outcome analyses, but the analysis plan was first committed alongside the results,
so its timing rests on internal file hashes. The file, the plan and the hashes will be deposited publicly at
submission.

### 2.6 Model benchmark

Seventeen model families were compared on 46 lab-model–drug pairs using identical splits and identical treated-patient
sets: the published single-pathway and two-pathway readouts, ridge on all network pathways, elastic net, random
forest and gradient boosting, four alternative feature sets from the original comparison, a multi-omics-style deep
network, a molecular-fingerprint network pretrained on cell lines and evaluated zero-shot and fine-tuned, a graph
convolutional network on the interaction network, and controls comprising 100 random pathway sets of matched size,
centrality-ranked pathways, and model-to-tumour alignment. Three tasks were scored: held-out lab-model response,
treated-patient survival, and cell-line cross-validation with either cells or drugs held out.

### 2.7 Software, data and reproducibility

Analyses used Python 3 with pandas, NumPy, SciPy, scikit-learn, statsmodels, gseapy and networkx. Log-rank tests use
the statsmodels implementation and Cox models its proportional-hazards regression; the custom time-varying Cox model
used in the pre-specified test agrees with it to eight decimals. Random seeds are fixed in every script. Every input
file is recorded with its size and SHA-256 hash. Code, derived tables and figures will be deposited at submission.

---

## 3. Results

### 3.1 The published results reproduce exactly on the original inputs

Run on the authors' own deposited inputs, the framework returned the reported colorectal result without modification:
activation of BH3-only proteins was the top-ranked pathway, and the median split of 114 5-fluorouracil-treated
patients with 8 deaths gave a log-rank P of 0.0144 against the published 0.014, while the same split in 298 untreated
patients gave P = 0.1605 against the published 0.16. All 8 deaths fell in the predicted non-responder group, so the
median-split hazard ratio is not estimable; the continuous score gives 1.52 per standard deviation (95% CI 0.94–2.46).
The bladder analysis reproduced with one qualification. The pipeline shortlisted 30 proximal pathways, matching the
published count, but the reported amino-acid pathway ranked second rather than first in its own model; it separated
cisplatin-treated patients at P = 0.031 with a hazard ratio of 2.66 (1.06–6.69), against the published 0.01, which
used half-maximal inhibitory concentrations that are not public, whereas we used the area under the dose-response
curve. The rank-1 pathway of our reproduction gave P = 0.0435 in 79 treated patients with 20 deaths, and P = 0.929 in
288 untreated patients. Of 77 individual items extracted from the original paper, all were either reproduced or
explained.

The mechanistic checks also reproduced. Bladder tumours carrying ERCC2 mutations scored as more cisplatin-sensitive
(one-sided P = 0.0030, and P = 0.00055 on current data), the cetuximab model separated BRAF V600E colorectal tumours
(P = 0.031 on the original data and P = 0.00072 on current data), and isogenic cell-line pairs behaved as reported,
with the colorectal pair reaching P = 0.0085 and the bladder pair P = 0.00022. We take these to show that the
organoid-trained models do learn biology that is detectable outside the organoids themselves, a point we return to in
section 3.6.

### 3.2 The headline result does not survive the current data release, and patient-side scoring is why

Running the identical pipeline on the current data release moved the colorectal result from P = 0.014 to P = 0.866, in
129 treated patients with 25 deaths, and changed the top-ranked pathway from activation of BH3-only proteins to
purine ribonucleoside monophosphate biosynthesis. Because both the data and the selected pathway changed, the raw
comparison is uninformative about cause, so we substituted inputs one at a time.

With the reported pathway frozen, restoring the authors' 2019 patient enrichment scores into the otherwise current
analysis returned P = 0.005, whereas restoring their organoid scores returned P = 0.620 and restoring their survival
table returned P = 0.774. Going the other way, substituting current patient scores into the otherwise 2019 analysis
moved the frozen pathway from P = 0.014 to P = 0.512. Longer follow-up is not the explanation: with the authors'
scores retained, current survival with its additional events gave P = 0.002, and capping current follow-up at the 2019
freeze date reproduced the original P = 0.014 exactly. The organoid side governs which pathway the model selects
rather than how the patients separate, since recomputing organoid scores alone moved the re-selected pathway to
P = 0.396 while leaving the frozen pathway at P = 0.014. The conclusion is narrow but firm: the 2019 and current
patient expression pipelines rank the same 5-fluorouracil patients differently for this pathway, and that single
substitution accounts for the result.

A second feature of the original cohort constrains what the biomarker can be said to predict. Of the 114 patients
recorded as receiving 5-fluorouracil, 94 also received oxaliplatin, so the cohort is in practice a
FOLFOX cohort. On current data the frozen pathway gave a hazard ratio of 1.22 per standard deviation among patients
who received oxaliplatin and 1.50 among the 23 who did not, with a score-by-oxaliplatin interaction of 0.88
(0.33–2.31, P = 0.789); the groups are far too small to separate a 5-fluorouracil effect from a regimen effect. In an
independent colorectal cohort the frozen pathway gave a relapse-free survival hazard ratio of 0.96 (0.70–1.31) in 126
patients treated without oxaliplatin, and the FOLFOX-versus-fluoropyrimidine interaction was not significant. Across
TCGA more generally, a drug's response label equals its regimen partner's label in 99% of shared regimens, so
drug-specific claims from such records are not identifiable in principle.

### 3.3 The framework does not generalise across cancers, drugs and lab-model sets

Applying the unchanged pipeline to all 57 analyses, 7 reached a treated-patient log-rank P below 0.05. The
dependence-aware permutation null, which shuffles survival jointly within shared patient pools, placed the expected
count at 2.87 with a 95th percentile of 6, giving P = 0.030; the naive binomial value was 0.023, so the shared-patient
structure barely alters the picture. Only 4 of the 7 pointed in the predicted direction, and none survived
false-discovery control, the smallest Benjamini-Hochberg q being 0.063 for a melanoma xenograft analysis whose effect
runs the opposite way. The original colorectal result sits at q = 0.27 within this family. Taking one analysis per
independent patient cluster, 6 of 11 clusters contained at least one nominal hit against 2.34 expected (P = 0.012), so
a weak excess of small P values is real; the question is what produces it.

The untreated comparison group answers that question. The same pathway splits reached P < 0.05 in 12 of 57 untreated
analyses, against 2.96 expected under the same permutation null (P = 0.0006), a larger excess than in treated
patients even though untreated patients cannot exhibit drug response. The score-by-treatment interaction, which is
the test a predictive biomarker must pass, reached P < 0.05 in 5 of 57 analyses with 3 of those 5 running the wrong
way, and its smallest q was 0.36. Adjustment for clinical covariates preserved the direction in 42 of 49 estimable
analyses, though 27 of those models had fewer than three deaths per estimated term; among the 22 adequately supported
models, 20 preserved direction. We note that the untreated group differs systematically from the treated group: in
colorectal cancer the untreated patients were a median of 13 years older, 84% versus 23% were stage III or IV, and
microsatellite-high tumours were three times more common, so untreated splits measure prognosis in a different case
mix rather than providing a control arm.

Pooling the 57 analyses by random-effects meta-analysis gave a hazard ratio of 0.96 per standard deviation
(95% CI 0.90–1.03) with between-analysis variance of 0.006, heterogeneity of 20%, and a prediction interval of
0.81–1.15. The one-sided 95% upper limit of 1.02 excludes an average effect above 1.02 per standard deviation.
Restricting to one analysis per patient cluster gave 0.88 (0.72–1.07) with an upper limit of 1.03, and within drug
classes the upper limits ranged from 1.07 to 1.15. This is the paper's central estimate of absence, and it is far more
informative than any individual null result.

Power explains why individual analyses cannot do better. The median analysis had 17 deaths and could detect only
hazard ratios above 3.9 at 80% power; just 2 of 57 analyses had 80% power for a hazard ratio of 1.5. For the original
colorectal analysis with its 8 deaths, power against a true hazard ratio of 1.5 was 0.09, the expected exaggeration of
a significant estimate was 4.2-fold, and the chance of recovering the wrong sign was 6%. A framework evaluated under
these conditions will produce occasional striking results whether or not it works.

Frozen signatures fared no better in independent cohorts. Of 196 primary tests, 14 reached P < 0.05 in the treated arm
against 9.8 expected, 10 of them in the predicted direction; of 114 tests that had a comparator arm, 5 interactions
reached P < 0.05; and 10 of 196 beat the random-signature null at 0.05, against 9.8 expected. One test survived
Benjamini-Hochberg correction across the 196: a colorectal 5-fluorouracil signature in a rectal cohort, with a hazard
ratio of 1.92 per standard deviation and q = 0.002, in a cohort with no comparator arm, so the result cannot
distinguish prognosis from prediction. The originally reported pathway itself gave a relapse-free survival hazard
ratio of 0.95 (0.72–1.25) in the largest external colorectal cohort.

### 3.4 Better models improve pre-clinical prediction but not patient prediction

A reasonable objection is that the single-pathway readout is simply a weak model. Across 46 lab-model–drug pairs and
17 model families, the objection holds for the pre-clinical tasks and fails for the patient task. On held-out lab
models, mean Spearman correlation rose from 0.072 for the published single pathway to 0.261 for a fine-tuned
fingerprint network, with gradient boosting at 0.220 and random forest at 0.214. On cell lines, gradient boosting led
both the cell-blind task at 0.452 and the drug-blind task at 0.558, against 0.023 for the single pathway in the
cell-blind task. In treated patients, however, every model lay between 0.464 and 0.528 in concordance, with random
pathway sets at 0.499, and no model's confidence interval excluded chance by a margin that would matter clinically.
Averaged over the 46 pairs, 55% of random pathway sets achieved a patient concordance at least as high as the
published pathway. Model-to-tumour alignment changed mean concordance by between −0.027 and +0.015 with no
significant effect, and reduced held-out lab-model correlation. Learning curves show the many-feature models
improving steadily with more lab models while patient concordance stays flat near 0.5 at every training size.

Joint models that learn from organoids and patients together behaved the same way. Across 11 analysis units, paired
bootstrap intervals for the difference in concordance between the joint model and a patient-only model excluded zero
in none of 20 unit-by-outcome comparisons, while the joint model beat an organoid-only model in 6 of 20. The inner
cross-validation chose the smallest available weight on the lab-model term in 55 of 61 fits. The information in these
joint models comes from the patients.

### 3.5 A pre-specified test of frozen hypotheses excludes moderate effects for three drugs

Stage 1 tested 35 frozen pathway hypotheses for seven drugs in pan-cancer TCGA. No drug showed the predicted
score-by-drug interaction, and all seven Holm-adjusted P values were 1.0. The closest was gemcitabine, with an
interaction hazard ratio of 1.12 (0.94–1.32, P = 0.199, random-signature P = 0.070); paclitaxel gave 1.00
(0.89–1.13) and 5-fluorouracil 0.93 (0.76–1.13). Stage 2 applied the same frozen scores to 17 controlled external
tests, of which one reached a one-sided P below 0.025, an oxaliplatin comparison of FOLFOX against FOLFIRI with a
progression-free survival interaction of 1.63 (1.00–2.64, P = 0.024, Holm 0.386); that test had 30% power and the
other oxaliplatin cohorts pointed the other way.

The value of this arm is not the absence of significance but the intervals. For paclitaxel, gemcitabine and
5-fluorouracil, the only drugs with at least 80% power for an interaction hazard ratio of 1.43, the data exclude
interaction effects above roughly 1.13 to 1.32 per standard deviation. For irinotecan, sorafenib, oxaliplatin and
pemetrexed the available patient data cannot decide either way, and we report them as such.

### 3.6 The colorectal biomarker measures apoptotic priming, not fluoropyrimidine response

The reported colorectal pathway is not noise; it is a real readout of the wrong thing. Across cancer cell lines with
lineage removed, the pathway score tracked sensitivity to the BCL-2/BCL-X_L inhibitor navitoclax in three independent
screens (rho −0.206 in 926 lines, −0.202 in 961, −0.211 in 772) and to ABT-737 (−0.246 and −0.238), all with
q < 0.001, while 5-fluorouracil ranked between 203rd and 1,179th of the drugs screened. The association is not
reducible to simpler markers: after adjustment for BCL2, BCL2L1 and MCL1 expression, an E2F proliferation score and
lineage, the pathway retained a partial correlation of −0.12 to −0.19 and ranked first of 672 Reactome pathways for
every BH3-mimetic tested, with no random gene set of matched size performing as well. Venetoclax and the BCL-X_L
-selective WEHI-539 behaved consistently, while the non-selective obatoclax did not.

Within colorectal lines specifically, the pathway did not track 5-fluorouracil in any screen. One isogenic pair did
support the organoid-derived direction after fluorouracil exposure. In the 19 colorectal organoids of the original
training panel, the navitoclax association was not visible (rho 0.05, 95% CI −0.44 to 0.51, P = 0.850), but the data
cannot settle the question: navitoclax was screened only to 2 µM, every organoid's area under the curve lay between
0.944 and 0.996, and all 19 half-maximal values exceed the top dose. We therefore state the apoptotic-priming finding
as established in cell lines and untested in organoids, and note that settling it requires a screen with a higher top
dose.

### 3.7 What does transfer when the design is adequate

Two findings from the same data illustrate what the patient side can support when events are plentiful and the
endpoint is response rather than survival. A pathway model trained on treated breast cancer cohorts and tested on a
held-out cohort predicted pathological complete response in 13 of 13 cohorts comprising 3,511 patients, with a mean
area under the curve of 0.752 (0.728–0.775), and in 8 of 15 further cohorts assembled later (mean 0.682). The
prediction held within receptor subgroups, exceeded receptor status alone (0.693) and proliferation alone (0.646),
and survived regressing proliferation out (0.721). Every one of 17 model families reached 0.734 or above, so the
result is a property of the data rather than of a model choice. Two cautions apply. The signal requires roughly 100
pathways, and random sets of 100 to 200 pathways reached 0.730 to 0.743, so individual pathways should not be read as
the biomarkers. And the model predicts response to chemotherapy in general: in randomised comparisons it did not
identify benefit from any individual added agent. Separately, a pathway score was strongly prognostic in 2,938
untreated lung cancer patients (hazard ratio 1.36 per standard deviation, 1.29–1.44) yet showed no interaction with
adjuvant chemotherapy in the one randomised trial available (1.02, P = 0.95). Both results reinforce the main
finding: pathway transcriptomics carries prognostic and general-chemosensitivity information, and the drug-specific
component is the part that does not survive testing.

---

## 4. Discussion

The published framework is computationally correct and its reported results are reproducible on the inputs on which
they were obtained. What does not hold is the inference drawn from them. Three independent lines of evidence point
the same way. The result is fragile to a change of expression pipeline, and we have localised that fragility to
patient-side scoring rather than to survival data, follow-up or the organoid panel. The approach does not generalise:
across 57 analyses the pooled effect is 0.96 per standard deviation with an upper bound of 1.02, and the same splits
separate untreated patients more often than treated ones. And the cohort in which the original claim was made cannot
support a drug-specific claim, because 94 of its 114 patients received a two-drug regimen and 8 deaths cannot
distinguish anything from anything.

We think the prognostic-versus-predictive distinction is the heart of the matter. A pathway score built from
proliferation-related, metabolic and stress-response biology will separate survival in almost any cohort, because it
is reading tumour aggressiveness. Splitting treated patients at the median of such a score and finding a survival
difference is therefore weak evidence for drug specificity, and the untreated excess we observe is what one would
predict if that were all that is happening. The test that distinguishes the two is the score-by-treatment
interaction, which requires a comparator arm; it reached nominal significance in 5 of 57 analyses with the wrong sign
in 3, and in the pre-specified arm it was null for all seven drugs with informative intervals for three.

It would be wrong to read this as a verdict on organoids. The functional literature supports organoid response as an
avatar of patient response for some drugs, and our own mechanistic reproductions show that the organoid-trained
models capture genuine biology: the bladder model's concordance with ERCC2 mutation, the colorectal model's
separation of BRAF V600E tumours, and most clearly the colorectal pathway's association with BH3-mimetic sensitivity
across three screens of about 800 to 960 lines, where it outranks all 671 other Reactome pathways after adjustment for
the obvious confounders. What fails is a narrower step, and it is worth naming precisely: transferring a pathway
weight learned from 15 to 50 cultured models into a survival comparison among a few dozen retrospectively treated
patients. The organoids are not the limiting factor. Our benchmark shows that modern models extract substantially
more signal from the same organoid data, and extract it reproducibly in cell lines, without that gain reaching
patients at all. The bottleneck sits on the patient side.

That diagnosis implies a different study design rather than abandonment. Hypotheses should be generated from data
that contain no patient outcomes, which keeps every patient available for testing and reduces the test burden by
orders of magnitude. The unit of analysis should be a drug or regimen pooled across cancer types rather than a single
cancer-by-drug pair, because pooling is what produces enough events for an interaction test. The primary endpoint
should be a treatment-by-biomarker interaction in a design with a comparator arm, timed from treatment start. And
underpowered comparisons should be reported as descriptive rather than as passes or failures. Our pre-specified arm
is a first implementation of this design, and its informative intervals for three drugs are, in our view, worth more
than the nominal significances in the exploratory survey.

Several limitations qualify our conclusions. The comparison group in the survey is defined by absent drug records
rather than by randomisation, and we have shown it differs substantially in age, stage and microsatellite status; the
few genuinely randomised comparisons available to us are small. Most analyses are underpowered by construction, which
is the finding rather than a flaw, but it means that small true effects in particular drug-cohort pairs remain
possible, as the prediction interval up to 1.15 makes explicit. Our reproduction of the bladder analysis used area
under the curve because the original sensitivity values are not public, and the reported pathway ranked second rather
than first in its own model, which we describe neutrally rather than as an error. Where no organoid screen existed we
substituted cell lines and have labelled those analyses as such throughout. The apoptotic-priming finding is
established in two-dimensional lines and not yet in organoids. And the pre-specification is internally time-stamped:
the hypothesis file and its hash were committed publicly before any outcome was opened, but the analysis plan was
committed alongside the results, so we do not claim external registration.

Four things would settle what we could not. Organoid panels screened with BH3-mimetics to a higher top dose would
test the apoptotic-priming claim where the original claim was made. Paired organoid and patient response data, which
exist but are largely under controlled access, would test the transfer step directly rather than through survival.
Randomised single-drug comparisons with expression, which are rare in public repositories, would make interaction
tests identifiable. And response labels that are not free-text clinical assessments would remove a large part of the
noise we had to work around. Until such data are available, we suggest that transcriptomic biomarkers learned from
pre-clinical models be reported with the interaction test, the power calculation and the regimen composition that
their claims require, and we provide the code, the frozen hypotheses and the power tables needed to do so.

---

## 5. Figure plan

Each main figure is assembled from existing panels; no new analysis is required except where noted. Full source paths
for every panel are in `FIGURES.md`.

**Figure 1. Framework, data and statistical hierarchy.** Workflow schematic; network-proximity schematic; data map of
all 57 analyses; flow diagram of the pre-specified arm. A new panel assigns each test family to the descriptive,
exploratory or confirmatory tier with its correction and primary statistic.

**Figure 2. Exact reproduction and cohort composition.** Original colorectal panels on the authors' inputs; bladder
panels on the published source data; FOLFOX split of the original cohort; the same pipeline on current data; the
one-factor-at-a-time decomposition of the 2019-to-current change.

**Figure 3. Generalisation across 57 analyses.** Forest of all 57 hazard ratios; quantile plot of treated versus
untreated P values against the permutation null; interaction forest; power against event count with the minimal
detectable hazard ratio.

**Figure 4. Pooled estimate and frozen signatures in independent cohorts.** Random-effects meta-analysis forest with
prediction interval and equivalence bounds; signature-by-cohort heatmap; colorectal external forest; survival curves
in the largest external cohort.

**Figure 5. What the biomarkers measure.** Pathway score against BH3-mimetic sensitivity in three screens; the
pathway's rank among 672 after adjustment; the same test in the 19 colorectal organoids with its dose-range caveat;
ERCC2 concordance; BRAF V600E separation; isogenic pairs.

**Figure 6. Pre-specified test.** Frozen hypothesis derivation; Stage 1 interaction forest; random-signature null;
external cohort forest; summary heatmap.

**Figure 7. Can better models rescue transfer?** Benchmark of 17 model families across the three tasks; per-pair
concordance against random pathway sets; joint-model comparison with paired bootstrap intervals.

Supplementary material comprises 25 supplementary figures and 11 supplementary tables, listed in `FIGURES.md`,
including the checklist of all 77 original items, the master table of the 57 analyses, the external test table, the
frozen hypothesis file with its hash, and the merged data-version table.

---

## 6. Outstanding items before submission

1. **Citation search.** PubMed has no cited-by index and the citation APIs were unreachable from the analysis
   environment. A Google Scholar, Web of Science or OpenAlex search for works citing the original paper is needed to
   support the novelty claim.
2. **Public deposit.** The frozen hypothesis file, its hash and the analysis plan should be deposited on Zenodo or
   OSF, and the wording in section 2.5 adjusted accordingly.
3. **Reproducibility package.** One top-level run script, an environment file with versions, the merged data-version
   table, and a deposit of derived tables and figures.
4. **Figure assembly.** Layout of the seven main figures from the listed panels, with consistent fonts and colours,
   and re-rendering of the oversized colorectal panels at journal dimensions.
5. **Two small analyses.** The bladder equivalent of the decomposition in section 3.2, and a random-pathway null plus
   mutation-burden adjustment for the ERCC2 and BRAF V600E concordance results.
