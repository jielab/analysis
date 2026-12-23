## Fig1. Recorded disease history on either side of baseline

a, Each row is a recurrent, observed six-source history shared by the indicated number of first-year ICD cases. We selected up to four histories per REF stratum, including examples with GP or lipid-prescription dates when available. The horizontal axis gives ordered time intervals. The center marks enrollment. Symbols within an interval are offset for visibility. Absent symbols indicate an undated source. SRD is self-report, GP is primary care, Rx is a lipid-regulating prescription, REF is the UK Biobank first occurrence, and FOD is the locally mapped first occurrence. b, Ribbon width represents the number of people in each joint prescription, REF and ICD timing category among all first-year ICD cases. Prescriptions supply treatment context. REF and mapped FOD can share underlying records. c, The denominator in each interval is all incident hospital cases first recorded in that interval. This date audit counts day zero as baseline disease.

## Fig2. Baseline metabolic profiles identify recorded prior history among first-year ICD cases

a, The full-anchor metabolic score was fitted using pre-baseline and later hospital diagnoses and evaluated among held-out participants. Each of 25 bins is expressed as a percentage of its group. b, A separately frozen metabolic score is grouped into five fixed intervals, including 1.0 in the last interval. Labels give the number with strictly pre-baseline REF divided by all classifiable cases in that interval. Whiskers show family-bootstrap 95% intervals where estimable. The horizontal line is the prior-REF fraction across intervals. c, The within-treatment AUC pools comparable prior/no-prior pairs within baseline lipid-treatment strata. d, Paired differences compare the record-classification models with age, sex and lipid treatment before and after adding the metabolic score. The outcome is recorded history. Clinical onset was not adjudicated.

## Fig3. Metabolic differences across disease-history definitions and biochemical pathways

a, Each point is a measured metabolic feature in assayed first-year cases. The horizontal axis is the prior-REF minus no-prior group mean, in SD units of the no-prior group. The vertical axis uses the Benjamini–Hochberg FDR computed jointly across estimable REF, GP and self-report feature contrasts. b, Eighteen named features ordered by average-linkage clustering of their REF, GP and self-report effect sizes using Euclidean distance. These source definitions overlap and share the same comparator. Rows with incomplete effects follow the cluster. c, Cholesterol concentrations in small VLDL, IDL and large LDL illustrate lipoprotein remodeling. Eight metabolites map to glycolysis, ketone body metabolism and phenylalanine metabolism. Node values are the same signed REF contrasts. An asterisk denotes FDR < 0.05 across the original feature contrasts. Arrows show biochemical relationships, including multiple reactions from glucose to pyruvate. The map is a descriptive annotation. It estimates neither enrichment nor flux. 3-HB is 3-hydroxybutyrate. d, Absolute triglyceride concentration and triglyceride percentage use their respective reference SDs. Whiskers give family-clustered 95% intervals. These contrasts describe all assayed cases, including participants outside the held-out score evaluation.

## Fig4. Ten-year clinical plus protein prediction after screening the training cohort

a and b, Selected fitted protein coefficients use the same horizontal scale. Each fit uses eight unpenalized clinical variables and a binomial glmnet LASSO protein score on the paired-assay cohort. The conventional arm uses ICD-10 eligibility. The other arm excludes baseline REF and then first-year training cases above the frozen metabolic cutoff. Scaling is estimated in each fit and the independent validation set selects its penalty. A coefficient depends on scaling, correlated predictors and shrinkage. c and d, Each row compares the same held-out people across training rules. Panel c uses all ICD-eligible participants. Panel d also requires baseline REF eligibility. Bias is predicted minus observed risk in percentage points. AUC, Brier, log loss and bias use censoring weights and paired family-bootstrap intervals. Harrell C uses comparable event-time pairs and has a point difference only. The last column isolates the added metabolic screen from the REF screen. Figs4 includes the size-matched random screen.

## Fig5. Matched twin count, prediction error and coverage of future events

A matched twin is a reference participant within the study's sex and baseline profile matching rules. Each reference family contributes at most one person. Matching requires the same sex, age within five years, routine measures within 1.5 reference SDs, LE8 behaviors within 35 points, and up to three principal components per assay within 1.5 reference SDs. a and b, Fixed minimum twin counts are applied to complete query profiles. Participant coverage uses all eligible test participants as denominator. Event coverage uses all observed ten-year events. At zero, incomplete profiles remain outside the selected set. Brier scores in each nested set use inverse censoring weights. The twin rate uses outcomes among up to 64 nearby donors, with shrinkage toward the donor event rate and a molecular fallback where needed. c, Highest minus lowest development-defined twin-count band at a common mix of baseline predicted-risk deciles, by assay. d, A symmetric decomposition of the crude metabolic Brier difference into event frequency and error within future cases and noncases. Fixed event mix combines the last two contributions. Family-bootstrap intervals condition on the fitted models.

## Figs1. Overlap and ascertainment of prior coronary disease

a, Mutually exclusive combinations among all eligible, assayed first-year cases. b, Full-anchor AUC for each prior-source group against the same no-prior comparator in held-out families. c, Frozen-score AUC under the stricter recorded-history checks. Numerators and comparator counts appear beside each group. Raw GP refers to directly mapped dated records. The non-REF comparison uses prior raw GP, self-report, ICD-9 or procedure evidence, which may also contribute to REF. NE denotes insufficient information.

## Figs2. Timing, center transport and baseline lipid treatment

a, Frozen-score discrimination in first-year ICD cases by time of hospital recording and presence of a pre-baseline GP prescription. b, Each model was fitted away from the indicated center group and evaluated within it in held-out families. Counts report prior REF and no-prior comparators. c, Yield at the independently fixed score cutoff. The denominator in each flagged or unflagged column is the number reviewed in that stratum. The overall row includes them.

## Figs3. Cholesterol concentration, composition and source-specific contrasts

a, Cholesterol concentration and percentage of total subclass lipid by particle size. Each difference uses its analyte-specific SD in the no-prior group. b, The same eight clinical markers are evaluated under three overlapping history definitions. Each definition shares the same no-prior comparator. Whiskers give family-clustered 95% intervals for mean differences scaled by the observed reference SD. Pre-baseline treatment and case ascertainment can both affect these contrasts.

## Figs4. Sensitivity of model comparisons to the test population

The combined REF and metabolic training screen is compared with ICD-only training, REF screening alone and the size-matched random exclusion. The upper panels use the protein risk model in the paired-assay cohort and the lower panels use the metabolic risk model. Within each panel, differences and 95% CIs compare predictions in the same test families. REF test and ICD test denote REF-eligible and more broadly ICD-eligible test populations, respectively. Positive AUC differences and negative Brier differences favor the combined screen.

## Figs5. Coverage, training exclusions and borrowing matched outcomes

a, Count-ranked and risk-only rules retain equal proportions within each baseline molecular-risk decile. Differences give the Brier score for count selection minus the score for risk-only selection. b, Observed events retained by each rule as a fraction of all observed events. c, Change in test Brier after removing sparsely represented training profiles, against the full fit and a size-matched random removal. d, Paired error differences for a local event rate or calibrated blend relative to the molecular model. Whiskers in a, c and d give family-bootstrap 95% CIs.

## Figs6. Within-risk error, conditional error and incomplete matching data

a, Censoring-weighted Brier score multiplied by 100 across molecular-risk deciles defined in the donor bank, by the four calibration-derived count bands. A cell contributes when at least five participants have known outcomes. b, Eligible participants, known outcomes, observed cases and censoring-weighted mean squared errors. People with incomplete matching coordinates remain visible. The crude Brier score averages these losses at the event frequency of each count group.

## Figs7. Recorded history and the match-count contrast across six outcomes

a and b, Full-anchor AUC for prior REF among first-year hospital cases with metabolic or protein measurements. Counts identify prior-REF and no-prior groups. c and d, Highest-minus-lowest count difference in Brier standardized to common predicted-risk deciles in the respective test cohort. NE denotes an unestimated AUC. Sample sizes differ by assay. These are separate endpoint analyses within UK Biobank. MI can overlap CAD, and heart failure or MI was not required to follow a prior CAD event.

## Figs8. Calibration and event concentration in the matching study

a, Clinical and behavioral predictions and the corresponding clinical, behavioral and metabolic predictions in the same test participants, grouped by donor-derived molecular-risk deciles. Observed and predicted group risks use censoring weights. b, Cumulative proportion of observed events by cumulative fraction of participants with known ten-year status, ordered from highest to lowest risk decile. The decile totals use observed counts. This figure describes the matching-study models in people with known status. The four protein LASSO training screens use their own evaluation cohort in Figure 4.

## Figs9. Timing of the hospital record and baseline lipid treatment

Full-anchor metabolic history scores in held-out cases across nine timing intervals. Points give medians and lines give interquartile ranges. a, All cases. b, Cases with documented baseline lipid treatment status. Enrollment separates the pre-baseline and post-baseline intervals. The score was measured once per person. Group summaries across these intervals describe different people.

## Figs10. Paired source dates, delays and review yield

a, Proportion of all first-year ICD cases with a dated entry by each time, on an asinh(days/150) time scale. Each source uses all first-year ICD cases in its denominator. b, Median row date minus column date in years, restricted separately for each pair to cases with both dates. Each cell also gives the proportion of identical dates among jointly dated cases. The workbook supplies each pair's denominator, IQR and count of records on opposite sides of baseline. c, Cumulative time between a prior REF date and first hospital ICD, stratified by whether that ICD occurred in year one or later. d, Proportion of prior-REF histories recovered by descending frozen score at each review workload. The diamond marks the development-fixed cutoff and the diagonal gives the random-review benchmark.

## Figs11. Can twin support forecast an individual's future prediction error?

a, Lines show the risk-only forecast made at baseline. Points show mean realized squared errors of the molecular disease-risk prediction within the same risk-decile and twin-count cells. The risk-only forecast combines molecular risk with donor-derived error calibration. b, The heatmap gives the change in mean forecast, augmented minus risk-only, multiplied by 1,000. The augmented forecast uses twin count, effective donor count, distance, donor correction and profile completeness. Its regression and shrinkage are fixed in development families. c, Test-set mean squared error (MSE) of each forecast against individual realized squared error with inverse censoring weights. The paired difference uses a whole-family bootstrap. This comparison evaluates predicting error itself. It is separate from the Brier score for predicting disease.

## Figs12. Contribution of non-lipid analytes and baseline lipid treatment

a, Frozen scores fitted with all analytes or the predefined list of named non-lipid analytes are evaluated within the same treatment groups. b, Sensitivity, specificity and predictive values for agreement with prior REF at the cutoff fixed separately for each panel during development. Whiskers are family-bootstrap 95% intervals where estimable. PPV and NPV denote positive and negative predictive value in the classifiable first-year cohort.

## GraphicalAbstract. Baseline metabolic history and prediction error among matched twins

a, CAD history classification in held-out first-year cases, with and without first-year MI, using the full-anchor score. Whiskers are family-bootstrap 95% intervals. b, CAD Brier error at low and high matched twin count in the common six-outcome cohort. Results are shown for the entire count group and for participants who subsequently developed CAD.

## Fig6. Coronary overlap, history specificity and matched twin support across outcomes

a, The denominator is all first-year hospital cases of each related outcome. The bars separate identical CAD and outcome record dates from two different first-year dates. b, Full-anchor MI scores in held-out first-year MI cases, by strictly prior MI REF or no prior MI record with and without baseline CAD REF. Points and lines give medians and interquartile ranges. c, Full-anchor discrimination of prior CAD or AF in all classifiable cases and after the indicated exclusion. Counts give prior-history and comparison cases. Whiskers are family-bootstrap 95% intervals. d, One low and one high CAD-derived matched twin count group are evaluated in the same complete participants with known ten-year status for all six outcomes. Each contrast uses endpoint-specific risk deciles and censoring weights. Inner and outer intervals are pointwise and simultaneous family-bootstrap 95% intervals.

## Figs16. Which case–comparison pairs contribute to history discrimination?

The first-year MI (a) and AF (b) analyses are partitioned by baseline CAD REF status in the history-positive case and in the history-negative comparator. Each point gives the fraction of these pairs ranked concordantly, with half credit for ties. The numbers on the left give the two group sizes and the fraction of all pairs. The weighted mean of the cell AUCs equals the overall empirical AUC. Repeated pairs share individuals. Whiskers resample whole families and are shown only for cells with at least five families on each side. The workbook reports all five secondary endpoints.

## Figs13. Case frequency and prediction error in the same twin-count groups

The same two groups of participants are compared for each target outcome. Counts were fixed using CAD development data. Each endpoint uses its own model and censoring weights. Panels show ten-year event frequency (a), overall Brier score (b), mean squared error among future cases (c), and mean squared error among noncases (d). The latter two panels have different horizontal scales.

## Figs14. Cross-outcome ranking by six frozen ten-year risk models

a, Rows give the outcome and columns give the model used to rank participants. All cells use the same participants eligible with known ten-year status for all six analyses. b, The paired AUC difference compares the endpoint-specific ranking with the CAD model ranking for that endpoint. Whiskers are family-clustered Bonferroni 95% simultaneous intervals across five contrasts. Workbook sheets also give IPCW average precision, the weighted event rate and a complete-profile sensitivity analysis. These values evaluate rankings. A CAD probability cannot be read as an absolute risk of another disease.

## Figs15. History classification and protein-model screening across outcomes

a, Paired change in AUC after adding the frozen metabolic score to age, sex and lipid treatment for classifying the recorded history of first-year cases. NE indicates that the estimate was unavailable. b, Paired change in ten-year clinical plus protein AUC on the common REF-eligible test sample after metabolic screening beyond REF. Each label gives the additional number of training exclusions. Whiskers are pointwise family-bootstrap 95% intervals conditional on the training sample. The workbook includes matched random removals and the all-ICD test set.
