# Allele3 | Spectrum and temporal change

## Five periods with fixed allele labels

At 375 of 3,772 non-MHC sites (9.94%), each of ALT1 and ALT2 was more frequent in at least one period. The waterfall follows those positions. With modern catalogue ranks held fixed, ALT2 led at 253, 156, 59, 33, 65 sites in order from 8–10 kyr BP to the present-day comparison. The samples differ in size and composition. TimeRarefaction.csv tests sensitivity to the number of sampled chromosome copies.

FigS4 uses a matched set for ALT1 and ALT2. REF is directly counted at selected published controls and ALT3 has its own measured panel. The four columns have separate denominators. The unused substitution in the two-ALT score analysis has no observed ALT3 in the focal catalogue.

## Three periods with adjustment

At 2,636 of 2,793 sites the same alternative led in all three bins. They represent 94.38% of this panel and contributed 89.90% (95% CI 87.23–92.58%) of the composition term. Within this subset, merging removed 43.40% of standardized squared change. For example, two frequencies can move in opposite directions without crossing. Their sum can then stay nearly constant. The denominator is a standardized squared-change statistic. See RankContribution.tsv.

The corresponding full-interval cross-region composition share was 44.74% across all eligible sites (44.18–45.14% omitting one region at a time). This is an internal check using the same regional samples. A missing ratio denotes signed components incompatible with a nonnegative share.

The weighted modern analysis is included in Modern.tsv.

At rarer ALT count 10, 12,550 of 82,254 gnomAD pairs were found together only after pooling groups (15.26%, random placement upper expectation 3.24%).

Combining the two ALT frequencies removed 44.78% (chromosome jackknife 95% CI 43.20–46.35%) of standardized squared temporal change at 2,793 ordered non-MHC sites. The estimate was 50.04% at a 5% floor and 44.04% after removing screened examples. These contrasts include population turnover and imputation effects.

Across regions, the average cross-product of changes in the ALT2 minus ALT1 frequency gap was 21.75 pp² in the first interval and 1.01 pp² in the second. Ancestry and period lengths differ.

Of 2,826 jointly testable sites, only ALT1 crossed the published threshold at 8 and only ALT2 at 4. Neither rank shows convincing enrichment. The selection statistics and dated frequencies use shared data.

## Endpoint precision

Of 19 screened pairs, 5 had a pointwise 95% interval inside ±1 percentage point. Below a 95% ceiling, 0 of 14 qualified. The number with sufficient precision even at zero change was 0. This comparison cannot establish stability over the full period.

## Two alternatives at one coordinate

Of 3,772 regional rank-concordant pairs outside the extended MHC, 59 moved in opposite directions by at least five percentage points each from 5–8 to 0–2 kyr BP. The sum of marginal frequencies changed by at most one point at 19 sites. 18 retained the same endpoint order. This exploratory screen does not establish an invariant sum, selection or ancestry-adjusted change.

Requiring all three periods to fall within one point, both alternatives to move monotonically and the sum to remain below 95% left 4 positions. See FigS3_ThreePeriods and FigS3_Ceiling. The additional filters are post hoc.

The high-statistic SNV list matched 14 records, including 4 ALT2 records. 2 also met the opposing-change screen. Missing records do not indicate a null test. See FigS3_ALT2, FigS3_Thresholds and FigS3_Sensitivities.

## Shared-data checks

Of 479 published leads, 452 matched one summary pair and 450 supplied nine windows. Median per-lead absolute frequency error averaged over windows was 0.0279 percentage points. Pruning with 503 comparators returned 484 leads including 362 exact matches. These checks do not refit the selection model.

## Other results

2,851 of 7,089 rank-concordant ALT2 bases met the joint early support criteria. Main_Results.tsv contains census, order, predicted impact, genomic context and temporal results. Source_Data/ contains the estimates, definitions, sensitivity tables and input checksums.

## Reading Paired_Sites.tsv

The rows are the union of the opposing-change screen and the ALT2 matches. Coordinates use GRCh38. RSID and X refer only to an ALT2 hit in the LD list. Missing values are unavailable. The early, middle and recent bins are 5–8, 2–5 and 0–2 kyr BP. Sum is the total of the two marginal frequencies (%) and share is 100 × ALT2 / sum. Changes d1, d2, net and gap are in percentage points and use recent minus early. Net = d1 + d2 and gap = d2 − d1. Strict_shape additionally requires a sum below 95%, a three-bin range ≤1 pp and both trajectories monotonic.

rs1146384 | C 38.38% to 29.09%, A 4.38% to 14.25%, three-period range of the sum 0.72 pp.

Paired intervals are in FigS3_PairedIntervals.csv. They are pointwise and conditional on the sampled panel.

Both alleles were tested at 2,826 pairs. Among them, only ALT1 crossed |X| > 5.45 at 8 sites, only ALT2 at 4, and both at 0. These pre-pruning record counts remain LD-correlated.
