# Allele rank and temporal measurement

turnover-20261220.FINAL

**Start with Turnover.md.** Read the modern replication rates and the same-position ancient ranking tests before interpreting the score contrasts.

The first contrast compares the second and leading alternative at different two-ALT positions. Frequencies, centered reference triplet, focal ALT and chromosome are matched. The two catalogues share the same predictor.

| Catalogue | Design | Measure | Estimate | 95% CI | Weight | Chromosomes |
|---|---|---|---:|---|---:|---:|
| gnomAD | k2 ALT2_minus_ALT1 | PHRED | -0.24343 | -0.26059 to -0.22628 | 9,339,900 | 22 |
| gnomAD | k2 ALT2_minus_ALT1 | PHRED_minus_unused | +0.008048 | +0.0065952 to +0.0095007 | 9,339,900 | 22 |
| gnomAD | k2 ALT2_minus_ALT1 | splice_abs | -0.0019694 | -0.002182 to -0.0017569 | 4,062,767 | 22 |
| gnomAD | k2 ALT2_minus_ALT1 | other_report_pp | -6.467 | -6.6343 to -6.2997 | 8,601,795 | 22 |
| gnomAD | three_arm total | PHRED | -0.55121 | -0.57815 to -0.52426 | 9,109,545 | 22 |
| gnomAD | three_arm site | PHRED | -0.31655 | -0.32845 to -0.30466 | 9,109,545 | 22 |
| gnomAD | three_arm rank | PHRED | -0.23465 | -0.25191 to -0.2174 | 9,109,545 | 22 |
| gnomAD | k3 ALT3_minus_ALT1 | PHRED | -0.36002 | -0.41325 to -0.3068 | 155,719 | 22 |
| All of Us | k2 ALT2_minus_ALT1 | PHRED | -0.26868 | -0.28927 to -0.24809 | 24,721,024 | 22 |
| All of Us | k2 ALT2_minus_ALT1 | PHRED_minus_unused | +0.0052022 | +0.003899 to +0.0065054 | 24,721,024 | 22 |
| All of Us | k2 ALT2_minus_ALT1 | splice_abs | -0.0021283 | -0.0023477 to -0.0019088 | 11,049,677 | 22 |
| All of Us | k2 ALT2_minus_ALT1 | other_report_pp | -24.418 | -24.585 to -24.251 | 18,731,259 | 22 |
| All of Us | three_arm total | PHRED | -0.47646 | -0.49757 to -0.45536 | 24,056,805 | 22 |
| All of Us | three_arm site | PHRED | -0.22702 | -0.23725 to -0.2168 | 24,056,805 | 22 |
| All of Us | three_arm rank | PHRED | -0.24944 | -0.26863 to -0.23024 | 24,056,805 | 22 |
| All of Us | k3 ALT3_minus_ALT1 | PHRED | -0.60885 | -0.65638 to -0.56131 | 551,977 | 22 |

Three-arm support holds all three sets of cells fixed. Total equals the site component plus the rank component. The k2 comparison uses maximal two-arm support. An open symbol means that no interval could be estimated.


## Within-position comparison

At two-ALT sites compute ALT2 minus ALT1, then standardize the two orders of the same nucleotide pair to equal weight within chromosome, triplet and geometric AF bin. Ratio means the frequency of ALT2 divided by that of ALT1. Upper limits are excluded. A missing row indicates a lack of common support.
- gnomAD, ratio 0.8 to 1. Mean paired PHRED difference -0.001129 (95% CI -0.0036956 to +0.0014376). 2,345,762 sites in supported cells, total weight 2,172,776.
- gnomAD, ratio 0.5 to 0.8. Mean paired PHRED difference +0.0014881 (95% CI +0.00037716 to +0.002599). 6,802,505 sites in supported cells, total weight 5,896,368.
- All of Us, ratio 0.8 to 1. Mean paired PHRED difference +0.0051769 (95% CI +0.0013178 to +0.0090359). 705,124 sites in supported cells, total weight 597,114.
- All of Us, ratio 0.5 to 0.8. Mean paired PHRED difference +0.0021296 (95% CI +0.0014943 to +0.0027648). 21,382,223 sites in supported cells, total weight 19,333,850.

Figure 2d uses the 0.8 to 1 group for Same site. Shared requires both catalogues to show the same bases in the same rank order. Residual subtracts the predicted score of the remaining unreported alternative at each position. Neither the rank comparison nor this adjustment establishes a causal effect.
## Ancient data

Figure 3c uses the same positions with at least two modern alternatives. Figure 4a shows coverage differences against ALT1 at K = 2 or 3. Panels b–d use only K = 2. AF + base matches directed substitutions, chromosome and AF. AF + triplet also matches the two flanks. Shared order adds agreement between catalogues to AF + base.

Of 844,232 targets, 104,625 measured ALT1 only, 965 ALT2 only, 3,393 both and 735,249 neither of the pair.

- k2_ALT2_AF_sub across 3,515 pairs and 13,853 people. Difference -0.0017843 pp per millennium. HC3 limits -0.010286 to +0.0067173. Chromosome limits -0.018146 to +0.014578.

- k2_ALT2_AF_tri across 1,738 pairs and 13,853 people. Difference -0.0010716 pp per millennium. HC3 limits -0.014093 to +0.01195. Chromosome limits -0.015997 to +0.013854.

- k2_ALT2_shared_order across 2,848 pairs and 13,853 people. Difference +0.00024946 pp per millennium. HC3 limits -0.0090045 to +0.0095034. Chromosome limits -0.016905 to +0.017404.

The split-sample slope product is an exploratory measure of reproducible variation in slopes. Estimates may be negative. Splits share loci and reuse individuals across repetitions. They do not constitute independent replication.

## Additional hypotheses

Use the two peak contrasts in balance_effects.tsv together. Check common support, both directions, event counts and threshold dependence. choice_transfer.tsv asks whether the extra nucleotide selected in a second catalogue has an unexpectedly similar scalar score. Only signed four-base profiles can address functional direction relative to REF.

Figure 5 separates matched ERV1 frequencies and controls. Figure S9 shows repeat families and archaic tracts. Context overlaps cannot identify introgression of a particular nucleotide.

See Availability.tsv for data gaps. Never infer a biological zero from a missing rank. All time-model table coefficients except columns labeled pp use frequency units. The age_magnitude file uses squared percentage points per millennium squared.

## Reciprocal tests at extra AF ≥ 0.0001

For each source catalogue, compare anchors at 40–60% with those at 30–40% and 60–70%. Values are extra detections per 100,000 eligible sites. Both contrasts must favour the centre to support a local peak. A positive choice estimate means smaller absolute PHRED distance than the chromosome-held-out expectation.
- gnomAD versus 30–40%. Difference -10.079 (95% CI -26.829 to +6.671), support standard.
- gnomAD versus 60–70%. Difference +9.4142 (95% CI -8.4207 to +27.249), support standard.
- gnomAD choice test across 12,497 supported sites. Excess similarity -0.011726 (95% CI -0.025122 to +0.0016696).
- All of Us versus 30–40%. Difference +75.423 (95% CI +36.559 to +114.29), support standard.
- All of Us versus 60–70%. Difference +92.563 (95% CI +42.325 to +142.8), support standard.
- All of Us choice test across 495 supported sites. Excess similarity +0.011212 (95% CI -0.090099 to +0.11252).

Intervals are pointwise. See the separate table families for adjusted q values. No product of split-sample slopes or score difference measures a selection coefficient.
