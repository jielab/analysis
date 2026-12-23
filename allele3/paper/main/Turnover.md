# Order of the same alternative bases through time

The primary test fixes the catalogue ranking before reading the ancient genotypes. Both alternatives must be called in both the NFE and EUR groups and the same leading base must be present in the full gnomAD and All of Us summaries. The NFE and EUR labels do not define identical populations.

At each position D is the frequency of modern ALT2 minus that of modern ALT1. The endpoints are 5,000–8,000 and 0–2,000 years before present. The middle window spans 2,000–5,000 years. Endpoints have the same regional and measurement technology weights. Positive D means that modern ALT2 led among those two bases.

Among 3,838 eligible positions, 5 had D above +5 percentage points early and below −5 points recently. 1 passed the two-endpoint Holm test across 5,392 targets. 1 also had the expected sign in the separate modern panel and retained direction in every regional deletion.

The 5-point margin is an analysis choice. Other margins and results outside the primary panel are descriptive. An eligible position does not need to satisfy the middle-window sign or the modern-panel sign. The panel of modern individuals is a separate diagnostic.

Check turnover_pc_balance.tsv before comparing supported_swing_pp and PC10_swing_pp. A difference after PC matching cannot establish selection or the source of introgressed DNA. Imputation, dates, migration, site clustering and residual population structure remain potential explanations. Split counts do not establish native multiallelic genotypes. The per-person probability bound assumes independent individuals.

For modern transfer, start with peer AFR, cut 0.001, fold 2. Replication means a matching reversal at the same coordinate and for the same two nucleotides in NFE versus AFR and EUR versus AFR. The random re-pairing expectation preserves the observed reversal directions within chromosome, reference, unordered ALT pair and frequency class. The intervals use chromosome deletion.

## Modern population comparisons

- AFR comparison. Of 11,596 jointly supported pairs, gnomAD showed 1,043 reversals. All of Us reproduced the direction at 992 and reversed the opposite way at 0. The remaining comparisons did not meet the twofold criterion in All of Us.
- EAS comparison. Of 5,303 jointly supported pairs, gnomAD showed 478 reversals. All of Us reproduced the direction at 413 and reversed the opposite way at 0. The remaining comparisons did not meet the twofold criterion in All of Us.

## Figure S10

Panel a compares the distance of the sample centroid and the median individual distance to the modern centroid. Panel b requires a twofold difference in both groups, with NFE or EUR versus AFR. Denominators are shared, testable gnomAD reversals. Panel c shades early D above +5 and recent D below −5 percentage points. Red points pass Holm correction. Panel d adds the modern and leave-region-out sign checks. No strong reversal is asserted from point estimates alone.
Read the source-stratified, shotgun and coverage ≥1 sensitivity columns beside the regional contrasts when present. A missing comparison means inadequate common support. All these sensitivities use the original panel genotype calls.

## Geometry and amplitude

turnover_displacement.tsv separates centroid changes within shared strata from shifts in the frequency of those strata. PC1 and PC2 components add. Distances do not. The early and recent comparison uses shared support across all three periods. The 5,000-year transition was chosen after inspecting the plot and is exploratory.
turnover_amplitude.tsv averages squared changes of ALT2 minus ALT1 over all supported sites before subtracting individual sampling variance. Negative estimates are retained. The main swing is early minus recent. The exploratory 5 ka step compares 5–6 with 4–5 millennia before present.
All locus gaps and changes with suffix pp are in percentage points. The four modern NFE_gap, EUR_gap, AFR_g_gap and AFR_a_gap columns are fractions. The position is GRCh38. The comparison concerns the two recorded alternatives only.
