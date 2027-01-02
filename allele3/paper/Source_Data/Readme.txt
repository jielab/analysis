Multiallelic spectra and predicted effects across 10,000 years of human evolution
Source data | GRCh38 | Comma-separated UTF-8 | NA = unavailable

Map of final figures to input tables (CSV stems). We retained historical table
names for compatibility. Their numeric prefixes may differ from figure numbers.
Fig1  PCA Fig4_Epochs Fig4_CarrierBasis Fig4_Rarefaction
Fig2  S1_Census Pooling Fig1_Transfer
Fig3  Partition FigS3_All Architecture
Fig4  RegionPairs RegionalPartition
Fig5  Fig2_Gradient Fig2_Residual Fig3_Context
FigS1  FigS1_Comparison S3_Controls Reich_Windows Reich_Leads
FigS2  Reich_PairAudit Reich_JointTests Selection Architecture Fig4_AncientMatched
FigS3  FigS3_PairedIntervals Geometry
Graphical_Abstract  PCA TimeOrder TimeLinks
FigS4  TimeOrder TimeBands TimeBandLinks

TimeOrder tracks unadjusted ALT2 minus ALT1 frequency gaps at fixed sites.
TimeLinks counts positions in each adjacent pair of periods. The both_led
subset requires each ALT to lead strictly in at least one period. Ties
are separate. TimeSwitches requires both gaps to exceed the stated margin.
The REF panel comprises directly assayed lead controls. ALT3 uses measurable
four-allele sites. Only ALT1 and ALT2 are paired. TimeRarefaction samples
chromosome copies at each paired site without replacement, conditional on
imputed calls. It does not control ancestry, ascertainment or relatedness.

Use ./allele3.paper.sh figures /path/to/Source_Data --out /path/to/Figures
in the allele3 directory. The renderer recomputes the following exports.
RankSites joins Partition and FigS3_All by chromosome, position, REF and both
alternatives. The same nucleotide must lead strictly in all three bins for an
unchanged order. RankContribution gives both the share of the entire composition
term and the share of standardized squared change within a group. The intervals
use a 22-autosome delete-one jackknife and t(21) quantile. GeographicShare
contains signed cross-region products and their ratios. No fraction is assigned
when a component is negative or the total is nonpositive. These are checks in
overlapping data. Omit-one-region ranges are not confidence intervals.

PCA contains genetic PC1, PC2 and age in years BP, without individual IDs.
Early, middle and recent denote 5–8, 2–5 and 0–2 kyr BP. Oldest is 8–10 kyr BP.
The 503 modern comparators are a separate group. Fractional rates run from 0 to 1.
Percentages are marked pct and differences in percentage points are marked pp.
A weight in the score tables sums minimum matched counts across cells.
Residual = focal minus unused in the same cells. Pooling and Strata contain
bounds on expectations, not confidence limits. Fig1_Transfer describes rank
reversals across modern population groups. Weighted modern comparisons are
a separate analysis. See Inputs.csv for the run receipts used for this export.

Akbari et al., Nature 654, 419–428 (2026), doi 10.1038/s41586-026-10358-1.
FigS1_Comparison uses interpolated approximate percentages from their Fig. 3a–f.
The statistics in FigS2_Published are rounded values from their Supplementary
Figs. S5.1–80, with a reciprocal chain remap. FigS2_WindowWeights and
FigS2_FrequencyCheck compare the approximate black trace of panel 386 of
Supplementary Fig. S5.33 after reweighting by the project window counts.
These are checks on shared data. No selection model was refitted.

FigS3 tables use recent minus early changes. Gap is ALT2 minus ALT1.
Sum is the total of the two measured marginal frequencies. The exploratory
screen does not test equivalence. Gap tests use Holm correction over eligible
non-MHC pairs. Reich_PairAudit gives pointwise normal intervals accounting for
within-person covariance. Missing tests do not establish null effects.
Geometry conditions on midpoint and distance. A margin of 100 pp accepts
any opposing pair. Stability counts precision at a specified margin.

Weighted modern comparison included = yes
