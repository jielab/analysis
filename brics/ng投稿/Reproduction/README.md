# BRiCS aggregate analysis and figure reproduction

Run the following with Python 3 from the unpacked submission directory. All paths in the scripts are relative to the script location. No individual-level data or network access are needed for this step.

```bash
python3 Reproduction/derive.py
python3 Reproduction/figures.py
```

Install numpy, pandas and matplotlib in the analysis environment if needed. The plotting script uses DejaVu Sans and writes PDF, editable SVG and 420-dpi PNG. The PDFs embed TrueType fonts. The same vector figures appear in the manuscript PDF. R² values are displayed to three decimals in publication materials. Use the machine-readable data for arithmetic.

## Provenance

The study summaries and the seven plotted score atlases were checked against jielab/analysis at revision 6ef73aa2d271f72476c6944251dc7f4b33140282 in brics/paper. The associated method files in jielab/scripts at revision 12c19704636bb61331c68f0cedbc0c1bc51c3884 were inspected to interpret the output. These identify the inspected snapshots. A job-specific code receipt would be needed to establish the exact execution revision.

The original export consists of summary/status.tsv, summary/performance.tsv and summary/contrasts.tsv plus the trait workbooks. Fig1.out.xlsx supplies the atlas, Fig3.out.xlsx the calibration weights and edu/Figs2.out.xlsx the schooling coefficients, scoring counts and chromosome-level checks. The bundled data keep all pooled rows and the four displayed reference groups for quantitative outcomes. Disease subgroup cells are excluded. The exploratory test set had been viewed previously.

If reproducing the same export from an intact copy of the original paper directory, run the following first. This optional step requires openpyxl for reading the original Excel files and rewrites the local aggregate inputs. Use a copy of this package to preserve its frozen values.

```bash
python3 Reproduction/prepare.py /path/to/original/brics/paper
```

The refit experiment comes from the earlier three-trait European-discovery PRS-CS analysis archived on 22 December 2026. The original aggregate files are supplied alongside the newer results with distinct names. Do not substitute the five-panel screen for these inputs or combine their denominators. The original refit file contains rounded metrics. The retention fractions are the separately exported percentages calculated before rounding.

## Display map

| Display | Aggregate inputs |
|---|---|
| Table 1 and full screen | Screen_all.tsv, status.tsv, performance.tsv, contrasts.tsv |
| Fig. 1 | block_inputs.tsv and Figure1.tsv. The two example profiles in a are illustrative. |
| Fig. 2 | block_inputs.tsv, Figure2.tsv and Benchmarks.tsv |
| Fig. 3 | Figure3.tsv, Figure3_coefficients.tsv and education_coefficients.tsv |
| Fig. 4 | Figure4_LDL.tsv, Figure4_models.tsv, Benchmarks.tsv and stack_weights.tsv |
| Fig. 5 | Figure5_EUR_retention.csv, EUR_rankings.csv, EUR_refits.csv and EUR_eligible.csv |
| Supplementary Fig. 1 | Screen_all.tsv, AP and Brier columns for the four diseases |
| Supplementary Fig. 2 | FigureS2.tsv |
| Supplementary Tables 1–5 | Figure1.tsv, performance.tsv and Benchmarks.tsv |
| Supplementary Tables 6–8 | EUR_eligible.csv, FigureS2.tsv, EUR_maps.csv and EUR_refits.csv |
| Graphical abstract | block_inputs.tsv, Screen_all.tsv and Figure5_EUR_retention.csv |

The original names of the five earlier files were Figure3_shares.csv, FigureS8.csv, Pooled_refits.csv, TableS9.csv and Figure4_maps.csv, respectively, for the retention, rankings, refits, eligible-set and map files.

## Quantities and checks

Regional minus reference is the direction of every difference. Higher predictive R², AUROC and average precision are favourable. Lower Brier score and mean squared error are favourable. The featured flag marks examples chosen after result review. For all pooled comparisons the script checks common sample counts and family counts and recomputes point differences from absolute performance. Confidence limits are from the original paired analyses. No participant-level bootstrap can be recreated from aggregate tables alone.

The radial heights in Figure 1 use the base-10 logarithm of a positive variance share, scaled between one part per million and 10%, clipped and raised to 1.7. Dots flag the ten leading blocks without relying on radial height. Figure 2 uses a common logarithmic height scale from one part per million to one. Figure 3 restricts displayed coefficients to nonconstant blocks. The position of a tile in Figure 5 is set by a recursive area split. The areas are proportional to the rounded shares in the original file. The percentages use the archived group totals. Correlations between block scores are excluded from these summaries.

The model labels universal.global.auto and universal.auto are the matched multi-panel comparison. Single-source models are single.global and single.regional. The channel comparison is block.glmnet minus csx.population. The ensemble is block.stack. The independent comparator is disco. The slope contrast compares block.glmnet.disco with block.glmnet.constant. The fitted mixture and neural predictors were used before their final DiscoDivas blend in the ensemble. A missing comparator was never scored as zero.
