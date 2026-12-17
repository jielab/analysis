# BRICS source data

This release documents the internal analyses used for the English manuscript. All tables are aggregate. The numerical source files are separate from the formatted tables. The accompanying code distribution includes the complete BRICS directory.

## Source versions

- Workbooks and region refits were taken from `jielab/analysis` at `01c255fdf88856efbaeead1760defe4a03f115fa` under `brics/paper/<trait>/` and `locus_ablation/train_ranked/` within each trait.
- The three alternative partitions per trait and error analyses were read from `brics/controls` at `ca07337937ef9f58a0c57021b821ff2e201ab248`. The nine compressed prediction inputs are represented only by their checksums, trait and seed. No person-level data accompany the manuscript.
- The input hashes for the aggregate files and the derived, outcome-free roster summaries are in `input_checksums.csv`. The original Git object identifiers of the nine inputs are in `prediction_input_checksums.csv`. `observed/` in the input list denotes files derived locally for the historical build. It is not an additional cohort.
- The original source package reports exploratory evaluation of a previously inspected TEST set. No external validation data or estimates from simulated test fixtures are included.

## Reading the estimates

Each figure has a matching CSV. Figure 4 uses a second file for rank overlap and Figure 5 has a separate decomposition file. In the refit files, input variance means the variance of a weighted regional score in TRAIN divided by the sum across regions. Groups are projected genetic reference assignments. The code uses the original strings `ldl` and `t2dm` for LDL cholesterol and prevalent type 2 diabetes.

`Figure3.csv` reports pooled refits. `ablation_by_group.csv` also includes the other reference groups. In those two files, gain is regional minus global for predictive R² and AUROC. Retention is the gain divided by the gain on the intact genome. The low and high columns refer to the reduction in MSE or Brier score, defined as global loss minus regional loss, based on 500 family bootstrap replicates. The unscaled Brier units differ from the display scale in Table S5. Source files with names ending in `_ablation_paired_contrasts.csv` retain the original contrast sign indicated by the row name. For example, regional_minus_global is negative when the regional model lowers loss. Table 1 uses the original 200 family bootstrap draws for performance gains.

`map_retention.csv` averages the metrics from models fitted on three alternative contiguous partitions. The mean of three AUROCs is not the AUROC of an averaged prediction. Blank confidence limits indicate unavailable inference. `map.stability.csv`, `map.pairs.csv` and `map.thresholds.csv` describe agreement across the three control maps in the complete roster. Scores are predictions on the phenotype or probability scale. The T2D range in probability units is multiplied by 100 in prose to give percentage points. The Jaccard denominator is the union of the three sets. The alternative denominator is the average size of a single set.

`ensemble_bounds.csv` contains conditional arithmetic bounds. For any subset of size n, its mean between-map variance lies between the means of the n smallest and n largest within-person variances. Subtracting these extrema from the known mean of map-specific squared losses bounds the squared loss of the unweighted mean under exact membership and prediction consistency. These bounds provide no confidence level and do not identify the realized test value. They cannot be used for AUROC.

In `predictability.*`, the endpoint is a large squared prediction error defined in calibration families. Its AUROC must be distinguished from the AUROC for prevalent diabetes. The rule tables describe aggregate cutoffs.

## Release workflow

The report for the historical snapshot can be built from the protected original files using the optional `publication/legacy_roster.py` and the draft mode of `publication/build.py`. The two production entry points generate a new set of summaries from the original upstream inputs. They do not use the historical files as training inputs. After those analyses, reconcile manuscript placeholders, effect sizes, resampling counts, definitions and author disclosures before submission.
