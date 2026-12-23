# Source Data for the LE8 article

The CSV files contain aggregate summaries only. Each uses UTF-8. Outcome keys cvd_cad, mi, cvd_pad, cvd_hfail and cvd_afib denote CAD, MI, PAD, HF and AF. Layer prot indicates plasma proteins and met indicates NMR features. Empty cells are missing or unavailable estimates. The study uses overlapping analysis populations.

| Item | Source files | Selection |
|---|---|---|
| Fig. 1, Supplementary Tables 1, 4–5 and Supplementary Fig. 4 | endpoint, performance, contrasts | One endpoint row per outcome after deduplicating layers. Harrell_C is distinct from AUC_IPCW at ten years. |
| Supplementary Figs. 1–3 and Supplementary Table 3 | incident_association, cross_outcome | Per-s.d. log HRs, within-screen FDR < 0.05 and same sign across all five outcomes. |
| Fig. 2, Supplementary Figs. 5–6 and Supplementary Tables 6–9 | proxy_contrasts, pillar_fidelity, domain_summary, yang_transfer | Paired ordinary least-squares ΔR² is separate from the absolute R² of the deployed ridge predictors. Use the R2 rows of YSjointConceptPlus_Yin_50 for the latter. |
| Fig. 3, Supplementary Fig. 7 and Supplementary Tables 10–11 | panel_metrics, panel_contrasts, panel_status, baseline_check | Use All, landmark 0 for baseline. Landmarks 2 and 5 retain the end of follow-up at year 10. HF augmented models are diagnostic only. |
| Fig. 4 and Supplementary Table 12 | mediation, path_coloc | Selected cross-sectional score and marker pairs with prospective Cox associations. The legacy name indirect_beta denotes the descriptive product ab. |
| Fig. 5, Supplementary Figs. 8–10 and Supplementary Tables 13–16 | pgs_coloc, pgs_decomposition, pgs_leadtime, coloc, shared_regions, score_diagnostics | Filter matched_comparison to true before counting matched PGS tests. One MI protein PGS slope was unestimable. PP.H4_robust_min is the minimum over three priors. |

The aggregate models use the identifiers Clinical, NS_50, YSjoint_Yin_50, YSjointRescue_Yin_50 and YSjointConceptPlus_Yin_50. These refer to the clinical model, disease selection, LE8 selection, the hybrid and the compressed hybrid. All figures refer to the original frozen analysis. The new sensitivity analyses in the revised code have not been run on participants.

The manifest lists the row counts and SHA-256 checksums of the aggregate CSV exports. The workbooks file gives SHA-256 identifiers for the input workbooks in jielab/analysis under le8/paper at commit 01c255fdf88856efbaeead1760defe4a03f115fa. Supplementary Table 1 additionally uses the training, validation and prevalent donor counts reported in the C4 scheduler output. Supplementary Table 2 describes the phenotype coding. Training sample sizes and job status counts are in the accompanying run coverage file. The analysis script baseline is jielab/scripts at a2830c798cece461eeac63de9bb12e4df3b82442. The revised code includes Python scripts to reproduce the plots and numerical exports from those five workbooks.
