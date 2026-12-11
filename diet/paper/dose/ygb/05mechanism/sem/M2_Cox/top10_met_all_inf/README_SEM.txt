Membership from upstream Cox mediation CSVs: /work/sph-huangj/analysis/diet/main/dose/ygb/05mechanism/metabolite/M2/07_mediation_Cox_product.csv; /work/sph-huangj/analysis/diet/main/dose/ygb/05mechanism/inflammation/M2/07_mediation_Cox_product.csv
Eligible markers: 23 metabolites and 4 inflammatory markers.
Metabolite ranking: P_proportion ascending; ties by marker ID.
Eligibility: upstream candidate, positive proportion, unadjusted P_proportion < 0.05. No additional FDR filter.
Three nested models: all / top 10 / top 5 eligible metabolites, each with all eligible inflammatory markers. All use the same complete-case cohort based on the union of eligible indicators.
Measurement specification: top10_met_all_inf
Metabolites log1p then Z; inflammation directly Z; DOSE Z; M2 covariates in every structural regression.
WLSMV with ordered binary IS: effects are probit coefficients, not Cox hazard ratios; follow-up time is not modeled.
Same-data selection is exploratory, not independent or causal validation. Inspect fit and improper solutions.
