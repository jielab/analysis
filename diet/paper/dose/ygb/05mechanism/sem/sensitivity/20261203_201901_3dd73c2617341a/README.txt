All models are exploratory; report all attempted models, including failures.
cox_all: Cox P_proportion<0.05, either sign; cox_positive also requires proportion>0.
aft_positive: ACME and proportion BH-FDR<0.05, proportion>0.
xm_top10: top 10 metabolites by X-M FDR/P and all X-M FDR<0.05 inflammatory markers.
Cox/AFT candidate files retain upstream X-M FDR and M-Y P selection.
latent: full selected indicators, one factor per domain.
pruned: inflammation restricted to selected raw NEUT/CRP/PLT/MONO/LYMPH; excludes derived ratios.
pruned: sequentially discard indicators with absolute Pearson correlation>=0.90 to a retained indicator.
Pruning priority is alphabetical, not based on mediation significance. All exclusions are recorded.
pca: one PC1 per domain; variance explained and signed weights exported. No latent measurement model.
A single complete-case cohort for the union of ALL planned indicators is used for every model.
Metabolites log1p then Z; inflammation directly Z; DOSE Z; M2 covariates in all regressions.
IS is binary WLSMV/probit, not a Cox or AFT survival SEM. Follow-up time is not modeled.
Quality flags require convergence, small gradient, finite SE, post.check, no negative variance, no |loading|>1.
CFI>=0.90,TLI>=0.90,RMSEA<=0.08,SRMR<=0.08 are descriptive screening heuristics, not universal proof of fit.
Do not compare AIC/BIC or declare a winner across different observed-variable sets.
PCA path models are saturated/just identified here: fit indices cannot demonstrate superiority.
Same-data mediator selection makes subsequent inference exploratory; this is not independent validation.
PCA scores are treated as fixed observed variables; SE do not include score-estimation or selection uncertainty.
Effect stability across specifications is descriptive because latent factors/scores have different meanings.
No automated ranking by P values or winner selection is performed.
