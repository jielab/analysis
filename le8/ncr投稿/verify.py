"""Run python verify.py in the ncr投稿 directory with numpy, pandas and scipy >= 1.11.
This checks the released aggregate estimates and does not refit participant models."""
import numpy as np, pandas as pd
from pathlib import Path
D=Path(__file__).resolve().parent/'SourceData'
def t(name):
    return pd.read_csv(D/(name+'.csv'), low_memory=False)
from scipy.stats import false_discovery_control, hypergeom
assert set(t('status').M4_status)=={'not_requested'}
m=t('six_models');c=t('six_contrasts')
assert len(m)==90 and len(c)==126 and set(m.id)=={'M1','M2','M3','M5','M6'}
for row in c.itertuples():
 p=m[m.Y==row.Y].set_index('id')[row.measure]
 assert abs((p[row.id]-p[row.versus])-getattr(row,'delta_'+row.measure))<2.1e-6
i=t('interaction_screen'); assert len(i)==2816
rep=np.maximum.reduce([i.fit_p.fillna(1),i.test_p.fillna(1),np.minimum(1,2*i.direction_p.fillna(1))])
assert np.allclose(rep,i.p_replicate,atol=1e-14)
assert np.allclose(false_discovery_control(rep),i.replicate_q)
assert (i.replicate_q<.05).sum()==i.replicated.sum()==35
b=t('pillar_pathways');n=t('pillar_tests').total.sum()
assert np.allclose(b.p,hypergeom.sf(b.k-1,b.N,b.K,b.n),atol=1e-28)
assert np.allclose(false_discovery_control(np.r_[b.p,np.ones(n-len(b))])[:len(b)],b.global_q)
for k in ['pathway_validation','module_ablations','marker_residual','module_risk_residual','protein_alignment','group_paths','paired_recovery','protein_adjustment','matched_profiles','within_score_composition']:
 a=t(k);mask=a.p.notna()
 # The code uses the full row count in each BH family.
 padding=0
 assert np.allclose(false_discovery_control(np.r_[a.p.fillna(1),np.ones(padding)])[:len(a)][mask],a[mask].q_across_requested,atol=1e-9),k
 print(k,len(a),mask.sum(),(a.q_across_requested<.05).sum())
w=t('within_score_composition').dropna(subset=['RD'])
assert np.allclose(w.risk1-w.risk0,w.RD)
u=t('interaction_excess').query('status=="ok"')
assert np.allclose(u.risk00-u.risk01-u.risk10+u.risk11,u.observed)
print('Complete. Number of tests and models verified.')

a=t('module_members')
sizes=a[a.panel.isin(['YS','NS'])].groupby(['Y','platform','panel']).module.nunique()
assert len(sizes)==64 and (sizes==6).all()
both=t('pillar_pathways').merge(t('pathway_validation'),on=['Y','term','pillar','pathway'],validate='one_to_one')
both=both[(both.global_q<.05)&(both.q_across_requested<.05)]
keys=['Y','term','pillar','pathway']
assert len(both)==25 and sum(both.Y=='cvd_cad')==6
assert set(map(tuple,both[keys].values))==set(map(tuple,t('pathways_both')[keys].values))
print('Pathway intersection and 64 primary panel definitions verified.')
for row in t('source_index').itertuples():
 assert len(pd.read_csv(D/row.file,low_memory=False))==row.rows,row.file
g=t('health_pgs_grid').query("Y=='cvd_cad' and component=='mean'")
assert (len(g),g.N.sum(),g.events.sum())==(9,57033,2870)
z=t('low_score_yield')
assert len(z)==9 and np.allclose(z.share_of_test,z['N']/57033)
assert np.allclose(z.share_of_recorded_cases,z.events/2870)
assert np.allclose(z.risk_over_overall,z.observed_risk/z.overall_risk)
assert np.allclose(z.observed_risk,t('health_pgs_grid').query("Y=='cvd_cad' and health_group=='low' and PGS_group=='top20'").observed_risk)
print('CAD cross-classification, figures and source table counts verified.')

from scipy.stats import binomtest
for key in ['tail_twins','tail_masked_pairs','tail_budget','tail_masked','tail_increment']:
 a=t(key)
 if key=='tail_masked':a=a[a.mean_source=='fit']
 if 'known_pairs' in a:
  assert (a.known_pairs==a.both+a.neither+a.flag_only+a.reference_only).all()
  assert (a.pairs+a.unmatched==a.flagged).all()
  exact=[binomtest(int(u),int(u+v)).pvalue if u+v else np.nan for u,v in zip(a.flag_only,a.reference_only)]
  assert np.allclose(exact,a.exact_p,equal_nan=True)
  assert np.allclose(a.flag_risk-a.reference_risk,a.risk_difference,equal_nan=True)
 for p,q in [('p','q_across_requested'),('exact_p','exact_q')]:
  if p not in a:continue
  valid=a[p].notna()
  assert np.allclose(false_discovery_control(a[p].fillna(1))[valid],a.loc[valid,q],atol=1e-10)
a=t('tail_P95')
assert len(a)==144 and np.allclose(a.n/a.tail_n,a.share_at_or_above_mean)
assert np.allclose(a.risk/a.population_risk,a.vs_population)
print('Tail definitions, paired counts, exact tests and multiple testing verified.')
d=t('group_paths').merge(t('module_risk_residual'),on=['Y','module','platform'],suffixes=('','_b'))
assert len(d)==55872 and np.allclose(d.residual_covariance,d.residual_covariance_b,equal_nan=True)
assert np.allclose(d.residual_p,d.p_b,equal_nan=True)
b=t('pillar_pathways').merge(t('pathway_validation'),on=['Y','pillar','term','pathway'])
assert len(b)==323 and all(set(x.overlap.split('|'))==set(x.features.split('|')) for x in b.itertuples())
z=t('health_pgs_grid').query("Y=='cvd_cad' and component=='mean' and PGS_group=='top20'").set_index('health_group')
assert (z.N.sum(),z.events.sum())==(11361,746)
assert round(100*z.loc['intermediate','events']/z.events.sum(),1)==84.9
r=z.observed_risk
assert round(r.low/r.high,2)==5.74 and round(100*(r.low-r.high),2)==11.70
print('Figure 1, module residuals and pathway gene lists verified.')
