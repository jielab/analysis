"""Analysis of the frozen aggregate results. Run before figures.py."""
import numpy as np, pandas as pd
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'Source_data'
def read(n):return pd.read_csv(D/(n+'.tsv'),sep='\t')
def save(d,key):d.to_csv(D/(key+'.tsv'),index=False,sep='\t')
s=read('status').set_index('trait')
p=read('performance').set_index(['trait','ancestry','method']).sort_index()
c=read('contrasts').set_index(['trait','ancestry','method','reference','metric']).sort_index()
assert p.index.is_unique and c.index.is_unique
focal=['uc','cd','asthma','ra','ldl','height','edu']
quant=focal[4:]
assert s.status.eq('complete').all()
for (t,a,m,r,k),x in c.iterrows():
    field=dict(AUROC='auroc',AP='auprc',Brier='brier',predictive_R2='r2',MSE='primary_loss')[k]
    b,e=p.loc[(t,a,r)],p.loc[(t,a,m)]
    assert b.n_evaluable==e.n_evaluable and b.families==e.families
    assert np.isclose(e[field]-b[field],x.difference,atol=1e-10,rtol=0,equal_nan=True)
def pair(t):
    return ('universal.auto','universal.global.auto') if ',' in s.loc[t].discovery_panels else ('single.regional','single.global')
def contrast(t,m,r,a='ALL'):
    b,e=p.loc[(t,a,r)],p.loc[(t,a,m)]
    metric='predictive_R2' if t in quant else 'AUROC'
    key='r2' if t in quant else 'auroc'
    z=c.loc[(t,a,m,r,metric)]
    d=dict(trait=t,featured=t in focal,panels=s.loc[t].discovery_panels,group=a,n=int(b.n),cases=b.n_cases,families=int(b.families),metric=metric,base=r,added=m,base_value=b[key],added_value=e[key],**z[['difference','ci_low','ci_high','valid_draws']].to_dict())
    if t not in quant:
        for k,field in [('AP','auprc'),('Brier','brier')]:
            z=c.loc[(t,a,m,r,k)]
            d[k+'_base']=b[field]; d[k+'_added']=e[field]
            for f in ['difference','ci_low','ci_high']: d[k+'_'+f]=z[f]
    return d
traits=focal+sorted(set(s.index)-set(focal))
screen=pd.DataFrame([contrast(t,*pair(t)) for t in traits])
save(screen,'Screen_all')
a=read('block_inputs')
v=[]
for t in focal:
    b=a.query('trait==@t').sort_values('variance_share',ascending=False)
    assert b.block_id.is_unique and len(b)==2356 and set(b.block_id)==set(a[a.trait=='edu'].block_id)
    var=b.score_sd**2
    assert np.allclose(var/var.sum(),b.variance_share,atol=1e-12)
    x=b.variance_share.to_numpy()
    v.append(dict(trait=t,active=int((var>0).sum()),variants=int(b.n_snps.sum()),leading_block=b.block_id.iloc[0],top1=x[0],top10=x[:10].sum(),n50=np.searchsorted(x.cumsum(),.50)+1,n90=np.searchsorted(x.cumsum(),.90)+1))
atlas=pd.DataFrame(v)
save(atlas,'Figure1')
multi=[t for t in traits if ',' in s.loc[t].discovery_panels]
av=[t for t in multi if s.loc[t].disco_status=='complete']
pairs={'channel':('block.glmnet','csx.population'),'stack_vs_csx':('block.stack','csx.population'),'stack_vs_disco':('block.stack','disco'),'slope':('block.glmnet.disco','block.glmnet.constant'),'hybrid_vs_disco':('block.glmnet.disco','disco')}
bmk=pd.DataFrame([dict(comparison=name,**contrast(t,*spec)) for name,spec in pairs.items() for t in (multi if name=='channel' else av)])
save(bmk,'Benchmarks')
save(pd.concat([screen.iloc[:4].assign(comparison='matched'),bmk.query('comparison=="channel"').iloc[:4]]),'Figure2')
e=read('education_coefficients').merge(a.query('trait=="edu"')[['block_id','variance_share','score_sd']],on='block_id',validate='1:1')
assert np.allclose(e.score_sd_x,e.score_sd_y) and np.allclose(e.score_sd_x*e.correction_coef_per_score_unit,e.per_train_sd)
e=e.query('score_sd_x>0').sort_values('variance_share',ascending=False).copy()
e['rank']=np.arange(1,len(e)+1);e['adjustment_rank']=e.per_train_sd.abs().rank(ascending=False,method='min')
save(e.drop(columns=['score_sd_y']).rename(columns={'score_sd_x':'score_sd'}),'Figure3_coefficients')
save(screen.iloc[4:7].dropna(axis=1,how='all'),'Figure3')
save(p.reset_index().query('trait=="ldl" and ancestry=="ALL"').dropna(axis=1,how='all'),'Figure4_LDL')
save(bmk[bmk.trait.isin(focal)],'Figure4_models')
out=[]
for t in quant:
    m,r=pair(t)
    for a in ['ALL','EUR','AFR','EAS','SAS']:
        row=contrast(t,m,r,a)
        for suffix,model in [('base',r),('added',m)]:
            b=p.loc[(t,a,model)]
            bias=b.mean_prediction_minus_outcome**2/b.outcome_variance
            scale=(b.prediction_to_outcome_sd_ratio-b.correlation)**2
            corr=b.correlation**2
            assert abs(corr-bias-scale-b.r2)<1e-10
            for key,value in [('meanshift',b.mean_prediction_minus_outcome),('bias2',bias),('scale2',scale),('r_sq',corr)]:
                row[key+'_'+suffix]=value
        row.update(correlation_change=row['r_sq_added']-row['r_sq_base'],mean_reduction=row['bias2_base']-row['bias2_added'],scale_reduction=row['scale2_base']-row['scale2_added'])
        assert abs(row['correlation_change']+row['mean_reduction']+row['scale_reduction']-row['difference'])<1e-10
        out.append(row)
save(pd.DataFrame(out).drop(columns='cases'),'FigureS2')
print('Screen, positive, lower bound above zero:',len(screen),sum(screen.difference>0),sum(screen.ci_low>0))
print('Education, negative corrections among top ten:',sum(e.head(10).per_train_sd<0))
print(atlas.to_string(index=False))
