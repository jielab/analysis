"""Reconstruct the aggregate inputs from an existing BRiCS paper/ directory."""
from pathlib import Path
import sys,shutil
import pandas as pd, numpy as np
dst=Path(__file__).resolve().parents[1]/'Source_data'
dst.mkdir(exist_ok=True)
root=Path(sys.argv[1])
traits='uc cd asthma ra ldl height edu'.split()
def load(t,k,sh):
    path=root/t/(k+'.out.xlsx')
    return pd.read_excel(path,sheet_name=sh)
def save(d,key):
    d.to_csv(dst/(key+'.tsv'),sep='\t',index=False)
for key in ['status','performance','contrasts']:
    f=root/'summary'/(key+'.tsv')
    d=pd.read_csv(f,sep='\t')
    if key!='status':
        keep=d.ancestry.eq('ALL') | (d.trait.isin(['ldl','height','edu']) & ~d.ancestry.eq('OTH'))
        d=d.loc[keep]
    save(d,key)
atlas=[];stack=[]
for t in traits:
    a=load(t,'Fig1','atlas')
    meta=load(t,'Fig1','figure').iloc[0]
    assert meta.trait==t and meta.bootstrap==1000 and meta.validation=='exploratory_previously_inspected_test'
    assert len(a)==2356 and a.trait.eq(t).all() and a.n_train.eq(169778).all()
    atlas.append(a[['trait','source','phi','feature_index','block_id','chrom38','start38','end38','n_snps','n_train','score_sd','variance_share']])
for t in pd.read_csv(dst/'status.tsv',sep='\t').query('disco_status=="complete"').trait:
    a=load(t,'Fig3','stack_weights')
    assert np.isclose(a.weight.sum(),1)
    stack.append(a.assign(trait=t))
save(pd.concat(atlas),'block_inputs')
save(pd.concat(stack),'stack_weights')
for k in ['coefficients','counts','sums']:
    a=load('edu','Figs2',k)
    if k=='coefficients':a=a[['trait','block_id','score_sd','correction_coef_per_score_unit','per_train_sd']]
    save(a,'education_'+k)
