from pathlib import Path
from functools import lru_cache
import argparse, json, string
import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.patches import Patch

parser=argparse.ArgumentParser(description='Draw BRICS manuscript figures from analysis/brics/paper trait workbooks.')
parser.add_argument('--paper',type=Path,required=True,help='Directory containing height/, ldl/ and t2dm/ workbooks.')
parser.add_argument('--out',type=Path,required=True,help='Output directory for PNG, vector PDF, captions and CSV source data.')
args=parser.parse_args()
out=args.out; out.mkdir(exist_ok=True,parents=True)
src=out/'source_data'; src.mkdir(exist_ok=True)
traits=['height','ldl','t2dm']
names=['Height','LDL cholesterol','Type 2 diabetes']
tc=['#28638B','#98541F','#167A6B']
navy='#25445B'; teal='#13816C'; copper='#AA5C27'; subdued='#7891A5'
mc={'block.stack':teal,'disco':copper,'csx.population':'#38597C'}
refs={'csx.population':'PRS-CSx','disco':'DiscoDivas'}
tname=dict(zip(traits,names))
@lru_cache(None)
def rd(t,i,s):
    return pd.read_excel(args.paper/t/f'Fig{i}.out.xlsx',s)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'axes.titlesize':9,'axes.labelcolor':'#28363E','axes.edgecolor':'#A8B4B9','axes.linewidth':.65,'xtick.labelsize':7,'ytick.labelsize':7,'xtick.color':'#364851','ytick.color':'#364851','xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.6,'ytick.major.width':.6,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'axes.unicode_minus':True,'legend.fontsize':7})
def clean(ax,grid='x'):
    ax.grid(True,axis=grid,color='#E4E8EA',linewidth=.55)
    ax.set_axisbelow(True)
def points(ax,x,y,lo,hi,c=teal,marker='o'):
    if np.isfinite(lo) and np.isfinite(hi):ax.plot([lo,hi],[y,y],color=c,linewidth=1.45,solid_capstyle='round',zorder=3)
    ax.plot(x,y,marker=marker,ms=4,linestyle='none',color=c,zorder=4)
def header(fig,ax,letter,title):
    ax.set_title(title,fontweight='bold',loc='left',pad=9)
    box=ax.get_position()
    fig.text(box.x0-.032,box.y1+.019,letter,weight='bold',size=11)
def finish(f,id):
    f.savefig(out/(id+'.pdf'),facecolor='white',bbox_inches='tight',pad_inches=.12)
    f.savefig(out/(id+'.png'),dpi=360,facecolor='white',bbox_inches='tight',pad_inches=.12)
    plt.close(f)
def source(id,records):
    d=records if isinstance(records,pd.DataFrame) else pd.DataFrame(records)
    d.to_csv(src/(id+'.csv'),index=False)
def leg(f,labels,colors):
    f.legend([Line2D([],[],ls='none',marker='o',color=c,markersize=5) for c in colors],labels,loc='upper center',frameon=False,bbox_to_anchor=(.53,1.015),ncol=len(labels))
caps={}
def caption(id,title,body):caps[id]={'title':title,'legend':body}
# Regional score variance
f,ax=plt.subplots(2,3,figsize=(7.25,3.95),gridspec_kw={'height_ratios':[1,1.04]})
f.subplots_adjust(left=.1,right=.986,top=.90,bottom=.14,wspace=.35,hspace=.65)
R=[]
for j,t in enumerate(traits):
    d=rd(t,1,'ranked_blocks').sort_values('rank').copy()
    d['rank']=d['rank'].astype('int64');d['share_pct']=100*d.variance_share
    R.append(d[['trait','rank','block_id','chrom38','start38','end38','share_pct','cumulative_share','n_train']])
    chroms=d.groupby('chrom38').end38.max().sort_index()
    offsets=chroms.cumsum().shift(fill_value=0);means=offsets+chroms/2
    a=ax[0,j];g=d.chrom38
    a.scatter((d.start38+g.map(offsets))/1e9,d.share_pct,s=2,color=[tc[j] if v%2 else '#8C9DA5' for v in g],linewidth=0,alpha=.88)
    a.set_yscale('symlog',linthresh=.04,linscale=.9)
    a.set_yticks([0,.1,1,10]);a.set_yticklabels(['0','0.1','1','10']);a.set_ylim(-.01,60)
    chr_ticks=[1,6,11,16,22]
    a.set_xticks(means[chr_ticks]/1e9,chr_ticks);a.set_xlabel('Chromosome');clean(a,'y')
    if j==0:a.set_ylabel('Block variance share (%)')
    header(f,a,string.ascii_lowercase[j],names[j])
    a=ax[1,j];a.plot(d['rank'],100*d.cumulative_share,color=tc[j],linewidth=1.8)
    h=d.iloc[9];a.scatter(10,100*h.cumulative_share,c=tc[j],s=15)
    a.annotate(f'Top 10: {100*h.cumulative_share:.1f}%',(10,100*h.cumulative_share),xytext=(4,7),textcoords='offset points',size=7,color=tc[j],fontweight='bold')
    a.set_xscale('log');a.set_xticks([1,10,100,1000],['1','10','100','1,000']);a.set_xlim(.8,2356);a.set_ylim(0,102);a.set_yticks([0,25,50,75,100]);a.set_xlabel('Number of ranked blocks');clean(a,'y')
    if j==0:a.set_ylabel('Cumulative share (%)')
    header(f,a,string.ascii_lowercase[j+3],'')
finish(f,'Figure1');source('Figure1',pd.concat(R));caption('Figure1','Concentration of regional polygenic score variance across 2,356 autosomal blocks.','a–c, Each point shows the TRAIN variance of a regional score derived from the single European-discovery PRS-CS weights as a percentage of the sum of all regional score variances. Alternating colours distinguish chromosomes. The ordinate is linear around zero and logarithmic above 0.04%. d–f, Blocks ranked by decreasing variance share for the same traits. Points identify the cumulative share of the first ten blocks. These shares describe the score distribution and do not estimate proportions of phenotype variance explained.')
# Benchmark relative comparisons, 3 facets, horizontal dots + numeric labels
f,ax=plt.subplots(1,3,figsize=(7.35,2.62));f.subplots_adjust(left=.185,right=.986,top=.80,bottom=.245,wspace=.28)
R=[];rs=[(2,'single.regional','single.global'),(3,'universal.auto','universal.global.auto'),(3,'block.stack','csx.population'),(3,'block.stack','disco')]
for j,(a,t) in enumerate(zip(ax,traits)):
    metric='AUROC' if t=='t2dm' else 'predictive_R2'
    for k,(fi,m,r) in enumerate(rs):
        d=rd(t,fi,'matched_META_contrasts' if m=='universal.auto' else 'contrasts');v=d[(d.metric==metric)&(d.method==m)&(d.reference==r)&(d.ancestry=='ALL')].iloc[0]
        R.append(v);color=teal if m=='block.stack' else navy
        points(a,v.difference,3-k,v.ci_low,v.ci_high,color)
        a.annotate(f'{v.difference:.4f}',(v.difference,3-k),xytext=(0,7),textcoords='offset points',ha='center',fontsize=7,color=color)
    labels=['Regional − global (EUR)','Regional − global (META)','Block stack − PRS-CSx','Block stack − DiscoDivas']
    a.set_yticks(range(4),labels[::-1] if j==0 else ['']*4);a.set_ylim(-.4,3.65);a.set_xlim(-.0005,[.018,.058,.0115][j]);a.tick_params(axis='y',length=0);clean(a);a.axhline(1.5,ls=':',color='#B6BFC5',lw=.7);a.axvline(0,color='#70818A',lw=.7);a.xaxis.set_major_locator(MaxNLocator(4))
    a.set_xlabel('Δ AUROC' if t=='t2dm' else 'Δ predictive R²')
    header(f,a,string.ascii_lowercase[j],names[j])
source('Figure2',pd.DataFrame(R));finish(f,'Figure2')
caption('Figure2','Paired performance differences on the full test roster.','a–c, Points show differences in predictive R² for height and LDL cholesterol and in AUROC for type 2 diabetes. Higher values favour the first method. The two upper rows compare regional versus global fitting using the same weight source within each row, either independent European-discovery PRS-CS weights (EUR) or the matched csx.auto META weights. The two lower rows compare the multichannel block stack with the project implementations of PRS-CSx and DiscoDivas. Horizontal lines show the reported 95% family-bootstrap intervals (200 resamples). All estimates use the previously inspected TEST partition.')
# Stratified paired CIs
f,ax=plt.subplots(1,3,figsize=(7.35,3.0));f.subplots_adjust(left=.10,right=.985,top=.78,bottom=.19,wspace=.35)
R=[]
for j,(a,t) in enumerate(zip(ax,traits)):
    metric='AUROC' if t=='t2dm' else 'predictive_R2'
    d=rd(t,3,'contrasts');d=d.query('ancestry!="ALL" and metric==@metric');R.append(d)
    for k,g in enumerate(['EUR','AFR','SAS','EAS','OTH']):
        for idx,r in enumerate(refs):
            v=d[(d.ancestry==g)&(d.reference==r)].iloc[0];y=4-k+.12*(1-2*idx)
            if pd.isna(v.ci_low):continue
            points(a,v.difference,y,v.ci_low,v.ci_high,mc[r],['o','D'][idx])
    if t=='t2dm':a.text(.005,0,'CI unavailable',ha='left',va='center',fontsize=6.5,color='#687982')
    a.set_yticks(range(5),['OTH','EAS','SAS','AFR','EUR']);a.set_ylim(-.45,4.5);a.axvline(0,color='#566973',ls='--',lw=.8);a.xaxis.set_major_locator(MaxNLocator(5));a.tick_params(axis='y',length=0);clean(a)
    a.set_xlabel('Δ AUROC' if t=='t2dm' else 'Δ predictive R²')
    header(f,a,string.ascii_lowercase[j],names[j])
f.legend([Line2D([],[],ls='',marker=s,color=mc[r],ms=5) for r,s in zip(refs,['o','D'])],['Block stack − '+x for x in refs.values()],loc='upper center',bbox_to_anchor=(.53,1.035),ncol=2,frameon=False)
source('Figure3',pd.concat(R));finish(f,'Figure3')
caption('Figure3','Block-stack performance relative to multichannel comparators by projected genetic ancestry.','a–c, Points and horizontal lines show paired differences and 95% family-bootstrap intervals (200 resamples) for block stack minus each comparator. Test participants are grouped by their 1000 Genomes PCA assignment. EUR, European; AFR, African; SAS, South Asian; EAS, East Asian; OTH, other assignment. The type 2 diabetes OTH stratum had no reportable interval and is omitted from the plot. Each panel has its own scale.')
# Selective risk comparisons
f,ax=plt.subplots(1,3,figsize=(7.4,3.2));f.subplots_adjust(left=.191,right=.988,top=.82,bottom=.2,wspace=.3)
pol=['rejected','retained','count_pooled_20','count_within_20','risk_only_20','risk_plus_count_20']
labels=['Low support (~2%)','Retained (~98%)','High count, pooled','High count, within group','Risk only','Risk + count']
R=[]
for j,(a,t) in enumerate(zip(ax,traits)):
    d=rd(t,4,'policies').query('ancestry=="ALL"');base=d.query('policy=="all"').iloc[0].primary_loss
    for k,policy in enumerate(pol):
        v=d.query('policy==@policy').iloc[0]
        keys=['selected_minus_all_loss','selected_minus_all_loss_low','selected_minus_all_loss_high'];x,lo,hi=[v[k1]/base*100 for k1 in keys]
        R.append(dict(trait=t,policy=policy,n_roster=v.n_roster,n_selected=v.n_selected,n_evaluable=v.n_evaluable,coverage=v.coverage,full_loss=base,selected_loss=v.primary_loss,raw_difference=v[keys[0]],raw_low=v[keys[1]],raw_high=v[keys[2]],scaled_difference=x,scaled_low=lo,scaled_high=hi))
        points(a,x,5-k,lo,hi,[subdued,subdued,navy,navy,teal,teal][k])
    a.set_yticks(range(6),labels[::-1] if j==0 else ['']*6);a.axvline(0,color='#536873',ls='--',lw=.8);a.set_ylim(-.5,5.45);a.tick_params(axis='y',length=0);clean(a);a.xaxis.set_major_locator(MaxNLocator(4));a.set_xlabel('Loss difference (%)')
    header(f,a,string.ascii_lowercase[j],names[j])
source('Figure4',R);finish(f,'Figure4')
caption('Figure4','Performance after selecting test participants by neighbourhood support or forecast error.','a–c, For a fixed single-source regional predictor, points show selected-participant loss minus full-roster loss, expressed as a percentage of full-roster loss. Negative values indicate lower average error among selected participants. The first two rows partition the roster using the fitted support cutoff. The remaining rules target approximately 20% coverage using pooled count, ancestry-specific count, or a calibrated error forecast with or without count. The risk-only model uses predictors of error available before observing the test outcome. Lower Brier scores in selected diabetes subgroups can reflect differences in event prevalence. Horizontal lines show the reported family-bootstrap interval for the loss difference, scaled by the observed full-roster loss.')
# Refit and forecast tests
f,ax=plt.subplots(1,3,figsize=(7.4,2.5));f.subplots_adjust(left=.145,right=.98,top=.79,bottom=.24,wspace=.32)
titles=['Trimming vs random removal','Matched blend vs regional','Risk + count vs risk only']
R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        d=rd(t,5,'policies').query('ancestry=="ALL" and policy=="all"');fore=rd(t,'s3','forecast').query('ancestry=="ALL"').iloc[0]
        if j==0:v=d.query('method=="abm.trim"').iloc[0];prefix='trim_minus_random_loss';base=d.query('method=="abm.random"').iloc[0].primary_loss
        if j==1:v=d.query('method=="abm.match"').iloc[0];prefix='method_minus_reference_loss';base=d.query('method=="single.regional"').iloc[0].primary_loss
        if j==2:v=fore;prefix='added_count_forecast_mse';base=v.risk_only_forecast_mse
        x,lo,hi=[100*v[prefix+ix]/base for ix in ['','_low','_high']]
        points(a,x,2-k,lo,hi,tc[k]);R.append(dict(trait=t,comparison=titles[j],raw_estimate=v[prefix],raw_low=v[prefix+'_low'],raw_high=v[prefix+'_high'],denominator=base,scaled_estimate=x,scaled_low=lo,scaled_high=hi))
    a.set_yticks(range(3),names[::-1] if j==0 else ['']*3);a.set_ylim(-.42,2.42);a.axvline(0,color='#51636B',ls='--',lw=.8);clean(a);a.xaxis.set_major_locator(MaxNLocator(4));a.tick_params(axis='y',length=0);a.set_xlabel('Difference in loss (%)' if j!=2 else 'Difference in forecast MSE (%)')
    header(f,a,string.ascii_lowercase[j],['Trimmed refit','Matched blend','Count in error forecast'][j])
source('Figure5',R);finish(f,'Figure5')
caption('Figure5','Tests of neighbourhood trimming, matched prediction and individual loss forecasting.','a, Difference in full-test prediction loss between a model refitted after support-based trimming and a control refitted after random removal matched on role and ancestry. b, Difference between the calibrated matched-residual blend and its single-source regional anchor. c, Difference in mean squared error (MSE) for forecasting individual loss when neighbour count is added to the risk-only forecast. Negative values favour the first method in each panel. Points and the reported 95% family-bootstrap intervals are divided by the observed full-roster reference loss (a,b) or reference forecast MSE (c) and expressed as a percentage. In b the diabetes blend has zero fitted matching weight.')
# Calibration
f,ax=plt.subplots(1,3,figsize=(7.2,2.9));f.subplots_adjust(left=.09,right=.985,top=.74,bottom=.21,wspace=.43);R=[]
for j,(a,t) in enumerate(zip(ax,traits)):
    d=rd(t,'s1','curves');d=d[(d.ancestry=='ALL')&(d.curve=='calibration')&d.method.isin(mc)].copy();R.append(d)
    low=d[['x','y']].min().min();high=d[['x','y']].max().max()
    a.plot([low,high],[low,high],ls='--',lw=.8,color='#7C858A')
    for m,sym in zip(['csx.population','disco','block.stack'],['o','s','^']):
        v=d[d.method==m].sort_values('x');a.plot(v.x,v.y,color=mc[m],marker=sym,ms=2.6,lw=1,alpha=.92)
    clean(a,'y');a.set_xlabel('Mean predicted value' if t!='t2dm' else 'Mean predicted probability');a.xaxis.set_major_locator(MaxNLocator(4));a.yaxis.set_major_locator(MaxNLocator(4));a.set_ylabel('Observed mean' if t!='t2dm' else 'Event fraction')
    header(f,a,string.ascii_lowercase[j],names[j])
leg(f,['PRS-CSx','DiscoDivas','Block stack'],[mc[i] for i in ['csx.population','disco','block.stack']]);finish(f,'FigureS1');source('FigureS1',pd.concat(R))
caption('FigureS1','Observed and predicted values by test score bin.','Panels a–c show the mean observed outcome against the mean prediction on the full test roster. Bin boundaries were obtained in the calibration partition. The dashed diagonal denotes equality. Individual bins, their sample sizes and the original axis coordinates are retained in the figure source data.')
# Source concentration
f,ax=plt.subplots(1,2,figsize=(6.7,2.55));f.subplots_adjust(left=.18,right=.985,top=.75,bottom=.22,wspace=.32);R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        d=rd(t,1,'concentration').copy();d['trait']=t
        if j==0:R.append(d)
        vals=[d.loc[d.source==m,['top1','top10'][j]].iloc[0]*100 for m in ['cs.EUR','csx.auto']]
        a.plot(vals,[2-k,2-k],color='#A1B0B7',lw=1)
        for v,c,m,shift in zip(vals,[navy,teal],['o','D'],[-.05,.05]):
            a.plot(v,2-k+shift,m,color=c,ms=4.6)
    a.set_yticks(range(3),names[::-1] if j==0 else ['']*3);a.set_xlabel('Share of summed variance (%)');a.set_xlim(0,[40,80][j]);a.set_ylim(-.42,2.42);clean(a);a.tick_params(axis='y',length=0)
    header(f,a,string.ascii_lowercase[j],['Largest block','Ten largest blocks'][j])
f.legend([Line2D([],[],marker=m,color=c,ls='') for m,c in [('o',navy),('D',teal)]],['Single source (cs.EUR)','Comparison source (csx.auto)'],loc='upper center',bbox_to_anchor=(.5,1.01),ncol=2,frameon=False)
finish(f,'FigureS2');source('FigureS2',pd.concat(R));caption('FigureS2','Sensitivity of regional concentration to the SNP-weight source.','a,b, Fraction of summed TRAIN regional score variances in the leading block or the leading ten blocks using the score sources labelled cs.EUR and csx.auto in the atlas. Ranks are determined separately for each trait and weight source.')
# Coverage per projected stratum
f,ax=plt.subplots(1,2,figsize=(7.15,3.1));f.subplots_adjust(left=.09,right=.99,top=.75,bottom=.21,wspace=.31);R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        v=rd(t,4,'coverage').query('role=="test"').copy();v['trait']=t;v['excluded_pct']=100*(1-v.kept/v.n)
        if j==0:R.append(v)
        for ix,g in enumerate(['EUR','AFR','SAS','EAS','OTH']):
            row=v[v.ancestry==g].iloc[0];a.plot(row[['median_count','excluded_pct'][j]],4-ix+(.17*(1-k)),marker=['o','D','^'][k],ls='',color=tc[k],ms=4)
    a.set_yticks(range(5),['OTH','EAS','SAS','AFR','EUR']);a.set_ylim(-.45,4.5);a.set_xlabel(['Median number of matching donors','Below fitted support cutoff (%)'][j]);a.tick_params(axis='y',length=0);clean(a);a.xaxis.set_major_locator(MaxNLocator(5));header(f,a,string.ascii_lowercase[j],['Neighbourhood size','Participants below cutoff'][j])
leg(f,names,tc);finish(f,'FigureS3');source('FigureS3',pd.concat(R));caption('FigureS3','Donor support across projected genetic ancestry groups.','a, Median number of matching donors per TEST profile. The algorithm excludes donors in the query family. b, Percentage of TEST profiles below the fitted support cutoff in each ancestry group and trait. Coverage denominators include people with available profiles, including those without an evaluable phenotype.')
# Stack fitted weights
f,ax=plt.subplots(1,2,figsize=(7.25,3.8));f.subplots_adjust(left=.14,right=.985,top=.9,bottom=.405,wspace=.22);R=[]
cols=[navy,teal,copper,'#9A8BAD']
for j,(a,fi) in enumerate(zip(ax,[2,3])):
    for k,t in enumerate(traits):
        d=rd(t,fi,'stack_weights').copy();d['trait']=t;d['model']=['single.stack','block.stack'][j];R.append(d)
        left=0
        for ix,(_,row) in enumerate(d.iterrows()):
            a.barh(2-k,100*row.weight,left=left,height=.47,color=cols[ix]);left+=100*row.weight
    labels=[['Global','Regional','Ridge'],['DiscoDivas','Block glmnet','Block glmnet + DiscoDivas','Block net + DiscoDivas']][j]
    a.legend([Patch(color=c) for c in cols[:len(labels)]],labels,loc='upper left',bbox_to_anchor=(-.02,-.33),ncol=1,frameon=False,fontsize=6.7,labelspacing=.45)
    a.set_yticks(range(3),names[::-1] if j==0 else ['']*3);a.set_yticklabels(names[::-1] if j==0 else ['']*3);a.set_ylim(-.5,2.5);a.set_xlim(0,100);a.set_xticks([0,25,50,75,100]);a.set_xlabel('Weight in fitted stack (%)');a.tick_params(axis='y',length=0);clean(a);header(f,a,string.ascii_lowercase[j],['Single-source stack','Multichannel block stack'][j])
finish(f,'FigureS4');source('FigureS4',pd.concat(R));caption('FigureS4','Contributions of fitted ensemble components.','a,b, Mixture weights for each component of the single-source and multichannel stacks. For each trait and stack the fitted weights sum to one. Labels identify the component models and do not measure the importance of individual LD blocks.')
# Coverage of weights assigned across chromosomes
f,ax=plt.subplots(2,1,figsize=(7,3.65),sharex=True);f.subplots_adjust(left=.15,right=.985,top=.82,bottom=.14,hspace=.55);R=[]
for j,a in enumerate(ax):
    for k,t in enumerate(traits):
        d=rd(t,'s2','counts').copy();d['trait']=t;d=d.query("map=='SINGLE'").sort_values('chromosome')
        if j==0:R.append(d)
        x=d.chromosome
        y=(100*d.n_unassigned/d.n_weight_snps) if j==0 else d.n_empty_blocks
        a.plot(x+.16*(k-1),y,marker=['o','D','^'][k],color=tc[k],ls='none',ms=3.0)
    a.set_ylabel(['Unassigned (%)','Empty blocks (n)'][j]);a.xaxis.set_major_locator(MaxNLocator(integer=True));clean(a,'y');header(f,a,string.ascii_lowercase[j],['Unassigned scoring variants','Catalogue blocks without assigned scoring variants'][j])
ax[1].set_xticks(range(1,23));ax[1].set_xlabel('Chromosome');leg(f,names,tc);finish(f,'FigureS5');source('FigureS5',pd.concat(R))
caption('FigureS5','Coverage of the autosomal block catalogue.','a, Fraction of scoring variants in the single-source map that were unassigned, by trait and chromosome. b, Number of catalogue blocks without an assigned scoring variant. Point positions are offset horizontally to distinguish traits with the same count.')
# Distinct dimensions of local extremeness and multivariate support
f,ax=plt.subplots(1,2,figsize=(7.15,2.75));f.subplots_adjust(left=.16,right=.985,top=.75,bottom=.22,wspace=.28);R=[]
for k,t in enumerate(traits):
    v=rd(t,4,'coverage').query('role=="test"').sum(numeric_only=True)
    n,ext,rej,both=[int(y) for y in [v.n,v.n_extreme,v.n-v.kept,v.n_rejected_extreme]]
    ordinary,ordinary_rej=n-ext,rej-both
    a=ax[0]
    xe,xo=100*both/ext,100*ordinary_rej/ordinary
    a.plot([xo,xe],[2-k,2-k],color='#A7B6BE',lw=1)
    a.scatter([xo],[2-k],color=navy,s=18,zorder=3);a.scatter([xe],[2-k],color=teal,s=21,zorder=3,marker='D')
    a.text(xe,2-k+.15,f'{xe:.1f}%',ha='center',va='bottom',size=6.5,color=teal)
    a=ax[1];p=100*both/rej
    a.barh(2-k,p,height=.35,color=tc[k]);a.text(p+.09,2-k,f'{p:.2f}%',ha='left',va='center',fontsize=7)
    R.append(dict(trait=t,roster_n=n,extreme_n=ext,nonextreme_n=ordinary,rejected_n=rej,rejected_extreme_n=both,rejected_nonextreme_n=ordinary_rej,rejected_pct_of_extreme=xe,rejected_pct_of_nonextreme=xo,extreme_pct_of_rejected=p))
for j,a in enumerate(ax):
    a.set_yticks(range(3),names[::-1] if j==0 else ['']*3);a.set_ylim(-.45,2.55);clean(a);a.tick_params(axis='y',length=0);a.set_xlim(0,[12,4.25][j]);a.xaxis.set_major_locator(MaxNLocator(5));a.set_xlabel(['Profiles below support cutoff (%)','Extreme profiles among those below cutoff (%)'][j]);header(f,a,string.ascii_lowercase[j],['Rejection by extreme-score status','Composition of rejected profiles'][j])
f.legend([Line2D([],[],marker=m,color=c,ls='') for m,c in [('o',navy),('D',teal)]],['Nonextreme','Extreme'],loc='upper center',bbox_to_anchor=(.3,1.01),frameon=False,ncol=2)
finish(f,'FigureS6');source('FigureS6',R)
caption('FigureS6','Overlap between low neighbourhood support and an extreme regional score.','a, Percentage below the fitted support cutoff among TEST profiles classified as extreme or nonextreme. An extreme profile had at least one absolute regional z-score above the TRAIN 99th percentile of each TRAIN participant’s maximum absolute regional z-score. Block means and standard deviations came from TRAIN. b, Percentage of rejected TEST profiles meeting the same extreme-score definition. All 244,309 profiles enter these descriptive counts for each trait.')

(out/'captions.json').write_text(json.dumps(caps,indent=2))
(out/'figure_sources.txt').write_text("""All input files are from jielab/analysis, brics/paper/<trait>/, for height, ldl and t2dm. File names and sheets for each new figure:
Figure1: Fig1.out.xlsx / ranked_blocks
Figure2: Fig2.out.xlsx / contrasts and Fig3.out.xlsx / contrasts and matched_META_contrasts
Figure3: Fig3.out.xlsx / contrasts
Figure4: Fig4.out.xlsx / policies
Figure5: Fig5.out.xlsx / policies, Figs3.out.xlsx / forecast
FigureS1: Figs1.out.xlsx / curves
FigureS2: Fig1.out.xlsx / concentration
FigureS3: Fig4.out.xlsx / coverage
FigureS4: Fig2.out.xlsx and Fig3.out.xlsx / stack_weights
FigureS5: Figs2.out.xlsx / counts
FigureS6: Fig4.out.xlsx / coverage
In Figures 4 and 5, reported raw loss difference intervals are divided by the observed full-sample denominator. They are intervals for the rescaled difference, not recomputed bootstrap intervals for a ratio.
""")
