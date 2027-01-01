"""Recreate the main, supplementary and graphical figures from aggregate files."""
from pathlib import Path
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.ticker import FuncFormatter,MaxNLocator
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'Figures';F.mkdir(exist_ok=True)
def read(n):return pd.read_csv(ROOT/'Source_data'/(n+'.tsv'),sep='\t')
ink='#142D42';grey='#516879';line='#D5E0E6';teal='#00776E';blue='#345BA5';rust='#BB502E';orange='#C47110';lilac='#715192'
q=['ldl','height','edu'];b=['uc','cd','asthma','ra']
names=['Ulcerative colitis','Crohn’s disease','Asthma','Rheumatoid arthritis','LDL cholesterol','Height','Years of schooling']
name=dict(zip(b+q,names));color=dict(zip(b+q,[teal,blue,orange,lilac,teal,blue,rust]))
def pct(x,_):return f'{x:.0%}'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.0,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#8CA2AE','axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.65,'xtick.color':grey,'ytick.color':grey,'xtick.major.size':2.5,'ytick.major.size':2.5,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'axes.axisbelow':True,'axes.unicode_minus':True,'axes.labelpad':5})
def save(fig,n):
    for ext in ['pdf','png','svg']:
        fig.savefig(F/(n+'.'+ext),dpi=420,facecolor='white')
    plt.close(fig)
def panel(f,x,y,key,title):
    f.text(x,y,key,weight='bold',fontsize=12,va='center')
    f.text(x+.037,y,title,weight='bold',fontsize=9.3,va='center')
def baraxis(a,axis='x'):
    a.grid(axis=axis,lw=.55,color=line)
    if axis=='x':a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
def note(f,x,y,txt,size=8.3,c=ink,bold=False,**kw):f.text(x,y,txt,size=size,color=c,weight='bold' if bold else 'normal',va='center',**kw)
def forest(ax,d,y,col,marker='o',s=5,field=''):
    x=d[field+'difference'].values
    ci=np.array([x-d[field+'ci_low'].values,d[field+'ci_high'].values-x])
    ax.errorbar(x,y,xerr=ci,fmt=marker,ms=s,color=col,lw=1.25,capsize=2,capthick=.9,markeredgewidth=.8)
def bands(a,n):
    a.set_ylim(n-.5,-.5)
    for i in range(0,n,2):a.axhspan(i-.5,i+.5,color='#F2F6F8',zorder=-2)
    a.set_yticks(np.arange(n));baraxis(a)
def sym(cols,lab,mk):return [Line2D([],[],marker=m,color=c,linestyle='none',ms=5,label=l) for c,l,m in zip(cols,lab,mk)]
a=read('Figure1').set_index('trait');d=read('Screen_all').set_index('trait')
at=read('block_inputs');z=read('Benchmarks');z1=z.query('comparison=="channel"').set_index('trait')
from matplotlib.collections import PolyCollection
import matplotlib.colors as mc
from matplotlib.patches import Wedge,PathPatch,Ellipse
from matplotlib.path import Path as Mpath
def plain(f,bb,x=(0,1),y=(0,1)):
    ax=f.add_axes(bb);ax.axis('off');ax.set(xlim=x,ylim=y);return ax
def txt(ax,x,y,s,col=ink,fs=8,weight='normal',ha='center',**kw):
    ax.text(x,y,s,color=col,fontsize=fs,weight=weight,ha=ha,va='center',**kw)
def arr(ax,x,y,x2,y2,c=grey):
    ax.add_patch(FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',lw=.9,color=c,mutation_scale=9,shrinkA=1,shrinkB=1))
def tint(c,v):return tuple(np.ones(3)*(1-v)+np.array(mc.to_rgb(c))*v)
def axfig(f,w,h,box):return f.add_axes([box[0]/w,box[1]/h,box[2]/w,box[3]/h])
def rule(f,pos):f.add_artist(Line2D([.015,.985],[pos,pos],transform=f.transFigure,c=line,lw=.65))
bq=b+q
color.update({'ldl':'#B54629','height':'#27798F','edu':'#613A73','ra':'#933F68','asthma':'#BE6D04','cd':'#345BA5'})
w=7.16
def circ(ax,ts):
    ax.set_aspect('equal');ax.set_xlim(-1.19,1.19);ax.set_ylim(-1.19,1.19);ax.axis('off')
    regions=at[at.trait=='uc'].sort_values('feature_index')
    n=len(regions);groups=regions.chrom38.to_numpy()
    step=2*np.pi/(n+22*4)
    theta=np.pi/2-(np.arange(n)+4*(groups-1))*step
    for j,t in enumerate(ts):
        v=at[at.trait==t].sort_values('feature_index').variance_share.values
        r=1-j*.101; mag=(np.clip((np.log10(np.maximum(v,1e-7))+6)/5,0,1))**1.7
        for g in np.unique(groups):
            th=theta[groups==g];cur=th[0];end=th[-1]-step
            ax.add_patch(Wedge((0,0),r,np.degrees(end),np.degrees(cur),width=.087,facecolor=tint(color[t],.09),lw=0))
            if j==0:
                mid=(cur+end)/2;txt(ax,1.093*np.cos(mid),1.093*np.sin(mid),str(g),ink,6.45,'bold')
                ax.add_patch(Wedge((0,0),1.035,np.degrees(end),np.degrees(cur),width=.018,color=ink if g%2 else '#94A6B8',lw=0))
        radius=r-.086;vtx=[]
        for th,ht in zip(theta[v>0],mag[v>0]):
            ri=radius;ro=ri+.012+ht*.074
            vtx.append([(ri*np.cos(th),ri*np.sin(th)),(ro*np.cos(th),ro*np.sin(th)),(ro*np.cos(th-step),ro*np.sin(th-step)),(ri*np.cos(th-step),ri*np.sin(th-step))])
        ax.add_collection(PolyCollection(vtx,facecolors=color[t],edgecolors='none'))
        ids=np.argsort(-v)[:10]
        ax.scatter((r-.024)*np.cos(theta[ids]),(r-.024)*np.sin(theta[ids]),s=5,c=color[t],ec='white',lw=.28,zorder=3)
    txt(ax,0,.054,'2,356',ink,13,'bold');txt(ax,0,-.083,'LD blocks',grey,7.8)
# Empirical genomic map and matched design
f=plt.figure(figsize=(w,6.45))
panel(f,.012,.966,'a','From discovery weights to a pooled regional correction')
ax=plain(f,[.035,.73,.93,.196]);txt(ax,.0,.85,'Illustrative profiles',ink,8.1,'bold','left')
for i,profile in enumerate([[.72,.12,.16],[.16,.68,.16]]):
    left=.046;y=.53-i*.32
    txt(ax,.002,y,'A' if not i else 'B',grey,8,'bold','left')
    for v,k in zip(profile,[blue,teal,lilac]):
        ax.add_patch(Rectangle((left,y-.105),v*.228,.21,color=k,lw=0));left+=v*.228
        ax.axvline(left,ymin=y-.105,ymax=y+.105,lw=.75,c='white')
    txt(ax,.29,y,'1.00',grey,8,'bold','left')
ax.plot([.357,.388,.388,.357],[.54,.54,.21,.21],lw=.85,color=grey)
for x1,y1,x2,y2 in [(.388,.38,.429,.675),(.388,.38,.429,.2),(.725,.68,.79,.53),(.725,.2,.79,.37)]:arr(ax,x1,y1,x2,y2)
txt(ax,.444,.75,'Genome-wide sum',ink,8.1,'bold','left');txt(ax,.444,.557,'Global fit with age and sex',grey,7.45,'normal','left')
txt(ax,.444,.287,'2,356 block scores',teal,8.1,'bold','left');txt(ax,.444,.09,'Joint elastic-net correction',grey,7.45,'normal','left')
txt(ax,.89,.58,'BRiCS',teal,12,'bold');txt(ax,.89,.351,'One model for',grey,7.6);txt(ax,.89,.177,'all participants',grey,7.6)
rule(f,.697);panel(f,.012,.652,'b','Block profiles across the autosomes');panel(f,.567,.652,'c','Score concentration')
circ(f.add_axes([.001,.054,.542,.60]),bq)
ax=plain(f,[.573,.148,.417,.427]);txt(ax,.0,1.085,'Outer → inner',grey,7.2,'bold','left');txt(ax,.661,1.085,'Top 10',grey,7.3,'bold');txt(ax,.901,1.085,'N₅₀',grey,7.5,'bold')
for i,t in enumerate(bq):
    y=.92-i*.14
    ax.scatter(.022,y,s=30,c=color[t],marker='o');txt(ax,.064,y,['Ulcerative colitis','Crohn’s disease','Asthma','Rheumatoid arth.','LDL cholesterol','Height','Schooling'][i],ink,7.25,'normal','left')
    for x,v,lab in [(.66,a.loc[t].top10,f'{a.loc[t].top10:.1%}'),(.896,np.log10(a.loc[t].n50)/2.2,str(int(a.loc[t].n50)))]:
        ax.add_patch(Rectangle((x-.108,y-.06),.216,.121,color=tint(teal if x<.8 else blue,.06+.91*v),lw=0))
        txt(ax,x,y,lab,'white' if v>.58 else ink,7.6,'bold')
note(f,.572,.097,'N₅₀ is the number of blocks needed to reach',7.0,grey);note(f,.572,.071,'half the sum of block variances.',7.0,grey)
note(f,.038,.025,'Coloured points mark the ten highest-variance blocks for each trait. Ring order follows the key in panel c.',7.0,grey)
save(f,'Figure1')
# Shared chr6 region and complementary paired effect sizes
f=plt.figure(figsize=(w,6.36));panel(f,.012,.96,'a','A shared chromosome 6 peak across four inflammatory diseases')
ax=f.add_axes([.219,.577,.577,.295]);bands(ax,4)
ax.axvspan(21.68461,33.895225,facecolor='#F2D8B7',alpha=.63,zorder=-1)
for i,t in enumerate(b):
    sub=at[(at.trait==t)&(at.chrom38==6)].sort_values('start38')
    x=(sub.start38+sub.end38).to_numpy()/2e6;v=sub.variance_share.to_numpy()
    h=np.clip((np.log10(np.maximum(v,1e-6))+6)/6,0,1)*.74
    ax.hlines(i+.375,0,171,color='#C5D2DE',lw=.6)
    ax.vlines(x,i+.375,i+.375-h,color=color[t],lw=.72);ax.scatter(x,i+.375-h,c=color[t],s=2.7,ec='none')
    j=np.argmax(v);ax.scatter(x[j],i+.375-h[j],s=24,color=color[t],ec='white',lw=.45)
    ax.scatter(188,i,s=v[j]*336,c=color[t],clip_on=False)
    ax.text(198,i,f'{v[j]:.1%}',ha='left',va='center',weight='bold',color=color[t],fontsize=8)
ax.text(27.8,-.71,'MHC region',ha='center',va='bottom',fontsize=7.25,color='#805935')
ax.text(200,-.71,'Peak share',ha='center',va='bottom',fontsize=7.25,color=grey)
ax.set(xlim=(0,171),xticks=[0,25,50,75,100,125,150,170],xlabel='GRCh38 position on chromosome 6 (Mb)');ax.set_yticklabels(names[:4])
rule(f,.478);panel(f,.012,.426,'b','Matched AUROC');panel(f,.539,.426,'c','Gain over each starting model')
ax=f.add_axes([.217,.154,.269,.214]);bands(ax,4)
for i,t in enumerate(b):
    lo,hi=d.loc[t,['base_value','added_value']]
    ax.plot([lo,hi],[i,i],lw=2,c=color[t])
    ax.scatter(lo,i,s=29,edgecolors=color[t],facecolors='white',zorder=4,lw=1.15)
    ax.scatter(hi,i,s=23,facecolors=color[t],edgecolors='none',zorder=3)
ax.set(xlim=(.614,.735),xticks=[.62,.65,.68,.71,.73],xlabel='AUROC');ax.set_yticklabels(names[:4])
ax=f.add_axes([.561,.154,.399,.214]);bands(ax,4);ax.set_yticklabels([]);ax.axvline(0,color=grey,lw=.9)
forest(ax,d.loc[b],np.arange(4)-.14,teal,s=4.6);forest(ax,z1.loc[b],np.arange(4)+.14,blue,'s',4.1)
ax.set(xlim=(-.004,.0605),xticks=[0,.02,.04,.06],xlabel='Change in AUROC (95% interval)')
note(f,.043,.034,'○  Global     ●  Regional',7.65,grey)
f.legend(handles=sym([teal,blue],['Combined score','Population-specific scores'],['o','s']),loc='lower right',bbox_to_anchor=(.99,.0035),ncol=2,handletextpad=.15,columnspacing=1,fontsize=7.6)
save(f,'Figure2')
# Quantitative gains, genome-wide adjustments and a rank diagram
e=read('Figure3_coefficients')
eg=e.merge(at[at.trait=='edu'][['block_id','chrom38','feature_index']],on='block_id',validate='1:1')
f=plt.figure(figsize=(w,6.59));panel(f,.012,.965,'a','Quantitative prediction with fixed variant weights')
for j,t in enumerate(q):
    x=.037+.323*j
    note(f,x,.905,name[t],8.4,grey,True)
    note(f,x,.855,f'{d.loc[t].base_value:.3f}  →  {d.loc[t].added_value:.3f}',12,color[t],True)
    note(f,x,.808,f"ΔR²  {d.loc[t].difference:.3f}  ({d.loc[t].ci_low:.3f}–{d.loc[t].ci_high:.3f})",7.25,ink)
rule(f,.776);panel(f,.012,.74,'b','Signed regional adjustments for years of schooling')
ax=f.add_axes([.107,.484,.863,.203])
ax.axhline(0,c=grey,lw=.7)
mx=[];labs=[]
for k,sub in eg.groupby('chrom38'):
    ax.scatter(sub.feature_index,sub.per_train_sd,c=('#417197' if k%2 else '#85B8BE'),s=4,alpha=.77,ec='none')
    if k<=16 or k in [18,20,22]:mx.append(sub.feature_index.mean());labs.append(str(k))
z2=eg[eg['rank']<=10];ax.scatter(z2.feature_index,z2.per_train_sd,c=rust,s=18,lw=.3,ec='white')
ax.set(xlim=(-20,2370),ylim=(-.060,.034),ylabel='Years per s.d.',yticks=[-.05,-.025,0,.025]);ax.set_xticks(mx,labels=labs,fontsize=7.2);ax.set_xlabel('Chromosome')
ax.grid(axis='y',lw=.55,c=line)
for k,ss,pt in [(1,'Largest score variance',(560,-.046)),(999,'Largest positive adjustment',(1420,.030))]:
    row=eg[eg['rank']==k].iloc[0]
    ax.annotate(ss,(row.feature_index,row.per_train_sd),xytext=pt,fontsize=7.05,ha='left',va='center',arrowprops=dict(arrowstyle='-',color=grey,lw=.65))
panel(f,.012,.361,'c','Adjustment by input rank');panel(f,.528,.361,'d','Reordering of the top ten')
ar=f.add_axes([.105,.095,.36,.206]);ar.axhline(0,lw=.65,c=grey);ar.scatter(e['rank'],e.per_train_sd,s=3,color=teal,alpha=.5,lw=0)
ar.scatter(e['rank'][:10],e.per_train_sd[:10],s=16,color=rust,lw=.45,edgecolors='white')
ar.set(xscale='log',xlim=(.68,3030),ylim=(-.062,.035),xlabel='Rank by block score variance',ylabel='Years per s.d.')
ar.set_xticks([1,10,100,1000],labels=['1','10','100','1,000']);ar.set_yticks([-.06,-.03,0,.03]);ar.minorticks_off();ar.grid(axis='y',lw=.55,c=line)
ar.text(13,-.047,'Top ten',c=rust,fontsize=7.5);ar.plot([4,11],[-.033,-.045],lw=.75,c=rust)
ax=plain(f,[.55,.048,.424,.229])
txt(ax,.205,1.106,'Variance rank',grey,7.4,'bold');txt(ax,.71,1.106,'Adjustment rank',grey,7.4,'bold')
for i in range(1,11):
    r=e[e['rank']==i].iloc[0];y=1-(i-.5)/10
    txt(ax,.135,y,str(i),ink,6.9,'bold','right');ax.scatter(.184,y,s=11,c=rust)
    s=e[e.adjustment_rank==i].iloc[0]
    txt(ax,.695,y,str(i),ink,6.9,'bold','left')
    ax.scatter(.658,y,s=11,c=rust if s['rank']<=10 else teal)
    if s['rank']>10:txt(ax,.79,y,'← '+format(int(s['rank']),','),teal,6.7,'normal','left')
    if r.adjustment_rank<=10:
        y2=1-(r.adjustment_rank-.5)/10
        ax.add_patch(PathPatch(Mpath([(.184,y),(.437,y),(.52,y2),(.658,y2)],[1,4,4,4]),fc='none',ec=rust,lw=1,alpha=.9))
    else:ax.plot([.184,.31],[y,y],c='#A6B5BE',lw=.8)
save(f,'Figure3')
# LDL-C model landscape and calibration ensemble
pp=read('Figure4_LDL').set_index('method')
f=plt.figure(figsize=(w,6.75));panel(f,.012,.964,'a','LDL cholesterol prediction and calibration')
ax=f.add_axes([.108,.619,.846,.287]);ax.set(xlim=(.150,.222),ylim=(.972,1.093),xlabel='Predictive R²',ylabel='Calibration slope')
ax.axhline(1,ls='--',c=grey,lw=.9);ax.text(.179,1.004,'Unit slope',color=grey,fontsize=7.3)
ax.grid(axis='x',c=line,lw=.55)
for k,nm,dx,dy,col in [('csx.population','PRS-CSx',-.004,.017,blue),('block.glmnet','PRS-CSx + blocks',.003,-.001,teal),('disco','DiscoDivas',.003,.011,blue),('block.glmnet.constant','Common mixture',-.021,.009,teal),('block.glmnet.disco','Individual mixture',-.021,-.005,teal),('block.stack','Ensemble',-.002,.013,rust)]:
    row=pp.loc[k];ax.scatter(row.r2,row.calibration_slope,s=50 if k=='block.stack' else 34,marker='D' if k=='block.stack' else 'o',c=col,ec='white',lw=.7,zorder=4)
    ax.annotate(nm,(row.r2,row.calibration_slope),xytext=(row.r2+dx,row.calibration_slope+dy),color=col,ha='left',va='center',fontsize=7.6,weight='bold' if col==rust else 'normal',arrowprops=dict(arrowstyle='-',color=col,lw=.65))
ax.set_ylim(.992,1.09);ax.set_yticks([1,1.02,1.04,1.06,1.08]);ax.set_xticks([.15,.16,.17,.18,.19,.20,.21,.22]);ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:.3f}'))
rule(f,.529);panel(f,.012,.48,'b','Ensemble weights');panel(f,.51,.48,'c','Ensemble gains over comparators')
ax=plain(f,[.024,.128,.44,.25]);mat=read('stack_weights').pivot(index='trait',columns='component',values='weight')
for j,v in enumerate(['Disco','Block','Mixed','Neural']):
    txt(ax,.338+j*.182,1.075,v,grey,7,'bold')
ts=['ldl','height','uc','asthma','ra']
for i,t in enumerate(ts):
    y=.9-i*.20;txt(ax,.232,y,['LDL-C','Height','UC','Asthma','RA'][i],ink,7.6,'normal','right')
    for j,k in enumerate(['disco','block.glmnet','block.glmnet.disco','blocknet.disco']):
        x=.338+j*.182;val=mat.loc[t,k];v=.055+.93*val/.65
        ax.add_patch(Rectangle((x-.087,y-.093),.174,.186,color=tint(teal,min(1,v)),lw=0))
        txt(ax,x,y,f'{val:.0%}' if val>=.005 else '0%',('white' if v>.59 else ink),7.6,'bold' if val>.38 else 'normal')
for j,ts in enumerate([['ldl','height'],['uc','asthma','ra']]):
    ax=f.add_axes([.604,.29 if not j else .101,.352,.105 if not j else .134]);bands(ax,len(ts));ax.axvline(0,color=grey,lw=.78)
    for k,(m,col,mk) in enumerate([('stack_vs_csx',blue,'s'),('stack_vs_disco',rust,'o')]):
        temp=z[z.comparison==m].set_index('trait').loc[ts];forest(ax,temp,np.arange(len(ts))+(k-.5)*.33,col,mk,4)
    ax.set_yticks(range(len(ts)),labels=['LDL-C','Height'] if not j else ['UC','Asthma','RA'],fontsize=7.35)
    ax.set_xlim((-.004,.061) if not j else (-.006,.05));ax.set_xticks([0,.02,.04,.06] if not j else [0,.01,.02,.03,.04])
    if not j:ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:.3f}'))
    ax.tick_params(axis='x',labelsize=7.3);ax.text(.63,.25 if not j else .05,'ΔR²' if not j else 'ΔAUROC',transform=ax.transAxes,ha='right',va='top' if not j else 'bottom',color=ink,fontsize=7.2,weight='bold',bbox=dict(fc='white',ec='none',pad=.5))
note(f,.037,.079,'Weights fitted in the calibration sample',7.0,grey)
f.legend(handles=sym([blue,rust],['Versus PRS-CSx','Versus DiscoDivas'],['s','o']),loc='lower right',bbox_to_anchor=(.995,.002),ncol=2,handletextpad=.02,columnspacing=.92,fontsize=7.15)
save(f,'Figure4')
legacy=pd.read_csv(ROOT/'Source_data'/'Figure5_EUR_retention.csv').set_index('trait')
rank=pd.read_csv(ROOT/'Source_data'/'EUR_rankings.csv');lr=rank[rank.trait=='ldl'].sort_values('rank')
def tilemap(ax,v,x=0,y=0,w=1,h=1):
    if len(v)==1:
        wt,rank=v[0];ax.add_patch(Rectangle((x,y),w,h,fc=rust if rank<=10 else teal,ec='white',lw=.24))
        if w>.22 and h>.17:txt(ax,x+w/2,y+h/2,'#'+str(int(rank)),'white',7.2,'bold')
        return
    vals=v[:,0];total=vals.sum();k=int(np.argmin(abs(np.cumsum(vals)[:-1]-.5*total)))+1;left=sum(vals[:k])/total
    if w>=h:tilemap(ax,v[:k],x,y,w*left,h);tilemap(ax,v[k:],x+w*left,y,w*(1-left),h)
    else:tilemap(ax,v[:k],x,y,w,h*left);tilemap(ax,v[k:],x,y+h*left,w,h*(1-left))
f=plt.figure(figsize=(w,6.62));panel(f,.012,.961,'a','LDL-C score variance');panel(f,.51,.961,'b','Squared regional adjustments')
for j,k in enumerate(['variance_pct','correction_pct']):
    xx=.026+j*.5
    ax=plain(f,[xx,.667,.264,.235]);df=lr[lr[k]>0].sort_values(k,ascending=False);tilemap(ax,df[[k,'rank']].to_numpy())
    v=legacy.loc['ldl',['input_pct','correction_pct'][j]]
    note(f,xx+.284,.819,f'{v:.1f}%',14.4,rust,True);note(f,xx+.284,.761,'Top ten by',7.2,grey);note(f,xx+.284,.728,'input variance',7.2,grey)
note(f,.026,.631,'Each tile is a block. Orange marks the same ten blocks in both maps. Numbers indicate input ranks.',7.15,grey)
rule(f,.604);panel(f,.012,.564,'c','Different roles of neighbouring blocks on chromosome 19')
ax=plain(f,[.037,.386,.912,.14])
sub=lr[lr.block_id.isin(['chr19:43452809-44538508','chr19:44538777-44935569','chr19:44935569-46005096'])].sort_values('block_id')
for j,(_,row) in enumerate(sub.iterrows()):
    x=.256+j*.248;lab=['Left flank','Leading LDL-C block','Right flank'][j]
    txt(ax,x+.11,.932,lab,ink,7.45,'bold')
    for i,(v,k) in enumerate([(row['rank'],'Variance rank'),(row.correction_rank,'Adjustment rank')]):
        y=.60-i*.423
        if j==0:txt(ax,.22,y,k,grey,7.65,'normal','right')
        ax.add_patch(Rectangle((x,y-.171),.221,.342,fc=tint([rust,teal][i],.93 if v<=2 else .105),lw=0))
        txt(ax,x+.11,y,str(int(v)),'white' if v<=2 else ink,8.7,'bold')
rule(f,.352);panel(f,.012,.308,'d','Gain retained with the full genome-wide score')
for i,t in enumerate(['ldl','height','t2dm']):
    x=.041+i*.327
    ax=plain(f,[x,.072,.175,.171],(-1.08,1.08),(-1.08,1.08));ax.set_aspect('equal')
    for radius,c,k in [(1.0,teal,'rest_pct'),(.704,rust,'top10_only_pct')]:
        value=legacy.loc[t,k]
        ax.add_patch(Wedge((0,0),radius,0,360,width=.214,color='#E5EBEF',lw=0))
        ax.add_patch(Wedge((0,0),radius,90-3.6*value,90,width=.214,color=c,lw=0))
    txt(ax,0,0,['LDL-C','Height','T2D'][i],ink,7.8,'bold')
    note(f,x+.177,.188,f"{legacy.loc[t,'rest_pct']:.1f}%",10.8,teal,True);note(f,x+.177,.129,f"{legacy.loc[t,'top10_only_pct']:.1f}%",10.8,rust,True)
f.legend(handles=[Rectangle((0,0),1,1,color=c,label=l) for c,l in [(teal,'Outside the top ten only'),(rust,'Top ten only')]],loc='lower center',bbox_to_anchor=(.5,.002),ncol=2,fontsize=7.75)
save(f,'Figure5')
# Disease predictions, complementary metrics
f=plt.figure(figsize=(w,5.96));panel(f,.012,.956,'a','Average precision relative to case prevalence');panel(f,.012,.468,'b','Change in average precision');panel(f,.567,.468,'c','Change in Brier score')
ax=f.add_axes([.112,.593,.822,.293]);ax.set(xscale='log',yscale='log',xlim=(.00185,.043),ylim=(.002,.139))
xx=np.geomspace(.002,.042,170)
for m in [1,2,4]:
    ax.plot(xx,m*xx,c='#C4CFD4',ls='--',lw=.9);ax.text(.00218,m*.00218*1.13,f'{m}×',c=grey,fontsize=7.3)
for j,t in enumerate(b):
    r=d.loc[t];x=r.cases/r.n;lo=r.AP_base;hi=r.AP_added
    ax.plot([x,x],[lo,hi],c=color[t],lw=1.6)
    ax.scatter(x,lo,s=32,ec=color[t],fc='white',lw=1);ax.scatter(x,hi,s=21,c=color[t],zorder=4)
    point=[(1.1,.85),(1.11,1.08),(.88,1.15),(1.11,1.12)][j]
    ax.text(x*point[0],hi*point[1],name[t],c=color[t],ha='right' if j==2 else 'left',fontsize=7.65)
ax.set_xticks([.0025,.005,.01,.02,.04],labels=['0.25%','0.5%','1%','2%','4%']);ax.set_yticks([.0025,.005,.01,.02,.04,.08],labels=['0.25%','0.5%','1%','2%','4%','8%']);ax.minorticks_off();ax.set(xlabel='Test case fraction',ylabel='Average precision')
rule(f,.511)
for j,k in enumerate(['AP','Brier']):
    ax=f.add_axes([.206+.39*j,.153,.35,.232]);bands(ax,4);dd=d.loc[b].copy()
    dd[[k+'_'+field for field in ['difference','ci_low','ci_high']]]*=1000 if not j else 1e6
    forest(ax,dd,np.arange(4),teal if not j else blue,field=k+'_')
    ax.axvline(0,color=grey,lw=.75);ax.set_xlabel('Change × 1,000' if not j else 'Change × 1,000,000')
    ax.set_yticklabels(names[:4] if not j else ['']*4);ax.set_xlim((-.8,17) if not j else (-280,15))
note(f,.105,.031,'○  Global     ●  Regional         Higher average precision and lower Brier scores favour regional fitting.',7.35,grey)
save(f,'FigureS1')
ff=read('FigureS2')
f=plt.figure(figsize=(w,6.33));panel(f,.012,.957,'a','Mean height error in the African reference group');panel(f,.012,.661,'b','Components of the change in predictive R²')
ax=f.add_axes([.126,.815,.797,.071]);rr=ff.query("trait=='height' and group=='AFR'").iloc[0];ax.set(xlim=(-4.04,.42),ylim=(0,1))
ax.spines['left'].set_visible(False);ax.set_yticks([]);ax.set_xticks([-4,-3,-2,-1,0])
ax.axvline(0,c=grey,lw=.8,ls='--');ax.set_xlabel('Mean predicted minus observed height (cm)')
lo,hi=rr.meanshift_base,rr.meanshift_added
arr(ax,lo+.04,.46,hi-.04,.46,teal);ax.scatter(lo,.46,ec=blue,fc='white',lw=1.2,s=35);ax.scatter(hi,.46,c=teal,s=35)
txt(ax,lo,1.01,f'Global   {lo:.2f} cm',blue,7.9,'bold');txt(ax,hi-.20,1.01,f'Regional   {hi:.2f} cm',teal,7.9,'bold')
rule(f,.716)
for i,t in enumerate(q):
    ax=plain(f,[.102+.294*i,.171,.28,.367]);dy=ff[ff.trait==t]
    txt(ax,.5,1.229,name[t],ink,8.2,'bold')
    for j,col in enumerate(['Δr²','Mean','Scale','ΔR²']):txt(ax,(j+.5)/4,1.082,col,grey,7.1,'bold')
    for g,(_,row) in enumerate(dy.iterrows()):
        y=.9-g*.20
        if i==0:txt(ax,-.052,y,'Pooled' if g==0 else row.group,ink,7.25,'normal','right')
        for j,key in enumerate(['correlation_change','mean_reduction','scale_reduction','difference']):
            v=row[key];x=(j+.5)/4;h=(abs(v)/.20)**.54
            ax.add_patch(Rectangle((x-.119,y-.094),.238,.188,fc=tint((teal if v>=0 else rust),.05+.94*h),lw=0))
            txt(ax,x,y,('0.000' if abs(v)<.0005 else f'{v:.3f}').replace('-','−'),'white' if h>.59 else ink,6.65,'bold' if j==3 else 'normal')
note(f,.109,.093,'Δr²  Change in squared correlation      Mean and scale  Reductions in error penalties',7.35,grey)
note(f,.109,.045,'ΔR²  Total change in predictive R²       Teal  Positive contribution      Orange  Negative contribution',7.35,grey)
save(f,'FigureS2')
# Overview
f=plt.figure(figsize=(8.55,5.67));note(f,.032,.922,'BRiCS',20,teal,True);note(f,.185,.92,'Block-reweighted continuous shrinkage',15,ink,True)
note(f,.034,.839,'A common genomic profile for pooled prediction without assigning target ancestry labels',10.25,grey)
circ(f.add_axes([.009,.119,.448,.671]),bq)
note(f,.052,.091,'Seven trait profiles across 22 autosomes',8.5,grey,True)
note(f,.506,.728,'Ulcerative colitis',10.3,ink,True)
note(f,.506,.633,f"{d.loc['uc'].base_value:.3f}   →   {d.loc['uc'].added_value:.3f}",17.5,teal,True)
note(f,.506,.551,'AUROC with the same PRS-CSx weights',8.9,grey)
f.add_artist(Line2D([.501,.959],[.489,.489],transform=f.transFigure,c=line,lw=.7))
note(f,.506,.41,'LDL cholesterol',10.3,ink,True)
note(f,.506,.315,f"{legacy.loc['ldl'].rest_pct:.0f}% of the gain retained",15,rust,True)
note(f,.506,.232,'Only blocks outside the top ten were adjusted.',8.7,grey)
note(f,.506,.176,'The complete global score was retained.',8.7,grey)
note(f,.506,.084,'Separate PRS-CS refits in the same UK Biobank cohort',7.9,grey)
save(f,'BRiCS_GraphicalAbstract')
