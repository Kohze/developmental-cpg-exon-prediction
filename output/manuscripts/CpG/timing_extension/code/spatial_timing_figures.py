"""Draw shared-brain and perinatal-liver figures from the deposited measurements."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

DIR=Path(__file__).resolve().parents[1]
S=DIR/'source_data'
BLUE,ORANGE,TEAL='#246b83','#b65b2d','#31806d'
BRAIN_CAPTION='Regional transfer of exon changes. a, association with the mean across three brain regions and with deviations from that mean. b, mean local or matched distant CpG estimate in the two donor regions versus RNA change in the third. Counts in parentheses are genes. The prior-calibration subset uses intervals beginning strictly after discovery calibration ended. Points give gene-balanced cosines and lines give pointwise 95% gene-bootstrap intervals conditional on the selected panel.'
LIVER_CAPTION='Perinatal inclusion of the Herc4 cassette. a, whole liver. Filled points are stage means and open circles are specimens. The open E18.5 observation failed the 20-read depth rule and is excluded from the line. GSE132034 contributed one library per age. b, three SRP043589 specimens per age. c, DLK-positive hepatic populations, two libraries per age. Open symbols fail the depth rule. d, weakest of four prenatal-to-newborn falls and two day-1-to-day-3 recoveries among 34 fully covered cassettes. The three labelled cassettes exceed five percentage points on all six anchor-averaged changes. Triangles give the weakest change measured at either individual anchor for these three. Ages in a are categorical. Lines join measured stage means.'
def read(name):return pd.read_table(S/(name+'.tsv'))
def title(ax,s):ax.set_title(s,loc='left',fontweight='bold',fontsize=8,pad=8)
def save(fig,name):
    for ext in ['pdf','svg']:fig.savefig(DIR/f'{name}.{ext}',bbox_inches='tight',pad_inches=.05)
    plt.close(fig)
def forest(ax,df,names,filters):
    for i,(label,col,marker,rows) in enumerate(filters):
        v=df.loc[rows].set_index(names[0]).loc[names[1]]
        y=np.arange(len(v))+(i-.5)*.24
        ax.errorbar(v[names[2]],y,xerr=[v[names[2]]-v.low,v.high-v[names[2]]],fmt=marker,color=col,ms=4,capsize=2,lw=1.1,label=label)
    ax.axvline(0,color='#899394',ls=':',lw=.7)
    ax.set(yticks=np.arange(len(names[1])),yticklabels=names[3],xlabel='Alignment with RNA (cosine)',xlim=(-.4,.85))
    ax.invert_yaxis()
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.28),ncol=2,fontsize=6.4,frameon=False)
def brain():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.2,2.4),layout='constrained')
    v=read('regional_geometry').query('version=="raw" and regions=="forebrain / hindbrain / midbrain"')
    title(a,'a   Shared and regional changes')
    forest(a,v,('source',['rna','local','distant'],'estimate',['ENCODE RNA','Local CpG','Distant CpG']),
           [('Brain mean',BLUE,'o',v.metric=='common'),('Regional deviation',ORANGE,'s',v.metric=='regional')])
    v=read('brain_transfer_tests');title(b,'b   Two donor regions to a third')
    forest(b,v,('subset',['all','separate endpoints and discovery tissue','prior calibration in other tissue'],'cosine',['All (24)','Disjoint dates (20)','Prior calibration (15)']),
           [('Local CpG',BLUE,'o',v.comparison=='local'),('Distant CpG',ORANGE,'s',v.comparison=='distant')])
    save(fig,'spatial_transfer')
def liver():
    fig,axes=plt.subplots(2,2,figsize=(7.2,4.7),layout='constrained')
    a,b,c,d=axes.ravel();allv=read('herc4_liver_holdout')
    h=read('turn_specimens').query('gene=="Herc4"')
    stages=['E15.5','E16.5','E17.5','E18.5','P0','D1']
    title(a,'a   Whole liver');title(b,'b   Birth and recovery');title(c,'c   Sorted hepatic cells')
    for i,(name,col,m) in enumerate([('ENCODE',BLUE,'o'),('GSE100685',TEAL,'s'),('GSE132034',ORANGE,'^')]):
        if i<2:v=h[h.series==name].copy()
        else:
            v=allv[allv.study=='SRP200024'].copy();v['stage']=v.sample_title.str.extract(r'development-(.+)\.fq')
        v=v[v.stage.isin(stages)].copy()
        v['x']=v.stage.map({s:i for i,s in enumerate(stages)}).astype(float)+(i-1)*.07
        ok=v.both_depth20 if i==2 else np.ones(len(v),bool)
        avg=v[ok].groupby('x').mean_usage.mean()
        a.plot(avg.index,avg,marker=m,ms=3.5,color=col,lw=1,label=name)
        a.scatter(v.x,v.mean_usage,s=9,fc='none',ec=col,lw=.6)
    a.set(xticks=range(6),xticklabels=stages,ylabel='Exon inclusion (%)');a.tick_params(axis='x',labelrotation=45)
    a.legend(frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(.55,-.26),ncol=2)
    v=allv[allv.study=='SRP043589'].copy()
    v['day']=v.sample_title.str.split().str[1].astype(int);v=v[v.day.isin([-2,0,1,3])]
    for day,sub in v.groupby('day'):
        b.scatter(day+np.linspace(-.11,.11,len(sub)),sub.mean_usage,fc='white',ec=BLUE,s=13,zorder=3,lw=.7)
    avg=v.groupby('day').mean_usage.mean();b.plot(avg.index,avg,color=BLUE,marker='_',ms=8,lw=1)
    b.set(xticks=[-2,0,1,3],xlabel='Days from birth')
    v=read('herc4_sorted_runs');v=v[v.sample_title.str.contains('#',regex=False)].copy()
    v['age']=v.sample_title.str.extract(r'E([\d.]+)')[0].astype(float)
    for n,grp in v[v.age>=14.5].groupby('age'):
        for i,r in enumerate(grp.itertuples()):
            c.scatter(n+(i-.5)*.16,r.mean_pct,marker='o',fc=TEAL if r.both20 else 'white',ec=TEAL,s=19,lw=.8)
    c.set(xticks=[14.5,15.5,16.5,17.5,18.5],xlabel='Embryonic day');c.tick_params(axis='x',labelrotation=45)
    for ax in (a,b,c):ax.set(ylim=(-1.5,22),yticks=[0,5,10,15,20])
    c.set_ylabel('Exon inclusion (%)')
    title(d,'d   Specificity across eligible cassettes')
    scores=read('perinatal_panel_scores').dropna(subset='weakest_leg').sort_values('weakest_leg',ascending=False).reset_index(drop=True)
    d.axhline(5,color='#848b8c',ls=':',lw=.8)
    d.scatter(scores.index+1,scores.weakest_leg,s=11,color='#7498a1')
    for i,r in scores[scores.weakest_leg>=5].iterrows():
        x=i+1
        d.plot([x,x],[r.weakest_anchor_leg,r.weakest_leg],color=ORANGE,lw=.7)
        d.plot(x,r.weakest_anchor_leg,'^',color=ORANGE,ms=3)
        d.annotate(r.gene,(x,r.weakest_leg),xytext=([8,15,28][i],[4,1,-7][i]),textcoords='offset points',fontsize=6.5)
    d.set(xlabel='Cassette rank',ylabel='Weakest change (points)',xticks=[1,10,20,30],ylim=(min(scores.weakest_leg)-2,max(scores.weakest_leg)+5))
    save(fig,'herc4_lineage')
if __name__=='__main__':
    plt.rcParams.update({'font.size':7,'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42,
                         'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6})
    brain();liver()
