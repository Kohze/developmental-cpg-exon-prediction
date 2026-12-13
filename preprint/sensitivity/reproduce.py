from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from itertools import combinations,product
a=Path(__file__).resolve().parent/'inputs'
out=a.parent/'results'
out.mkdir(exist_ok=True)
def read(p):return pd.read_table(a/p)
def save(x,f):x.to_csv(out/(f+'.tsv'),sep='\t',index=False)
s=a
z=read(s/'benchmark_genes.tsv').merge(read(s/'timing_attribution_by_gene.tsv'),on='gene',validate='1:1')
assert np.allclose(z.combined-z.rna,z.total_pp)
save(z,'08_cpg');save(read(s/'benchmark_refit_intervals.tsv'),'08_refit')
print(z.total_pp.describe(),z.total_pp.abs().nlargest(5).index)
print(z.loc[z.total_pp.abs().nlargest(5).index,['gene','total_pp']])


print('balanced NUAK2 audit', ((z.total_pp.sum()-z.total_pp)/96).agg(['min','max']))

d=read('trajectory_prior_rna_rows.tsv.gz')
w=read('trajectory_prior_rna_weights.tsv').query('training=="observed_enc"')
def coef(model,key):return d.gene.map(w[w.model==model].set_index('gene')[key]).to_numpy()
r1=coef('prior only','rna_weight')*d.prior
r2=coef('prior + local','rna_weight')*d.prior
c=coef('prior + local','cpg_weight')*d.local_pred_enc
A,B,C,D=[(y-d.observed_ext).abs() for y in (r1,r2,r1+c,r2+c)]
for field,vals in [('rna_reweight_pp',.5*((B-A)+(D-C))),('local_signal_pp',.5*((C-A)+(D-B)))]:
 keys=['gene','event','pair','step']
 grouped=vals.groupby([d[col] for col in keys]).mean()
 for depth in (3,2,1):grouped=grouped.groupby(level=keys[:depth]).mean()
 np.testing.assert_allclose(grouped.loc[z.gene],z[field],atol=1e-10)
save(pd.DataFrame(dict(omitted=z.gene,remaining_mean=(z.total_pp.sum()-z.total_pp)/(len(z)-1))),'08_leverage')

from itertools import product
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
teal='#00756F';coral='#B34B21';navy='#16324A';gray='#627484';light='#DDE6EB';plum='#75478A'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.6,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.45,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':1.35,'legend.handletextpad':.45,'legend.columnspacing':1.2})
figs=out
def file(s):return read(out/(s+'.tsv'))
def start(titles,rects=None):
 global fig,axes
 fig=plt.figure(figsize=(7.1,3.16))
 rects=rects or [[.085,.2,.37,.57],[.59,.2,.37,.57]]
 axes=[fig.add_axes(r) for r in rects]
 for j,(ax,t) in enumerate(zip(axes,titles)):
    x=.012 if not j else rects[j-1][0]+rects[j-1][2]+.042
    fig.text(x,.923,chr(j+97),weight='bold',size=12,color=teal)
    fig.text(x+.031,.923,t,weight='bold',size=9.6)
    ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.5)
 return axes
def sub(ax,label,**kw):
 ax.text(0,1.103,label,size=8.1,transform=ax.transAxes,color=gray,**kw)
def end(i):
 for ext in ['pdf','svg']:fig.savefig(figs/(str(i).zfill(2)+'.'+ext))
 fig.savefig(out/(str(i)+'.png'),dpi=122);plt.close(fig)
def horiz(ax):
 ax.grid(False);ax.grid(axis='x',color=light,lw=.5);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
def dots(ax,x,y,c=teal,**kw):ax.scatter(x,y,c=c,edgecolors='white',linewidths=.55,zorder=4,**kw)
def band(ax,vals,y,col):
 ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1)
 dots(ax,vals,np.repeat(y,len(vals)),col,s=15)
a1,a2=start(['Sensitivity to individual genes','Which term changes the error?'],[[.085,.2,.34,.57],[.64,.2,.32,.57]])
v=file('08_cpg').sort_values('total_pp');sub(a1,'Mean error change with one gene omitted (points)')
score=(v.total_pp.sum()-v.total_pp)/96
a1.axhline(v.total_pp.mean(),lw=.8,color=gray,ls='--')
dots(a1,np.arange(1,98),score,teal,s=10)
a1.set(xlim=(0,100),ylim=(.034,.077),xticks=[1,25,50,75,97],yticks=[.04,.05,.06,.07],xlabel='Rank of omitted gene by error change')
a1.text(4,.071,'Tmem184b',size=8);a1.text(92,.038,'Nuak2',ha='right',size=8)
a1.text(7,.045,'All 97 genes  +0.062',color=gray)
horiz(a2);sub(a2,'Positive values indicate higher error')
a2.axvline(0,c=gray,lw=.85,ls='--')
r=file('08_refit').query('training=="ENCODE" and design=="mean" and comparison=="combined minus RNA"').iloc[0]
for j,(val,c) in enumerate([(v.rna_reweight_pp.mean(),plum),(v.local_signal_pp.mean(),teal),(r.estimate,coral)]):
 y=2-j
 a2.plot([0,val],[y,y],c=c,lw=2.2);dots(a2,val,y,c,s=33)
 a2.text(val+.018,y,f'{val:+.3f}',va='center',color=c,weight='bold')
a2.plot([r.low,r.high],[-.83,-.83],color=navy);dots(a2,r.estimate,-.83,navy,s=29,marker='D')
a2.set(xlim=(-.07,.27),xticks=[0,.1,.2],ylim=(-1.3,2.5),yticks=[2,1,0,-.83],yticklabels=['RNA weight','Local CpG','Combined','95% refit\ninterval'],xlabel='Mean error change (points)')
end(8)



