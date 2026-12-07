"""Molecular support and lineage-specific alternatives at the staggered Elmo2 exon."""
from revision_figures import *
def main():
    fig,ax=plt.subplots(3,2,figsize=(7.1,7.15),layout='constrained')
    d=read('trajectory_elmo2_fragment_counts.tsv').query("sites=='BC'").copy()
    colors=['#287e80','#abcdcc','#e8ac81','#aa502c']
    for i,t in enumerate(['forebrain','midbrain']):
        a=ax[0,i];title(a,'ab'[i],t.capitalize()+' B–C fragment states')
        cols=['s00','s01','s10','s11']
        h=d[d.tissue==t].copy();h[cols]=h[cols].div(h.n,axis=0)*100
        v=h.groupby('age')[cols].mean();bottom=np.zeros(len(v))
        for col,color in zip(cols,colors):
            a.bar(v.index,v[col],bottom=bottom,width=.76,color=color,label=col[1:]);bottom+=v[col].to_numpy()
        a.set(xlabel='Embryonic day',ylabel='Fragments (%)',xticks=v.index,ylim=(0,119))
        a.legend(frameon=False,ncol=4,fontsize=5.7,loc='upper center',handlelength=1,columnspacing=.8)
    c,e=ax[1];title(c,'c','Sorted E15.5 cortex');title(e,'d','SRRM4-deficient E18.5 brain')
    q=read('trajectory_elmo2_sorted_dna.tsv')
    x=read('trajectory_elmo2_sorted_rna.tsv');x['value']=x[['left_canonical','right_canonical']].mean(axis=1)
    for i,(name,grp) in enumerate([('progenitor','baseline'),('neuron','comparison')]):
        values=[q[(q.cell==name)&(q.mm10==k)].pct for k in [2165327488,2165327674]]+[x[x.group==grp].value]
        for j,(v,col) in enumerate(zip(values,[TEAL,RUST,GRAY])):
            c.scatter(j+(i-.5)*.24+np.array([-.02,.02]),v,s=18,marker=['o','s'][i],facecolors='none' if i==0 else col,edgecolors=col,lw=.8)
    c.set(xticks=range(3),xticklabels=['Site A','Site B','Exon usage'],ylabel='Protection or inclusion (%)',ylim=(-5,104))
    c.legend(handles=[Line2D([],[],marker=m,ls='',mfc=fc,mec=GRAY,label=l) for m,fc,l in [('o','none','Progenitor'),('s',GRAY,'Neuron')]],frameon=False,fontsize=6,ncol=2)
    s=read('trajectory_elmo2_srrm4_samples.tsv');s['value']=s[['left','right']].mean(axis=1)
    for i,(t,col) in enumerate([('cortex',TEAL),('hippocampus',RUST)]):
        h=s[s.tissue==t];means=[]
        for j,g in enumerate(['Control','KO']):
            y=h[h.genotype==g].value;means.append(y.mean());e.scatter(j+(i-.5)*.05+np.array([-.02,.02]),y,s=17,facecolors='none',edgecolors=col,lw=.8)
        e.plot(np.arange(2)+(i-.5)*.05,means,'o-',color=col,ms=3,label=t.capitalize())
    e.set(xticks=[0,1],xticklabels=['Control','Srrm4 mutant'],xlim=(-.28,1.28),ylim=(20,63),ylabel='Exon inclusion (%)');e.legend(frameon=False,ncol=2,fontsize=6)
    d=read('trajectory_elmo2_srrm4_predictions.tsv').query('threshold==15')
    for i,t in enumerate(['forebrain','midbrain']):
        a=ax[2,i];title(a,'ef'[i],t.capitalize()+' developmental forecasts')
        v=d[d.tissue==t].sort_values('step')
        for k,col,mark,lab in [('target',GRAY,'o','External RNA'),('local',TEAL,'s','Local CpGs'),('median',RUST,'^','Reference exons')]:
            a.plot(v.age+1,v[k],marker=mark,color=col,label=lab,lw=.9,ms=3)
        a.axhline(0,color='.65',lw=.6);a.set(xticks=v.age+1,ylim=(-11,39),xlabel='Interval ending (E day)',ylabel='Exon inclusion change (pp)')
        if i==0:a.legend(frameon=False,ncol=2,fontsize=5.8,loc='upper right')
    save(fig,'CpG',11)
if __name__=='__main__':main()
