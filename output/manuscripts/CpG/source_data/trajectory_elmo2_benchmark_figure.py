"""Plot replication of the Elmo2 shift and matched-support cohort benchmarks."""
from revision_figures import *
def main():
    fig,ax=plt.subplots(3,2,figsize=(7.1,7.15),layout='constrained')
    d=read('trajectory_elmo2_daily_deltas.tsv');sites=['165327488','165327674','165327694'];pair=','.join(sites[:2]);triplet=','.join(sites)
    for i,t in enumerate(['forebrain','midbrain']):
        a=ax[0,i];b=ax[1,i];title(a,'ab'[i],t.capitalize()+' RNA');title(b,'cd'[i],t.capitalize()+' methylation')
        for q,groups in [(a,[('ENCODE',TEAL,'o','ENCODE'),('external',RUST,'s','External RNA')]),(b,[(pair,TEAL,'o','Sites A+B'),(triplet,RUST,'s','Sites A+B+C'),('distant','#777777','^','Distant triplet')])]:
            for assay,col,marker,label in groups:
                v=d[(d.tissue==t)&(d.assay==assay)].sort_values('step')
                q.plot(v.step+11.5,v.delta,marker=marker,color=col,label=label,lw=1,ms=3)
            q.axhline(0,color='.55',lw=.6);q.axvspan(12.5+i-.12,12.5+i+.12,color='#e7dcb7',alpha=.6,zorder=0)
            q.set(xticks=np.arange(12.5,17),xlabel='Interval ending (E day)')
        a.set(ylabel='Exon inclusion change (pp)',ylim=(-14,30));b.set(ylabel='Methylation change (pp)',ylim=(-30,12))
        if i==0:a.legend(frameon=False,fontsize=6,ncol=2);b.legend(frameon=False,fontsize=6,ncol=3,loc='lower right')
    e,f=ax[2];z=read('trajectory_elmo2_peak_stability.tsv');labs=[*sites,pair,triplet,'distant','ENCODE','external']
    title(e,'e','Peak day under specimen selection')
    mat=z.pivot(index='assay',columns='tissue',values='matching_choices').loc[labs,['forebrain','midbrain']]
    recount=read('trajectory_elmo2_bam_filter_peaks.tsv').query("site=='AB'").pivot(index='rule',columns='tissue',values='hits')
    for rule in ['strict','include_ends','include_low_mapq']:
        mat.loc[rule]=recount.loc[rule,mat.columns]
    e.imshow(mat,cmap='Blues',vmin=0,vmax=64,aspect='auto')
    for j in range(len(mat)):
        for i in range(2):e.text(i,j,str(mat.iloc[j,i]),ha='center',va='center',color='white' if mat.iloc[j,i]>38 else '#303030',fontsize=6.2)
    e.set(xticks=[0,1],xticklabels=['Forebrain','Midbrain'],yticks=range(11),yticklabels=['A','B','C','A+B (BED)','A+B+C','Distant','ENCODE RNA','External RNA','A+B (BAM)','Include read ends','Include low MAPQ'])
    title(f,'f','Agreement with external RNA')
    z=read('trajectory_rna_benchmark_canonical_summary.tsv.gz').query("metric=='shape'")
    for j,(p,col,lab) in enumerate([('rna',GRAY,'ENCODE RNA'),('local',TEAL,'Local CpG'),('distant',RUST,'Distant CpG')]):
        v=z[z.source==p].set_index('group').loc[['within','between']]
        f.errorbar(np.arange(2)+(j-1)*.12,v['mean'],yerr=[v['mean']-v.lo,v.hi-v['mean']],fmt='o',ms=4,color=col,label=lab,lw=1)
    f.axhline(0,color='.5',lw=.7);f.set(xticks=[0,1],xticklabels=['Within tissue','Tissue difference'],ylabel='Trajectory correlation',xlim=(-.5,1.5),ylim=(-.20,.77));f.legend(frameon=False,ncol=2,fontsize=6)
    save(fig,'CpG',10)
if __name__=='__main__':main()
