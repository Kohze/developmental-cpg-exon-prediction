"""Identify intermediate RNA excursions beyond both endpoints and score frozen predictors."""
from revision_figures import *
from trajectory_test import contrast

keys=['gene','event','fid','tissue']
cols=['observed_e','observed_x','local_pred_e','control_pred_e']
labels=['ENCODE','External RNA','Local CpG','Distant CpG']
def main():
    a=read('trajectory_predictions.tsv.gz')
    b=read('external_trajectory_predictions.tsv.gz')
    d=a.merge(b,on=keys+['step'],suffixes=('_e','_x'),validate='one_to_one')
    assert np.allclose(d.local_pred_e,d.local_pred_x) and np.allclose(d.control_pred_e,d.control_pred_x)
    rows=[]
    for group,v in d.groupby(keys):
        v=v.sort_values('step')
        if list(v.step)!=list(range(7)):continue
        pos=np.vstack([np.zeros(4),v[cols].cumsum().to_numpy()])
        # Freeze the largest intermediate overshoot in ENCODE, including its direction.
        margin=np.stack([pos[1:-1]-np.maximum(0,pos[-1]),np.minimum(0,pos[-1])-pos[1:-1]])
        sign,stage=np.unravel_index(margin[:,:,0].argmax(),(2,6))
        rows.append(dict(zip(keys,group),stage=stage+1,direction=1-2*sign,flagged=bool((v.flagged_e|v.flagged_x).any()),**dict(zip(cols,margin[sign,stage]))))
    z=pd.DataFrame(rows)
    z.to_csv(R/'trajectory_excursions_profiles.tsv',sep='\t',index=False)
    obs=z.drop_duplicates(['event','tissue'])
    out=[]
    for cut in [5,10,15]:
        q=z[z.observed_e>=cut].copy()
        if q.empty:continue
        for c in cols[1:]:
            q[c+'_err']=abs(q[c]-q.observed_x)
        q['diff']=q.local_pred_e_err-q.control_pred_e_err
        for c in ['observed_x','local_pred_e_err','control_pred_e_err','diff']:
            g=q.groupby(['gene','event','tissue'])[c].mean().groupby(['gene','event']).mean().groupby('gene').mean()
            mean,lo,hi=contrast(g)
            out.append(dict(threshold=cut,metric=c,mean=mean,lo=lo,hi=hi,genes=len(g)))
    summ=pd.DataFrame(out);summ.to_csv(R/'trajectory_excursions_summary.tsv',sep='\t',index=False)
    print('complete',len(z),len(obs),obs.gene.nunique())
    for cut in [5,10,15]:
        q=obs[obs.observed_e>=cut];print(cut,len(q),q.gene.nunique(),(q.observed_x>0).sum(),(q.observed_x>=cut).sum())
    print(summ.round(2).to_string(index=False))
    fig,grid=plt.subplots(3,2,figsize=(7.1,7.6),layout='constrained')
    ax=grid[0]
    s=ax[0];title(s,'a','Intermediate exon usage')
    s.scatter(obs.observed_e,obs.observed_x,c=obs.stage,cmap='viridis',s=17,alpha=.72,linewidths=0)
    s.axhline(0,color=GRAY,lw=.7);s.axvline(10,color=GRAY,lw=.8,ls='--')
    s.set(xlabel='ENCODE excursion (percentage points)',ylabel='External RNA excursion (pp)')
    cb=fig.colorbar(s.collections[0],ax=s,orientation='horizontal',pad=.19,aspect=40,ticks=range(1,7));cb.ax.set_xticklabels([str(i)+'.5' for i in range(11,17)]);cb.set_label('Intermediate embryonic day')
    s=ax[1];title(s,'b','Prediction of external excursion')
    for off,c,label,col in [(-.12,'local_pred_e_err','Local',TEAL),(.12,'control_pred_e_err','Distant',RUST)]:
        h=summ[summ.metric==c];s.errorbar(h.threshold+off,h['mean'],yerr=[h['mean']-h.lo,h.hi-h['mean']],fmt='o',ms=4,capsize=3,color=col,label=label)
    s.set(xticks=[5,10,15],xlabel='Minimum ENCODE excursion (pp)',ylabel='Mean absolute error (pp)');s.legend(frameon=False)
    for s,t,letter in zip(grid[1],['hindbrain','midbrain'],'cd'):
        v=d[(d.fid==185)&(d.tissue==t)].sort_values('step')
        assert len(v)==7
        title(s,letter,'Tcf12 in '+t)
        for c,label,col,style in zip(cols,labels,['#283746','#587ca0',TEAL,RUST],['-','--','-','--']):
            s.plot(range(8),np.r_[0,v[c].cumsum()],style,marker='o',ms=2.8,lw=1.35,color=col,label=label)
        s.set(xticks=range(8),xticklabels=[str(n)+'.5' for n in range(10,17)]+['P0'],xlabel='Sampled stage',ylabel='Change since E10.5 (pp)')
        s.tick_params(axis='x',labelsize=7);s.axhline(0,color=GRAY,lw=.5)
        if letter=='c':s.legend(frameon=False,fontsize=7,ncol=2)
    from trajectory_test import age,A
    early=pd.read_table(A/'daily_frozen_cpg_specimens.tsv.gz');early['stage']='E'+early.age.astype(str)
    later=read('later_methylation.tsv.gz');later['stage']=later.stage.map(age)
    dna=pd.concat([early,later]).query("fid in [185,177] and tissue in ['midbrain','hindbrain']").copy()
    dna['protected']=100-dna['mean']
    dna.to_csv(R/'trajectory_excursions_tcf12_specimens.tsv',sep='\t',index=False)
    for s,t,letter in zip(grid[2],['hindbrain','midbrain'],'ef'):
        title(s,letter,'CpG methylation in '+t)
        for fid,offset,color,label in [(185,-.09,TEAL,'Tcf12 flank'),(177,.09,RUST,'Distant')]:
            v=dna[(dna.tissue==t)&(dna.fid==fid)].copy()
            v['x']=v.stage.map(ST.index)
            assert v.groupby('stage').size().eq(2).all() and len(v)==16
            s.scatter(v.x+offset,v.protected,s=8,alpha=.5,color=color)
            m=v.groupby('x').protected.mean();s.plot(m.index+offset,m,color=color,lw=1.25,label=label)
        s.set(xticks=range(8),xticklabels=[str(n)+'.5' for n in range(10,17)]+['P0'],xlabel='Sampled stage',ylabel='Protected CpG calls (%)',ylim=(-3,103))
        s.tick_params(axis='x',labelsize=7)
        if letter=='e':s.legend(frameon=False,fontsize=7)
    save(fig,'CpG',12)
if __name__=='__main__':main()
