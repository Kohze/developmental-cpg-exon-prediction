"""Audit whether a common junction-usage threshold reproduces three transcript exchange dates."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
DATES={'hindbrain':'E12.5','midbrain':'E13.5','forebrain':'E14.5'}
STAGES=[f'E{d}.5' for d in range(10,17)]
EVENT='ENSMUSG00000031708.16:83573323-83573410-83573455-83573870'

def run(root):
    data=pd.read_table(root/'trajectory_opposed_locus_counts.tsv.gz')
    data=data[data.event.eq(EVENT)&data.tissue.isin(DATES)&data.stage.isin(STAGES)].copy()
    assert not data.duplicated(['study','specimen']).any()
    assert data[['left_total','right_total']].min().min()>=20
    for side in ['left','right']:
        data[side]=100*data[side+'_inc']/data[side+'_total']
    data['mean']=(data.left+data.right)/2
    data['pooled']=100*(data.left_inc+data.right_inc)/(data.left_total+data.right_total)
    long=data.melt(id_vars=['study','tissue','stage','specimen'],value_vars=['left','right','mean','pooled'],var_name='measure',value_name='inclusion')
    rows=[]
    for (study,tissue,measure),g in long.groupby(['study','tissue','measure']):
        v=g.groupby('stage').inclusion.mean().reindex(STAGES)
        assert v.notna().all()
        i=STAGES.index(DATES[tissue])
        rows.append(dict(study=study,tissue=tissue,measure=measure,target=STAGES[i],first_below_50=v.index[v<50][0],lower_open=v.iloc[i],upper_closed=v.iloc[:i].min(),change=v.iloc[i]-v.iloc[i-1]))
    intervals=pd.DataFrame(rows)
    bounds=intervals.groupby(['study','measure']).agg(lower_open=('lower_open','max'),upper_closed=('upper_closed','min')).reset_index()
    bounds['feasible']=bounds.lower_open<bounds.upper_closed
    intervals.to_csv(root/'trajectory_tecr_junction_dates.tsv',sep='\t',index=False)
    bounds.to_csv(root/'trajectory_tecr_junction_thresholds.tsv',sep='\t',index=False)
    fig=plt.figure(figsize=(7.1,5.25),layout='constrained')
    axes=fig.subplot_mosaic([['a','b'],['c','d']])
    colors=['#267580','#72608c','#ab562f']
    for j,(study,label) in enumerate([('ENCODE','ENCODE'),('external canonical','GSE100685')]):
        a,b=axes['ab'[j]],axes['cd'[j]]
        for (tissue,target),color in zip(DATES.items(),colors):
            s=long[(long.study==study)&(long.tissue==tissue)&(long.measure=='mean')]
            v=s.groupby('stage').inclusion.mean().reindex(STAGES)
            a.scatter(s.stage.map(STAGES.index),s.inclusion,color=color,s=8,alpha=.5,lw=0)
            a.plot(range(7),v,color=color,label=tissue.capitalize(),lw=1)
            i=STAGES.index(target)
            a.plot([i-1,i],v.iloc[i-1:i+1],color=color,lw=3)
        a.axhline(50,color='.5',lw=.8,ls=':')
        a.set(xticks=range(7),xticklabels=STAGES,ylim=(0,95));a.tick_params(axis='x',rotation=35)
        if j==0:a.set_ylabel('Mean junction inclusion (%)');a.legend(frameon=False,fontsize=6)
        a.set_title('ab'[j]+'   '+label,loc='left',size=9,weight='bold')
        for i,measure in enumerate(['left','right','mean','pooled']):
            g=intervals[(intervals.study==study)&(intervals.measure==measure)].set_index('tissue')
            for k,(tissue,color) in enumerate(zip(DATES,colors)):
                row=g.loc[tissue];y=i+(k-1)*.19
                if row.lower_open<row.upper_closed:
                    b.plot([row.lower_open,row.upper_closed],[y,y],color=color,lw=2.2,solid_capstyle='butt')
                else:b.plot(row.lower_open,y,'x',color=color,ms=4)
        b.set(yticks=range(4),yticklabels=['Left','Right','Mean','Pooled'],xlim=(16,74),ylim=(3.45,-.45),xlabel='Eligible inclusion threshold (%)')
        b.set_title('cd'[j]+'   Thresholds giving the exchange date',loc='left',size=8,weight='bold')
    for ax in axes.values():
        ax.tick_params(labelsize=7);ax.spines[['right','top']].set_visible(False)
    for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_tecr_junction_date_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
    fig,axgrid=plt.subplots(3,2,figsize=(7.1,7.35),layout='constrained')
    first,second,rna,dna,comparison,specimens=axgrid.flat
    all_pairs=pd.read_table(root/'trajectory_exchange_junction_transfer.tsv')
    for ax,n,title in [(first,1,'a   One or more specimens per stage'),(second,2,'b   Two or more specimens per stage')]:
        for i,measure in enumerate(['left','right','mean']):
            g=all_pairs[(all_pairs.minrep==n)&(all_pairs.measure==measure)]
            both=g[g.encode_covered & g.external_covered]
            fit=both[both.encode_feasible==True]
            tally=[len(both),len(fit),int((fit.transfers==True).sum())]
            ax.plot(range(3),tally,color=['#80699a','#99652f','#286b7c'][i],marker=['^','s','o'][i],ms=4,lw=1,ls=['--',':','-'][i],label=measure.capitalize())
        ax.set(xticks=range(3),xticklabels=['Covered','ENCODE fit','Transferred'],ylabel='Tissue pairs',ylim=(-1,22))
        ax.set_title(title,loc='left',size=8,weight='bold')
        if n==1:ax.legend(fontsize=6,frameon=False)
    passed=all_pairs[(all_pairs.minrep==1)&(all_pairs.measure=='mean')&(all_pairs.transfers==True)]
    event,=passed.event.unique()
    cutoff,=passed.signed_frozen_threshold.unique()
    assert passed.gene.eq('Tmem184b').all()
    counts=pd.read_table(root/'trajectory_exchange_junction_specimens.tsv.gz')
    counts=counts[counts.event.eq(event)&counts.stage.isin(STAGES)].copy()
    counts['usage']=50*(counts.left_inc/(counts.skipping+counts.left_inc)+counts.right_inc/(counts.skipping+counts.right_inc))
    counts=counts[(counts.skipping+counts.left_inc>=20)&(counts.skipping+counts.right_inc>=20)]
    earlyfile=root/'daily_frozen_cpg_specimens.tsv.gz'
    if not earlyfile.exists():earlyfile=root.parent/'all_switches_dec01'/earlyfile.name
    early=pd.read_table(earlyfile)
    early['stage']='E'+early.age.astype(str)
    later=pd.read_table(root/'later_methylation.tsv.gz')
    later['stage']=later.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True)
    nominated=pd.read_table(root/'trajectory_exchange_matched_timing.tsv').query("gene=='Tmem184b' and t1=='midbrain' and t2=='forebrain'").iloc[0]
    assert int(nominated.signs)==-1 and nominated.discovery=='hindbrain'
    profile=pd.concat([early,later])
    profile=profile[profile.fid.eq(nominated.fid)&profile.tissue.isin(DATES)&profile.stage.isin(STAGES)].copy()
    profile['protection']=100-profile['mean']
    assert len(profile)==42 and profile.biosample.is_unique
    records=[]
    for tissue,color in zip(DATES,colors):
        target='E14.5' if tissue=='forebrain' else 'E13.5'
        i=STAGES.index(target)
        for series,style in [('ENCODE','-'),('GSE100685','--')]:
            g=counts[counts.series.eq(series)&counts.tissue.eq(tissue)]
            y=g.groupby('stage').usage.mean().reindex(STAGES)
            rna.plot(range(7),y,color=color,ls=style,lw=1)
            y0=g[g.stage<target].usage.max();y1=g[g.stage==target].usage.min()
            records.append(dict(series=series,tissue=tissue,cutoff=cutoff,prior_specimen_max=y0,target_specimen_min=y1,every_specimen=y0<=cutoff<y1))
        g=profile[profile.tissue==tissue]
        mean=g.groupby('stage').protection.mean().reindex(STAGES)
        dna.scatter(g.stage.map(STAGES.index),g.protection,s=6,color=color,alpha=.55)
        dna.plot(range(7),mean,color=color,lw=1,label=tissue.capitalize())
        dna.plot([i-1,i],mean.iloc[i-1:i+1],color=color,lw=3)
    pd.DataFrame(records).to_csv(root/'trajectory_exchange_tmem184b_threshold_specimens.tsv',sep='\t',index=False)
    rna.axhline(cutoff,color='.45',lw=.8,ls=':')
    from matplotlib.lines import Line2D
    rna.legend(handles=[Line2D([],[],color='.4',ls=st,label=n) for n,st in [('ENCODE','-'),('GSE100685','--')]],fontsize=6,frameon=False)
    rna.set_title('c   Tmem184b cassette inclusion',loc='left',size=8,weight='bold')
    dna.set_title('d   Downstream CpG protection',loc='left',size=8,weight='bold')
    dna.legend(fontsize=6,frameon=False)
    for ax,ylabel in [(rna,'Mean junction inclusion (%)'),(dna,'Protected calls (%)')]:
        ax.set(xticks=range(7),xticklabels=STAGES,ylabel=ylabel,ylim=(0,100))
        ax.tick_params(axis='x',rotation=35)
    later_pairs=pd.read_table(root/'trajectory_exchange_junction_transfer_from_E11.5.tsv')
    robust=pd.read_table(root/'trajectory_exchange_junction_specimen_bounds.tsv')
    both=later_pairs[(later_pairs.minrep==2)&later_pairs.encode_covered&later_pairs.external_covered]
    for i,measure in enumerate(['left','right','mean']):
        subset=both[both.measure==measure]
        indiv=robust[(robust.measure==measure)&(robust.start==1)]
        for j,(g,col,label) in enumerate([(subset,'#267580','Stage means'),(indiv,'#ab562f','Every specimen')]):
            success=(g.transfers==True).sum()
            fitted=g.transfers.notna().sum()
            y=i+.18*(2*j-1)
            comparison.plot([0,success],[y,y],color=col,lw=2)
            comparison.scatter(success,y,color=col,s=15,label=label if i==0 else None)
            comparison.text(success+.17,y,f'{success}/{fitted}',va='center',fontsize=6)
    comparison.set(yticks=range(3),yticklabels=['Left','Right','Mean'],ylim=(2.65,-.7),xlim=(0,5.5),xticks=range(5),xlabel='Comparisons transferring')
    comparison.legend(fontsize=6,frameon=False,loc='lower right')
    comparison.set_title('e   Replicated series from E11.5',loc='left',size=8,weight='bold')
    g=robust[(robust.start==1)&(robust.gene=='Tmem184b')&(robust.measure=='mean')]
    for j,row in enumerate(g.itertuples()):
        for offset,lo,hi,col in [(-.13,row.train_lo,row.train_hi,'#267580'),(.13,row.test_lo,row.test_hi,'#ab562f')]:
            specimens.plot([lo,hi],[j+offset,j+offset],lw=3,color=col)
        specimens.plot(row.frozen,j,'D',color='.2',ms=4)
    specimens.set(yticks=range(len(g)),yticklabels=[t.capitalize()+' / FB' for t in g.t1],xlabel='Inclusion threshold (%)',ylim=(len(g)-.5,-.5))
    specimens.set_title('f   Tmem184b specimen thresholds',loc='left',size=8,weight='bold')
    for ax in axgrid.flat:
        ax.tick_params(labelsize=7);ax.spines[['right','top']].set_visible(False)
    for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_exchange_junction_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
    print(bounds.round(3).to_string(index=False))
if __name__=='__main__':run(ROOT)
