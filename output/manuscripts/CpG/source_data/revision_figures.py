"""Render the developmental trajectory and fetal annotation comparisons from observed data."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

R=Path(__file__).resolve().parent
P=R.parent.parent if R.name=='source_data' else R.parents[2]/'output/manuscripts'
ST=[f'E{x}.5' for x in range(10,17)]+['P0']
TEAL='#126f72'
RUST='#ab502a'
GRAY='#48484d'
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':8,'axes.titlesize':9,'pdf.fonttype':42,'svg.fonttype':'none','font.family':'DejaVu Sans'})
def read(file):
    return pd.read_table(R/file)
def title(ax,letter,label):
    ax.set_title(f'({letter})  {label}',loc='left',fontweight='bold',pad=8)
def save(fig,k,n):
    for ext in ['pdf','svg']:
        fig.savefig(P/k/f'figure_{n}.{ext}',bbox_inches='tight',pad_inches=.09)
    plt.close(fig)
def dlk():
    d=read('fetal_end_model_test.tsv')
    fig,axes=plt.subplots(3,2,figsize=(7,7.45),layout='constrained')
    ax,b,c,e,f,transfer_ax=axes.flat
    title(ax,'a','Annotated terminal exon')
    for y,name,left,right,col in [(1,'C',109460112,109460381,RUST),(0,'C2',109460118,109463336,TEAL)]:
        ax.plot([(left-109460000)/1000,(right-109460000)/1000],[y,y],lw=6,color=col,solid_capstyle='butt')
        ax.text((right-109460000)/1000,y+.15,f'{right:,}',ha='left' if y==1 else 'right',fontsize=7)
    ax.set(yticks=[0,1],yticklabels=['C2','C'],ylim=(-.45,1.52),xlabel='Position relative to chr12:109,460,000 (kb)')
    title(b,'b','Predicted and observed C2 usage')
    order=['M21','free_start','free_end','free_both']
    for (t,lib),g in d.groupby(['tissue','bam']):
        g=g.set_index('model')
        vals=list(g.loc[order,'predicted'])+[g.observed.iloc[0]]
        b.plot(range(5),vals,'o-',color=TEAL if t=='liver' else RUST,lw=.8,ms=3,alpha=.72)
    b.axhline(50,color='0.7',ls=':',lw=.7)
    b.set(xticks=range(5),xticklabels=['M21',"5′","3′","5′ + 3′",'Reads'],ylabel='C2 share (%)',ylim=(-3,103))
    b.legend(handles=[Line2D([],[],color=cl,label=t) for t,cl in [('Liver',TEAL),('Forebrain',RUST)]],fontsize=7,frameon=False)
    title(c,'c','Which model addition matters?')
    order=['M21','long_C','short_C2','RefSeq_added','free_both']
    for j,m in enumerate(order):
        g=d[d.model==m].sort_values('bam')
        c.scatter(g.absolute_error,j+np.linspace(-.15,.15,len(g)),s=11,c=g.tissue.map({'liver':TEAL,'forebrain':RUST}),alpha=.8)
        c.plot(g.absolute_error.mean(),j,'|',ms=12,mew=1.6,color='black')
    c.set(yticks=range(5),yticklabels=['M21','+ long C','+ short C2','+ RefSeq','Both ends free'],xlabel='Absolute error (percentage points)')
    c.invert_yaxis()
    title(e,'d','Remove all route reads from fitting')
    m=read('fetal_masked_junction_sensitivity.tsv')
    for j,model in enumerate(['M21','free_both']):
        g=m[m.model==model].groupby('bam').masked_predicted.agg(['min','max','mean'])
        for i,row in enumerate(g.itertuples()):
            x=j+(i-3.5)*.032
            e.plot([x,x],[row.min,row.max],color=GRAY,lw=1)
            e.scatter(x,row.mean,s=13,color=GRAY)
    e.set(xticks=[0,1],xticklabels=['M21','Both ends free'],xlim=(-.48,1.48),ylim=(-5,105),ylabel='Fitted C2 share (%)')
    transfer=read('fetal_transfer_specimens.tsv')
    external=transfer[transfer.protocol=='external_series']
    observed=external[external.model=='direct_mean']
    title(f,'e','Fixed prediction in external tissues')
    for j,(tissue,z) in enumerate(observed.groupby('tissue')):
        f.scatter(z.observed_pct,j+np.linspace(-.17,.17,len(z)),s=7,color=GRAY,alpha=.64)
    for model,col,ls in [('free_both',TEAL,'-'),('direct_mean',RUST,'--')]:
        f.axvline(external.loc[external.model==model,'forecast_pct'].iloc[0],color=col,ls=ls,lw=1.1)
    f.set(yticks=range(6),yticklabels=sorted(observed.tissue.unique()),xlabel='Observed or predicted C2 share (%)')
    title(transfer_ax,'f','Transfer error against direct counts')
    near=['free_both','direct_mean','short_C2']
    for protocol,col,marker,label in [('external_series',RUST,'s','External'),('opposite_tissue',TEAL,'o','Opposite tissue')]:
        err=transfer[transfer.protocol==protocol].groupby('model').error_pp.mean()
        transfer_ax.plot(err.loc[near],np.arange(3)+(.09 if protocol=='external_series' else -.09),marker,ms=4,color=col,label=label)
    transfer_ax.set(yticks=range(3),yticklabels=['Both ends free','Direct counts','+ short C2'],xlabel='Mean absolute error (pp)',xlim=(0,12),ylim=(2.65,-.5))
    transfer_ax.legend(frameon=False,loc='lower left',fontsize=6,ncol=2)
    save(fig,'Dlk1',6)
def atlas():
    fig,axs=plt.subplots(3,2,figsize=(7.1,8.35),layout='constrained',gridspec_kw={'height_ratios':[1.4,1,.95]})
    a,b,c,d,weight_ax,increment_ax=axs.flat
    n=read('trajectory_predictions.tsv.gz').groupby(['tissue','step']).size().unstack()
    cmap=LinearSegmentedColormap.from_list('coverage',['#ecf5f4','#086062']).with_extremes(bad='#efefef')
    a.imshow(n,aspect='auto',cmap=cmap)
    for i in range(len(n)):
        for j in range(7):
            v=n.iloc[i,j]
            a.text(j,i,'–' if pd.isna(v) else str(int(v)),ha='center',va='center',size=6,color='white' if v>n.max().max()*.57 else 'black')
    a.set(yticks=range(len(n)),yticklabels=n.index,xticks=range(7),xticklabels=ST[1:],xlabel='Interval ending at stage');a.tick_params(labelsize=7);a.tick_params(axis='x',rotation=40)
    title(a,'a','Eligible ENCODE predictions')
    for ax,file,groups,labels,letter,head in [
        (b,'trajectory_summary.tsv',[ST[i]+' to '+ST[i+1] for i in range(7)], [x+'–'+y.replace('E','') for x,y in zip(ST,ST[1:])],'b','Amplitude by interval'),
        (c,'daily_lags.tsv',[-1,0,1],['DNA earlier','Same interval','DNA later'],'c','One-day offset'),
        (d,'timing_summary.tsv',['all','consecutive','replicate_supported_same_direction'],['All staggered peaks','Consecutive support','Strong, same direction'],'d','Across-tissue displacement')]:
        for shift,prefix,col,marker in [(-.12,'',TEAL,'o'),(.12,'external_',RUST,'s')]:
            tab=read(prefix+file)
            if 'baseline' in tab:tab=tab[tab.baseline=='control_error']
            tab=tab.set_index('offset' if file=='daily_lags.tsv' else 'group').loc[groups]
            ax.errorbar(tab.effect,np.arange(len(tab))+shift,xerr=[tab.effect-tab.lo,tab.hi-tab.effect],fmt=marker,color=col,ms=3.5,capsize=2,lw=.9,label='External RNA' if prefix else 'ENCODE RNA')
        ax.axvline(0,color='0.45',lw=.8,ls=':')
        ax.set(yticks=range(len(groups)),yticklabels=labels,xlabel='Local − distant match rate (pp)' if ax==d else 'Local − distant absolute error (pp)')
        ax.invert_yaxis();ax.tick_params(labelsize=7)
        title(ax,letter,head)
    b.legend(fontsize=6.6,frameon=False,loc='lower center',bbox_to_anchor=(.5,-.35),ncol=2)
    from trajectory_test import gene_average
    title(weight_ax,'e','Does a weaker CpG effect transfer?')
    title(increment_ax,'f','Increment after gene holdout')
    for j,(pref,col) in enumerate([('',TEAL),('external_',RUST)]):
        rows=read(pref+'peer_clock_predictions.tsv.gz')
        w=np.linspace(0,1,11)
        curve=[]
        for scale in w:
            forecast=(rows.peer+scale*(rows.local_adjusted-rows.peer)).clip(-100,100)
            rows['difference']=(forecast-rows.observed).abs()-rows.peer_error
            curve.append(gene_average(rows,['difference']).difference.mean())
        weight_ax.plot(w,curve,color=col,ls='--' if pref else '-',lw=1.2)
        stats=read(pref+'peer_clock_summary.tsv').query("subset=='all' and model=='local_shrunk'").set_index('baseline')
        for i,k in enumerate(['peer','control_shrunk']):
            v=stats.loc[k]
            increment_ax.errorbar(v.difference,i+.1*(2*j-1),xerr=[[v.difference-v.lo],[v.hi-v.difference]],fmt='s' if pref else 'o',ms=4,color=col,capsize=2)
    weight_ax.set(xlabel='Fraction of discovery slope retained',ylabel='Change in error (pp)',xticks=[0,.5,1])
    increment_ax.axvline(0,color='.55',ls=':',lw=.8)
    increment_ax.set(yticks=[0,1],yticklabels=['vs RNA peers','vs distant CpG'],xlabel='Change in error (pp)',ylim=(1.5,-.5))
    save(fig,'CpG',6)
def cases():
    df=read('external_candidate_stages.tsv')
    rr=read('external_all_stage_counts.tsv.gz')
    rr['value']=50*(rr.left_inc/rr.left_total+rr.right_inc/rr.right_total)
    rr=rr[(rr.left_total>=20)&(rr.right_total>=20)]
    early_dir = R if R.name == 'source_data' else R.parent/'all_switches_dec01'
    early=pd.read_table(early_dir/'daily_frozen_cpg_specimens.tsv.gz')
    early['stage']='E'+early.age.astype(str)
    later=read('later_methylation.tsv.gz')
    later['stage']=later.stage.replace({'postnatal 0 days':'P0'})
    dna=pd.concat([early,later])
    dna['value']=100-dna['mean']
    source=[]
    fig,axes=plt.subplots(2,2,figsize=(7,5.1),layout='constrained',sharex=True)
    for j,(fid,held,name) in enumerate([(542,'midbrain','Elmo2 upstream triplet'),(634,'forebrain','Clta downstream triplet')]):
        for i,(col,label) in enumerate([('usage','Cassette usage (%)'),('local','Mean methylation (%)')]):
            ax=axes[i,j]
            for tissue,cl,mark in [('hindbrain',TEAL,'o'),(held,RUST,'s'),('midbrain' if held=='forebrain' else 'forebrain','#525993','^')]:
                sub=df[(df.fid==fid)&(df.tissue==tissue)].set_index('stage').reindex(ST)
                y=sub[col] if i==0 else 100-sub[col]
                ax.plot(range(8),y,marker=mark,color=cl,ms=3.6,lw=1.1,label=tissue.capitalize())
                event=sub.event.dropna().iloc[0]
                points=rr[(rr.event==event)&(rr.tissue==tissue)] if i==0 else dna[(dna.fid==fid)&(dna.tissue==tissue)]
                for n,stage in enumerate(ST):
                    id_col = 'sample_acc' if i == 0 else 'biosample'
                    specimens = points.loc[points.stage.eq(stage) & points.value.notna()].sort_values(id_col)
                    assert specimens[id_col].is_unique
                    paired_stage = pd.notna(y.iloc[n])
                    if paired_stage:
                        assert len(specimens)==2 and np.isclose(specimens.value.mean(),y.iloc[n],atol=.001)
                    if specimens.empty:
                        continue
                    offsets = np.linspace(-.07,.07,len(specimens)) if len(specimens)>1 else np.array([0.])
                    ax.scatter(n+offsets,specimens.value,facecolors='none',edgecolors=cl,s=10,linewidths=.5,alpha=.72)
                    for specimen, value in specimens[[id_col,'value']].itertuples(index=False,name=None):
                        source.append(dict(fid=fid,gene=sub.gene.dropna().iloc[0],assay='RNA' if i==0 else 'WGBS',
                                           tissue=tissue,stage=stage,specimen=specimen,value=value,
                                           included_in_paired_stage_mean=paired_stage))
            ax.axvspan(2,3,color='#e8e8e8',zorder=-1)
            ax.axvline(6.5,color='.5',lw=.8,ls=':')
            ax.set(ylim=(-2,102),xticks=range(8),xticklabels=ST,ylabel=label)
            ax.tick_params(axis='x',rotation=40,labelsize=7)
            title(ax,'abcd'[2*i+j],name)
            if i==0:ax.legend(frameon=False,fontsize=7)
    pd.DataFrame(source).to_csv(P/'CpG/figure_7_source.tsv',sep='\t',index=False)
    save(fig,'CpG',7)
if __name__=='__main__':dlk();atlas();cases()

