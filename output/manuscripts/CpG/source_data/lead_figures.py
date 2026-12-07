"""Lead each paper with the primary biological comparison at its measured scale."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import matplotlib
ST=[f'E{x}.5' for x in range(10,17)]+['P0']
TEAL,RUST,GRAY='#126f72','#ab502a','#48484d'
def save(fig,folder):
    for ext in ['pdf','svg']:
        fig.savefig(folder/f'figure_1.{ext}',bbox_inches='tight',pad_inches=.09)
    plt.close(fig)
from matplotlib import rc_context

STYLE={'axes.spines.top':False,'axes.spines.right':False,'font.family':'Arial','font.size':7,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6.5,'pdf.fonttype':42,'svg.fonttype':'none'}
def title(axis,letter,text):
    axis.set_title('      '+text,loc='left',size=7,fontweight='bold',pad=8)
    axis.annotate(letter,xy=(0,1),xycoords='axes fraction',xytext=(0,8),textcoords='offset points',fontsize=8,fontweight='bold',va='baseline')


@rc_context(STYLE)
def cpg(folder):
    src=folder/'source_data'
    fig=plt.figure(figsize=(7.1,7.15),layout='constrained')
    grid=fig.add_gridspec(4,4,height_ratios=[1,.94,1.08,.82])
    b=fig.add_subplot(grid[2,:2])
    d=fig.add_subplot(grid[2,2:])
    coverage=pd.read_table(src/'trajectory_exchange_junction_specimens.tsv.gz')
    screen=pd.read_table(src/'trajectory_exchange_matched_timing.tsv')
    event,=screen[screen.gene=='Tmem184b'].event.unique()
    rna=coverage[(coverage.event==event)&(coverage.left_inc+coverage.skipping>=20)&
                 (coverage.right_inc+coverage.skipping>=20)].copy()
    rna['value']=50*(rna.left_inc/(rna.left_inc+rna.skipping)+rna.right_inc/(rna.right_inc+rna.skipping))
    calls=pd.read_table(src/'trajectory_tmem184b_tissue_dna.tsv')
    dna=calls[calls.depth>=5].rename(columns={'protection':'value'}).assign(series='CpG protection')
    cutoff,=pd.read_table(src/'trajectory_exchange_tmem184b_threshold_specimens.tsv').cutoff.unique()
    intervals=pd.read_table(src/'trajectory_tmem184b_first_crossings.tsv').query("level=='stage means'")
    rna_bounds=intervals[intervals.series.ne('WGBS') & intervals.first_examined.eq('E10.5')]
    dna_bounds=intervals[intervals.series.eq('WGBS') & intervals.immediately_preceding]
    bands=[(v.lower_exclusive.max(),v.upper_inclusive.min()) for v in [rna_bounds,dna_bounds]]
    tissues=['hindbrain','midbrain','forebrain','limb']
    precision=pd.read_table(src/'trajectory_tmem184b_date_precision_means.tsv')
    for i,tissue in enumerate(tissues):
        for row,assay in enumerate([rna,dna]):
            ax=fig.add_subplot(grid[row,i])
            crossing=4 if tissue in ['forebrain','limb'] else 3
            if tissue!='limb':ax.axhspan(*bands[row],color='#e5edf5',zorder=-1)
            ax.axvspan(crossing-1,crossing,color='#efeadb',alpha=.8,zorder=0)
            for name,col,marker,shift in [('ENCODE',RUST,'o',-.08),('GSE100685',GRAY,'^',.08),('CpG protection',TEAL,'s',0)]:
                g=assay[(assay.series==name)&(assay.tissue==tissue)&assay.stage.isin(ST[:7])].copy()
                if g.empty:continue
                g['x']=g.stage.map(ST.index)
                avg=g.groupby('x').value.mean().reindex(range(7))
                if row==0 and tissue!='limb':
                    bounds=precision[(precision.series==name)&(precision.tissue==tissue)].sort_values('age')
                    assert np.allclose(avg.to_numpy(),100*bounds.estimate.to_numpy())
                    ax.vlines(bounds.age-10.5+shift,100*bounds.lower,100*bounds.upper,
                              color=col,alpha=.65,lw=.75,zorder=1)
                ax.scatter(g.x+shift,g.value,s=7,color=col,alpha=.55,lw=0)
                ax.plot(avg.index+shift,avg,color=col,marker=marker,ms=3,lw=.95,label=name)
            if row==0:ax.axhline(cutoff,color='.5',lw=.7,ls=':')
            ax.set(ylim=(-3,103),yticks=[0,25,50,75,100],xticks=range(7),xticklabels=ST[:7] if row else [])
            ax.tick_params(axis='x',rotation=40)
            if i==0:
                title(ax,'ab'[row],tissue.capitalize() if row==0 else 'Maff-intronic CpG')
                ax.set_ylabel(['Tmem184b inclusion (%)','Protected calls (%)'][row])
                if row==0:ax.legend(frameon=False,loc='upper left',fontsize=6)
            elif row==0:ax.set_title(tissue.capitalize(),loc='left',size=7,fontweight='bold',pad=8)
            if i:ax.tick_params(labelleft=False)
    h=pd.read_table(src/'trajectory_complete_stage_contrasts.tsv')
    h=h[h.series.eq('GSE100685')]
    title(b,'c','External RNA: same 73 genes at every stage')
    provenance=pd.read_table(src/'trajectory_strain_endpoints.tsv')
    assert provenance.groupby('stage').strain.nunique().eq(1).all()
    strains=provenance.groupby('stage').strain.first().reindex(ST)
    for i,(before,after) in enumerate(zip(strains,strains.iloc[1:])):
        if before!=after:b.axvspan(i-.47,i+.47,color='#eeeadd',zorder=0)
    for key,label,color,marker,offset in [('control','Distant CpG',RUST,'s',-.12),('zero','Unchanged usage',TEAL,'o',.12)]:
        v=h[h.comparator.eq(key)].sort_values('step')
        assert len(v)==7 and v.genes.eq(73).all()
        x=v.step+offset
        b.vlines(x,v.lower,v.upper,color=color,lw=.9)
        b.scatter(x,v.effect,color=color,marker=marker,s=10,label=label,zorder=3)
    b.axhline(0,color='.45',lw=.8,ls=':')
    b.axvline(5.5,color='.6',ls=':',lw=.8)
    b.set(xticks=range(7),xticklabels=ST[1:],xlabel='Stage at end of interval',ylabel='Local minus comparator error (pp)')
    b.tick_params(axis='x',rotation=40)
    b.legend(fontsize=5.8,frameon=False,loc='best',ncol=2)
    title(d,'d','External RNA: intervals grouped by ENCODE change')
    scores=pd.read_table(folder/'source_data/trajectory_moving_intervals_summary.tsv')
    for offset,comparator,color,marker,label in [(-.18,'control_error_ext',RUST,'s','Distant CpG'),(0,'zero_error_ext',GRAY,'^','Zero change'),(.18,'rna_error',TEAL,'o','ENCODE RNA')]:
        v=scores[scores.comparator==comparator].set_index('subset').loc[['other','strong']]
        y=np.arange(2)+offset
        d.hlines(y,v.lo,v.hi,color=color,lw=1)
        d.scatter(v.difference,y,color=color,s=15,marker=marker,label=label)
    d.axvline(0,color='.55',lw=.8,ls=':')
    d.set(yticks=[0,1],yticklabels=['Other','Strong change'],ylim=(1.9,-.6),xlabel='Local minus comparator error (pp)')
    d.legend(fontsize=5.8,ncol=3,loc='lower center',frameon=False)
    bottom=grid[3,:].subgridspec(1,2,width_ratios=[1.55,1])
    e=fig.add_subplot(bottom[0])
    title(e,'e','Predicting between-tissue RNA differences')
    pairs=pd.read_table(src/'trajectory_all_tissue_difference_scores.tsv')
    pairs=pairs[(pairs.comparator=='zero_error') & (pairs.subset=='all') & (pairs.pair!='All')]
    x=np.arange(len(pairs))
    e.vlines(x,pairs.lower,pairs.upper,color=TEAL,lw=1)
    e.scatter(x,pairs.difference,color=TEAL,s=13,zorder=3)
    e.axhline(0,color='.45',lw=.8,ls=':')
    e.set(xticks=x,xticklabels=[f"{pair.split(' / ')[0]} /\n{pair.split(' / ')[1]}\n({n})" for pair,n in zip(pairs.pair,pairs.comparisons)],
          ylabel='Excess error (pp)',ylim=(-.65,7.2))
    e.tick_params(axis='x',labelsize=6.2)
    f=fig.add_subplot(bottom[1])
    title(f,'f','Matched cardiac specimens')
    heart=pd.read_table(src/'trajectory_tmem184b_heart_matched.tsv')
    rule=pd.read_table(src/'trajectory_tmem184b_paired_cutoffs.tsv').query("level=='stage means' and best_train")
    f.axvline(rule.cutoff.item(),color=TEAL,ls=':',lw=.9)
    f.axhline(cutoff,color=GRAY,ls=':',lw=.9)
    f.vlines(heart.score,heart.left_percent,heart.right_percent,color=GRAY,lw=.9)
    for side,color,marker in [('left',RUST,'o'),('right',TEAL,'_')]:
        f.scatter(heart.score,heart[side+'_percent'],s=12,marker=marker,color=color,label=side.capitalize(),zorder=3)
    f.set(xlim=(20,60),ylim=(20,65),xlabel='Two-CpG score (points)',ylabel='Exon inclusion (%)')
    f.legend(loc='lower right',frameon=True,facecolor='white',edgecolor='none',ncol=2,fontsize=5.8)
    save(fig,folder)

@rc_context(STYLE)
def dlk(folder):
    fig=plt.figure(figsize=(7.1,6.45),layout='constrained')
    grid=fig.add_gridspec(3,2,height_ratios=[1,1,.92])
    a,b,c,h=(fig.add_subplot(grid[i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)])
    methylation=fig.add_subplot(grid[2,0])
    junction=fig.add_subplot(grid[2,1])
    ann=pd.read_table(folder/'source_data/lead_dlk1_exon_chains.tsv')
    title(a,'a','Annotated and observed splice forms')
    exact=pd.read_table(folder/'source_data/fetal_liver_cls_full_chain_reads.tsv')
    exact=exact[exact.exact_transcript_and_tail & exact.platform.eq("pacBioSII-Cshl")]
    assert exact.start.nunique()==exact.end.nunique()==1
    initial,terminal=int(exact.start.iloc[0])+1,int(exact.end.iloc[0])
    tick_labels=[]
    for y,source,route in [(3,"M21","C"),(2,"M21","C2"),(.8,"Liver","C"),(-.2,"Liver","C2")]:
        row=ann[ann.form==route].iloc[0]
        ex=[tuple(map(int,v.split('-'))) for v in row.exons1.split(',')]
        if source=="Liver":
            ex[0]=(initial,ex[0][1])
            ex[-1]=(ex[-1][0],terminal)
            count=int(exact.route.eq(route).sum())
            tick_labels.append(f"Liver {route} ({count})")
        else:
            tick_labels.append(f"M21 {route}")
        col=RUST if route=="C" else TEAL
        conv=lambda x:(x-109453000)/1000
        a.hlines(y,conv(ex[0][0]),conv(ex[-1][1]),color='.45',lw=.8)
        for left,right in ex:
            a.add_patch(Rectangle((conv(left),y-.12),conv(right)-conv(left),.24,facecolor=col,linewidth=0))
    a.axvline(conv(terminal),ymin=.07,ymax=.52,lw=.7,ls=':',color=GRAY)
    a.set(yticks=[3,2,.8,-.2],yticklabels=tick_labels,ylim=(-.65,3.55),xlim=(.1,10.65),xlabel='Position relative to chr12:109,453,000 (kb)')
    title(b,'b','Fetal specimens')
    d=pd.read_table(folder/'source_data/lead_dlk1_specimens.tsv')
    b.axhline(50,color='.7',lw=.7);b.axvline(50,color='.7',lw=.7)
    b.plot([0,100],[0,100],ls=':',color='.55',lw=.8)
    low=pd.read_table(folder/'source_data/lead_dlk1_low_depth.tsv')
    b.scatter(d.rsem_C2_pct,d.C2_pct_of_C_pair,s=12,alpha=.55,color=TEAL,label='At least 20 reads')
    b.scatter(low.rsem_C2_pct,low.C2_pct_of_C_pair,s=18,marker='o',facecolors='none',edgecolors=RUST,lw=.8,label='Below 20 reads')
    b.legend(frameon=False,loc='lower right',fontsize=6)
    b.scatter(d.rsem_C2_pct.median(),d.C2_pct_of_C_pair.median(),marker='+',s=70,lw=1.5,color='black')
    b.set(xticks=[0,25,50,75,100],yticks=[0,25,50,75,100],xlim=(-3,103),ylim=(-3,103),xlabel='C2 share of M21 C + C2 TPM (%)',ylabel='C2 share of C + C2 junction reads (%)')
    title(c,'c','Annotation and junction disagreement')
    z=pd.read_table(folder/'source_data/lead_dlk1_fetal_models.tsv')
    cls=pd.read_table(folder/'source_data/fetal_liver_cls_benchmark_end_model_test.tsv')
    cls=cls[cls.model.eq("CLS C and C2")].set_index("bam")
    for off,release,col in [(-.055,'M21',RUST),(.055,'M39',TEAL)]:
        models=[release+'_'+v for v in ['native','C2_109460622','C2_109460381']]
        y=z.pivot(index='bam',columns='model',values='absolute_error')[models].copy()
        if release=="M39":
            assert set(y.index)==set(cls.index)
            y["Six CLS"]=cls.absolute_error
        xx=np.arange(y.shape[1])+off
        for row in y.to_numpy():
            c.plot(xx,row,lw=.5,alpha=.4,color=col)
        c.plot(xx,y.mean(),color=col,marker='o',ms=3,lw=1.6,label=release)
    c.set(xticks=range(4),xticklabels=['Native','Brain end','Short end','Six CLS'],ylabel='Absolute error (points)',ylim=(0,95),xlim=(-.2,3.24))
    c.legend(frameon=False,fontsize=6)
    title(h,'d','Postnatal use of the distal sequence')
    neural=pd.read_table(folder/'source_data/lead_dlk1_neural_coverage.tsv')
    stages=['P0','P3','P14','P28','P63']
    for off,t,col,label in [(-.08,'forebrain',TEAL,'Forebrain'),(.08,'hindbrain',RUST,'Hindbrain')]:
        v=neural[neural.tissue==t]
        x=v.age.map(stages.index).to_numpy()+off
        h.scatter(x,v.ratio,color=col,s=9,alpha=.45,linewidths=0)
        h.plot(np.arange(5)+off,v.groupby('age').ratio.median().reindex(stages),color=col,lw=1.2,label=label)
    h.set(xticks=range(5),xticklabels=stages,ylabel='Distal / proximal coverage',xlabel='Sampled postnatal stage')
    h.legend(frameon=False,fontsize=6)
    stages = pd.read_table(folder/'source_data/fetal_fixed_cpg_stages.tsv')
    ages = np.arange(10.5, 17)
    for axis, field, letter, panel, units in [
        (methylation, 'cpg', 'e', 'Focal CpG across fetal stages', 'Bisulfite protection (%)'),
        (junction, 'rna', 'f', 'Use of the C acceptor', 'C share of donor reads (%)')
    ]:
        title(axis, letter, panel)
        for tissue, color, marker, start in [('midbrain', TEAL, 'o', 12.5),
                                             ('hindbrain', '#58528e', 's', 15.5),
                                             ('heart', RUST, '^', 12.5)]:
            v = stages[stages.tissue == tissue].set_index('age')[field].reindex(ages)
            axis.plot(v.index, v, color=color, marker=marker, ms=3, lw=.7, label=tissue.capitalize())
            focus = v.loc[start:start+1]
            axis.plot(focus.index, focus, color=color, lw=2.4, zorder=1)
        axis.set(xticks=ages, xlabel='Embryonic day', ylabel=units)
    methylation.legend(frameon=False, fontsize=6, ncol=1)
    save(fig,folder)

@rc_context(STYLE)
def fn1(folder):
    fig=plt.figure(figsize=(7.1,6.65),layout='constrained')
    grid=fig.add_gridspec(3,2,height_ratios=[1,1,.75])
    a,b,c,d=(fig.add_subplot(grid[i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)])
    recovery=fig.add_subplot(grid[2,:])
    data=pd.read_table(folder/'source_data/lead_fn1_genotypes.tsv')
    for axis,cohort,groups,labels,letter in [(a,'EZH2 reconstitution',['WT','EzhDKO','addback'],['Wild type','Double knockout','EZH2 addback'],'a'),(b,'PRC2 subunit loss',['WT','Suz12KO','P213JAEKO'],['Wild type','Suz12 knockout','Six-subunit knockout'],'b')]:
        title(axis,letter,cohort)
        v=data[data.cohort==cohort].pivot(index=['group','sample_acc'],columns='gene',values='usage').reset_index()
        for g,label,col,mark in zip(groups,labels,[GRAY,RUST,TEAL],['o','s','^']):
            z=v[v.group==g]
            axis.scatter(z.Fn1,z.Enah,marker=mark,s=22,facecolors='none',edgecolors=col,lw=.8)
            axis.scatter(z.Fn1.mean(),z.Enah.mean(),marker=mark,s=27,color=col,label=label)
        if axis==a:
            means=v.groupby('group')[['Fn1','Enah']].mean().loc[groups].values
            for i,col in enumerate([RUST,TEAL]):
                axis.annotate('',xy=means[i+1],xytext=means[i],arrowprops=dict(arrowstyle='->',color=col,lw=.9,connectionstyle='arc3,rad=.18',shrinkA=5,shrinkB=5))
        axis.set(xlim=(50,100),ylim=(-2,41),xlabel='Fn1 EDB inclusion (%)',ylabel='Enah 11a inclusion (%)')
        axis.legend(frameon=False,fontsize=6,loc='upper right')
    title(c,'c','Distance from wild type after addback')
    genes=pd.read_table(folder/'source_data/fn1_all_cassette_profile_genes.tsv.gz').query("panel=='eligible'").pivot(index='gene',columns='contrast',values='distance_sq')
    changes=(genes['addback minus WT']-genes['EzhDKO minus WT']).sort_values()
    c.plot(np.arange(1,len(changes)+1),changes,color='.45',lw=1)
    c.axhline(0,color='.65',lw=.6,ls=':')
    for gene,col,offset in [('Enah',RUST,(24,-1)),('Fn1',TEAL,(24,9))]:
        ix=changes.index.get_loc(gene)+1
        c.scatter(ix,changes[gene],color=col,s=15,zorder=3)
        c.annotate(gene,(ix,changes[gene]),xytext=offset,textcoords='offset points',size=6,color=col,arrowprops=dict(arrowstyle='-',lw=.5,color=col))
    c.set(xlabel='Genes ordered by distance change',ylabel='Change in squared distance (pp\u00b2)')
    title(d,'d','Exon responses to regulator loss')
    depletion=pd.read_table(folder/'source_data/fn1_enah_mesc_rbfox2.tsv').groupby(['group','gene']).usage.mean().unstack()
    prc=data[data.cohort=='EZH2 reconstitution'].groupby(['group','gene']).usage.mean().unstack()
    contrasts=[(prc.loc['EzhDKO']-prc.loc['WT'],'Ezh1/Ezh2 loss',GRAY,'o')]
    for group,color,mark in [('shFox2-1',RUST,'s'),('shFox2-2',TEAL,'^')]:
        contrasts.append((depletion.loc[group]-depletion.loc[['shGFP','shLuc']].mean(),group,color,mark))
    d.axhline(0,color='.65',lw=.6,ls=':');d.axvline(0,color='.65',lw=.6,ls=':')
    for row,label,col,mark in contrasts:
        d.annotate('',xy=(row.Fn1,row.Enah),xytext=(0,0),arrowprops=dict(arrowstyle='-',lw=1,color=col))
        d.scatter(row.Fn1,row.Enah,label=label,color=col,marker=mark,s=23)
    d.set(xlabel='Fn1 EDB change (pp)',ylabel='Enah 11a change (pp)',xlim=(-85,6),ylim=(-40,28))
    d.legend(fontsize=6,frameon=False,loc='upper left')
    title(recovery,'e','Recovery of each splice boundary after EZH2 addback')
    source=pd.read_table(folder/'source_data/fn1_all_cassette_focal_recovery_fractions.tsv')
    source=source[source.estimator.eq('all partners')]
    groups=[('Fn1','left'),('Fn1','right'),('Enah','left'),('Enah','right')]
    for x,(gene,edge) in enumerate(groups):
        block=source[source.gene.eq(gene)&source.boundary.eq(edge)].sort_values('sample')
        ref=block.iloc[0]
        lo,hi=sorted((100*(v-ref.ko_mean)/(ref.wt_mean-ref.ko_mean) for v in [ref.wt_min,ref.wt_max]))
        recovery.fill_between([x-.31,x+.31],lo,hi,color='#e7e5df',zorder=0)
        for offset,(_,row),color,marker in zip([-.17,0,.17],block.iterrows(),[TEAL,RUST,'#63568b'],['o','s','^']):
            recovery.scatter(x+offset,100*row.recovery,s=22,color=color,marker=marker,
                             label=row['sample'] if x==0 else None)
    recovery.axhline(100,color='.5',lw=.8,ls=':',zorder=0)
    recovery.set(xticks=range(4),xticklabels=['Fn1 left','Fn1 right','Enah left','Enah right'],
                 ylabel='KO displacement recovered (%)',ylim=(60,118))
    recovery.legend(loc='lower left',ncol=3,fontsize=6,frameon=False)
    save(fig,folder)
if __name__=='__main__':
    folder=Path(__file__).resolve().parent.parent
    inputs=folder/'source_data'
    for filename,render in [('lead_elmo2_changes.tsv',cpg),('lead_dlk1_exon_chains.tsv',dlk),('lead_fn1_genotypes.tsv',fn1)]:
        if (inputs/filename).is_file():
            render(folder)
            break
    else:
        raise SystemExit('Run the copy of this script in the manuscript source_data directory.')
