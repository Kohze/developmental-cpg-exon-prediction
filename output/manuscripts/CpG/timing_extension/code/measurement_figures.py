"""Produce editable double-column main figures from the deposited measurements."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from measurement_analysis import NAMES,ROOT

BLUE='#176388';ORANGE='#a54b13';TEAL='#007662';INK='#263540';GREY='#687882';PALE='#d3dfe4'
plt.rcParams.update({'font.family':'Arial','font.size':6.5,'axes.titlesize':7,'axes.labelsize':6.5,
    'axes.titlelocation':'left','axes.titleweight':'bold','axes.labelcolor':INK,'text.color':INK,
    'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,'legend.frameon':False,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.5,'lines.linewidth':.75,
    'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2.3,'ytick.major.size':2.3,
    'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white','hatch.linewidth':.4})
SECTIONS={'terminal':'Separating tissue composition from splice choice','brain':'Sequence order and coding constraints',
'heart':'Which junction partners account for the response?','liver':'How much can unclassified transcripts change the result?',
'timing':'Attribution of external prediction error'}
CAPTIONS={
'terminal':'G3bp2 phasing and sample composition. a, exact splice-route and terminal-end combinations counted across 12 ENCODE files; transcript paths are schematic. b, source of reads at each end. c, inclusion conditional on end for each of eight gastrocnemius and four hippocampal files. d, symmetric decomposition of the pooled percentage-point difference. Diamonds show all files and grey marks omit one of six experiments. The omission range measures influence.',
'brain':'Dinucleotide order and coding context. a, CpGs in the Rock1 reference sequences oriented from the cassette 5′ boundary. Each tick is one CpG; rectangles show the exons to scale. b, frequencies standardized on mouse and human length and GC content; bars show 95% gene-group bootstrap intervals. c, excess over a synonymous-codon reference that preserves each mouse peptide and partial edge codons. Intervals condition on learned codon frequencies. d, paired contrasts quantify specificity to the dinucleotide ordering and to concordant developmental splicing. The coding analysis includes 570 concordant and 2,734 other mouse exons.',
'heart':'Decomposition of all-partner usage into choice between inclusion and bypass, and the share attributable to all other partners. a, analytical definition. b–d, each connected set corresponds to a genomic anchor in the indicated experiment. Circles show the all-partner change, triangles the contribution from inclusion versus bypass and crosses the remaining partner contribution. Each estimate averages the four cross-condition library comparisons (two libraries per arm); triangles and crosses sum to the circle on the percentage-point scale. At Mfn2 the left junction pools both included leaders and the right junction identifies the 83-nt form. Vertical offsets separate coincident symbols.',
'liver':'Uncertainty from transcript structure assignment at fixed estimated abundance. a, E18–P0 change envelopes over all four cross-specimen pairs. Dashed lines allow assignments to vary by specimen. Solid capped lines keep each transcript on one route across stages. Each envelope spans the smallest and largest attainable changes over the four pairs. b–d, each interval allocates every unclassified transcript to bypass or inclusion, respectively. Diamonds show the inclusion share among classified models. Blue circles and orange triangles show the two direct junction estimates. Each stage contains two independent specimens. Bounds are structural allocation limits, conditional on the supplied RSEM abundances.',
'timing':'Components of external forecast error. a, weights assigned to the CpG term by the frozen leave-gene-out fits. b, per-gene contribution of changing the RNA weight and adding the local predictor, averaged over both orders of addition. c, paired external error changes for the 97 genes, ordered from improvement to worsening. d, mean components and total with 95% paired gene-bootstrap intervals (10,000 resamples); the distant comparison uses its separately trained coefficients. Positive changes indicate higher absolute error.'}
def panel(ax,letter,title):
    ax.set_title(title,pad=6,loc='left',x=.065)
    ax.text(0,1.0,letter,transform=ax.transAxes,ha='left',va='bottom',fontsize=8,fontweight='bold',color='black',clip_on=False,
            bbox=dict(boxstyle='square,pad=0',facecolor='white',edgecolor='none'))
def canvas():
    fig,axes=plt.subplots(2,2,figsize=(183/25.4,124/25.4),layout='constrained')
    fig.get_layout_engine().set(w_pad=.055,h_pad=.07,wspace=.075,hspace=.095)
    return fig,axes.flat
def zero(ax):ax.axvline(0,color=GREY,ls=(0,(2,2)),lw=.55,zorder=0)
def icon(c,m,lab):return Line2D([],[],color=c,marker=m,ls='none',ms=3.5,label=lab)
def block(ax,x,y,w,c):ax.add_patch(Rectangle((x,y-.08),w,.16,facecolor=c,edgecolor=c,lw=.5))
def terminal(read):
    fig,(a,b,c,d)=canvas()
    panel(a,'a','Four routes on individual RNAs')
    g=read('G3bp2_by_file.tsv')
    a.set(xlim=(0,1.22),ylim=(-.37,3.8));a.axis('off')
    for i,(tag,inc,long) in enumerate([('SI',1,0),('SS',0,0),('LI',1,1),('LS',0,1)]):
        y=3-i;end=.82 if long else .65
        block(a,.05,y,.095,GREY);block(a,.48,y,end-.48,TEAL)
        if inc:
            block(a,.28,y,.08,ORANGE)
            a.plot([.145,.21,.28],[y,y+.15,y],color=INK);a.plot([.36,.42,.48],[y,y+.15,y],color=INK)
        else:a.plot([.145,.31,.48],[y,y+.23,y],color=INK)
        a.text(.87,y,f'{int(g[tag].sum()):,}',va='center',weight='bold')
    a.text(.05,3.53,'5′',ha='left');a.text(.68,3.53,'3′');a.text(.87,3.53,'Reads')
    panel(b,'b','Tissue composition of each end')
    z=g.groupby('tissue')[['SI','SS','LI','LS']].sum();vals=[z.SI+z.SS,z.LI+z.LS]
    for i,v in enumerate(vals):
        hip=100*v.hippocampus/v.sum();b.barh(i,hip,color=BLUE,height=.48);b.barh(i,100-hip,left=hip,color='#ead4b5',hatch='///',edgecolor=ORANGE,linewidth=.4,height=.48)
        b.text(hip*.5,i,f'{hip:.1f}%',ha='center',va='center',color='white',weight='bold')
        b.text(hip+(100-hip)*.5,i,f'{100-hip:.1f}%',ha='center',va='center',color=INK,fontsize=5.5)
    b.set(xlim=(0,100),ylim=(1.68,-.58),yticks=[0,1],yticklabels=['Proximal','Distal'],xlabel='Share of qualifying reads (%)')
    b.text(0,1.48,'Solid, hippocampus        Hatched, gastrocnemius',fontsize=6)
    panel(c,'c','Splice choice within each file')
    for r in g.itertuples():
        hip=r.tissue=='hippocampus';c.plot([0,1],[r.proximal_pct,r.distal_pct],marker='o' if hip else '^',linestyle='-' if hip else '--',ms=3,c=BLUE if hip else ORANGE,alpha=.87)
    c.set(xlim=(-.28,1.28),xticks=[0,1],xticklabels=['Proximal','Distal'],ylabel='Cassette inclusion (%)',ylim=(0,104))
    c.legend(handles=[icon(BLUE,'o','Hippocampus'),icon(ORANGE,'^','Gastrocnemius')],loc='center',ncol=2)
    panel(d,'d','Contribution to pooled end difference')
    s=read('g3bp2_weight_decomposition.tsv')
    names=['pooled_pp','between_tissues_pp','within_tissue_file_mix_pp','within_file_usage_pp']
    for i,k in enumerate(names):
        v=s[k].iloc[1:];d.hlines(i,v.min(),v.max(),color=GREY,lw=.8);d.scatter(v,i+np.linspace(-.11,.11,len(v)),c=GREY,s=5)
        d.plot(s[k][0],i,'D',c=BLUE,ms=4)
    d.set(yticks=range(4),yticklabels=['Pooled difference','Tissue mix','File mix within tissue','Within-file usage'],xlabel='Distal minus proximal (percentage points)',ylim=(3.6,-.6));zero(d)
    return fig
def brain(read):
    fig,(a,b,c,d)=canvas()
    panel(a,'a','Rock1 sequence around the cassette')
    x=read('rock1_context_positions.tsv')
    for j,(sp,col) in enumerate([('mouse',BLUE),('human',ORANGE)]):
        z=x[x.species==sp];a.hlines(j,-1500,1500,color=GREY,lw=.5);a.vlines(z.CG_offset_from_exon_5prime,j-.12,j+.12,color=col,lw=.65)
        a.add_patch(Rectangle((0,j-.19),int(z.length.iloc[0]),.38,facecolor=INK))
    a.set(yticks=[0,1],yticklabels=['Mouse','Human'],ylim=(1.65,-.65),xlim=(-1500,1500),xticks=[-1500,-750,0,750,1500],xlabel='Distance from cassette 5′ boundary (nt)')
    panel(b,'b','Exons lacking each motif in both species')
    z=read('dinucleotide_specificity.tsv').set_index('quantity')
    for j,motif in enumerate(['CG','GC']):
        for k,(gp,col,m) in enumerate([('case',BLUE,'o'),('comparator',ORANGE,'^')]):
            r=z.loc[motif+' '+gp];y=j+(k-.5)*.24
            b.hlines(y,r.low_pp,r.high_pp,color=col);b.plot(r.estimate_pp,y,m,color=col,ms=4)
    b.set(ylim=(1.80,-.5),yticks=[0,1],yticklabels=['CpG','GpC'],xlabel='Standardized frequency (%)',xlim=(0,33))
    b.legend(handles=[icon(BLUE,'o','Concordant'),icon(ORANGE,'^','Other')],loc='lower right',ncol=2)
    panel(c,'c','Mouse protein-preserving reference')
    cd=read('coding_null_summary.tsv').sort_values('case',ascending=False)
    for i,r in enumerate(cd.itertuples()):
        c.plot([r.reference_pct,r.observed_pct],[i,i],color=GREY)
        c.plot(r.reference_pct,i,'s',mfc='white',mec=TEAL,ms=4);c.plot(r.observed_pct,i,'o',color=BLUE,ms=4)
    c.set(yticks=[0,1],yticklabels=['Concordant','Other'],xlabel='CpG-free coding exons (%)',xlim=(0,33),ylim=(1.8,-.5))
    c.legend(handles=[Line2D([],[],marker='s',mfc='white',mec=TEAL,ls='none',ms=4,label='Codon reference'),icon(BLUE,'o','Observed')],loc='lower right',ncol=2)
    panel(d,'d','Specificity of the developmental contrast')
    r=read('coding_null_contrast.tsv').iloc[0]
    v=[(z.loc[k].estimate_pp,z.loc[k].low_pp,z.loc[k].high_pp) for k in ['CG difference','GC difference','difference of differences']]+[(r.excess_difference_pp,r.low_pp,r.high_pp)]
    for i,(m,lo,hi) in enumerate(v):d.hlines(i,lo,hi,color=BLUE);d.plot(m,i,'D',color=BLUE,ms=3.6)
    d.set(yticks=range(4),yticklabels=['CpG contrast','GpC contrast','CpG minus GpC','Coding excess contrast'],ylim=(3.6,-.6),xlabel='Difference (percentage points)',xlim=(-5,6));zero(d)
    return fig
def heart(read):
    fig,(a,b,c,d)=canvas();panel(a,'a','Partitioning the reads at one anchor')
    a.axis('off')
    a.text(.03,.78,'Outer-anchor reads',transform=a.transAxes,weight='bold')
    for y,lab,color in [(.57,'I   Inclusion junction',BLUE),(.39,'S   Direct bypass',ORANGE),(.21,'O   Other splice partners',GREY)]:
        a.plot([.04,.10,.15],[.69,y,y],transform=a.transAxes,color=color)
        a.text(.18,y,lab,transform=a.transAxes,va='center')
    a.text(.03,.02,'All-partner usage  =  I/(I + S)  ×  (I + S)/(I + S + O)',transform=a.transAxes,weight='bold',fontsize=6.3)
    z=read('anchor_partner_decomposition.tsv')
    for ax,letter,g,sub in [(b,'b','Svil','coding cassette'),(c,'c','Mfn2','two leader junctions'),(d,'d','Pdlim7','alternative partners')]:
        panel(ax,letter,g+'  |  '+sub)
        for i,(study,side) in enumerate([(k,s) for k in ['culture','Tet2/3','Setd2'] for s in ['L','R']]):
            r=z[(z.gene==g)&(z.study==study)&(z.anchor==side)].iloc[0]
            vals=[r.total_pp,r.route_pp,r.other_partner_component_pp]
            ax.hlines(i,min(vals),max(vals),color=PALE)
            for off,v,col,m in zip([-.12,0,.12],vals,[INK,BLUE,ORANGE],['o','^','x']):ax.plot(v,i+off,m,c=col,ms=3.1)
        ax.set(xlim=(-31,8),ylim=(5.65,-.65),yticks=range(6),yticklabels=['Culture · L','Culture · R','Fetal TET · L','Fetal TET · R','SETD2 · L','SETD2 · R'],xlabel='Perturbation minus control (pp)');zero(ax)
    a.legend(handles=[icon(INK,'o','Total'),icon(BLUE,'^','Route choice'),icon(ORANGE,'x','Other partners')],loc='upper right',bbox_to_anchor=(1,.92))
    return fig
def liver(read):
    fig,(a,b,c,d)=canvas();panel(a,'a','Sensitivity of the E18–P0 change')
    u=read('transcript_assignment_changes.tsv');gs=['Pstk','Sidt2','Tmub2']
    for i,g in enumerate(gs):
        z=u[u.gene==g]
        a.hlines(i-.13,z.lower_change_pp.min(),z.upper_change_pp.max(),color=GREY,lw=1,linestyles='--')
        endpoints=[z.shared_lower_change_pp.min(),z.shared_upper_change_pp.max()]
        a.plot(endpoints,[i+.13]*2,color=TEAL,lw=1.2,marker='|',ms=4)
    a.set(yticks=range(3),yticklabels=gs,ylim=(2.65,-.65),xlabel='Change in inclusion (percentage points)');zero(a)
    a.legend(handles=[Line2D([],[],c=GREY,ls='--',label='Free by specimen'),Line2D([],[],c=TEAL,label='Fixed by transcript')],loc='upper center',bbox_to_anchor=(.5,-.21),ncol=2)
    z=read('transcript_assignment_bounds.tsv')
    for ax,letter,g in zip([b,c,d],'bcd',gs):
        panel(ax,letter,g+'  |  Six liver specimens')
        x=z[z.gene==g].sort_values(['stage','biosample'])
        for j,r in enumerate(x.itertuples()):
            ax.vlines(j,r.lower_pct,r.upper_pct,color=INK,lw=1)
            ax.hlines([r.lower_pct,r.upper_pct],j-.07,j+.07,color=INK,lw=.6)
            ax.plot(j,r.model_inclusion_pct,'D',ms=3.6,c=TEAL)
            ax.plot(j-.13,r.left,'o',ms=3,c=BLUE);ax.plot(j+.13,r.right,'^',ms=3.5,c=ORANGE)
        for v in [1.5,3.5]:ax.axvline(v,c=PALE,lw=.6)
        ax.set(ylim=(-2,102),xlim=(-.5,5.5),xticks=[.5,2.5,4.5],xticklabels=['E16.5','E18','P0'],ylabel='Inclusion (%)')
    b.legend(handles=[icon(TEAL,'D','Model'),icon(BLUE,'o','Left junction'),icon(ORANGE,'^','Right junction')],loc='lower left',bbox_to_anchor=(0,-.35),ncol=3)
    return fig
def timing(read):
    fig,(a,b,c,d)=canvas();panel(a,'a','Methylation weights from training')
    w=read('trajectory_prior_rna_weights.tsv').query("training=='observed_enc'")
    for j,(k,col,m) in enumerate([('prior + local',BLUE,'o'),('prior + distant',ORANGE,'^')]):
        v=w[w.model==k].cpg_weight.value_counts()
        for i,weight in enumerate([0,.05,.1]):
            n=v.get(weight,0);xp=i+(j-.5)*.23;a.plot([xp,xp],[0,n],color=col);a.plot(xp,n,m,c=col,ms=4)
            a.text(xp,n+4,str(n),ha='center',fontsize=5.6)
    a.set(xlim=(-.42,2.42),ylim=(-4,111),xticks=[0,1,2],xticklabels=['0','0.05','0.10'],xlabel='Fitted coefficient',ylabel='Held-out genes')
    a.legend(handles=[icon(BLUE,'o','Local'),icon(ORANGE,'^','Distant')],loc='center right')
    v=read('timing_attribution_by_gene.tsv');panel(b,'b','Error components within held-out genes')
    zero(b);b.axhline(0,color=GREY,lw=.55,ls='--')
    b.scatter(v.rna_reweight_pp,v.local_signal_pp,facecolors='none',edgecolors=BLUE,s=13,lw=.55)
    b.set(xlabel='RNA reweighting component (pp)',ylabel='Local predictor component (pp)')
    panel(c,'c','Effect of adding local methylation')
    z=v.sort_values('total_pp');xx=np.arange(1,len(z)+1)
    c.axhline(0,c=GREY,ls='--',lw=.55)
    c.vlines(xx,0,z.total_pp,color=np.where(z.total_pp<0,TEAL,ORANGE),lw=.65)
    c.set(xlim=(0,len(z)+1),xlabel='Gene ordered by change in error',ylabel='Change in absolute error (pp)')
    panel(d,'d','Paired error attribution')
    s=read('timing_attribution.tsv').set_index('quantity')
    for i,k in enumerate(['rna_reweight_pp','local_signal_pp','total_pp','distant_total_pp']):
        r=s.loc[k];d.hlines(i,r.low_pp,r.high_pp,color=BLUE);d.plot(r.mean_pp,i,'D',c=BLUE,ms=3.8)
    d.set(yticks=range(4),yticklabels=['RNA reweighting','Local predictor','Combined','Distant model'],ylim=(3.65,-.65),xlabel='Change in mean absolute error (pp)');zero(d)
    return fig

END_SECTION='Cleavage-site evidence across the last exon'
END_CAPTION='G3bp2 aligned ends and independent 3′-end catalogues. a, histogram of all 5,763 qualifying molecules in 10-nt bins, in transcript orientation, with three PolyASite v2 cluster representatives. b, reads retained as a fraction of those within 250 nt of the original M21 boundary. Circles center on the annotation and triangles on the data-derived mode; centering on the mode is descriptive. c, inclusion/bypass counts per file within the three bulk-atlas BED intervals, sorted by tissue and experiment. Shading follows the logarithm of the total per cell. d, exact-base endpoint distributions around each M21 end, with sequence and atlas evidence. Coordinates are GRCm38. Aligned ends can be affected by library preparation and alignment.'
def endpoint(read):
    fig,(a,b,c,d)=canvas();fig.set_size_inches(183/25.4,147/25.4)
    panel(a,'a','Continuous ends across the last exon')
    m=read('g3bp2_alignment_ends.tsv.gz');p=read('g3bp2_polyasite_clusters.tsv')
    rep=[92054498,92053715,92052160];t=92055053
    names=['Proximal','Middle','Distal']
    for route,col,ls in [('include',BLUE,'-'),('skip',ORANGE,'--')]:
        vals=t-m.loc[m.route.eq(route),'end_3prime'];bins=np.arange(0,3401,10)
        h,_=np.histogram(vals,bins=bins)
        a.stairs(h,bins,color=col,ls=ls,lw=.8,label=route.capitalize())
    a.set(yscale='symlog',ylim=(0,4500),xlim=(0,3300),xlabel='Distance from terminal splice boundary (nt)',ylabel='Reads per 10 nt')
    a.set_yticks([0,1,10,100,1000],['0','1','10','100','1,000'])
    for k,n in zip(rep,names):
        a.axvline(t-k,color=GREY,ls=':',lw=.5);a.text(t-k,2400,n,ha='center',fontsize=5.8)
    a.legend(loc='upper left',bbox_to_anchor=(.50,.90),fontsize=5.8)
    panel(b,'b','Dependence on endpoint tolerance')
    w=read('g3bp2_endpoint_windows.tsv')
    for end,color in [('proximal',ORANGE),('distal',BLUE)]:
        den=len(m[m.end_3prime.sub(92054499 if end=='proximal' else 92052163).abs()<=250])
        for method,mark,ls in [('M21','o','-'),('mode','^','--')]:
            z=w[(w.end==end)&(w.reference==method)].groupby('radius')[['include','skip']].sum().sum(axis=1)
            b.plot(range(len(z)),100*z/den,lw=.8,marker=mark,ms=3,color=color,ls=ls,label=end.title()+' / '+method)
    b.set(xticks=range(6),xticklabels=['5','10','25','50','100','250'],ylim=(-3,105),xlabel='Half-width of endpoint window (nt)',ylabel='Reads retained (%)')
    b.legend(fontsize=5.5,loc='lower right')
    panel(c,'c','Splice routes in atlas cleavage regions')
    g=read('G3bp2_by_file.tsv').sort_values(['tissue','experiment','file'])
    z=read('g3bp2_polyasite_by_file.tsv');ids=['5:'+str(x+1)+':-' for x in rep]
    for i,r in enumerate(g.itertuples()):
        for j,k in enumerate(ids):
            row=z[z.cluster.eq(k)&z.file.eq(r.file)].iloc[0];value=np.log10(1+row['include']+row['skip'])/3.3;color=plt.cm.Blues(min(.95,value))
            c.add_patch(Rectangle((j-.5,i-.5),1,1,fc=color,ec='white',lw=.35))
            c.text(j,i,f"{int(row['include'])} / {int(row['skip'])}",ha='center',va='center',color='white' if value>.58 else INK,fontsize=5.6)
    c.set(xlim=(-.5,2.5),ylim=(len(g)-.5,-.5),yticks=range(len(g)),yticklabels=g.file,xticks=range(3),xticklabels=names,xlabel='Inclusion / bypass reads')
    c.tick_params(length=0)
    panel(d,'d','Single-base ends near the annotation')
    for x,label,col,ls in [(92054499,'Proximal',ORANGE,'--'),(92052163,'Distal',BLUE,'-')]:
        h=(x-m.end_3prime).value_counts().reindex(range(-60,61),fill_value=0)
        d.plot(h.index,h.values,color=col,ls=ls,label=label)
    d.set(xlim=(-60,60),ylim=(0,1175),xlabel='Offset from M21 end in transcript direction (nt)',ylabel='Reads at exact boundary')
    d.axvline(0,c=GREY,lw=.5,ls=':');d.legend(loc='upper right')
    ctx=read('g3bp2_end_context.tsv').query("reference=='mode'").set_index('end')
    for end,xy,col in [('proximal',(-57,740),ORANGE),('distal',(12,570),BLUE)]:
        r=ctx.loc[end]
        detail=f'{int(r.downstream_A)} A in next 20 nt' if end=='proximal' else r.canonical_hexamer.replace('@',' at ')+' nt'
        d.annotate(detail,(r.offset_in_transcription,r.reads_exact),xytext=xy,fontsize=5.6,color=col,arrowprops=dict(arrowstyle='-',lw=.55,color=col))
    return fig

def make(key):
    folder=ROOT/NAMES[key];src=folder/'source_data'
    fig=globals()[key](lambda file:pd.read_table(src/file))
    for ext in ['pdf','svg']:fig.savefig(folder/('measurement_figure.'+ext))
    plt.close(fig)
    if key!='timing':
        index=folder/'figures.tsv';d=pd.read_table(index)
        d=d[d.file!='measurement_figure']
        d=d[d.file!='end_regions'].reset_index(drop=True)
        d.loc[len(d)]=['measurement_figure',SECTIONS[key],CAPTIONS[key]]
        if key=='terminal':
            second=endpoint(lambda file:pd.read_table(src/file))
            for ext in ['pdf','svg']:second.savefig(folder/('end_regions.'+ext))
            plt.close(second)
            d.loc[len(d)]=['end_regions',END_SECTION,END_CAPTION]
        d.to_csv(index,sep='\t',index=False)
if __name__=='__main__':
    for key in sys.argv[1:] or NAMES:make(key)
