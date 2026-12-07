"""Fetal Dlk1 clone and cleavage measurements, and tissue-specific temporal profiles."""
from revision_figures import *
def clones():
    fig,(a,b,c)=plt.subplots(3,1,figsize=(6.8,6.1),layout='constrained',height_ratios=[1,1,1.35])
    base=109460381
    x=read('fetal_clone_molecules.tsv')
    sel=x[x.accession.str.startswith(('BQ','CB590','CJ','EU'))].sort_values('end')
    for i,r in enumerate(sel.itertuples()):
        color=RUST if r.route=='C' else TEAL
        a.plot([(-269 if r.route=='C' else -263),r.end-base],[i,i],lw=3,color=color)
        a.scatter(r.end-base,i,marker='o' if r.leading_tail_A else '|',color=color,s=32)
    a.set_yticks(range(4),[f'{r.accession}   {r.route}' for r in sel.itertuples()])
    a.axvline(0,color=GRAY,lw=.7,ls=':');a.set_xlabel('Position relative to the M21 short end (nt)')
    title(a,'a','Terminal sequence on individual clones')
    bed=pd.read_csv(R/'fetal_clone_polyasite.bed',sep='\t',header=None)
    pos=bed[3].str.split(':').str[1].astype(int)-base
    b.vlines(pos,0,bed[4],color=TEAL);b.scatter(pos,bed[4],s=bed[7]*4+6,color=TEAL)
    b.axvline(0,color=GRAY,lw=.7,ls=':');b.set_ylabel('Mean tags per million');b.set_xlabel(a.get_xlabel());title(b,'b','Cleavage clusters in PolyASite 2.0')
    for ax in (a,b):ax.set_xlim(-750,3100)
    q=pd.concat([read('fetal_end_model_test.tsv'),read('fetal_clone_end_model_test.tsv')])
    mods=['M21','short_C2','109460622_C2','109460650_C2','109460711_C2']
    dat=q.pivot(index='bam',columns='model',values='absolute_error')[mods]
    for v in dat.values:c.plot(range(5),v,color='#9ba6ac',lw=.8,marker='o',ms=2)
    c.plot(range(5),dat.mean(),color=TEAL,lw=2,marker='s',ms=4)
    c.set_xticks(range(5),['M21','M21 short\n+0','Fetal clone\n+241','Atlas cluster\n+269','Atlas cluster\n+330']);c.set_ylabel('Absolute error (pp)');title(c,'c','Eight fetal libraries fitted with different C2 ends')
    save(fig,'Dlk1',7)
def dynamics():
    pred=read('external_trajectory_predictions.tsv.gz')
    pairs=read('trajectory_tissue_identity_pairs.tsv.gz')
    pairs=pairs.query("source=='external' and subset=='daily' and intervals=='0,1,2,3,4,5'").sort_values(['gene','fid']).drop_duplicates('gene')
    assert set(zip(pairs.tissue1,pairs.tissue2))=={('hindbrain','midbrain')}
    matrices=[]
    fig=plt.figure(figsize=(7,7.3),layout='constrained');gs=fig.add_gridspec(3,3,height_ratios=[2.5,1.1,1.0])
    for c in ['observed','local_pred','control_pred']:
        x=pred[pred.fid.isin(pairs.fid)&(pred.step<6)].pivot(index='fid',columns=['tissue','step'],values=c)
        dif=(x['hindbrain']-x['midbrain']).reindex(pairs.fid)
        scaled=dif.sub(dif.mean(axis=1),axis=0).div(dif.std(axis=1,ddof=0).replace(0,np.nan),axis=0).fillna(0)
        matrices.append(scaled.to_numpy())
    order=np.lexsort((pairs.gene,matrices[0].argmax(axis=1)))
    for i,(mat,name) in enumerate(zip(matrices,['Splice usage','Local CpG forecast','Distant CpG forecast'])):
        a=fig.add_subplot(gs[0,i]);img=a.imshow(mat[order],vmin=-2,vmax=2,cmap='BrBG',aspect='auto',interpolation='nearest')
        title(a,'abc'[i],name);a.set_xticks(range(6),['11.5','12.5','13.5','14.5','15.5','16.5'],rotation=45);a.set_xlabel('Interval ending (E day)')
        a.set_yticks(range(len(order)) if i==0 else [],pairs.gene.to_numpy()[order] if i==0 else [],fontsize=5.4)
    fig.colorbar(img,ax=a,shrink=.6,label='Within-row z score')
    ax=fig.add_subplot(gs[1,:]);d=read('trajectory_tissue_identity_summary.tsv')
    for source,col,offset in [('ENCODE',TEAL,-.09),('external',RUST,.09)]:
        v=d[d.source==source].set_index('subset').loc[['daily','outside_focal','outside_discovery','unflagged']]
        ax.errorbar(np.arange(4)+offset,v.gain,yerr=[v.gain-v.lo,v.hi-v.gain],fmt='o',color=col,lw=1.3,ms=4,label=source)
    ax.axhline(0,color=GRAY,lw=.7);ax.set_xticks(range(4),['Daily intervals','Omit E12.5 to E13.5','Omit discovery interval','Unflagged intervals']);ax.set_xlim(-.5,3.5);ax.legend(frameon=False,ncol=2,loc='upper left');ax.set_ylabel('Local minus distant\ntrajectory correlation');title(ax,'d','Tissue-specific trajectory agreement')
    ax=fig.add_subplot(gs[2,:])
    counts=read('trajectory_tissue_identity_discovery.tsv')
    for key,label,col in [('selected_events','Selected RNA events',GRAY),('paired_events','With matched CpG features',TEAL)]:
        ax.plot(counts['first']+1,counts[key],marker='o',ms=4,color=col,label=label)
    ax.set_xticks(counts['first']+1);ax.set_xlabel('Discovery interval ending (E day)');ax.set_ylabel('Distinct events');ax.legend(frameon=False,loc='upper right');title(ax,'e','Where the trajectory panel came from')
    save(fig,'CpG',9)
if __name__=='__main__':clones();dynamics()
