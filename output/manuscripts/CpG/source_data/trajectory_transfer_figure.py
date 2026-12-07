from revision_figures import *
def main():
    ranks=read('trajectory_gene_transfer_ranks.tsv')
    stats=read('trajectory_gene_transfer_summary.tsv')
    components=read('trajectory_prrc2b_summary.tsv')
    fig,axes=plt.subplots(2,2,figsize=(7.1,5.8),layout='constrained')
    a,b,c,d=axes.flat
    title(a,'a','Gene ranks across distinct tissues')
    z=ranks[ranks.protocol=='disjoint_tissues']
    a.scatter(z.weaker_gain_train,z.weaker_gain_test,s=11,c=np.where(z.selected,TEAL,'0.67'),alpha=.8)
    pr=z[z.gene=='Prrc2b'].iloc[0]
    a.annotate('Prrc2b',(pr.weaker_gain_train,pr.weaker_gain_test),xytext=(-61,-20),textcoords='offset points',arrowprops=dict(arrowstyle='-',lw=.6),fontsize=7)
    a.axhline(0,color='.5',lw=.6);a.axvline(0,color='.5',lw=.6)
    a.set(xlabel='Ranking-set gain over better baseline (pp)',ylabel='Test-set gain (pp)')
    title(b,'b','External error gain in top quarter')
    labels=['Distant CpG','Zero change','Random sign','Local sign advantage']
    for off,name,color,marker in [(-.12,'shared_tissues',RUST,'s'),(.12,'disjoint_tissues',TEAL,'o')]:
        h=stats[(stats.protocol==name)&(stats.subset=='top_quarter')].set_index('baseline').loc[['control','zero','sign_neutral','specific_sign']]
        b.errorbar(h.gain_pp,np.arange(4)+off,xerr=[h.gain_pp-h.lo,h.hi-h.gain_pp],fmt=marker,color=color,ms=3,capsize=2,label='Shared tissues' if off<0 else 'Distinct tissues')
    b.axvline(0,color='.5',lw=.7,ls=':');b.set(yticks=range(4),yticklabels=labels,ylim=(4,-.55),xlabel='Error reduction (pp)');b.legend(frameon=False,fontsize=6,ncol=2,loc='lower center')
    title(c,'c','Which Prrc2b sites contribute?')
    labels={32156813:'A',32156850:'B',32157020:'C'}
    def tag(v):return '+'.join(labels[int(i)] for i in v.split(','))
    h=components[components.subset=='all'].copy();h['pattern']=h.sites.map(tag);h=h.set_index('pattern').loc[['A','B','C','A+B','A+C','B+C','A+B+C']]
    c.scatter(h.gain_zero,range(7),s=18,color=TEAL);c.axvline(0,ls=':',lw=.7,color='.4');c.set(yticks=range(7),yticklabels=h.index,ylim=(6.6,-.6),xlabel='Gain over zero change (pp)')
    title(d,'d','Triplet sensitivity to exclusions')
    h=components[components['count']==3].set_index('subset').loc[['all','unflagged','omit_focal_interval','omit_forebrain','omit_hindbrain','omit_liver']]
    for col,marker,color,label in [('gain_zero','o',TEAL,'Zero change'),('gain_remote','s',RUST,'Distant CpG')]:
        d.scatter(h[col],range(6),s=14,marker=marker,color=color,label=label)
    d.axvline(0,color='.5',ls=':',lw=.7);d.set(yticks=range(6),yticklabels=['All','Unflagged','Omit focal interval','Omit forebrain','Omit hindbrain','Omit liver'],ylim=(6.4,-.5),xlabel='Error reduction (pp)')
    d.legend(loc='lower center',ncol=2,fontsize=6,frameon=False)
    save(fig,'CpG',8)
if __name__=='__main__':main()
