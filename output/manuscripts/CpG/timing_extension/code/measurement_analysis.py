"""Reproduce the five measurement audits from the manuscript source tables."""
from pathlib import Path
import itertools
import sys
import numpy as np
import pandas as pd

ROOT = Path("output/manuscripts")
NAMES = dict(terminal="Terminal_exon_DTU", brain="Conserved_brain_cassettes",
             heart="Cardiac_TET_splicing", liver="Perinatal_liver_splicing", timing="CpG/timing_extension")

def put(folder, name, data):
    data.to_csv(folder / (name + ".tsv"), sep="\t", index=False)

def terminal(p):
    z=pd.read_table(p/"G3bp2_by_file.tsv")
    def split(d):
        d=d.copy()
        for k,inc,skip in [('p','SI','SS'),('d','LI','LS')]:
            d[k+'n']=d[inc]+d[skip]
            d[k+'w']=d[k+'n']/d[k+'n'].sum()
            d[k+'q']=100*d[inc]/d[k+'n']
        within=(d.dw+d.pw)/2*(d.dq-d.pq)
        mix=(d.dq+d.pq)/2*(d.dw-d.pw)
        return within.sum(),mix.sum(),(d.dw*d.dq-d.pw*d.pq).sum()
    def terms(d):
        w,f,pooled=split(d)
        tissue=d.groupby('tissue',as_index=False)[['SI','SS','LI','LS']].sum()
        # Decompose the proximal/distal file weights hierarchically. Average both
        # end-specific tissue weights before attributing the within-tissue terms.
        _,t,_=split(tissue)
        per=[]
        for name,g in d.groupby('tissue'):
            tw=.5*((g.SI+g.SS).sum()/(d.SI+d.SS).sum()+(g.LI+g.LS).sum()/(d.LI+d.LS).sum())
            within,mix,_=split(g)
            per.append((tw*within,tw*mix))
        within,mix=np.sum(per,axis=0)
        assert np.isclose(pooled,t+within+mix) and np.isclose(pooled,w+f)
        return [pooled,t,mix,within,w,f]
    rows=[]
    for omit in ['none',*z.experiment.unique()]:
        d=z if omit=='none' else z[z.experiment!=omit]
        rows.append([omit,len(d),*terms(d)])
    put(p,'g3bp2_weight_decomposition',pd.DataFrame(rows,columns=['omitted_experiment','files','pooled_pp','between_tissues_pp','within_tissue_file_mix_pp','within_file_usage_pp','flat_within_pp','flat_mix_pp']))
    return rows[0]

def brain(p):
    z=pd.read_table(p/"atlas_sequences_and_flanks.tsv.gz")
    # These two palindromic dinucleotides are invariant to reverse complementation.
    for motif in ['CG','GC']:
        for sp in ['mouse','human']:
            z[sp+'_'+motif]=z[sp+'_sequence'].str.count(motif)
        z[motif]=(z['mouse_'+motif]==0)&(z['human_'+motif]==0)
    assert z.CG.eq(z.zero).all()
    cols=[]
    for key,bins in [('ml',[0,30,60,120,240,np.inf]),('mg',[-.001,.4,.5,.6,1]),('hl',[0,30,60,120,240,np.inf]),('hg',[-.001,.4,.5,.6,1])]:
        z[key+'_bin']=pd.cut(z[key],bins).cat.codes;cols.append(key+'_bin')
    strata=z.groupby(cols).ngroup().to_numpy();cases=z.case.to_numpy().astype(int)
    idx=2*strata+cases;size=2*(strata.max()+1)
    groups,G=pd.factorize(z.group);n=len(G)
    def calc(weights):
        def count(w):return np.bincount(idx,weights=w,minlength=size).reshape(-1,2)
        ns=count(weights);ok=(ns>0).all(axis=1);ns=ns[ok];den=ns[:,1].sum()
        v=[]
        for motif in ['CG','GC']:
            hits=count(weights*z[motif].to_numpy())[ok]
            v+= [100*hits[:,1].sum()/den,100*(hits[:,0]*ns[:,1]/ns[:,0]).sum()/den]
        a,b,c,d=v
        return [*v,a-b,c-d,(a-b)-(c-d)]
    pt=calc(np.ones(len(z)));rng=np.random.default_rng(20261208)
    reps=np.array([calc(np.bincount(rng.integers(n,size=n),minlength=n)[groups]) for _ in range(5000)])
    lo,hi=np.quantile(reps,[.025,.975],axis=0)
    results=pd.DataFrame({'quantity':['CG case','CG comparator','GC case','GC comparator','CG difference','GC difference','difference of differences'],'estimate_pp':pt,'low_pp':lo,'high_pp':hi})
    put(p,'dinucleotide_specificity',results)
    put(p,'dinucleotide_sequences',z[['mouse_id','human_id','group','case','mouse_CG','human_CG','mouse_GC','human_GC','CG','GC']])
    return results.round(2).to_string(index=False)

def heart(p):
    z=pd.read_table(p/"discovery_candidates_by_library.tsv");rows=[]
    for (g,t),v in z.groupby(['gene','study']):
        for k in ['L','R']:
            m=v[['condition',k,'S','D'+k]].copy();m.columns=['group','inc','skip','total']
            assert ((m.inc+m.skip<=m.total)&(m.inc+m.skip>0)&(m.total>0)).all()
            m['q']=m.inc/(m.inc+m.skip);m['f']=(m.inc+m.skip)/m.total
            for c,h in itertools.product(m[m.group=='control'].itertuples(),m[m.group=='perturbation'].itertuples()):
                route=100*(h.q-c.q)*(h.f+c.f)/2
                coverage=100*(h.f-c.f)*(h.q+c.q)/2
                total=100*(h.inc/h.total-c.inc/c.total)
                assert np.isclose(route+coverage,total)
                rows.append([g,t,k,route,coverage,total,100*(1-c.f),100*(1-h.f)])
    d=pd.DataFrame(rows,columns=['gene','study','anchor','route_pp','other_partner_component_pp','total_pp','control_other_pct','perturbed_other_pct'])
    s=d.groupby(['gene','study','anchor'],as_index=False).mean()
    put(p,'anchor_partner_decomposition',s)
    return s[s.gene.isin(['Svil','Mfn2'])].round(1).to_string(index=False)

def shared_route_bounds(models, earlier, later):
    pair = models[models.biosample.isin([earlier, later])]
    amounts = pair.pivot(index='transcript', columns='biosample', values='TPM')[[earlier, later]].to_numpy()
    routes = pair.groupby('transcript').route
    assert routes.nunique().eq(1).all() and np.isfinite(amounts).all()
    classes = routes.first().to_numpy()
    ambiguous = classes == 'other'
    difference = np.diff(100 * amounts / amounts.sum(axis=0), axis=1).ravel()
    known = difference[classes == 'include'].sum()
    delta = difference[ambiguous]
    envelope = [known + delta.clip(max=0).sum(), known + delta.clip(min=0).sum()]
    # Keep one assignment per transcript across stages while varying rounded TPM.
    low, high = (amounts - .005).clip(min=0), amounts + .005
    extremes = []
    for allocation in itertools.product([False, True], repeat=ambiguous.sum()):
        included = classes == 'include'
        included[ambiguous] = allocation
        numerator_low, numerator_high = low[included].sum(axis=0), high[included].sum(axis=0)
        lower = 100 * numerator_low / (numerator_low + high[~included].sum(axis=0))
        upper = 100 * numerator_high / (numerator_high + low[~included].sum(axis=0))
        extremes.append([lower[1] - upper[0], upper[1] - lower[0]])
    return envelope + [min(row[0] for row in extremes), max(row[1] for row in extremes)]

def liver(p):
    m=pd.read_table(p/'transcript_model_TPM.tsv')
    z=m.pivot_table(index=['biosample','gene','stage'],columns='route',values='TPM',aggfunc='sum').reset_index()
    v=pd.read_table(p/'paired_junction_and_transcript_usage.tsv')
    z=z.merge(v[['biosample','gene','gene_TPM','left','right','model_inclusion_pct']],on=['biosample','gene'],validate='one_to_one')
    assert np.allclose(z['include']+z['skip']+z['other'],z.gene_TPM)
    z['lower_pct']=100*z['include']/z.gene_TPM;z['upper_pct']=100*(z['include']+z.other)/z.gene_TPM
    # Allow every nonnegative transcript TPM to vary independently by half
    # the 0.01-TPM reporting increment, including displayed zeros.
    assert np.allclose(m.TPM*100,np.round(m.TPM*100))
    for bound,amount in [('low',-.005),('high',.005)]:
        m[bound]=(m.TPM+amount).clip(lower=0)
    msum=m.groupby(['biosample','gene','route'])[['low','high']].sum().unstack()
    lower=msum['low','include']/(msum['low','include']+msum['high','skip']+msum['high','other'])
    upper=(msum['high','include']+msum['high','other'])/(msum['high','include']+msum['high','other']+msum['low','skip'])
    z=z.merge(pd.DataFrame({'rounded_lower_pct':100*lower,'rounded_upper_pct':100*upper}),on=['biosample','gene'],validate='one_to_one')
    assert np.allclose(z.model_inclusion_pct,100*z['include']/(z['include']+z['skip']))
    put(p,'transcript_assignment_bounds',z)
    rows=[]
    for g,d in z.groupby('gene'):
        a=d[d.stage=='embryonic 18 days'];b=d[d.stage=='postnatal 0 days']
        for before,after in itertools.product(a.itertuples(),b.itertuples()):
            rows.append([g,before.biosample,after.biosample,after.lower_pct-before.upper_pct,after.upper_pct-before.lower_pct,after.model_inclusion_pct-before.model_inclusion_pct,after.left-before.left,after.right-before.right,after.rounded_lower_pct-before.rounded_upper_pct,after.rounded_upper_pct-before.rounded_lower_pct])
    ans=pd.DataFrame(rows,columns=['gene','E18','P0','lower_change_pp','upper_change_pp','classified_change_pp','left_change_pp','right_change_pp','rounded_lower_change_pp','rounded_upper_change_pp'])
    extra = [shared_route_bounds(m[m.gene == row.gene], row.E18, row.P0) for row in ans.itertuples()]
    ans[['shared_lower_change_pp','shared_upper_change_pp','shared_rounded_lower_change_pp','shared_rounded_upper_change_pp']] = extra
    put(p,'transcript_assignment_changes',ans)
    return ans.groupby('gene').agg({'lower_change_pp':'min','upper_change_pp':'max','classified_change_pp':['min','max']}).round(2).to_string()

def timing(p):
    d=pd.read_table(p/'trajectory_prior_rna_rows.tsv.gz')
    w=pd.read_table(p/'trajectory_prior_rna_weights.tsv').query("training=='observed_enc'")
    def weights(model,key):return d.gene.map(w[w.model==model].set_index('gene')[key]).to_numpy()
    a=weights('prior only','rna_weight')*d.prior
    b=weights('prior + local','rna_weight')*d.prior
    c=weights('prior + local','cpg_weight')*d.local_pred_enc
    far=weights('prior + distant','rna_weight')*d.prior+weights('prior + distant','cpg_weight')*d.control_pred_enc
    target=d.observed_ext
    abs_err=lambda y:(y-target).abs()
    A,B,C,D=map(abs_err,[a,b,a+c,b+c])
    d['rna_reweight_pp']=.5*((B-A)+(D-C));d['local_signal_pp']=.5*((C-A)+(D-B))
    d['total_pp']=D-A;d['distant_total_pp']=abs_err(far)-A
    d['local_minus_distant_pp']=D-abs_err(far)
    assert np.allclose(d.total_pp,d.rna_reweight_pp+d.local_signal_pp)
    cols=['rna_reweight_pp','local_signal_pp','total_pp','distant_total_pp','local_minus_distant_pp']
    keys=['gene','event','pair','step'];g=d.groupby(keys)[cols].mean()
    for i in [3,2,1]:g=g.groupby(level=keys[:i]).mean()
    ref=pd.read_table(p/'gene_errors.tsv').set_index('gene');assert np.allclose(g.total_pp,ref.loc[g.index,'difference'])
    put(p,'timing_attribution_by_gene',g.reset_index())
    rng=np.random.default_rng(20261208);v=g.to_numpy();ix=rng.integers(len(g),size=(10000,len(g)))
    ci=np.percentile(v[ix].mean(axis=1),[2.5,97.5],axis=0)
    ans=pd.DataFrame(dict(quantity=cols,mean_pp=v.mean(axis=0),low_pp=ci[0],high_pp=ci[1],genes=len(g)))
    put(p,'timing_attribution',ans)
    return ans.round(4).to_string(index=False)

if __name__=="__main__":
    for key in sys.argv[1:] or NAMES:
        print(key,globals()[key](ROOT/NAMES[key]/'source_data'))
