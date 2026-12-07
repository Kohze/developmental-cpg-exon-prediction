"""Compare the leading transcript and cassette-compatible transcript pools in individual libraries."""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parent
def read(name):
    return pd.read_table(root / ('trajectory_tecr_' + name + '.tsv'))

encode = read('transcripts').rename(columns={'TPM':'tpm','file':'library'})
encode['stage'] = encode.source.str.split('/').str[1]
encode['transcript'] = encode.transcript_id.str.split('.').str[0]
external = read('external_tpm').rename(columns={'gsm':'library'})
annotation = read('external_annotation')
annotation['route'] = np.select([annotation.include, annotation.skip], ['include','skip'], default='other')
external = external.merge(annotation[['transcript','route']],validate='many_to_one',how='left')
assert external.route.notna().all()
data = pd.concat([encode.assign(series='ENCODE'),external.assign(series='GSE100685')])
rows = []
for keys, frame in data.groupby(['series','tissue','stage','library']):
    ranked = frame.sort_values('tpm',ascending=False)
    first, second = ranked.iloc[0], ranked.iloc[1]
    pools = ranked.groupby('route').tpm.sum()
    rows.append(dict(zip(['series','tissue','stage','library'],keys), leader=first.transcript, leader_route=first.route,
        runner_up=second.transcript, leader_gap=first.tpm-second.tpm,
        interval_margin=first.TPM_ci_lower_bound-ranked.iloc[1:].TPM_ci_upper_bound.max(),
        inclusion_tpm=pools['include'],skipping_tpm=pools['skip'],other_tpm=pools['other'],
        index_balance=100*(ranked.set_index('transcript').tpm['ENSMUST00000019382']-ranked.set_index('transcript').tpm['ENSMUST00000165740'])/pools.sum()))
libraries = pd.DataFrame(rows)
libraries.to_csv(root/'trajectory_tecr_library_leaders.tsv',sep='\t',index=False)
stages = [f'E{d}.5' for d in range(10,17)]+['P0']
fig, axes = plt.subplots(3,3,figsize=(8,6.6),layout='constrained',sharex=True)
from trajectory_tecr_exchange_methylation import methylomes as read_methylomes
methylomes=read_methylomes()
methylomes['stage']=methylomes.stage.replace('postnatal 0 days','P0')
for col,tissue in enumerate(['forebrain','hindbrain','liver']):
    for j,(series,color) in enumerate([('ENCODE','#116E78'),('GSE100685','#AC4E29')]):
        subset = libraries.query('series==@series and tissue==@tissue')
        for row,field,style,label in [(0,'index_balance','-',series),(1,'inclusion_tpm','-','Inclusion'),(1,'skipping_tpm','--','Skipping')]:
            ax=axes[row,col]
            for i,stage in enumerate(stages):
                y=subset.loc[subset.stage==stage,field]
                x=i+(j-.5)*.16
                ax.scatter(x+np.linspace(-.035,.035,len(y)),y,s=9,color=color,alpha=.6,marker='o' if style=='-' else 'x')
            means=subset.groupby('stage')[field].mean().reindex(stages)
            ax.plot(np.arange(8)+(j-.5)*.16,means,color=color,lw=1.3,ls=style,label=label)
    for fid,site,color,marker in [(1254,'Upstream','#66438c','o'),(1253,'Downstream','#648438','s')]:
        v=methylomes[(methylomes.fid==fid)&(methylomes.tissue==tissue)].copy()
        v['protected']=v['mean'] if fid==1253 else 100-v['mean']
        for k,stage in enumerate(stages):
            y=v.loc[v.stage==stage,'protected']
            axes[2,col].scatter(k+np.linspace(-.04,.04,len(y)),y,color=color,s=8,alpha=.55,marker=marker)
        means=v.groupby('stage').protected.agg(['mean','count']).reindex(stages)
        axes[2,col].plot(range(8),means['mean'].where(means['count']==2),color=color,label=site,lw=1.3)
    axes[2,col].set_ylim(0,100)
    if tissue!='liver':
        end_stage=4 if tissue=='forebrain' else 2
        for ax in axes[:,col]:ax.axvspan(end_stage-1,end_stage,color='#ded8c4',alpha=.38,zorder=-2)
    for row in range(3):
        ax=axes[row,col]
        ax.set_title(f'({chr(97+row*3+col)})  {tissue.capitalize()}',loc='left',size=10)
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=8)
        ax.set_xticks(range(8),stages,rotation=60)
    axes[0,col].axhline(0,color='.45',lw=.8,ls=':')
    axes[0,col].set_ylim(-95,95)
    axes[1,col].set_ylim(bottom=0)
axes[0,0].set_ylabel('Index transcript difference\n(% of gene TPM)')
axes[1,0].set_ylabel('Route abundance (TPM)')
from matplotlib.lines import Line2D
axes[1,2].legend(handles=[Line2D([0],[0],color='0.25',ls=ls,label=label) for ls,label in [('-','Inclusion'),('--','Skipping')]],frameon=False,fontsize=8)
axes[0,0].legend(frameon=False,fontsize=8)
axes[2,0].set_ylabel('Protected calls (%)')
axes[2,2].legend(frameon=False,fontsize=8)
for ext in ['pdf','svg']:
    fig.savefig(root/f'trajectory_tecr_leader_figure.{ext}')
for keys,g in libraries.groupby(['series','tissue']):
    print(keys)
    print(g.groupby('stage').agg(leader=('leader',lambda x:','.join(i[-5:] for i in sorted(set(x)))),inc=('inclusion_tpm','mean'),skip=('skipping_tpm','mean'),margin=('interval_margin','min')).round(1))
