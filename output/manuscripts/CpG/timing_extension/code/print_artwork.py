"""Rebuild main-article vector artwork at 183 mm using each original figure's plotting code."""
from pathlib import Path
import re
import sys
import runpy
from unittest.mock import patch
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.text import Text
from matplotlib.collections import Collection
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter,LogFormatter,NullFormatter
import numpy as np
from measurement_analysis import ROOT,NAMES

def prepare(fig,supplementary=False):
    old=fig.get_size_inches()
    fig.set_size_inches(183/25.4, min(228/25.4,max(63/25.4,(183/25.4)*old[1]/old[0])))
    for ax in fig.axes:
        for axis in (ax.xaxis,ax.yaxis):
            if axis.get_scale() in ('log','symlog'):
                if isinstance(axis.get_major_formatter(),LogFormatter):
                    axis.set_major_formatter(FuncFormatter(lambda value,pos:f'{value:g}'))
                axis.set_minor_formatter(NullFormatter())
        for im in list(ax.images):
            a=im.get_array()
            if a.ndim!=2:continue
            x0,x1,y0,y1=im.get_extent();xl=ax.get_xlim();yl=ax.get_ylim()
            ys=np.linspace(y1,y0,a.shape[0]+1) if im.origin=='upper' else np.linspace(y0,y1,a.shape[0]+1)
            ax.pcolormesh(np.linspace(x0,x1,a.shape[1]+1),ys,a,cmap=im.cmap,norm=im.norm,edgecolors='none',linewidth=0,zorder=im.get_zorder())
            im.remove();ax.set_xlim(xl);ax.set_ylim(yl)
        title=ax.get_title(loc='left')
        m=re.match(r'^\(?([A-Za-z])\)?\s{1,}(.+)$',title)
        if m and not supplementary:
            ax.set_title('       '+m[2],loc='left',size=7,fontweight='bold',pad=6)
            ax.annotate(m[1].lower(),(0,1),xycoords='axes fraction',xytext=(0,6),textcoords='offset points',va='baseline',size=8,weight='bold')
        ax.tick_params(which='both',width=.5)
    fig.canvas.draw()
    for artist in fig.findobj():
        if isinstance(artist,Text):
            s=artist.get_text().strip()
            letter=bool(re.fullmatch(r'[a-l]',s)) and artist.get_fontweight() in ('bold','heavy',700)
            original=artist.get_fontsize()
            artist.set_fontfamily('Arial')
            if supplementary:
                artist.set_fontsize(max(5,min(7,original*(183/25.4)/old[0])))
            else:
                artist.set_fontsize(8 if letter else max(5.5,min(7,original*(.80 if original>7 else 1))))
        if isinstance(artist,(Collection,Line2D,Patch)):
            artist.set_rasterized(False)
            if isinstance(artist,Collection):
                widths=artist.get_linewidths()
                if len(widths):artist.set_linewidths([max(.25,min(1,v)) if v>0 else 0 for v in widths])
            else:
                lw=artist.get_linewidth()
                if lw:artist.set_linewidth(max(.25,min(1,lw)))
    # Force constrained layout for sources originally produced with tight_layout.
    if not supplementary and not fig.get_layout_engine():fig.set_layout_engine('constrained')
    fig.canvas.draw()

def run(key):
    folder=(ROOT/NAMES[key]).resolve();original=Figure.savefig;done=set()
    def export(fig,path,*args,**kwargs):
        if not hasattr(fig,'_at_print_size'):
            prepare(fig);fig._at_print_size=True
        target=folder/Path(path).name;done.add(target.stem)
        with matplotlib.rc_context({'pdf.fonttype':42,'svg.fonttype':'none','savefig.bbox':None}):
            original(fig,target,bbox_inches=None,facecolor='white')
    with patch.object(Figure,'savefig',export):
        if key=='timing':
            source=folder.parent/'source_data';sys.path.insert(0,str(source))
            import render_article_figure as legacy
            for i in range(1,7):legacy.render(i)
        else:
            import figures
            method={'heart':'cardiac','brain':'conserved'}.get(key,key)
            getattr(figures,method)()
    if key=='timing':
        # This figure defines its own 183-mm aligned table and interval layout.
        runpy.run_path(str(folder/'code/frozen_model.py'),run_name='__main__')
        done.add('frozen_errors')
    print(key,len(done),'original main figures rebuilt')
if __name__=='__main__':
    for key in sys.argv[1:] or NAMES:run(key)
