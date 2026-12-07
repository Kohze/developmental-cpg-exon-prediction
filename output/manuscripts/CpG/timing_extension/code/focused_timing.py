"""Typeset the short CpG research article using the deposited evidence figures."""
from pathlib import Path
from types import SimpleNamespace
from render_article import HEADER,render
from measurement_figures import CAPTIONS

if __name__=='__main__':
    base=next(p/'output/manuscripts' for p in Path(__file__).resolve().parents if (p/'output/manuscripts').is_dir())
    folder=base/'CpG/timing_extension'
    figures=[
        SimpleNamespace(file='frozen_errors',section='Error relative to a preceding RNA measurement',
                        caption='External prediction error. Left, RNA-only mean absolute error for each tissue pair. Right, changes after adding the local CpG term, with 95% paired gene-bootstrap intervals. Positive values indicate higher error. Tissue-specific strata can share genes.'),
        SimpleNamespace(file='measurement_figure',section='Attribution of external prediction error',caption=CAPTIONS['timing'])]
    header=HEADER.replace('margin=24mm,top=22mm,bottom=22mm','margin=22mm,top=20mm,bottom=20mm').replace('5pt plus 1pt minus 1pt','4pt plus 1pt minus 1pt')
    render(folder,(folder/'manuscript.md').read_text(encoding='utf8'),'focused_article',figures,header)
