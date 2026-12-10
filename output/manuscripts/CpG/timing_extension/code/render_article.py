"""Typeset the manuscript and specimen-level appendix in each study package with LuaLaTeX."""
from pathlib import Path
import math
import re
import shutil
import subprocess
import sys
import tempfile
import markdown
import pandas as pd
from bs4 import BeautifulSoup, NavigableString

ROOT = Path('output/manuscripts')
HEADER = r'''\documentclass[11pt,a4paper]{article}
\usepackage[margin=24mm,top=22mm,bottom=22mm]{geometry}
\usepackage{fontspec}
\setmainfont{Cambria}
\setsansfont{Calibri}
\usepackage{graphicx,booktabs,longtable,array,ragged2e,float,xcolor,hyperref,placeins,needspace}
\definecolor{ink}{HTML}{213E50}
\hypersetup{colorlinks=true,urlcolor=ink,linkcolor=ink}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt plus 1pt minus 1pt}
\setlength{\emergencystretch}{3em}
\renewcommand{\arraystretch}{1.13}
\raggedbottom
\begin{document}
'''
def escape(s):
    replacements={'\\':r'\textbackslash{}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_','{':r'\{','}':r'\}','~':r'\textasciitilde{}','^':r'\textasciicircum{}','\u200b':''}
    def word(m):
        raw=m.group()
        if len(raw)<17 and not (len(raw)>=10 and re.search(r'[0-9_]',raw)):return ''.join(replacements.get(ch,ch) for ch in raw)
        return r'\allowbreak{}'.join(''.join(replacements.get(ch,ch) for ch in raw[i:i+5]) for i in range(0,len(raw),5))
    return re.sub(r'\S+',word,s)

def inline(node):
    if isinstance(node,NavigableString):return escape(str(node))
    t=''.join(inline(v) for v in node.children)
    if node.name=='span' and re.fullmatch(r'ref-\d+',node.get('id','')):
        return r'\hypertarget{'+node['id']+'}{}'+t
    if node.name=='a':
        target=node.get('href','')
        if re.fullmatch(r'#ref-\d+',target):
            return r'\hyperlink{'+target[1:]+'}{'+t+'}'
        if re.fullmatch(r'[a-z0-9_]+\.pdf',target) and re.fullmatch(r'Figure \d+',t):
            return r'\hyperref[fig:'+target[:-4]+']{'+t+'}'
        url=node.get('href','').replace('%',r'\%').replace('#',r'\#')
        return r'\href{'+url+'}{'+t+'}'
    if node.name in ('em','i'):return r'\emph{'+t+'}'
    if node.name in ('strong','b'):return r'\textbf{'+t+'}'
    if node.name=='sup':return r'\textsuperscript{'+t+'}'
    if node.name=='code':return r'\textsf{'+t+'}'
    if node.name=='br':return r'\newline{}'
    return t

def table(node):
    rows=[row.find_all(['td','th'],recursive=False) for row in node.find_all('tr')]
    n=len(rows[0]);assert all(len(row)==n for row in rows)
    sizes=[max(5,min(38,max(len(row[k].get_text(strip=True)) for row in rows))**.82) for k in range(n)]
    if rows[0][0].get_text(strip=True)=='Gene' and n>=6:
        sizes[0]*=1.15
    fractions=[x/sum(sizes) for x in sizes]
    columns=''.join(r'>{\RaggedRight\arraybackslash}p{\dimexpr '+f'{x:.5f}'+r'\linewidth-'+str(4)+r'pt\relax}' for x in fractions)
    out=[r'\begingroup\footnotesize\setlength{\tabcolsep}{2pt}',r'\begin{longtable}{'+columns+'}',r'\toprule']
    h=' & '.join(r'\textbf{'+inline(x)+'}' for x in rows[0])+r'\\\midrule'
    out.extend([h,r'\endfirsthead',r'\toprule',h,r'\endhead',r'\bottomrule\endfoot'])
    out.extend(' & '.join(inline(x) for x in row)+r'\\' for row in rows[1:])
    out.extend([r'\end{longtable}',r'\endgroup'])
    return '\n'.join(out)

def render(folder,source,stem,figures,header=HEADER):
    doc=BeautifulSoup(markdown.markdown(source,extensions=['tables','sane_lists']),'html.parser')
    byline=doc.select_one('.authors')
    front=[]
    if byline:
        names=[author.get_text(strip=True) for author in byline.select('.name')]
        keywords=doc.select_one('.keywords').get_text(strip=True)
        metadata=r'\hypersetup{pdftitle={'+doc.h1.get_text(strip=True)+'},pdfauthor={'+' and '.join(names)+'},pdfkeywords={'+keywords+'}}'
        byline_paragraph=byline.find_parent('p')
        authors, affiliations, contact, date=[v.strip() for v in inline(byline_paragraph).split(r'\newline{}')]
        affiliations=affiliations.split(' · ')
        author_block=authors+r'\\[3pt]'+'\n'+('\\\\'+'\n').join(r'{\small '+line+'}' for line in [*affiliations,contact])
        header=re.sub(r'\\usepackage\[[^\]]+\]\{geometry\}',lambda _:r'\usepackage[margin=26mm]{geometry}',header)
        header=header.replace(r'\setmainfont{Cambria}',r'\IfFontExistsTF{Times New Roman}{\setmainfont{Times New Roman}}{\setmainfont{TeX Gyre Termes}}')
        header=header.replace(r'\setsansfont{Calibri}','').replace(r'colorlinks=true,urlcolor=ink,linkcolor=ink','hidelinks')
        definitions=[r'\title{'+inline(doc.h1)+'}',r'\author{'+author_block+'}',r'\date{'+date+'}',metadata]
        header=header.replace(r'\begin{document}','\n'.join([*definitions,r'\begin{document}']))
        abstract_title=doc.find('h2',string='Abstract')
        abstract=abstract_title.find_next_sibling('p')
        front=[r'\maketitle',r'\begin{abstract}\bfseries',inline(abstract),r'\end{abstract}',r'\noindent\textbf{Keywords}\quad '+escape(keywords)+'.']
        for el in [doc.h1,byline_paragraph,abstract_title,abstract,doc.select_one('.keywords').find_parent('p')]:
            el.decompose()
    out=[header,*front];section=None;consumed=set();bookmark=0
    def emit():
        for r in figures:
            if r.section!=section:continue
            consumed.add(r.file)
            position='H' if folder.name=='Perinatal_liver_splicing' else '!htbp'
            out.extend([r'\begin{figure}['+position+r']\centering',r'\includegraphics[width=\linewidth,height=0.57\textheight,keepaspectratio]{'+r.file+'.pdf}',r'\caption{'+escape(r.caption)+'}'+r'\label{fig:'+r.file+'}',r'\end{figure}'])
        out.append(r'\FloatBarrier')
    for el in doc.children:
        if isinstance(el,NavigableString):continue
        if el.name=='h1':
            out.append(r'{\sffamily\bfseries\color{ink}\fontsize{22}{25}\selectfont '+inline(el)+r'\par}\vspace{6pt}')
        elif el.name in ('h2','h3'):
            if el.name=='h2':
                if section is not None:emit()
                section=el.get_text(strip=True)
                if section=='Supplementary event and sample identifiers':out.append(r'\clearpage')
                out.append(r'\Needspace{7\baselineskip}')
                bookmark+=1
                out.append(r'\pdfbookmark[1]{'+escape(section)+'}{section'+str(bookmark)+'}')
            out.append(r'\Needspace{4\baselineskip}'+(r'\section*{' if el.name=='h2' else r'\subsection*{')+inline(el)+'}')
        elif el.name=='table':out.append(table(el))
        elif el.name in ('ul','ol'):
            env='itemize' if el.name=='ul' else 'enumerate'
            bibliography=section=='References' and el.name=='ol'
            if bibliography:out.append(r'\begingroup\small\interlinepenalty=10000')
            out.extend([r'\begin{'+env+'}',*['\\item '+inline(li) for li in el.find_all('li',recursive=False)],r'\end{'+env+'}'])
            if bibliography:out.append(r'\endgroup')
        else:out.append(inline(el)+'\n')
    emit();assert consumed=={r.file for r in figures},consumed
    out.append(r'\end{document}')
    tex=folder/(stem+'.tex');tex.write_text('\n'.join(out),encoding='utf8')
    with tempfile.TemporaryDirectory() as work:
        cmd=['lualatex','-interaction=nonstopmode','-halt-on-error','-output-directory='+work,tex.name]
        for _ in range(2):
            process=subprocess.run(cmd,cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if process.returncode:raise RuntimeError(process.stdout[-4000:].decode('utf8','replace'))
        shutil.copyfile(Path(work)/(stem+'.pdf'),folder/(stem+'.pdf'))
        log=(Path(work)/(stem+'.log')).read_text(encoding='utf8',errors='replace')
        warnings=re.findall(r'Overfull \\[hv]box[^\n]*|Missing character:[^\n]*',log)
        if warnings:print(stem,folder.name,warnings[:6])
    print(folder.name,stem,flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:
        folder=ROOT/name;figs=list(pd.read_table(folder/'figures.tsv').itertuples())
        render(folder,(folder/'manuscript.md').read_text(encoding='utf8'),'article',figs)
        if (folder/'supplementary_tables.md').exists():
            render(folder,(folder/'supplementary_tables.md').read_text(encoding='utf8'),'supplementary_tables',[])
