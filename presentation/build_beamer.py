"""Build a Beamer presentation with editable TikZ diagrams and speaker notes."""
import json
from pathlib import Path
p=Path(__file__).resolve().parent
slides=json.loads((p/'slides.json').read_text())
b=chr(92)
def esc(value):
    table={b:b+'textbackslash{}','&':b+'&','%':b+'%','_':b+'_','#':b+'#','$':b+'$','{':b+'{','}':b+'}'}
    return ''.join(table.get(c,c) for c in str(value)).replace('–','--').replace('—','---').replace('×',b+'('+b+'times'+b+')').replace('“','``').replace('”',"''").replace('’',"'")
head=r'''@documentclass[aspectratio=169,11pt]{beamer}
@usepackage[T1]{fontenc}
@usepackage[utf8]{inputenc}
@usepackage{lmodern,booktabs,tabularx,tikz}
@usetikzlibrary{arrows.meta}
@definecolor{ink}{HTML}{10233F}
@definecolor{teal}{HTML}{087C83}
@definecolor{soft}{HTML}{E9F4F4}
@setbeamercolor{normal text}{fg=ink,bg=white}
@setbeamercolor{structure}{fg=teal}
@setbeamercolor{frametitle}{fg=ink}
@setbeamercolor{title}{fg=ink}
@setbeamerfont{title}{size=@LARGE,series=@bfseries}
@setbeamerfont{frametitle}{size=@Large,series=@bfseries}
@setbeamertemplate{navigation symbols}{}
@setbeamertemplate{footline}{@hfill@insertframenumber/@inserttotalframenumber@hspace{4mm}@vspace{3mm}}
@setbeamertemplate{itemize items}[circle]
@setbeamersize{text margin left=8mm,text margin right=8mm}
@title{Viral Sample Pooling}
@subtitle{Graph design and HCV sequence recovery}
@author{Trilok Padhi (@texttt{02716700}) @and Mark Grinshpon (Panther ID: TBD)}
@institute{Approximation Algorithms}
@date{November 29, 2026}
@begin{document}
@begin{frame}@titlepage
@note{This project implements the chapter's graph-based pool design and sequence deconvolution methods. The presentation uses a new subset of exactly 300 public HCV sequence records from eight specimens. The professor's intended unit for samples remains unconfirmed.}
@end{frame}
'''.replace('@',b)
def graph(edges,chosen=(),scale=1):
    pos={'A':'0,1.6','B':'2,1.6','C':'0,0','D':'2,0'}
    s='@begin{tikzpicture}[scale='+str(scale)+',every node/.style={circle,draw=ink,minimum size=7mm,fill=soft}]\n'
    for k,xy in pos.items():
        fill='fill=teal,text=white' if k in chosen else ''
        s+='@node['+fill+'] ('+k+') at ('+xy+') {'+k+'};\n'
    for a,c in edges:s+='@draw[ink] ('+a+') -- ('+c+');\n'
    return(s+'@end{tikzpicture}\n').replace('@',b)
all_edges=['AB','AC','AD','BC','BD','CD']
parts=[head]
for item in slides:
    parts.append(b+'begin{frame}[t]{'+esc(item['title'])+'}\n')
    if item['kind']=='graphs':
        parts.append('@begin{columns}[T]@column{0.48@textwidth}@textbf{Compatibility graph G}\\[4mm]\n'.replace('@',b))
        parts.append(graph(['AB','AC','BC','CD'],scale=1.15))
        parts.append('@par Edges allow shared pools. A pool must be a clique. G stays fixed.\n@column{0.48@textwidth}@textbf{Unresolved-pair graph H}\\[4mm]\n'.replace('@',b))
        parts.append(graph(all_edges,scale=1.15))
        parts.append('@par H starts complete. Delete pairs when a chosen pool separates them.@end{columns}\n@vfill@small Illustrative G. The public-data experiment assumes complete compatibility.\n'.replace('@',b))
    elif item['kind']=='greedy':
        parts.append('@begin{columns}[T]\n'.replace('@',b))
        for title,edges,chosen in [('Initially: 6 pairs',all_edges,()),('After {A,B}: 2 pairs',['AB','CD'],('A','B')),('After {A,C}: 0 pairs',[],('A','C'))]:
            parts.append('@column{0.32@textwidth}@small@textbf{'.replace('@',b)+esc(title)+'}'+b+'par'+graph(edges,chosen,0.85))
        parts.append('@end{columns}@vfill Add singleton @texttt{@{D@}} for coverage.\\[2mm]\nSignatures: A=110, B=100, C=010, D=001.\\[2mm]\n@small Four mutually compatible specimens, capacity T=2. Illustrative greedy choices.\n'.replace('@',b))
    elif item['kind']=='pipeline':
        parts.append('@begin{center}@begin{tikzpicture}[node distance=4cm,every node/.style={draw=ink,fill=soft,minimum width=2.7cm,minimum height=1.2cm}]\n@node (pd) at (0,0) {PD};@node (gi) at (4.4,0) {GI};@node (kg) at (8.8,0) {kGEM};\n@draw[-{Latex}] (pd)--(gi);@draw[-{Latex}] (gi)--(kg);@end{tikzpicture}@end{center}\n'.replace('@',b))
        parts.append('@begin{itemize}\n'.replace('@',b))
        for line in item['body']:parts.append(b+'item '+esc(line)+'\n')
        parts.append('@end{itemize}\n@vfill k = W times the number of specimens in the union of two pools.\n'.replace('@',b))
    elif item['kind']=='table':
        cols=len(item['headers'])
        parts.append(b+'small\n'+b+'renewcommand{'+b+'arraystretch}{1.12}\n'+b+'begin{tabularx}{'+b+'textwidth}{'+('X'+'r'*(cols-1))+'}\n'+b+'toprule\n')
        parts.append(' & '.join(b+'textbf{'+esc(v)+'}' for v in item['headers'])+b+b+'\n'+b+'midrule\n')
        for row in item['rows']:parts.append(' & '.join(esc(v) for v in row)+b+b+'\n')
        parts.append(b+'bottomrule\n'+b+'end{tabularx}\n')
        if item.get('footer'):parts.append(b+'vfill\n'+b+'small '+esc(item['footer'])+'\n')
    else:
        parts.append(b+'begin{itemize}\n'+b+'setlength{'+b+'itemsep}{3mm}\n')
        for line in item['body']:parts.append(b+'item '+esc(line)+'\n')
        parts.append(b+'end{itemize}\n')
        if item.get('footer'):parts.append(b+'vfill '+b+'small '+esc(item['footer'])+'\n')
    parts.append(b+'note{'+esc(item['note'])+'}\n'+b+'end{frame}\n')
parts.append(b+'end{document}\n')
(p/'main.tex').write_text(''.join(parts).replace(b+'[4mm]',b+'par'+b+'vspace{4mm}').replace(b+'[2mm]',b+'par'+b+'vspace{2mm}'))
notes=['# Presenter notes\n\nA roughly 12-minute presentation. All result slides use the new 300-record subset.\n']
for i,item in enumerate(slides,2):notes.append(f"\n## Slide {i}: {item['title']}\n\n{item['note']}\n")
(p/'SPEAKER_NOTES.md').write_text('\n'.join(notes))
