"""Regenerate the monochrome sign/gain figure and the regression check."""
import csv
from pathlib import Path
from decimal import Decimal as D, getcontext
getcontext().prec = 44

with open('rows.csv', encoding='utf-8') as f:
    a = list(csv.DictReader(f))
assert len(a)==124
nodes=[]
signs = []
for j, row in enumerate(a):
    m = int(row['m'])
    assert m==j+1
    if j and row['sign']!=a[j-1]['sign']:
        v,w = D(a[j-1]['A_m']),D(row['A_m'])
        nodes.append(D(j)+v/(v-w))
        signs.append(j)
assert signs == [1,2,6,13,24,40,61,87,121]

def fit(i):
    obs = [(D(k),x**(D(1)/3)) for k,x in enumerate(nodes[2:-1],1) if k>=i]
    mu = sum(k for k,x in obs)/len(obs)
    a = sum(x for k,x in obs)/len(obs)
    b = sum((k-mu)*x for k,x in obs)/sum((k-mu)**2 for k,x in obs)
    return b,a-b*mu,(a+b*(7-mu))**3

for i in (1,3):
    print("nodes",i,"through 6. slope, intercept, prediction:",
          *(format(x,'.8f') for x in fit(i)))

p=[r'\begin{tikzpicture}[x=.116cm,y=.285cm,font=\footnotesize]']
for m in range(20,121,20):
    p.append(rf'\draw[gray!45] ({m},0)--({m},14.6);')
for m in [1,20,40,60,80,100,120]:
    p.append(rf'\draw ({m},0)--({m},-.27) node[below]{{$ {m}$}};')
p.append(r'\draw[->] (0,0)--(128,0) node[right]{$m$};')
for y in [0,2,4,6,8,10]:
    p.append(rf'\draw[gray!50] (0,{y}) node[left,black]{{$ {y}$}}--(125,{y});')
p += [r'\node[anchor=west] at (0,11) {消えた桁数};',
      r'\node[anchor=east] at (0,14.5) {$+$};',
      r'\node[anchor=east] at (0,12.6) {$-$};',
      r'\node[anchor=west] at (50,16.2) {$A_m$ の符号};']
for m in signs[2:]:
    p.append(rf'\draw[densely dashed,gray] ({m+.5},11.8)--({m+.5},15.2) node[above,black]{{$ {m}$}};')
for m,row in enumerate(a,1):
    y=14.5 if int(row['sign'])>0 else 12.6
    p.append(rf'\fill ({m},{y}) circle[radius=1pt];')
    n=int(row['gain'])
    if n:
        p.append(rf'\draw ({m},0)--({m},{n});\fill ({m},{n}) circle[radius=1.15pt];')
    if m in [39,121,122]:
        if m==39:
            p.append(r'\node[above right] at (39,10) {$39$};')
        else:
            u,v=(109,5.5) if m==121 else (116,8)
            p.append(rf'\draw[->] ({u},{v}) node[above]{{$ {m}$}}--({m},{n+.45});')
p.append(r'\end{tikzpicture}')
Path('signplot.tex').write_text('\n'.join(p)+'\n', encoding='utf-8')
