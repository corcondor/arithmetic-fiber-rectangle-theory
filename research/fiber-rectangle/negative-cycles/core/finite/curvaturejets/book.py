"""Build the follow-up notes using Pandoc 3 and Tectonic."""
from pathlib import Path
import re
import subprocess
import tempfile
import shutil

here = Path(__file__).resolve().parent
parts = [
 ("cubic","The distinguished root and the contact order at 1728"),
 ("seven","Exact distances in the deformation parameter"),
 ("limit","The limit of the undeformed differences"),
 ("rate","Uniform convergence on the residue-one disk"),
 ("sieve","A joint test at all exponents"),
 ("anchors","Distinct primes and four consecutive differences"),
 ("rays","Finiteness at every fixed multiplier"),
 ("quartic","Simultaneous curvature conditions with quartic twists"),
 ("polygon","Valuations of the full deformation polynomial"),
 ("first","Lower bounds at every exact depth"),
 ("exponent","The local cubic and its elliptic invariant"),
 ("nonautomatic","Transcendence of digit series"),
 ("minus","The dichotomy in every residue class"),
]
base = "https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/research/ncv-orthogonality-hamilton/research/fiber-rectangle/negative-cycles/core/finite/curvaturejets/"
def href(m):
    from posixpath import normpath
    url=m[1]
    if url.startswith("http"):
        return m[0]
    if url.split(".")[0] in dict(parts) and url.endswith(".md"):
        return r"\hyperref[sec:"+url[:-3]+"]"
    return r"\href{https://github.com/"+normpath(base.split("github.com/")[1]+url)+"}"

src = (here/"front.tex").read_text()
for i,(stem,title) in enumerate(parts,1):
    src += r"\noindent\textcolor{sea}{\textbf{%02d}}\quad\hyperref[sec:%s]{%s}\dotfill \pageref{sec:%s}\par"%(i,stem,title,stem)+"\n"
src+=r"""
\vfill
{\small\color{muted}Each part uses local notation and numbering. See the \href{"""+base+r"""README.md}{project record} for scripts and verification instructions.}
"""
for i,(stem,title) in enumerate(parts,1):
    s=subprocess.check_output(["pandoc","--from=markdown+tex_math_dollars-smart","--to=latex","--no-highlight","--wrap=none",str(here/(stem+".md"))],text=True)
    s=re.sub(r'\\label\{[^}]+\}','',s)
    s=re.sub(r'\\href\{([^}]+)\}',href,s)
    section=s.splitlines()[0][len(r"\section{"):-1]
    s=s.split("\n",1)[1]
    src += r"\clearpage\phantomsection\label{sec:%s}\pdfbookmark[1]{%s}{part%d}"%(stem,title,i)
    src += r"{\sffamily\bfseries\color{sea}PART %02d\par}\vspace{4pt}{\raggedright\LARGE\bfseries "%i+section+r"\par}\vspace{4pt}"+"\n"
    src += s+"\n"
src += r"\end{document}"
with tempfile.TemporaryDirectory() as folder:
    name = "Cubic_contacts_and_seven"
    tmp = Path(folder)
    (tmp/(name+".tex")).write_text(src)
    subprocess.run(["tectonic","--only-cached","--keep-logs",name+".tex"],check=True,cwd=tmp)
    shutil.copyfile(tmp/(name+".pdf"),here/(name+".pdf"))
    for line in (tmp/(name+".log")).read_text().splitlines():
        if any(word in line for word in ("Overfull","Undefined","undefined","Missing character")):
            print(line)
