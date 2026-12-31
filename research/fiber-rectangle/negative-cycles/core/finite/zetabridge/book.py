"""Build the follow-up notes using Pandoc 3 and Tectonic."""
from pathlib import Path
import re
import subprocess
import tempfile
import shutil

here = Path(__file__).resolve().parent
parts = [
 ("cubic", "The cubic law and exact reconstruction"),
 ("diagonal", "Recovery from high odd weights"),
 ("discontinuity", "The rescaled determinant and the unscaled limit"),
 ("seven", "The second digit on eight arithmetic classes"),
 ("fixed", "Unbounded multipliers at fixed depth"),
 ("branching", "A uniform count at every fixed depth"),
 ("graph7", "Counting the successes of the second-digit test"),
 ("frobenius", "The cubic and the ordinary curvature test"),
 ("shifts", "Simultaneous discrepancies at many shifts"),
 ("logarithms", "Separating shifts by linear forms in logarithms"),
]
base = "https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/research/ncv-orthogonality-hamilton/research/fiber-rectangle/negative-cycles/core/finite/zetabridge/"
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
    name = "Zeta_variation_and_seven"
    tmp = Path(folder)
    (tmp/(name+".tex")).write_text(src)
    subprocess.run(["tectonic","--only-cached","--keep-logs",name+".tex"],check=True,cwd=tmp)
    shutil.copyfile(tmp/(name+".pdf"),here/(name+".pdf"))
    for line in (tmp/(name+".log")).read_text().splitlines():
        if any(word in line for word in ("Overfull","Undefined","undefined","Missing character")):
            print(line)
