"""Build the follow-up notes using Pandoc 3 and Tectonic."""
from pathlib import Path
import re
import subprocess
import tempfile
import shutil

here = Path(__file__).resolve().parent
parts = [
 ("growth", "Growth estimates and local monodromy"),
 ("zeros", "Interpolation, the determinant tail and zeta values"),
 ("Certificate", "Enclosing a complex zero and its action"),
 ("Local_powers", "Powers of the operator at a simple zero"),
 ("local_error", "The square-lattice period in a local correction"),
 ("branch", "The selected branch and its turning profile"),
 ("resonance", "Two signs at the exponential scale"),
 ("wiener", "A conditional frequency theorem for averages"),
 ("oscillation", "Optimal order of sign changes on progressions"),
 ("arithmetic", "Application to the arithmetic classes"),
 ("mean", "A frequency test using the mean of just one sign"),
]
base = "https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/research/ncv-orthogonality-hamilton/research/fiber-rectangle/negative-cycles/core/finite/oscillation/"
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
{\small\color{muted}The numbered parts are self-contained supplements with local section numbering. References to pages 2--10 of the sign-interval note refer to the separate \href{"""+base+r"""Bracket_sign_intervals.pdf}{twelve-page paper}. See the \href{"""+base+r"""README.md}{project record} for scripts and verification instructions.}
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
    name = "Actions_and_sign_changes"
    tmp = Path(folder)
    (tmp/(name+".tex")).write_text(src)
    subprocess.run(["tectonic","--keep-logs",name+".tex"],check=True,cwd=tmp)
    shutil.copyfile(tmp/(name+".pdf"),here/(name+".pdf"))
    for line in (tmp/(name+".log")).read_text().splitlines():
        if any(word in line for word in ("Overfull","Undefined","undefined","Missing character")):
            print(line)
