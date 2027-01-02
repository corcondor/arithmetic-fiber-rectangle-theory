from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"ternary"))
import ternary as t
import jets,sys
from flint import fmpz_mod_poly_ctx,fmpz_mod_poly
def ring(e):
    t.M=5**e
    t.F=fmpz_mod_poly_ctx(t.M)
    t.T=t.F([0,1])
    t.U=1-t.T
    t.t=t.R(t.U)
t.nmod_poly_orig=t.nmod_poly
def new(self,u,ord=0):
    self.u=u if isinstance(u,fmpz_mod_poly) else t.F([u%t.M])
    self.b=ord
    if not self.u:
        self.b=0
        return
    if not self.u[0]:
        i=1
        while not self.u[i]:i+=1
        self.u=self.u.right_shift(i)
        self.b+=i
t.R.__init__=new
t.ring=ring
jets.series(2,int(sys.argv[1]))
