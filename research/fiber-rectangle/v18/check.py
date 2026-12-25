"""Exact smoke tests and a fully public example of sharpness and lift obstruction."""
from collapse import *
from classify import analyse
from random import Random
if not __debug__: raise RuntimeError("Enable assertions")
def test():
 # Two gates (y0+x0)(y1+x1), (y2+x0)(y3+x1); order of low columns is x0,x1,x0+x1.
 Y=[sum(1<<a for a in range(16)if a>>i&1)for i in range(4)]
 d=dict(rows=list(range(16)), O=[[b,a,a^b]for a,b in (Y[:2],Y[2:])], T=[1,2])
 opts,L=analyse(d,[0,1])
 assert sorted(opts)==[[1,2],[1,3],[2,3]]
 # Each exchanged basis produces the same high-high defect, in the other output.
 cross=(Y[0]&Y[3])^(Y[1]&Y[2])
 assert rank([65535]+Y+[cross])==6
 assert cross==(Y[0]&Y[1])^(Y[2]&Y[3])^((Y[0]^Y[2])&(Y[1]^Y[3]))
 print('full Boolean table modulo affine terms: 1 basis')
 # Width test: add one retained function which vanishes on the 16 x 4 rectangle.
 # On the 65th point, extend the six input bits by zero.
 X=[sum(1<<(4*y+x) for y in range(16) for x in range(4) if x>>j&1)for j in range(2)]
 V=[sum(1<<(4*y+x) for y in range(16)for x in range(4)if y>>j&1)for j in range(4)]
 F=[(1<<65)-1,1<<64]
 ab=[V[0]^X[0],V[1]^X[1]];cd=[V[2]^X[0],V[3]^X[1]]
 target=[ab[0]&ab[1],cd[0]&cd[1]]
 half=[V[0]^V[2]^X[0],V[1]^V[3]^X[1]]
 sizes=[]
 for pair in opts:
  controls={1:ab,2:cd}
  if 3 in pair:
   missing=3-next(i for i in pair if i!=3)
   controls[3]=controls.pop(missing)
   controls[3-missing]=half
  r=target.copy()
  for t,(a,b) in controls.items():
   for j in ids(t):r[j]^=a&b
  P=F+[v for u in controls.values() for v in u]+r
  def reg(Q):return [z&((1<<64)-1) for z in Q]
  bound=rank(reg(P))+rank(F)-rank(reg(F))
  assert rank(P)==bound
  sizes.append(bound)
 assert sorted(sizes)==[6,7,7]
 print('simultaneous dimensions',sorted(sizes))
 # Test the single-gate Koszul formula for all nonzero pairs up to width five.
 count=0
 for w in range(2,6):
  for a,b in combinations(range(1,1<<w),2):
   A=[[3*(r>>j&1) for j in range(w)]for r in [a,b]]
   for p in range(w):
    r,bound,q=wedge(A,p)
    assert r==bound and q==1
    count+=1
 print('exterior ranks checked',count)
 # Compare all subspaces in each low slice with direct enumeration for small tensors.
 rng=Random(20261226)
 for w in range(1,5):
  for h in range(1,7):
   A=[[rng.randrange(8)for i in range(w)] for j in range(h)]
   C=atlas(A);B=[sum(t<<(30*j)for j,t in enumerate(row))for row in A]
   for t in range(1,8):
    ok=[v for v in range(1,1<<w)if rank(B+[sum(t<<(30*j)for j in ids(v))])==rank(B)]
    assert ok==C.get(t,[])
 print('complete enumeration checks passed')
if __name__=='__main__':test()
