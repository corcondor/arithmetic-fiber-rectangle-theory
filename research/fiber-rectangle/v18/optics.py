"""Rational interval test for three rectangular phase measurements."""
from fractions import Fraction as F
from itertools import combinations,product
from math import factorial
p=17
modes=[z for z in product(range(p),repeat=2)if z!=(0,0)]
def rot(z):a,b=z;return -b%p,a
def can(z):return min(z,rot(z),rot(rot(z)),rot(rot(rot(z))))
def mul(u,v):return ((u[0]*v[0]-u[1]*v[1])%p,(u[1]*v[0]+u[0]*v[1])%p)
def dot(u,v):return (u[0]*v[0]+u[1]*v[1])%p
def atan(r,n):return sum(F((-1)**i,(2*i+1)*r**(2*i+1))for i in range(n))
def bounds():
 # Machin identity. Odd truncation counts bound atan and cos from above.
 lo=16*atan(5,42)-4*atan(239,43);hi=16*atan(5,43)-4*atan(239,42)
 s=10**27;a=F(int(lo*s),s);b=F(int(hi*s)+1,s)
 out=[(0,0)]
 for j in range(1,9):
  def part(pi,n):
   x=2*pi*j/p
   return 2-2*sum((-1)**k*x**(2*k)/factorial(2*k)for k in range(n))
  u=int(part(a,25)*s);v=int(part(b,26)*s)+1
  assert 0<u<v and v-u<20
  out.append((u,v))
 return s,out+out[1:][::-1]
def main():
 S,B=bounds()
 axes=sorted({can(x)for x in modes if dot(x,x)})
 assert len(axes)==64 and axes[0]==(0,1)
 v={x:[tuple(r*t for r,t in zip(B[dot(x,y)],B[dot(rot(x),y)])) for y in modes]for x in axes}
 assert all(sum(u==0 for u,_ in c)==32 for c in v.values())
 def val(A):
  return tuple(min(sum(v[x][j][k]for x in A)for j in range(len(modes)))for k in range(2))
 pair={A:val(A)for A in combinations(axes,2)}
 def loss(A):
  z=[pair[b]for b in combinations(A,2)]
  return tuple(min(x[i]for x in z)for i in range(2))
 cand={A:loss(A)for A in combinations(axes,3)if A[0]==axes[0]}
 peak=max(a for a,b in cand.values())
 win={A for A,(a,b) in cand.items()if b>=peak}
 def equiv(A):
  for a in axes:
   C=[mul(a,x) for x in A]
   for sign in [1,-1]:
    yield tuple(sorted(can((x,y*sign%p))for x,y in C))
 # Multiplication in the group algebra modulo z^17 - 1 makes exact ties decidable.
 def signature(A,erase):
  def h(n):
   d=[0]*p;d[0]+=2;d[n]-=1;d[-n]-=1
   return d
  L=[]
  for C in (combinations(A,2) if erase else [A]):
   for i,y in enumerate(modes):
    if sum(v[x][i][0]for x in C)>erase_bound[1]:continue
    if sum(v[x][i][1]for x in C)<erase_bound[0]:raise AssertionError
    co=[0]*p
    for x in C:
     for j,a in enumerate(h(dot(x,y))):
      for k,b in enumerate(h(dot(rot(x),y))):co[(j+k)%p]+=a*b
    L.append(tuple(co))
  assert L and len(set(L))==1
  return L[0]
 erase_bound=(peak,max(cand[g][1] for g in win))
 assert len({signature(g,True)for g in win})==1
 base=min(win)
 assert len(cand)==1953 and len(win)==90 and sum(a>0 for a,b in cand.values())==1344
 print('candidates',len(cand),'top',len(win),'orbits',len({min(equiv(g))for g in win}))
 second=max(b for A,(a,b)in cand.items()if A not in win)
 assert second<peak
 def num(x):return x/(6*S**2)
 def report(A):return dict(axes=A,before=num(val(A)[0]),after=num(loss(A)[0]))
 prior={A:val(A) for A in cand}
 best=max(a for a,b in prior.values());good={A for A,(a,b)in prior.items() if b>=best}
 erase_bound=(best,max(prior[g][1] for g in good))
 assert len({signature(g,False)for g in good})==1
 tie=max(prior[g][0] for g in win)
 opt={g for g in win if prior[g][1]>=tie}
 assert opt=={w for w in equiv(min(opt)) if w in win}
 assert min(opt)==((0,1),(1,3),(4,5)) and min(good)==((0,1),(1,3),(5,11))
 print('best before among robust ties',report(min(opt)))
 print('survive' ,report(base),'other at most',num(second))
 print('before',report(min(good)),len(good),'orbits',len({min(equiv(g))for g in good}))
 print('rational lower',peak,'denominator',6*S**2)
 print('recover all despite one loss',sum(a>0 for a,b in cand.values()))
if __name__=='__main__':main()
