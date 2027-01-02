from flint import fmpz_mat as Mat,fmpz
from math import log,comb
import sys,time,random
from pathlib import Path
from sympy import primerange
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
from localnodes import data
def make(e,K,d):
 rows=data(e)
 out=[];n=d+1
 for p,L in rows.items():
  def score(k):
   return n*k-sum(k-j*B for B,_ in L for j in range((k+B-1)//B))
  k=max(range(K+1),key=score)
  if k==0: continue
  spec=sorted([(k-j*B,j,w) for B,w in L for j in range((k+B-1)//B)], reverse=True)
  assert len(spec)<n
  out.append((p,k,spec,score(k)))
 return out
def update(Mat0,spec,p,k,n):
 P=p**k
 ev=Mat([[0 if i<j else comb(i,j)*pow(w,i-j,P)%P for i in range(n)] for h,j,w in spec])
 R=(ev * Mat(n,n,[v%P for v in Mat0]).transpose()).tolist()
 L=[[int(x%P) for x in l] for l in R]
 slots=list(range(n));pivot=[]
 for r,(h,j,w) in enumerate(spec):
  m=p**h
  col=next(i for i in slots if L[r][i]%p);slots.remove(col);pivot.append(col)
  inv=pow(L[r][col],-1,m)
  L[r]=[x*inv%m for x in L[r]]
  for t in range(r+1,len(spec)):
   z=L[t][col];M=p**spec[t][0]
   if z:L[t]=[(v-a*z)%M for v,a in zip(L[t],L[r])]
 U=[[int(i==j) for j in range(n)] for i in range(n)]
 for r in reversed(range(len(spec))):
  m=p**spec[r][0];col=pivot[r]
  for i in range(n):
   if i==col:U[i][col]=m
   else:U[i][col]=-sum(a*b for a,b in zip(U[i],L[r]))%m
 return Mat(U)*Mat0
def seek(e,K,d,goal):
 start=time.time();n=d+1;out=make(e,K,d);random.Random(19).shuffle(out)
 size=sum((n*k-score)*log(p) for p,k,s,score in out)
 cap=sum(score*log(p) for p,k,s,score in out)/n/(2*K+d/2)/log(10)
 print('target',goal,'capacity',cap,'time',time.time()-start,flush=True)
 M=Mat([[int(i==j) for j in range(n)] for i in range(n)]);acc=0;Q=1
 out=[line for line in out if line[2]]
 for step,(p,k,spec,score) in enumerate(out,1):
  M=update(M,spec,p,k,n)
  acc+=(n*k-score)*log(p)
  h=round(goal*log(10,2)*acc/size*16)
  old=[(h*j)//16 for j in range(n)]
  top=max(v.bit_length()+old[i%n] for i,v in enumerate(M) if v)
  cut=[fmpz(2)**abs(c+400-top) for c in old]
  reduced=Mat(n,n,[(v//cut[i%n] if old[i%n]+400<top else v*cut[i%n]) for i,v in enumerate(M)])
  m,T=reduced.lll(transform=True,delta=.75,eta=.55)
  if not m[0,0] and not any(m[0,j] for j in range(n)):raise Exception('precision')
  M=T*M
  if step%40==0:print(step,len(out),top,round(time.time()-start,2),flush=True)
 Q=1
 for p,k,spec,score in make(e,K,d):Q*=p**k
 X=10**goal
 for j in range(n):
  c=[int(M[j,i]) for i in range(n)]
  lim=(X*(X+1))**K*sum(abs(v)*X**i for i,v in enumerate(c))
  if lim>=Q:continue
  for a in range(2,1000):
   if all(sum(v*pow(t,i,a) for i,v in enumerate(c))%a for t in range(a)):
    X2=10*X
    if (X2*(X2+1))**K*sum(abs(v)*X2**i for i,v in enumerate(c))>=Q*2**K: continue
    Path(f'proof{e}.txt').write_text(' '.join(map(str,[e,K,d,goal+1,a]))+'\n'+'\n'.join(map(str,c))+'\n')
    print('done',a,goal+1,flush=True);return
 print('NO',flush=True)
if __name__=='__main__':seek(*map(int,sys.argv[1:]))
