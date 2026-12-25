from collapse import *
def analyse(d,I):
 A=gates(d,I)
 n=len(d['rows']);w=len(A[0]);pack=lambda r:sum(x<<(j*30)for j,x in enumerate(r))
 S=list(table(map(pack,A)).values())
 planes={t:v for t,v in atlas(A).items() if len(v)>=3}
 assert all(len(a)==3 for a in planes.values()) and len(S)==len(I)*2
 print('candidate planes',len(planes),'need',len(I))
 pool={t:[sum(t<<(30*i)for i in ids(v))for v in L[:2]] for t,L in planes.items()}
 keep=set(pool);options=[]
 for t in pool:
  if rank(v for x in pool if x!=t for v in pool[x])==len(S):keep.remove(t)
 for trial in combinations(set(pool)-keep,len(I)-len(keep)):
  T=sorted(keep.union(trial));B=[v for t in T for v in pool[t]]
  if rank(B)==len(S):options.append(T)
 print('bases',len(options),len(keep))
 return options,planes
