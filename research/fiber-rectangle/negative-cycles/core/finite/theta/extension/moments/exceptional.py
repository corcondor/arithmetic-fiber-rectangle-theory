from check import *
totals={}
for p in range(11,104,2):
    if any(p%d==0 for d in range(3,int(p**.5)+1,2)):continue
    totals[p]=0
    M=9*p
    V,inv=units(p,M)
    K,beta=data(M,p**(V[-1]+2))
    print('p',p)
    for r in range(1,p-1):
        n=N(r,K,p,p)
        if n[p]==n[1]:n=N(r,K,3*p,p)
        h=[(n[i*p]-n[i])*pow(i,-1,p)%p for i in range(1,len(n)//p+1)]
        j=next(i+1 for i,d in enumerate(h) if d)
        s=h[j-1]
        C=sample(p,r,j,0,0,s,2,K,beta,V,inv)
        if C%p and j==1:continue
        print(' r,j,s',r,j,s)
        for b in range(j):
            div=p if b==0 and C%p==0 else 1
            deg=j if div==p else b
            ys=[sample(p,r,j,b,q,s,2,K,beta,V,inv) for q in range(deg+1)]
            assert all(y%div==0 for y in ys)
            T=[(y//div)%p for y in diff(ys)]
            roots=[q for q in range(p) if not sum(d*comb(q,i) for i,d in enumerate(T))%p]
            assert not roots or len(T)<=3 and all((T[1]+(T[2]*(2*q-1)*pow(2,-1,p) if len(T)==3 else 0))%p for q in roots)
            totals[p]+=len(roots)
            print(' b,div,Newton,roots',b,div,T,roots)
assert sum(totals.values())==44
print(totals)
print("PASS")
