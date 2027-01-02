"""Quantum phase identification on K_{2,s}. Python 3, no packages.
The finite calculation uses a birth-and-death chain on even weights.
The reference law is uniform on even subsets. All results here are
classical computations of measurement probabilities, not device data.
"""
import math,csv,sys
from fractions import Fraction
from itertools import combinations
from collections import Counter

def exact(s):
    pairs=[(1<<i)+(1<<j) for i,j in combinations(range(s),2)]
    dist=Counter([0])
    obj=Counter([0])
    for t in range(9):
        assert sum(dist.values())==sum(obj.values())==len(pairs)**t
        assert all((v.bit_count()&1)==0 for v in dist)
        for y,k in dist.items():
            d=y.bit_count()
            assert k*math.comb(s,d)==obj[d]
        assert sum(k*k for k in dist.values())*(2**s)==sum(math.comb(s,i)*(len(pairs)-2*i*(s-i))**(2*t) for i in range(s+1))
        a=Counter()
        b=Counter()
        for y,w in dist.items():
            for j in pairs: a[y^j]+=w
        for d,w in obj.items():
            b[d+2]+=math.comb(s-d,2)*w
            b[d]+=d*(s-d)*w
            b[d-2]+=math.comb(d,2)*w if d>=0 else 0
        dist,obj=a,+b
def recurrence(s,ts):
    from math import lgamma, log, exp, sqrt, fsum
    T=max(ts)
    ref=[exp(lgamma(s+1)-lgamma(d+1)-lgamma(s-d+1)-(s-1)*log(2)) for d in range(0,s+1,2)]
    total=fsum(ref)
    assert abs(total-1)<1e-9
    ref=[x/total for x in ref]
    a,b,c=([] for _ in range(3))
    for d in range(0,s+1,2):
        a.append((s-d)*(s-d-1)/(s*(s-1)))
        b.append(2*d*(s-d)/(s*(s-1)))
        c.append(d*(d-1)/(s*(s-1)))
    count=len(a)
    g=[1.]+[0.]*(count-1)
    out={}
    for t in range(T+1):
        if t in ts:
            assert abs(fsum(g)-1)<2e-9
            val=fsum(sqrt(x*y) for x,y in zip(ref,g))**2
            tv=fsum(abs(x-y) for x,y in zip(ref,g))/2
            out[t]=[val,tv]
        if t==T: break
        g=[g[0]*b[0]+g[1]*c[1]]+[g[i]*b[i]+g[i-1]*a[i-1]+g[i+1]*c[i+1] for i in range(1,count-1)]+[g[-2]*a[-2]+g[-1]*b[-1]]
    return out
def main():
    for s in range(3,11):exact(s)
    print("exact XOR versus recurrence and return moments: PASS")
    with open("profile.csv","w",newline="",encoding="utf-8") as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(["s","target_c","copies","actual_c","Popt","limit","TV","TV_limit"])
        for s in (32,128,512,2048,8192):
            us=[i/8 for i in range(-12,17)]
            ts=[max(0,int((math.log(s)+2*c)*s/8)) for c in us]
            out=recurrence(s,set(ts))
            for u,t in zip(us,ts):
                z=4*t/s-math.log(s)/2
                v,tv=out[t]
                pred=math.exp(-math.exp(-2*z)/4)
                tvl=math.erf(math.exp(-z)/(2*math.sqrt(2)))
                w.writerow([s,u,t,round(z,12),round(v,12),round(pred,12),round(tv,12),round(tvl,12)])
                if u in (-1,0,1):
                    print("s",s,"target",u,"t",t,"P",round(v,9),"asymptotic at actual c",round(pred,9),"TV",round(tv,9))
    print("PASS")
if __name__=="__main__":main()
