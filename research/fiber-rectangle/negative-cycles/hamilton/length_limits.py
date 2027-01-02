"""Check the endpoint formulas of lengths.tex. Only standard Python required."""
from decimal import Decimal as D, getcontext

if not __debug__:
    raise RuntimeError("Enable assertions")
getcontext().prec=44
ONE=D(1)
ZERO=D(0)
EPS=D("1e-37")


def factor(s,a):
    return (1-2*s*a+s*a*a)*(2*s*a).exp()


def endpoints(s,L):
    """Return both sign means and a minimizing list for 1/2 < s < 1."""
    assert ZERO<s<=ONE and L>=ZERO
    base=(-2*s*L).exp()
    if s==1:
        return max(ZERO,1-L)**2,base,[]
    q=int(L)
    hi=base*max(ONE,factor(s,ONE))**q*max(ONE,factor(s,L-q))
    if 2*s<=1 or not L:
        return base,hi,[]
    tau=(1-s)/s
    beta=1-tau.sqrt()
    alpha=1-tau
    n=int(L/beta)
    # Test a few extra integer candidates to tolerate round-off at integers.
    bag=[]
    for j in range(1,max(1,n+1)+1):
        a=L/j
        if a<=alpha+EPS:
            bag.append((base*factor(s,a)**j,(a,)*j))
    for p in range(1,n+2):
        b=p+1-L
        disc=b*b-4*p*tau
        if disc<-EPS:
            continue
        for root in {-1,1}:
            x=(b+root*max(ZERO,disc).sqrt())/2
            y=(b-x)/p
            u,v=1-x,1-y
            if min(u,beta-u,v-beta,alpha-v)<-EPS:
                continue
            assert abs(x*y-tau)<EPS and abs(u+p*v-L)<EPS
            bag.append((base*factor(s,u)*factor(s,v)**p,(u,)+(v,)*p))
    lo,atoms=min(bag)
    return lo,hi,atoms


def discrete(s,unit,M):
    """Independently optimize products over all lists on a mesh, unused mass allowed."""
    w=[factor(s,D(i)/unit) for i in range(unit+1)]
    lo=[ONE]*(M+1)
    hi=[ONE]*(M+1)
    for u in range(1,unit+1):
        for z in range(u,M+1):
            lo[z]=min(lo[z],lo[z-u]*w[u])
            hi[z]=max(hi[z],hi[z-u]*w[u])
    return lo,hi


if __name__=="__main__":
    unit=100
    cases=0
    for i in (1,10,25,40,49,50,51,54,60,66,70,75,80,90,95,99,100):
        s=D(i)/100
        a,b=discrete(s,unit,4*unit)
        for j in (0,1,5,10,20,40,50,60,65,66,67,70,75,80,90,99,100,101,
                  120,135,150,160,190,200,220,250,300,330,375,400):
            L=D(j)/unit
            g,h,t=endpoints(s,L)
            low,high=(a[j]*(-2*s*L).exp(),b[j]*(-2*s*L).exp())
            cases+=1
            assert -EPS<=g<=h+EPS<=1+2*EPS
            assert abs(high-h)<EPS and low+EPS>=g and low-g<D("0.004")
            if s==D("0.75") and L in (D("0.70"),ONE):
                expected=D(507)/1600 if L<1 else D(49)/256
                assert abs(g-expected)<EPS
                print("s",s,"L",L,"lo","%.10f"%g,"hi","%.10f"%h,
                      "minimizing degrees",["%.9f"%x for x in t])
            if 2*s<=1 or s==1:
                assert abs(g-low)<EPS
    print("grid comparisons",cases,"step 1/%s"%unit)
