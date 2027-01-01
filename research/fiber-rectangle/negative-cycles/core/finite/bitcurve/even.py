"""Verify Hamming reference words and a larger family of even depths."""
from collections import Counter
from jets import parameters, jets, val

if not __debug__:
    raise SystemExit("Enable assertions")


def root(c, width):
    # Unique y==1 mod 4 with y*y==c mod 2**(width+1)
    assert width >= 3 and c%8==1
    y = 1
    k = 2
    while k < width:
        k = min(2*k-1, width)
        m = 1<<k
        y = (y+((c-y*y)//2)*pow(y, -1, m)) % m
    assert (y*y-c) % (2<<width)==0 and y%4==1
    return y


def words(p0,p1,high):
    c = root(5*pow(p0,-1,1<<(high+21)),high+20)
    twice = -5*p1*pow(p0*p0, -1, 1<<65)%(1<<65)
    assert [(val(i-twice)) for i in range(41,48,2)] == [1, 2, 1, 5]
    print("2*slope mod 2^64", twice%(1<<64))
    rec = []
    hist = Counter()
    for b in range(9,high+1):
        D = 1<<b
        for sign in (1,-1):
            r = (sign*c+twice*(D//2))%(4*D)
            assert r%4==sign%4
            k = 20*D+r
            n = min(2*b+1,b+20)
            mask = (1<<n)-1
            z = (k*k*((p0&mask)+((p1*k*D)&mask))-5)&mask
            h = val(z)-1
            assert b+2 <= h < 2*b-2
            hist[h-b-2] += 1
            rec.append((b, r, h))
    assert rec[:4]==[(9,305,12),(9,1231,11),(10,2097,12),(10,975,14)]
    print("last scale",high, "reference words",len(rec), "truncated hits at 2b-2",0)
    print("excess over b+2 and frequency",sorted(hist.items()))
    e = max(hist)
    print("largest excess",e)
    for b,r,h in rec:
        if h==b+2+e:
            print("at",b, "branch",r%4, "valuation",h)
    print("max reference valuation",max(r[2] for r in rec))
    return rec


def wide(p0,p1,high,C):
    # d = 8*l ==40 mod 64. Even-depth test with d<2*C.
    # A zero for b >= 26 requires one of two lifts of k modulo 2^(b+23).
    # For smaller b handle any remaining lift by a direct jet calculation.
    hist=Counter()
    R=jets(105,95)
    high_jets=0
    largest=-100
    lift=-100
    total=0
    base=1<<(high+27)
    pinv = pow(p0,-1,base)
    slope = -p1*pinv**2 % (1<<35)
    for d in range(40,2*C,64):
        l = d//8
        c = root((l*pinv)%base,high+25)
        t = l*slope % (1<<32)
        for b in range(10,high+1):
            D=1<<b
            if C > (1<<(b-4)) and d>=2*(1<<(b-4)):
                continue
            cmax=min(C,1<<(b-4))
            n=b+min(b-3,23)
            mask=(1<<n)-1
            lb=d*D//2
            ub=min(cmax,d)*D
            assert lb < ub <= 1<<n
            assert 10*((2*b+3)+(n+1)-b+2) <= (D//2)
            for sign in (1,-1):
                total+=1
                k=(sign*c+t*(D//2))&mask
                if not(lb<k<ub):
                    continue
                hist[b]+=1
                # The two-term approximation may be exact to extra bits.
                N=min(2*b+3,b+44)
                w=(k*k*(p0+p1*D*k)-l)%(1<<N)
                if not w:
                    assert b<=40
                    m=D*k
                    high_jets+=1
                    f=0
                    for x in reversed(R):
                        f=(f*m+x)%(1<<95)
                    w=(k*k*((m+1)*f//4)-l)%(1<<93)
                    print("sharper",b,d,k,val(w))
                v=val(w)
                largest=max(largest,v-b)
                lift=max(lift,v-2*b)
                assert 10*((2*b+3)+v-b+2) < (D//2)
    print("bound", C, "two signs, total tests",total, "surviving tests",sum(hist.values()))
    print("higher jets",high_jets,"max v(w)-b",largest,"max v(w)-2b",lift)
    print("scales through 26",sorted((i,k) for i,k in hist.items() if i<=26))
    print("number of later scales needing treatment",sum(i>26 for i in hist))



if __name__=='__main__':
    r,e,_=parameters()
    p0,p1=r//4,(r+e)//4%(1<<93)
    assert p0%8==5 and p1%2
    words(p0,p1,8192)
    wide(p0,p1,8192,16384)
