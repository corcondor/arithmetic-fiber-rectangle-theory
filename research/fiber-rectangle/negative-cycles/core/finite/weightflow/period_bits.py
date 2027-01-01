"""Binary carries in a period, independently of the Lie test.
Regenerate the parity automaton, ordinary coefficients and counting recurrence.
No numerical fitting. Python 3.10+.
"""
from math import comb
from moving import catalan, plain_period

if not __debug__:
    raise RuntimeError("Enable assertions")


def new(mask, bit):
    out=0
    for i in range(12):
        if not (mask>>i)&1:
            continue
        h,w,low=i//6,(i//2)%3,i%2
        for e in range(bit+1):
            if (h^e)&low:
                continue
            z=bit-w
            a,b,c=h*(1-e),e+(z<0),z%2
            out ^= 1<<(6*a+2*b+c)
    return out


def machine():
    S=[64]
    rows=[]
    for mask in S:
        row=[]
        for bit in (0,1):
            nm=new(mask,bit)
            if nm not in S:
                S.append(nm)
            row.append(S.index(nm))
        rows.append(row)
    good=[(x^(x>>1))&1 for x in S]
    return S,rows,good


S,R,G=machine()


def hit(m):
    s=0
    while m:
        s,m=R[s][m%2],m//2
    return G[s]


def submask(m):
    y,k=0,(m-1)&m
    while k>0:
        if 2*k<=m and not (2*(m-2*k))&(k-1):
            y^=1
        k=(k-1)&m
    return y


def lowbits(N,B):
    """Coefficient of (1-y)^k from the quadratic equation, then
    multiply by F(16 t^2)^k via its ballot coefficients.
    Neither digit formula nor triangular inversion is used here.
    """
    mod=1<<B
    p=[0]*(N+1)
    f=catalan(N)
    prev2=[1]+[0]*N
    prev=[1]+[(-a)%mod for a in f[:N]]
    c=1
    for k in range(1,N+1):
        c=c*(4*k-2)//k
        factor=(c//2)**2%mod
        for j in range(min((N-k)//2,(B-1)//4)+1):
            b=(k*comb(2*j+k,j)//(2*j+k)*16**j*factor)%mod
            if b:
                for h in range(N-k-2*j+1):
                    p[h+k+2*j]+=prev[h]*b
        prev2,prev=prev,[1]+[(prev[i]-prev2[i-1])%mod for i in range(1,N-k)]
    return [v%mod for v in p]


def run():
    for i,(s,r,g) in enumerate(zip(S,R,G)):
        print("state mask next0 next1 accept",i,s,*r,g)
    assert sum(G)==3 and len(S)==9
    counts=[]
    v=G
    for k in range(65):
        counts.append(v[0])
        v=[v[i]+v[j] for i,j in R]
    # Characteristic denominator (1-z)(1-2z+z^3-z^4-z^5).
    den=(1,-3,2,1,-2,0,1)
    assert [sum(x*counts[i-j] for j,x in enumerate(den) if i>=j)
            for i in range(65)]==[0,0,1,0,1,1]+[0]*59
    print("Counts 0..20",*counts[:21])
    print("Count 64",counts[64])
    N,B=4096,16
    p=lowbits(N,B)
    assert p[1:99]==[a%(1<<B) for a in plain_period(catalan(97))]
    for m,x in enumerate(p[1:],1):
        b=m.bit_count()
        u=b-2
        assert (x%2)==(m==1 or b==2)
        assert u<0 or x%(1<<u)==0
        assert (u>=0 and (x>>u)&1)==hit(m)==submask(m)
        if b==1 and m>=4:
            assert x%4==2
    print("Direct mod 2^16, parity, carry and submask tests:",N)
    print("Exact power series comparisons:",98)
    for e in range(1,13):
        c=sum(hit(m) for m in range(1,1<<e))
        h=sum(v%2 for v in p[1:1<<e])
        assert c==counts[e] and h==1+comb(e,2)
        print("bits, lower bound hits, odd:",e,c,h)
    print("Special masks at 2^k-1:",*(hit((1<<k)-1) for k in range(1,21)))
    assert all(hit((1<<i)-1)==(i%2==0) for i in range(1,201))
    print("PASS")


if __name__=="__main__":
    run()
