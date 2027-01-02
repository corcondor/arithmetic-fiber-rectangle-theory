"""Opposite signs in full fibres. Verify the interpolation at extra points
using Taylor coefficients and Sylvester matrices instead of differentiating."""
import hashlib
from flint import nmod_poly as P, nmod_mat as Mat
from sympy import primerange
from build import run

# u values. First square, then nonsquare.
FIBRES = {
    13: (2, 1),
    19: (4, 1),
    31: (5, 1),
    43: (13, 1),
    61: (2, 1),
    67: (2, 1),
    73: (1, 2),
    97: (8, 1),
    103: (1, 2),
    109: (1, 2),
    127: (1, 2),
    139: (3, 1),
    151: (1, 2),
    157: (1, 2),
    163: (1, 2),
    181: (1, 3),
    193: (1, 2),
    199: (1, 5),
    211: (1, 2),
    223: (1, 4),
    229: (1, 2),
    241: (1, 2),
}


def taylor(p,u,r,v):
    a=[r,v]
    prev=0
    for i in range(p):
        sq=sum(a[h]*a[i-h] for h in range(i+1))%p
        b=(2*a[i]-2*u*sq-2*prev)%p
        if i<p-2:
            a.append(b*pow((i+1)*(i+2),-1,p)%p)
        elif i==p-2:
            first=b  # (p-2)! = 1
        prev=sq
    return first,(-b)%p   # (p-1)! = -1


def interpolate(p,row):
    f=P([],p)
    x=P([0,1],p)
    b=P([1],p)
    for i,a in enumerate(row):
        f+=b*((a-int(f(i)))*pow(int(b(i)),-1,p)%p)
        b*=x-i
    return f


def independent(p,u,r):
    m=(p+2 if p%6==1 else p-2)//3
    rows=[]
    for y in zip(*(taylor(p,u,r,v) for v in range(m+1))):
        f=interpolate(p,y)
        a=[int(f[i]) for i in range(m,-1,-1)]
        rows.extend([0]*i+a+[0]*(m-i-1) for i in range(m))
    return int(Mat(rows,p).det())


def certify(fibres,octets):
    z=iter(run("resultant",([p,*pair,0] for p,pair in fibres.items())))
    print("p degree_without_zero u(+) disc(+) u(-) disc(-) SHA256 of both coefficient lists"+(" (uint16 little-endian)" if octets==2 else ""))
    for p,pair in fibres.items():
        digest=hashlib.sha256()
        out=[p,1+p*(p//6)]
        for u,sgn in zip(pair,(1,-1)):
            data=list(map(int,next(z).split()))
            assert all(0<=v<p for v in data)
            digest.update(b"".join(x.to_bytes(octets,"little") for x in data))
            f=P(data,p)
            assert f.degree()==out[1]+1 and not f[0] and f[1]
            d=int(f.discriminant())
            assert pow(d,p//2,p)==sgn%p
            # Check discriminants via an ordinary resultant of a monic polynomial.
            g=f*pow(int(f[f.degree()]),-1,p)
            n=g.degree()
            assert (int(g.resultant(g.derivative()))*(-1)**(n*(n-1)//2)*
                    pow(int(f[n]),2*n-2,p))%p==d
            nonzero=0
            for r in range(1,p):
                if r<=2 or not nonzero:
                    check=independent(p,u,r)
                    assert int(f(r))==check
                    nonzero+=bool(check)
                else:
                    break
            assert nonzero
            out.extend([u,d])
        print(*out,digest.hexdigest(),flush=True)
    assert next(z,None) is None


if __name__=="__main__":
    assert list(FIBRES)==[p for p in primerange(13,258) if p%6==1 and p not in (37,79)]
    certify(FIBRES,1)
