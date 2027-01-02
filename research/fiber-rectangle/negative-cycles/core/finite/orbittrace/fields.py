from flint import nmod_poly as poly
import math
def polys(p):
    d=p//2
    def f(i):
        b=[0]*(1+d)
        for k in range(d+1):
            j=i-3*k; l=d-k-j
            if min(l,j)>=0:b[l]=math.comb(d,k)*math.comb(d-k,j)*pow(4,k,p)*pow(-3,-j,p)%p
        return poly(b,p)
    return f(p-1),f(p-2)

def tests(p):
    H,C=polys(p)
    x=poly([0,1],p)
    _,fs=H.factor()
    assert H.degree() == p//6 and H.gcd(C).degree() == 0
    assert H.gcd(H.derivative()).degree() == 0
    seen=set()
    for f,ex in sorted(fs,key=lambda t:(t[0].degree(),repr(t[0]))):
        assert ex==1
        d=f.degree()
        assert f.degree() in (1, 2, 4)
        if repr(f) in seen:continue
        t=poly([(-1)**(d-i)*int(f[i]) for i in range(d+1)],p)
        assert not H%t
        seen.update((repr(f),repr(t)))
        h=x%f
        c=C%f
        assert c
        yield [p,d]+[int(g[i]) for g in (f,h,c) for i in range(d)]


def unpack(s):
    return list(map(int,s.split(',')))


def power(v,p,j,f):
    for _ in range(j):
        v=v**p%f
    return v


def labels(p,lines,count):
    """Check orbits. Yield (monic factor, h, coordinates) for every computed h.
    The last flag says whether to count a separate Frobenius orbit."""
    H,J=polys(p)
    done=poly([1],p)
    for row in tests(p):
        s=next(lines).split()
        d=row[1]
        f=poly(row[2:2+d]+[1],p)
        h=poly(row[2+d:2+2*d],p)
        assert unpack(s[2])==row[2+d:2+2*d] and int(s[0])==p and int(s[1])==d
        v=poly([0,1],p)%f
        assert v==h and not H%f and J%f==poly(row[2+2*d:],p)
        assert len(s)==3+count*(2 if h else 1)
        t=poly([(-1)**(d-i)*int(f[i]) for i in range(d+1)],p)
        values=[None if a=='-' else poly(unpack(a),p) for a in s[3:]]
        for a in values:
            assert a is None or a.degree()<d
        done*=f
        yield f,h,values[:count],True
        if h:
            if f==t:
                e,j=h,0
                while e!=-h:
                    e=(e**p)%f
                    j+=1
                    assert j<d
                for a,b in zip(values[:count],values[count:]):
                    if a is None:
                        assert b is None
                    else:
                        assert power(a,p,j,f)==b
            else:
                done*=t
            yield f,-h,values[count:],f!=t
    assert H==int(H[H.degree()])*done
