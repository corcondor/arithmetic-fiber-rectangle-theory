"""Hasse labels and obstructions for r = -1/6. The last column is the number
of distinct labels left after the test through degree six."""
from sympy import primerange
from fields import tests, labels
from build import run


def results():
    primes=list(primerange(13,258))
    lines=iter(run("spectral",(row for p in primes for row in tests(p))))
    total=0
    witnesses=[]
    for p in primes:
        n=z4=z6=0
        for f,h,vals,add in labels(p,lines,7):
            if not add:
                continue
            w1,w3,a,b,T,r4,r6=vals
            assert w1 and (5*w1*(T-b-4*a)+192*w3)%f==0
            n+=f.degree()
            if not r4:
                assert r6 is not None
                z4+=f.degree()
                if not r6:
                    z6+=f.degree()
                witnesses.append((p,str(h),str(r6)))
            else:
                assert r6 is None
        assert n==p//6 and z6==0
        total+=n
        yield p,n,z4,z6
    assert next(lines,None) is None and total==1026
    assert witnesses==[(19,'0','15'),(181,'128','1')]
    yield "labels",total,"(p,h,R6)",witnesses


if __name__=="__main__":
    print("p labels R4=0 R4=R6=0")
    for row in results():
        print(*row,flush=True)
