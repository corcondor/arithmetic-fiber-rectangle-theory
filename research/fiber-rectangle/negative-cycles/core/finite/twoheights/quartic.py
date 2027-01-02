"""The 64 dyadic classes and the period 40 for the primitive eighth roots."""
from collections import Counter
from math import factorial

if not __debug__:
    raise RuntimeError("Use Python without -O.")


def val(n):
    return (n & -n).bit_length()-1 if n else 10**6


def mul(a,b,q):
    """Monic reduction modulo X^4+1 over Z/q."""
    c=[0]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if i+j<4:
                c[i+j]+=x*y
            else:
                c[i+j-4]-=x*y
    return [x%q for x in c]


def step(j):
    return [j**3,j**2,j,1], j**4+1


def dyadic(B,N):
    """2^ceil(number of odd factors / 4) times the inverse product.

    Eight consecutive factors always have four odd entries. Inside
    a block, accumulate with each odd inverse multiplied by two.
    Divide the raw coefficients exactly before reducing modulo B.
    """
    unit=[1,0,0,0]
    seq={-1:unit}
    v=unit
    for j in (1,0):
        v=mul(v,[j,-1,0,0],B)
        seq[j-3]=v
    v=unit
    for l in range(2,2+N,8):
        q=8*B
        c=v
        for j in range(l,l+8):
            a,b=step(j)
            t=pow(b>>(j%2),-1,q)
            c=mul(c,[t*x for x in a],q)
            divisor=1<<max(0,(j-l+1)//2-1)
            assert all(x%divisor==0 for x in c)
            v=[(x//divisor)%B for x in c]
            seq[j-2]=v
    return seq


def check_two():
    unit=[1,0,0,0]
    M,N,H=64,16,40
    seq=dyadic(2**H,M*N)
    hist=Counter()
    slopes={}
    for a in range(-3,M-3):
        # A scaled block beginning at a+3 repeated in groups
        # of eight, separately from the initial product.
        v=unit
        for l in range(a+3,a+3+M,8):
            c=v
            for j in range(l,l+8):
                r,b=step(j)
                t=pow(b>>(j%2),-1,32)
                c=mul(c,[t*x for x in r],32)
            assert all(x%8==0 for x in c)
            v=[x//8 for x in c]
        assert v==unit
        if a%4==0:
            continue
        row=[seq[a+M*i][3] for i in range(N)]
        bounds=[]
        for n in range(N):
            u=min(val(row[0]),H)
            assert u>=2*n
            bounds.append(u-val(factorial(n)))
            row=[y-x for x,y in zip(row,row[1:])]
        if a<0:
            assert seq[a][3]==0 and bounds[1]<min(bounds[2:]+[N+1])
            slopes[a]=bounds[1]
        else:
            assert bounds[0]<min(bounds[1:]+[N+1])
            hist[bounds[0]]+=1
    print('mod 4 scaled blocks:',M)
    print('constant dominates, valuation histogram:',sorted(hist.items()))
    print('negative anchors, slope valuation:',sorted(slopes.items()))
    assert sum(hist.values())+len(slopes)==48


def check_five():
    unit=[1,0,0,0]
    v=unit
    A=[]
    for j in range(2,42):
        a,b=step(j)
        t=pow(b,-1,5)
        v=mul(v,[t*x for x in a],5)
        if (j-2)%4==0:
            A.append(v[3])
    assert v==unit and all(A)
    print('A(0), A(4), ..., A(36) modulo 5:',A)
    print('All positive indices covered.')


if __name__=='__main__':
    check_two()
    check_five()
