"""Count the joint-bit support at w=3r+2 in three independent ways."""
from collections import defaultdict
from math import sqrt, pi
from walks import supported


def algebraic(K):
    # rho = z*rho + z^2*(1+rho^2)
    rho = [0,0]
    rho2 = [0,0]
    g = [0,0]  # rho/(1-rho)
    l = [0,0]  # z*rho/(1-z*rho)
    c = [0,1]
    for i in range(2,K+1):
        rho.append(rho[-1]+(i==2)+rho2[i-2])
        rho2.append(sum(rho[j]*rho[i-j] for j in range(1,i)))
        g.append(rho[i]+sum(rho[j]*g[i-j] for j in range(1,i)))
        l.append(rho[i-1]+sum(rho[j-1]*l[i-j] for j in range(1,i)))
        c.append(c[-1]+(i==2)+g[i]+2*g[i-1]-l[i-1])
    return c


def transitions(state):
    c,h = state
    for y in range(2):
        x,t = divmod(2*c+y,3)
        if h >= x:
            yield y, x, (t,h+y-x)


def harmonic(state):
    c,h = state
    return max(0,h+1-c)


def reverse(K):
    # Terminal paths by suffix, with no square-root series.
    row = {(0,0):1,(1,1):1,(2,1):1}
    C = [0]*(K+1)
    for k in range(K):
        new = defaultdict(int)
        for st,v in row.items():
            c,h = st
            tr = list(transitions(st))
            assert sum(harmonic(z) for _,_,z in tr)==2*harmonic(st)
            if c==2 and h>=1:
                C[k+1] += v
                if k+2<=K:
                    C[k+2] += v
            if c==1:
                for j in range(min(h,K-2-k)):
                    C[k+3+j] += v
            for y,x,z in tr:
                new[z] += v
        row = new
    return C


def via_digits(r):
    # top to bottom using popcounts, without enumerating terms
    n = (3*r+2)//2
    if r%2==0 and (r-1).bit_count()>(n-1).bit_count():
        return False
    while r:
        if r.bit_count()>n.bit_count():
            return False
        r >>= 1
        n >>= 1
    return True


def brute(K):
    c = [0]*(K+1)
    primary = [0,0,0]
    for r in range(1,1<<K):
        ok = via_digits(r)
        if r<16384:
            assert ok == supported(3*r+2,r)
        if ok:
            c[r.bit_length()] += 1
            primary[(3*r+2)>>K] += 1
    for j in range(1,K+1):
        c[j]+=c[j-1]
    print('direct check 1 <= r <',1<<K, 'three starting states', primary)
    assert primary[2]==2
    return c


def mass(j):
    # Each j-bit cylinder on 0..3 has mass h(state) / 2^(j+1).
    v = [(0,0),(1,1),(2,1)]
    for i in range(j):
        new = []
        for st in v:
            child = [None,None]
            if st is not None:
                for y,x,z in transitions(st):
                    child[y] = z
            new.extend(child)
        v = new
    h = [harmonic(s) if s is not None else 0 for s in v]
    assert sum(h) == 2 << j
    pre = 0
    for i,a in enumerate(h):
        if i >= 3*(1<<(j-1)):
            # CDF y/3 <= G(y) <= y/2
            assert 2*i <= 3*pre and pre <= i
        pre += a
    print('cylinders',len(h),'positive',sum(i>0 for i in h),'max numerator',max(h))


if __name__ == "__main__":
    C = algebraic(320)
    assert reverse(320)==C
    assert brute(20)==C[:21]
    print("counts below successive powers of two",*C[1:21])
    for i in [10,20,40,80,160,320]:
        print(i, C[i], format(sqrt(i)*C[i]/2**i,'.11f'))
    for j in (4,8,12,16):
        mass(j)
    print('liminf, limsup (decimal approximations)',
          format(4/sqrt(6*pi),'.11f'),format(6/sqrt(6*pi),'.11f'))
