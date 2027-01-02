"""Exact dual rows, the Hamming test and the observed sign changes.
Python 3.10+, standard library. The signs are never inferred from a fit.
"""
from fractions import Fraction as Q
from math import factorial
from collections import Counter
from decimal import Decimal as Dec, getcontext
from laurent import expand

if not __debug__:
    raise SystemExit("Run with assertions enabled")
getcontext().prec = 42


def v(x):
    if x == 0:
        return 10**6
    if isinstance(x, Q):
        return v(x.numerator)-v(x.denominator)
    return (x & -x).bit_length()-1


def decimal(x):
    return Dec(x.numerator)/Dec(x.denominator)


def row_data(N):
    w, g = [0, 1], [0, 1]
    for i in range(2, N+1):
        w.append(sum(w[i-j]*(1-2*j)*g[j] for j in range(1, i)))
        g.append(sum(j*w[i+1-j]*w[j] for j in range(1,i+1)))
    def op(a):
        return [0]+[sum(j*w[i+1-j]*a[j] for j in range(1,i+1)) for i in range(1,N+1)]
    f = op(op(g))
    sq = [0,0]+[sum(w[j]*w[i-j] for j in range(1,i)) for i in range(2,N+2)]
    K = [0]+[sum(w[j]*sq[i-j+2] for j in range(1,i+1)) for i in range(1,N+1)]
    for m in range(1,N+1):
        assert v(f[m]) == m.bit_count()-1
        beta = [0]*m+[Q(1)]
        for k in range(m-1,0,-1):
            beta[k] = Q(2*k*k,m-k)*sum(
                (j+1)*K[j-k]*beta[j] for j in range(k+1,m+1))
        terms = [beta[k]*f[k] for k in range(1,m+1)]
        c = sum(terms)
        L = (4**(m-1))*factorial(m-1)*c
        assert L.denominator == 1 and L
        assert f[m] != 0
        vals = [v(a)+1-m.bit_count() for a in terms]
        yield m,int(L),2**m*c/factorial(2*m),abs(c)/max(map(abs,terms)),vals,K,f


def bit_test(m):
    b, q = v(m), v(m+1)
    J = 1 << (2*b+q+3)
    t, R = divmod(m,J)
    bits = max(1,(t//2).bit_length())
    residue = expand(bits+3,m)[0].get(0,0)
    assert residue%8 == 4
    u = (m>>b)**2*((m+1)>>q)*(residue//4)
    eta = (t-(u+1)//2) % (1<<bits)
    X = t//2
    distance = (X^eta).bit_count()
    defect = (X & ~eta).bit_count()
    assert 2*defect == distance + X.bit_count()-eta.bit_count()
    eps = int(2*R >= J)
    low = [] if defect else sorted([R]+([R-J//2] if eps else []))
    exact = not defect and not (eps and eta & 1)
    return J,t,R,eps,X,eta,defect,low,exact


def census(N=124):
    groups = Counter()
    odd_tie, flips, turn = [], [], []
    exact_count = 0
    As, LL = [Q(0)], [0]
    print("m,J,t,R,epsilon,X,eta_low,defect,sharp,vh,min_val,gain,k_indices,sign,A_m,log10_rho,L_m")
    for m,L,A,rho,vals,K,f in row_data(N):
        J,t,R,eps,X,eta,defect,low,exact = bit_test(m)
        h = v(L)+v(m)-3*(m-1)
        h0 = -t.bit_count()
        cuts = [k for k,x in enumerate(vals,1) if x==h0]
        assert cuts == low and min(vals)>=h0
        assert h>=h0+eps and (h==h0+eps)==exact
        ks = [k for k,x in enumerate(vals,1) if x==min(vals)]
        gain = h-min(vals)
        assert (gain==0)==(len(ks)%2==1)
        if m<=100:
            groups['diag' if ks==[m] else 'solo' if len(ks)==1 else 'tie']+=1
            if len(ks)>1 and not gain: odd_tie.append(m)
            exact_count += int(exact)
        if m>1 and A*As[-1]<0:
            flips.append(m-1)
            turn.append((m-1, decimal(m-1+As[-1]/(As[-1]-A))))
        As.append(A)
        LL.append(L)
        print(m,J,t,R,eps,X,eta,defect,int(exact),h,min(vals),gain,
              '/'.join(map(str,ks)),1 if L>0 else -1,
              format(decimal(A),'.17E'),format(decimal(rho).log10(),'.11f'),L,sep=',')
    # Compare dual rows with repeated polynomial products acting on f.
    p=f[:]
    for m in range(1,N+1):
        assert LL[m]==4**(m-1)*p[m]
        p=[0]*(m+1)+[(r-m)*p[r]+2*(r+1)*sum(k*k*K[r-k]*p[k] for k in range(m,r))
                     for r in range(m+1,N+1)]
    assert groups==dict(diag=35,solo=16,tie=49)
    assert odd_tie==[37,65,66,69,74,75]
    assert flips==[1,2,6,13,24,40,61,87,121]
    assert LL[121]>0>LL[122]
    assert [v(LL[m])+v(m)-3*(m-1) for m in range(68,128,8)]==[3,3,7,6,3,3,4,4]
    assert [v(LL[m])+v(m)-3*(m-1) for m in range(50,64,4)]==[2,2,1,2]
    import sys
    print(groups,'odd ties',odd_tie,'sharp',exact_count,'of 100',file=sys.stderr)
    for m,x in turn:
        print('linear',m,format(x,'.11f'),file=sys.stderr)

if __name__=='__main__':
    census()
