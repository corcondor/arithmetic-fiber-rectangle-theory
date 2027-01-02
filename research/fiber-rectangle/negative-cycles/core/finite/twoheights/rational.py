"""Exact cross-checks of the first variation, interpolation and residues.

No modular arithmetic is used in the formulas being compared. Python
standard library. symbolic.py checks the full first variation
in two variables independently using python-flint.
"""
from math import comb, factorial, prod
from fractions import Fraction as Q
from finite import first, second, gap, real_num, v2, bound, P
from functools import cache

if not __debug__:
    raise RuntimeError('Enable assertions.')


def diff(L):
    return sum((-1)**i*comb(len(L)-1,i)*v for i,v in enumerate(L))


def dd(L):
    return Q((-1)**(len(L)-1)*diff(L),factorial(len(L)-1))


def val(x):
    return v2(x.numerator)-v2(x.denominator) if x else float('inf')


def residue(x):
    return x.numerator*pow(x.denominator,-1,P) % P


def calc(k,D,E,details=False):
    l = Q(E,D)
    X,Y = 2**D,2**E
    T = E-D
    @cache
    def A(n):
        return n**D-1
    @cache
    def R(n):
        return Q(n**E-1,A(n)) if abs(n)!=1 else l
    def H0(n):
        return Q(D*(n**D+n),A(n))
    def h(n):
        return Q(2*(n**D-X),A(n)*A(n+1))
    def hat(n):
        return Q(2*(n**E-Y),A(n)*A(n+1))
    def rest(n):
        return Q(E*(n**E+n),A(n))-H0(n)*R(n)

    p2=prod(A(j) for j in range(2,k+3))
    R0=[R(j) for j in range(2,k+3)]
    C=diff(R0)
    assert residue(C)==first(k,D,E)
    if C:
        return p2*C,None
    assert k>=2
    # Telescoped formula over Q, at a vanishing leading coefficient.
    # Use a nonzero integration constant to test independence.
    u=Q(71,113)
    R1=[]
    L1=[]
    S=[]
    for j in range(2,k+3):
        L1.append(rest(j)-D*u*R(j))
        if j<k+2:
            R1.append(T*R(j))
            S.append(D*(hat(j)-h(j)*R(j)+u*(R(j)-R(j+1))))
        u-=h(j)
    behind=diff(L1)+k*(diff(R1)-diff(S))+E*diff([h(i) for i in range(2,k+2)])
    assert residue(behind)==second(k,D,E)

    # Interpolation, then remove the real poles by a divided difference.
    c=[dd(R0[:i+1]) for i in range(k)]
    def eval_series(n,weighted):
        v=0
        for i in range(k-1,-1,-1):
            z=c[i]*(Q(k*(1+i),k-i) if weighted else 1)
            v=(n-2-i)*v+z
        return v
    def V(n):
        return eval_series(n,True)
    eps0=eval_series(0,False)-1
    eps1=eval_series(-1,False)-l
    def T0(n):
        return 2*((n**D-X)*(E-D*V(n))+D*k*((n**D-X)*R(n+1)-(n**E-Y)))
    def divisor(n):
        return Q(A(n),n*n-1) if abs(n)!=1 else Q(D,2)
    def numer(n):
        return T0(n)/(divisor(n)*divisor(n+1))
    values=[numer(i) for i in range(-2,k+2)]
    poles=[Q(values[i],prod(i-j for j in range(4) if i!=j)) for i in range(4)]
    assert poles==[0,2*((X-1)*(V(-1)-l)+k*(Y-X)),
                   -2*(X*(V(0)-l)+k*(Y-X*l)),2*(V(1)-l)]
    main=Q(-2*real_num(k,D,E),D*(k+1)*(k+2))
    err=2*((k+2)*eps0+(X-1)*(eps0-2*eps1))/((k+1)*(k+2))
    assert main+err==sum(poles[i]/(k*comb(k+3-i,3-i)) for i in range(4))
    other=[
        diff([rest(j) for j in range(2,k+3)]),
        k*diff(R1),
        (-1)**(k-1)*factorial(k-1)*dd(values),
        err
    ]
    assert min(map(val,other))>=bound(k,D)
    assert main+sum(other)==behind
    if details:
        print('k,D,E =',k,D,E,'v2(real), v2(remainder), bound, v2(total) =',
              val(main),val(sum(other)),bound(k,D),val(behind))
    assert (p2*behind).denominator==1 and behind
    return Q(0),p2*behind


def replay():
    small=allcases=last=0
    exceptions=[]
    # An independent unoptimized scan of all the polynomial-ratio
    # cases where the threshold test did not apply.
    for k in range(2,256):
        for D in range(2,k,2):
            for E in range(2*D,D+k,D):
                g=gap(k,D,E)
                if g is None or g<=0:
                    p=prod(j**D-1 for j in range(2,k+3))
                    t=calc(k,D,E)[1]/p
                    s=Q(-2*real_num(k,D,E),D*(k+1)*(k+2))
                    if val(t)!=val(s):
                        exceptions.append((k,D,E,t.numerator,t.denominator,val(t),val(s)))
                    last+=1
    assert last==165
    print('valuation exceptions (k,D,E,num,den,actual,principal)',exceptions)
    assert len(exceptions)==1 and exceptions[0][:3]==(3,2,4) and exceptions[0][-2:]==(4,2)
    for k in range(2,15):
        for D in range(2,17,2):
            for E in range(2,23,2):
                if D==E:
                    continue
                a,b=calc(k,D,E)
                small+=not a
                allcases+=1
    print('rational rechecks of the final modular cases',last)
    print('small comparisons and second-coefficient checks',allcases,small)
    for pars in [(4,2,4),(5,4,8),(8,6,12),(9,8,16),
                 (34,16,48),(49,32,64),(128,4,8),(256,2,4)]:
        calc(*pars,details=True)


if __name__=='__main__':
    replay()
