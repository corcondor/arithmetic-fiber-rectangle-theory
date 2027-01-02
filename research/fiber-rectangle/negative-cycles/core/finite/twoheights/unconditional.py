"""Test the congruence at both zero and nonzero highest coefficients."""
from math import prod
from decode import top,Q,divided,value,ev,power,gap
from finite import real_num,bound
from rational import val


def run(k,D,E,verbose=False):
    r=k+1
    M=k*D+E+2*k
    P=prod(j**D-1 for j in range(2,k+3))
    a,b=top(r,D,E)
    C=Q(a,P)
    B=Q(b+M*a,P)
    goal=Q(-2*real_num(k,D,E),D*(k+1)*(k+2))
    beta=bound(k,D)
    assert val(C)>=beta+(k.bit_length()-1)+val(D)-1+val(k)
    assert val(B-goal)>=beta
    if k>=1024 and max(D,E)**32<=2**k:
        assert goal and val(B)==val(goal)
        assert val(B/goal-1)*4>=k
    if verbose:
        print('k,D,E',k,D,E,'v(C),v(B),v(B-goal),beta',val(C),val(B),val(B-goal),beta)
    return int(bool(C))


def test(k,D,E):
    r=k+1
    M=k*D+E+2*k
    X=(r+1)**2
    P=prod(j**D-1 for j in range(2,k+3))
    a,b=top(r,D,E)
    F=E
    for _ in range(k):
        F=(D,F)
    L=value(F)
    Z={i:value((2*i,F)) for i in range(0,3*k+14)}
    expect=Q(-2*real_num(k,D,E),D*(k+1)*(k+2))
    for step,offset in ((1,0),(2,0),(3,2)):
        nodes=[offset+step*j for j in range(k+1)]
        nodes[-1]+=2
        for d in (0,1,4,8):
            if d:
                col={n:Z[n+d]-X**d*Z[n] for n in nodes}
                scale=1-X**d
            else:
                col={n:Z[n]-2*M*(X**n-1)*L for n in nodes}
                scale=1
            coef=divided(col)/(-2**(2*r-1)*P*scale)
            assert coef==Q(b+(2*k+2*sum(nodes)+Q(2*r*d,scale))*a,P)
            assert val(coef-expect)>=bound(k,D)
    for u in (ev,gap,power):
        u.cache_clear()


if __name__=='__main__':
    n=c=0
    for k in range(2,32):
        for D in range(2,19,2):
            for E in range(2,25,2):
                if D!=E:
                    n+=1
                    c+=run(k,D,E)
    print('exact triples',n,'top zero',n-c,'top nonzero',c)
    for k in range(2,8):
        for D,E in ((2,4),(4,2),(4,8),(6,4)):
            test(k,D,E)
    print('raw grid divided differences',6*4*3*4)
    for k,D,E in [(128,6,4),(256,4,6),(1024,2,4),(1025,4,2)]:
        run(k,D,E,True)
    print('All comparisons passed.')
