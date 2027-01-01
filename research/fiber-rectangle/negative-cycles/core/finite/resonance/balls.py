"""Evaluate from the unscaled integer recurrence with rigorous real balls."""
from math import comb
from flint import arb, ctx

if not __debug__:
    raise SystemExit('Enable assertions')

def ratio(d,k,m):
    s=d+2
    T=s*k
    ctx.prec=m+(T+1)*m.bit_length()+144
    power=[arb(i)**d for i in range(m+1)]
    g=[arb(0),arb(1)]
    for M in range(2,m+1):
        if M>2:
            g.append(2*sum(comb(M-2,i-1)*(power[i]*(2*(M-i)-s*i)
                                +power[M-i]*(2*i-s*(M-i)))*g[i]*g[M-i]
                           for i in range(1,(M+1)//2)))
            if M%2==0:
                i=M//2
                g[M]+=2*comb(M-2,i-1)*power[i]*(2*i-s*i)*g[i]**2
        else:
            g.append(arb(-2*d))
    y=[arb(0)]*m+[arb(1)]
    for i in range(m-1,0,-1):
        y[i]=2*sum(comb(m-i-1,l-1)*g[l]*y[i+l]*
                    ((s*i+(T-2)*l)*power[i+l]-(2*i+(T-2)*l)*power[l])
                    for l in range(1,m-i+1))
    value=sum(comb(m-1,i-1)*(arb(i)**(d+T))*g[i]*y[i] for i in range(1,m+1))
    a=arb(2)/s
    z=(-1)**(m-1)*value/g[m]/power[m]
    for l in range(k):
        z*= (1-a+l)/(m-a+l)
    return z, value

def scaled_floor(x):
    y=x*10**14
    n=y.floor().unique_fmpz()
    assert n is not None and y>n and y<n+1
    return int(n)


def run(d,k,m):
    z,L=ratio(d,k,m)
    assert z.rel_accuracy_bits()>64 and L.rel_accuracy_bits()>64
    sign=('+' if L>0 else '-')
    if k==1:
        a=arb(2)/(d+2)
        y=1-(m-1)*4*(1-a)*(1-2*a)/(2-a)**2
        if m>=512:
            assert abs(z-y)<arb(1600)/(d-2)
        print(d,k,m,sign,scaled_floor(z),scaled_floor(z-y))
    else:
        print(d,k,m,sign)


if __name__=='__main__':
    print('d k m sign(L) [k=1 only: floor(10^14 Z/C_m), floor(10^14 discrepancy)]')
    for d,m in [(2,5),(4,7),(8,11),(8,20),(20,23),(30,33),(60,63),
                (100,103),(288,512)]:
        run(d,1,m)
    for d in (8,20,24,30,40,60,80,100,120,160):
        run(d,2,2*(d+1)+2)
    for d in (20,40,60,80,100):
        run(d,3,3*(d+1)+2)
