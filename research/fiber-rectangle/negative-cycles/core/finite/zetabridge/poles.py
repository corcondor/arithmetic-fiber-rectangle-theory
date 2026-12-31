"""Extra pole tests for the fixed-depth theorem, using seven.py."""
import seven as s


def check(t,e):
    f=s.Rat(s.red(s.product([max(i,0) for i in s.exps[t]])),
            s.red(s.product([max(-i,0) for i in s.exps[t]])))
    J=f.euler()/f
    p,d=s.initial(t,e)
    for _ in range(2 if t==0 else 1):
        p,d=s.cartier49(p,d)
    a,b=s.cartier49(p,d)
    A=s.Rat(s.red(s.div7(a)),s.red(s.product(b)))
    g,u=s.frobenius_error(t)
    l,w=s.cartier7(p*g,[x+y for x,y in zip(d,u)])
    B=s.Rat(s.red(l),s.red(s.product(w)))
    R=(A-(B/J).euler())/J
    Q=s.red(s.z**2-2*s.z-2) if t==0 else s.red(s.z+1)
    assert R.p % Q and not R.q % (Q**3) and R.q % (Q**4)
    x=s.red(s.z)
    assert R.p.degree()<=R.q.degree()
    if t==0:
        bound=(x-3)**4*(x-2)**3*Q**3
        expected=(x-2)*Q
        den=(x-1)*(x+1)*(x+2)*(x-3)
    else:
        bound=(x+2)**16*Q**3
        expected=Q
        den=(x-1)*(x+2)
    assert not bound%R.q
    assert J.p*den==J.q*expected*5
    print("offset",t,"e",e,"order -3 at",Q,"support and J verified")


if __name__=="__main__":
    for e in (29,37,38,39,43):
        check(0,e)
    for e in (4,5,6):
        check(-1,e)
