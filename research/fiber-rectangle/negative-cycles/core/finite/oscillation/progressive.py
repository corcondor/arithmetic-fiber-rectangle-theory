"""Certificate for a progressive path to a simple zero. Python 3, python-flint 0.9.0.
Use with orbit.py and zero_path.py from the sign-interval note. Run without -O.
"""
from flint import arb, acb
from zero_path import c,r0,v0,local,N,R
if not __debug__:
    raise RuntimeError("Enable assertions")

def extend(state,h,progressive):
    u,r,v,w,q=state
    y,s,t=local(u,r,v,h)
    assert sum(abs(y[k])*2**k for k in range(1,N+1))+arb(4)/(3*4**N)<abs(r)/2
    if progressive:
        assert sum(abs(y[k]) for k in range(1,N+1))+arb(4)/(7*8**N)<abs(r)/6
        assert (-w*h).real>arb("0.56")*abs(w*h)
    g=[0]+[a/r for a in y[1:]]
    root=[acb(1)]
    for j in range(1,N+1):
        root.append(sum((4*k-3*j)*g[k]*root[j-k] for k in range(1,j+1))/(3*j))
    eps=arb(0,arb(2)/2**N)
    cut=acb(eps,eps)
    Q=q+h*w*(sum(root[k]/(k+1) for k in range(N+1))+cut)
    W=w*(sum(root)+cut)
    return u+h,s,t,W,Q

def polygon():
    state=(acb(0),acb(r0),acb(v0),acb((4*r0).root(3)),acb(0))
    for target,steps,progressive in [(acb(6),1536,False),(acb(0,3),2048,True),(acb(-3,2),1024,True)]:
        h=(target-state[0])/steps
        for _ in range(steps):
            state=extend(state,h,progressive)
        print('reached',target)
    h=(c-state[0])/512
    for _ in range(504):
        state=extend(state,h,True)
    for _ in range(123):
        state=extend(state,(c-state[0])/8,True)
    u,r,v,w,q=state
    d,D=arb("1e-10"),arb("2e-9")
    assert 14*d<abs(u-c)<D
    assert (w*(u-c)).real>arb("0.70")*abs(w*(u-c))
    _,rc,vc=local(u,r,v,c-u)
    local(c,rc,vc,h)
    H=lambda x:4*(x/R)**2/(1-x/R)
    for rad in (d,D):
        assert abs(rc)+H(rad)<abs(vc)*rad
    assert abs(vc)>arb("0.16")
    assert 4/R*((1-D/R)**(-2)-1)<abs(vc)/1000
    print("simple zero within 1e-10 of c on the progressive path")
    print("rho(c)",rc)
    print("rho'(c)",vc)
    M=abs(rc)+D*abs(vc)+H(D)
    err=arb(0,2*D*(4*M).root(3))
    Qrel=q+acb(err,err)
    print("Q(u*)-Q(0)",Qrel)
    # Use the output enclosure in action.txt, whose validity is checked by action.py.
    Q0=arb("1.0320321794267 +/- 4e-14")
    Q=Q0+Qrel
    print("Q(u*)",Q)
    assert abs(Q-acb('-1.6080289004','6.2606584930'))<arb("1e-9")
    return Q
if __name__=='__main__':
    polygon()
