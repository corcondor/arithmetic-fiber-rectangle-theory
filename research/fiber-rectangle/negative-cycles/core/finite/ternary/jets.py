"""Rebuild the 5-adic coefficients in jets.txt, including their supports."""
from ternary import R, invert, trajectory, cutT
import ternary as core

def series(J,e):
    core.ring(e)
    M,t=core.M,core.t
    a=trajectory(e)
    ai=R(1,-1)
    v=cutT(1-a)
    vi=R(1)
    for _ in range(e.bit_length()):
        ai*=2-ai*a
        vi*=2-vi*v
    assert not (a*ai-1).u and not (v*vi-1).u
    b=a.d()*ai
    Y=[(a+2*a.d())*vi*pow(2,-1,M)]
    Z=[-cutT(a.d())*vi]
    assert not (Y[0].d()+Z[0]*Y[0]-a*pow(2,-1,M)).u
    assert not (t*(Z[0].d()+(1+b+Z[0])*Z[0])+(b-1)*Y[0]+a*pow(2,-1,M)).u
    for k in range(1,J):
        f=-Y[-1]-t*sum((Z[j]*Z[k-j] for j in range(1,k)),R(0))
        g=-sum((Z[j]*Y[k-j] for j in range(1,k)),R(0))
        r=R(0);u=R(0)
        for j in range(e):
            F=(f-t*(u.d()+(1+b+2*Z[0])*u)-(b-1)*r).digit(j)
            G=(g-r.d()-Z[0]*r-Y[0]*u).digit(j)
            W=R(1,1)*F
            jx=invert(2,G+W+W.d())
            jr=(t*(R(1,1)*(jx.d()+3*jx)-t*jx)-W).digit(0)
            u+=5**j*jx
            r+=5**j*jr
        assert not (f-t*(u.d()+(1+b+2*Z[0])*u)-(b-1)*r).u
        assert not (g-r.d()-Z[0]*r-Y[0]*u).u
        Z.append(u);Y.append(r)
        h=cutT(u+int(k==1))
        print(k,(-int(h.u[-1-h.b]) if h.b<0 else 0)%M,u.bounds())
if __name__=='__main__':
    series(496,26)
