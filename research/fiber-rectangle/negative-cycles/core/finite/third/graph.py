"""Third finite-size coefficients from marked ranks and signed graph path sums.

Run python -B graph.py in finite/third. Python >=3.10 with mpmath.
Rounding enclosures apply to the graph ratios, not to their extrapolations.
"""
import sys
from pathlib import Path
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import comb, factorial

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from finite_dp import PI, SCALE, bounds, dec, extrap, histogram
from cumulants import odd_zeta, theory


def marked(N, h, number):
    """Linear and mixed log coefficients via k equal marks and a +w,-w pair.

    Return C[h] and 2*[P2^2] if h=2, or [P_h P_2] if h>2, for all even
    degrees through h. Coefficient of k in log M(k copies z, w, -w),
    then coefficient of z^h w^2 divided by two for the mixed part.
    """
    assert h % 2 == 0 and N >= h+2
    zero, one = number(0), number(1)
    ps = range(2, h+1, 2)
    c, pair = [zero]*(h+1), [zero]*(h+1)
    for k in range(h+1):
        # State (r,l) has r equal marks, l probe marks. For l=1,
        # reflect the sign of w if the negative probe came first. This
        # accounts for the missing odd terms on transitions from 1 to 2.
        dp = [[[zero]*(3*(h+1)) for _ in range(3)] for _ in range(k+1)]
        dp[0][0][0] = one
        for t in range(1, N+1):
            denom = one/(N-t+1)
            b = one*N/(t*(N-t)) if t<N else zero
            for r in range(min(t,k),max(0,t+k-N)-1,-1):
                a = one*(N*r-t*k)/(t*(N-t)) if t<N else zero
                more = (k-r+1)*denom
                for l in range(min(t-r,2),max(0,t-r+k+2-N)-1,-1):
                    stay = (N-t+1-k-2+r+l)*denom
                    probe = (3-l)*denom
                    cur = dp[r][l]
                    prev = dp[r-1][l] if r else None
                    other = dp[r][l-1] if l else None
                    # Multiply by (1-a*z-b*w)^(-1) when exactly one
                    # probe has been encountered, (1-a*z)^(-1) otherwise.
                    x = y = u = zero
                    for j in range(0,3*(h+1),3):
                        x = stay*cur[j]+a*x
                        u = stay*cur[j+2]+a*u
                        if prev:
                            x += more*prev[j]
                            u += more*prev[j+2]
                        if other:
                            x += probe*other[j]
                            u += probe*other[j+2]
                        if l == 1:
                            y = stay*cur[j+1]+a*y+b*x
                            if prev:
                                y += more*prev[j+1]
                            u += b*y
                            cur[j+1] = y
                        cur[j] = x
                        cur[j+2] = u
        f = dp[k][2]
        # Even functions of w by exchange of probes, and of z by reflection.
        # log F(z,0) and [w^2]log F(z,w) = [w^2]F(z,w)/F(z,0).
        assert abs(f[0]-1) < number(1)/10**40
        l0, l2 = [zero]*(h+1), [zero]*(h+1)
        l2[0] = f[2]
        for p in ps:
            l0[p] = f[3*p]-sum((i*l0[i]*f[3*(p-i)] for i in range(2,p,2)),zero)/p
            l2[p] = f[3*p+2]-sum(l2[i]*f[3*(p-i)] for i in range(0,p,2))
            # Through z^p the multiplicity polynomial has degree <=p.
            if k<=p:
                weight = (one*(-1)**(k-1)*comb(p,k)/k if k
                          else -sum(one/i for i in range(1,p+1)))
                c[p] += weight*l0[p]
                pair[p] += weight*l2[p]/2
    return c, pair


def inputs():
    z = {p: theory(p//2)[0]*(p//2) for p in (2,4,6,8)}
    z.update({p:odd_zeta(p) for p in (3,5,7)})
    beta = {p: theory(p//2)[1] for p in (2,4,6,8)}
    theta = {2:z[2]-D('1.5'),
             4:1-10*z[3]-13*z[2]+61*z[4]/2,
             6:-72*z[2]*z[3]+36*z[3]-84*z[5]-221*z[4]+12*z[2]+2399*z[6]/6}
    k = {p:4*(z[p]+p//2*z[p+1]-(p//2+1)*z[p+2]) for p in (2,4,6)}
    return z,beta,theta,k


def estimates(z,beta,theta,k):
    # Independent checks from the one-mark transform and translation invariance.
    phi2 = z[2]-D(5)/3
    ell2 = -2*theta[4]+4*beta[4]+2*z[4]
    order = 6
    for a,b in zip(marked(13,order,Q),marked(13,order,D)):
        assert all(abs(dec(x)-y)<D('1e-48') for x,y in zip(a,b))
    print('Marked ranks: N=13, through h=6, fractions vs decimals PASS')
    yy = {p:{} for p in k}
    ll = {p:{} for p in k}
    print('N  single residuals h=2,4,6     pair residuals h=2,4,6')
    for j in range(5,13):
        N=2**j+1
        c,m=marked(N,order,D)
        for p in k:
            yy[p][N]=N*(N*(N*(c[p]-z[p]/(p//2))-beta[p])-theta[p])
            ll[p][N]=N*(N*m[p]-k[p])
        print(N,*(f'{ds[p][N]:.10f}' for ds in (yy,ll) for p in k),flush=True)
    phi={p:extrap(yy[p]) for p in k}
    ell={p:extrap(ll[p]) for p in k}
    for p in k:
        print('h =',p, 'phi, ell',f'{phi[p]:.16f}',f'{ell[p]:.16f}')
    print('h = 2 exact-expression values',f'{phi2:.16f}',f'{ell2:.16f}')
    assert abs(phi[2]-phi2)<D('1e-12') and abs(ell[2]-ell2)<D('1e-12')
    from mixed import extract
    from chambers import universal
    ref=universal()
    exact_ell=extract()
    exact_phi={h:ref[3,h] for h in k}
    for h in k:
        print("chambers",h,"phi, ell",f"{exact_phi[h]:.19f}",f"{exact_ell[h]:.19f}")
        assert abs(phi[h]-exact_phi[h])<D('1e-12') and abs(ell[h]-exact_ell[h])<D('1e-12')
    return exact_phi,exact_ell


def samples(h,N,kind):
    """(probability of balanced spin class, + histogram, - histogram), cycle difference."""
    db=2**(h-1)*factorial(h-1)*factorial(h//2-1)
    H=[histogram(h,sg,N,kind=='mixed') for sg in (1,-1)]
    if kind=='repeat':
        assert h==2
        r=(N-1)//2
        return [(Q(1),Counter({0:N}),Counter({2:r,-2:r,0:1}))],db*r
    if kind=='balanced':
        # Padding by v=(1,1,-1,-1) and -v. Of six balanced s, four
        # give only zero charges on padding, two give charges -4,4.
        assert h==4
        r=(N-9)//2
        H4=[hist.copy() for hist in H]
        for hist in H4:
            hist[0]-=2*r
            hist[-4]+=r
            hist[4]+=r
        return [(Q(2,3),*H),(Q(1,3),*H4)],db
    return [(Q(1),*H)],db


def graph(h,N,kind):
    cases,db=samples(h,N,kind)
    sums=[[Q(0),Q(0)] for _ in range(2)]
    nu=eta=xi=mu4=Q(0)
    ds=set()
    for weight,plus,minus in cases:
        ps=[]
        for hist,ab in zip((plus,minus),sums):
            assert sum(hist.values())==N and sum(x*k for x,k in hist.items())==0
            v=Q(sum(x*x*k for x,k in hist.items()),N)
            ps.append(v)
            nu+=weight*v/2
            eta+=weight*v*v/2
            xi+=weight*v**3/2
            mu4+=weight*Q(sum(x**4*k for x,k in hist.items()),2*N)
            lo,hi=bounds(hist)
            ab[0]+=weight*lo
            ab[1]+=weight*hi
        ds.add(ps[0]-ps[1])
    assert len(ds)==1
    d=ds.pop()
    assert h==2 or d==0
    def scaled(x,y):
        assert x>0 and y>0
        return N**h*(x-y)/(SCALE*db), 2*N**h*(x-y)/(db*(x+y))
    p,m=sums
    low=scaled(p[0],m[1])
    high=scaled(p[1],m[0])
    assert all(0 <= (v-u)*N**3 < Q(1,10**17) for u,v in zip(low,high))
    return [dec((x+y)/2) for x,y in zip(low,high)]+[dec(x) for x in (nu,eta,xi,mu4,d)]


def checks(z,beta,theta,k,phi,ell):
    Z=z[2]
    cases=[(2,'constant',14),(4,'constant',14),(6,'constant',12),
           (2,'repeat',10),(2,'mixed',10),(4,'mixed',10),(4,'balanced',10)]
    print('Third residuals subtract both lower orders at actual N, divide by c_h.')
    for h,kind,last in cases:
        a=h//2
        c=D((-1)**a*2*h)/factorial(a-1)
        u=z[h]/a
        rho=h*(h+1)*(h+2)//6
        got={};hat={};pr={};ph={}
        print('h =',h,kind)
        print('N   raw residual  contrast residual   raw minus prediction   contrast minus prediction')
        for j in range(last-5,last+1):
            N=2**j+1
            R,C,nu,eta,xi,mu4,d=graph(h,N,kind)
            var=eta-d*d/4-nu*nu
            if kind=='balanced':
                assert abs(var-D(512)/9*(D(N-9)/N)**2)<D('1e-55')
            else:
                assert abs(var)<D('1e-55')
            mean1=Z*nu
            mean2=beta[2]*nu+Z**2*eta/2
            mean3=theta[2]*nu+z[4]*mu4/2+(Z*beta[2]+k[2]/2)*eta+Z**3*xi/6
            H=theta[h]+rho*z[h+2]/(a+1)+k[h]*nu-u*Z**2*d**2/12
            J=phi[h]+rho*beta[h+2]+ell[h]*nu+Z*k[h]*var-beta[h]*Z**2*d**2/4
            ph[N]=J
            pr[N]=J+H*mean1+beta[h]*mean2+u*mean3
            got[N]=N*(N*(N*(R/c-u)-beta[h]-u*mean1)-H-beta[h]*mean1-u*mean2)
            hat[N]=N*(N*(N*(C/c-u)-beta[h])-H)
            print(f'{N:5d} {got[N]:17.9f} {hat[N]:16.9f} {got[N]-pr[N]:18.9f} {hat[N]-ph[N]:20.9f}',flush=True)
        x,y=extrap(got),extrap(hat)
        a0,b0=extrap(pr),extrap(ph)
        print('extrapolated raw, contrast',f'{x:.10f}',f'{y:.10f}')
        print('predicted    raw, contrast',f'{a0:.10f}',f'{b0:.10f}')
        assert max(abs(x-a0),abs(y-b0))<D('0.00001')
        print('differences',f'{x-a0:.4E}',f'{y-b0:.4E}',flush=True)


def main():
    with localcontext() as ctx:
        ctx.prec=65
        values=inputs()
        phi,ell=estimates(*values)
        checks(*values,phi,ell)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
