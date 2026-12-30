"""Independent complex calculation, mpmath 1.3.0. No rigorous error enclosure."""
from functools import cache
from mpmath import mp
from jets import lie


def delete(gaps):
    v=[mp.mpc(0)]
    for x in gaps:
        v.append(v[-1]+x)
    s=[[(x-y)**2 for y in v] for x in v]

    @cache
    def phi(I):
        if len(I)==2:
            return s[I[0]][I[1]]**2
        return sum((s[i][I[j-1]]-s[i][I[(j+1)%len(I)]])*phi(I[:j]+I[j+1:])
                   for j,i in enumerate(I))
    return phi(tuple(range(len(v))))


def pair(lam):
    tau=1j*mp.ellipk(1-lam)/mp.ellipk(lam)  # mpmath uses the parameter k^2
    q=mp.exp(mp.pi*1j*tau)
    u,v=(mp.jtheta(i,0,q)**4 for i in (2,4))
    assert abs(u/(u+v)-lam)<mp.mpf('1e-80')
    return u,v


def form(r,t):
    y=[(1-mp.sqrt(1-4*i*t))/(2*t) for i in range(r+1)]
    uv=[pair((y[i]-y[i-1])/(y[i+1]-y[i-1])) for i in range(1,r)]
    gaps=[mp.fprod(z[int(i<j)] for i,z in enumerate(uv,1)) for j in range(1,r+1)]
    return delete(gaps)


def main():
    mp.dps=95
    N=96
    u0,v0=pair(mp.mpf('0.5'))
    assert abs(u0-v0)<mp.mpf('1e-80')
    print('95 decimal digits, 96 circular samples, radius 1/(16r)')
    print('r   rounded real coefficient   observed relative complex error')
    for r,L,_ in lie(8):
        if r<3:
            continue
        radius=mp.mpf(1)/(16*r)
        ts=[radius*mp.expjpi(mp.mpf(2)*k/N) for k in range(N)]
        y=mp.fsum(form(r,t)/t**(r-1) for t in ts)/(N*u0**((r-1)*(2*r+2)))
        err=abs((y-L)/L)
        assert err<mp.mpf('1e-50'), (r,err)
        print(r,int(mp.nint(y.real)),mp.nstr(err,4))


if __name__=='__main__':
    main()
