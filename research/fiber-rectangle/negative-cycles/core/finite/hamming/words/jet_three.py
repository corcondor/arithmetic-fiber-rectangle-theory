"""Certify the first three coefficients of the signed analytic lift.
Run in the same directory as laurent.py (from the preceding note).
"""
from laurent import expand
if not __debug__:
    raise SystemExit('Enable assertions')

n, bits = 9, 39
D=2**n
M=2**10
x,y,z,u,v=[expand(bits,i*D)[0][0] for i in (0,1,-1,2,-2)]
def div(a,b):
    assert a % b == 0
    return (a//b) % M

a = [x%M,div(y-z,2*D),div(y+z-2*x,2*D*D),
     div(u-v-2*y+2*z,4*D**3)*pow(3,-1,M)%M]
assert a == [148,832,480,768]
print('R(0),R(+D),R(-D),R(+2D),R(-2D) mod 2^39',x,y,z,u,v)
print('R[j] for j=0..3 mod 1024:',a)
# H(S)=Gamma(4S)=g+2Z(S). Use g mod 512 and solve mod 256.
N=256
a[0]=x%4096
g, = [j for j in range(1,2*N,4) if (j*j*x-20)%(16*N)==0]
assert g%256==49
def stuff(h):
    # h^2 sum_i 4^i (a[i]+a[i-1]) S^i h^i
    p=[1]
    out=[-20,0,0,0]
    for j in range(1,6):
        p = [sum(p[i]*h[k-i] for i in range(len(p)) if 0<=k-i<len(h)) for k in range(4)]
        if j>=2:
            i=j-2
            c=4**i*(a[i]+(a[i-1] if i else 0))
            for k in range(4-i):
                if k<len(p):
                    out[k+i]+=c*p[k]
    return out
h=[g]
for j in range(1,4):
    c=stuff(h)[j]
    assert c%16==0
    h.append(2*((-c//16)*pow(g*(a[0]//4),-1,N)%N))

out=stuff(h)
print('H coeffs',h)
print('residuals',[i%(16*N) for i in out])

assert all(i%(16*N)==0 for i in out)
assert h[1:]==[30,426,448]
