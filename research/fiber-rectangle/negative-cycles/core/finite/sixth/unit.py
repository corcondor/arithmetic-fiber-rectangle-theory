"""Dyadic unit by ordinary coefficients and an independent moving path check."""
from math import comb
from band import precompute, test, v


def static(N):
    # w, s and u represent W, W^2 and W^3 in ordinary powers.
    w, s, u = [0,1], [0,0], [0,0]
    for n in range(2,N+2):
        s.append(sum(w[j]*w[n-j] for j in range(1,n)))
        u.append(sum(w[j]*s[n-j] for j in range(1,n)))
        a = sum(w[n+1-j]*j*(3-2*j)*s[j] for j in range(2,n+1))
        assert a%2 == 0
        w.append(a//2)
    b = w
    for _ in range(3):
        b = [sum(w[n+1-j]*j*b[j] for j in range(1,n+1)) for n in range(N+1)]
    c = [0]
    for n in range(1,N+1):
        c.append(b[n]-2*(n+1)*sum(i*c[i]*u[n-i+2] for i in range(1,n)))
    return c


def main():
    bits = 64
    c = static(5*bits-4)
    y = [sum((-1)**i*comb(j-i,i)*c[j-i] for i in range(j//2+1))
         for j in range(len(c))]
    a = [0]+[y[j]-2*y[j-1] for j in range(1,len(c))]
    print("v2(A_j), 2 <= j <= 21", [v(abs(x)) for x in a[2:22]])
    assert a[1] == 1
    for j,x in enumerate(a[2:],2):
        assert x % (1 << max((j+3)//5,(j-1).bit_length())) == 0
    limit = sum(a) % (1<<bits)
    for k in (8,15,32,64):
        print("Lambda mod 2^%d =" % k, limit % (1<<k))
    data = precompute(1920,12)
    print("n t k b residue_mod_4096 difference_valuation lower_bound")
    for t in range(7,11):
        for k in range(1,(1920>>t)+1,2):
            n,b = k<<t,k.bit_length()-1
            e,res = test(n,data,details=True)
            assert e == 0
            diff = (res-limit) % 4096
            lower = min(t+1,t+2-b)
            print(n,t,k,b,res,v(diff) if diff else '>=12',lower)
            assert diff % (1<<lower) == 0
            if b >= 2:
                assert diff and v(diff) == lower


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Use assertions")
    main()
