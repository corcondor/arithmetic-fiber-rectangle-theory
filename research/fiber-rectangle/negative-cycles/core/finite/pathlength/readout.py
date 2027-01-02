"""Check the linear last-level readout by independent tensor series arithmetic."""
from fractions import Fraction
from itertools import product
from math import factorial
from functools import cache


def opposite(s):
    return s.translate(str.maketrans("01","10"))


def words(n):
    return (''.join(w) for w in product("01", repeat=n))


def dim_list(n):
    # log(1-t^3/(1-t^2)) = log(1-t^2-t^3) - log(1-t^2)
    P = [3,0,2]
    idx = [0]*(n+1)
    for k in range(1,n+1):
        if k>=3:
            P.append(P[-2]+P[-3])
        v = P[k] - 2*int(k%2==0) - sum(d*idx[d] for d in range(1,k) if k%d==0)
        assert v%k==0 and v>=0
        idx[k]=v//k
    return idx


def sample(order,swap):
    # Different jets through length w, identical below w. No group-like
    # relation is needed for this identity.
    @cache
    def g(s):
        if not s:
            return 1
        if '1' not in s:
            return 0
        return (int(s,2)+len(s)**2)%23-10+(swap*(3*int(s,2)+7*len(s)) if len(s)==order else 0)

    @cache
    def inv(s):
        return 1 if not s else -sum(g(s[:j])*inv(s[j:]) for j in range(1,len(s)+1))

    @cache
    def middle(s):
        return sum(inv(opposite(s[:j]))*g(s[j:]) for j in range(len(s)+1))

    @cache
    def M(s):
        # g exp(tau e_0) g^{-1}, at a rational specialization tau=7
        return int(not s)+sum(g(s[:j])*Fraction(7**(k-j),factorial(k-j))*inv(s[k:])
                             for j in range(len(s)) for k in range(j+1,len(s)+1)
                             if '1' not in s[j:k])
    return M,middle


def check(w):
    m,f=sample(w,0)
    n,g=sample(w,1)
    assert all(n(v)==m(v) for k in range(w+1) for v in words(k))
    count = 0
    for u in words(w-2):
        v='0'+u+'1'
        t=v.lstrip('0')
        r=w-len(t)
        def measurement(ring):
            return sum(ring('0'*(r-j)+t+'0'*(j+1)) for j in range(r+1))-ring(opposite(v)+'0')
        assert measurement(n)-measurement(m)==7*(g(v)-f(v))
        count+=1
    return count


if __name__=='__main__':
    d=dim_list(32)
    print('w = 1,...,32, primitive ranks excluding Tate')
    print(d[1:])
    assert d[2:13]==[0,1,0,1,0,1,1,1,1,2,2]
    assert d[24]==34
    print('Length 2 to 11, admissible words verified:',sum(check(w) for w in range(2,12)))
