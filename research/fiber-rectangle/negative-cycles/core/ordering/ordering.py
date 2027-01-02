"""Rational checks for the spin crossing, norm and finite ordering theorem.
Original questions by Yuta Shibahara (corcondor).
Joint work by Yuta Shibahara and AI, research draft.
The separate exhaustive fixed-point verification is in sign.cpp.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import factorial, comb, prod
from functools import lru_cache


def require(test):
    if not test:
        raise ArithmeticError("failed exact check")


def exp_lower(x):
    return sum(x**k / factorial(k) for k in range(25))


def exp_upper(x):
    require(0 <= x <= 1)
    return exp_lower(x) + x**25 / factorial(25) / (1 - x / 26)


def moments():
    n = 337
    h2, h4 = [sum(Q(1, k**s) for k in range(1, n)) for s in (2, 4)]
    require(Q("3.28") < 2*h2 < 2*(h2 + Q(1, n-1)) < Q("3.29"))
    require(h4 > Q("1.08"))
    require(exp_lower(Q("5.83")) > n)
    H = Q("6.83")
    rho = (H + 1) / (n - 1)
    T = Q("3.29") * (Q("3.29") + 4*rho + Q(6, n-1))
    K = 3*Q("3.28")**2 + 12*Q("1.08")
    require(4*T < Q("45.2") < Q("45.23") < K)
    require(2*(Q("45.23") + 3*Q("3.28")**2) > 155)
    W = (Q("3.29") + 8*rho + Q(16, n-1)) / n
    V = 32*W
    v = 16*Q(n-4, n-5)*W
    B = (Q(16, n) + Q(160, n*n)) / (1 - Q(8, n))
    b = Q(8, n-5) * (2*H/n + Q(4, n-1)) / (1 - Q(8, n))
    require(V < Q(".335") and v < Q(".168"))
    require(B < Q(".0501") and b < Q(".0013"))
    root = Q("0.0081")
    require(root**2 > Q(".0501")*Q(".0013"))
    tilt = 1 + Q(".084")*exp_upper(Q(".1675")) + root*exp_upper(Q(".3851"))
    require(tilt < Q("1.12"))
    require(8*155*(1-Q(6, 7)*Q("1.12")) == Q("49.6"))
    print("Large N, rational bounds: M4 > 155, M4/(3 M22) > 7/6, tilt < 28/25.")


def sizes():
    ratios = {}
    for n in range(9, 337):
        ratios[n] = prod(Q(max(t,n-t), max(t,n-t)-4) for t in range(1,n))
    require(max(ratios.values()) == ratios[9] == 4900)
    require(25*336*4900 < 10**9)
    require(comb(52, 4) == 270725)
    # Independent enumeration via signed charge and size generating functions.
    lists = {(0,0): 1}
    for w in (-4,-2,0,2,4):
        d = {}
        for (n,s), v in lists.items():
            for z in range(41-n):
                key = n+z,s+w*z
                d[key] = d.get(key,0) + v
        lists = d
    count = sum(lists.get((n,0),0) for n in range(1,41))
    require(count == 23792)
    print("Small: 23792 histograms. Error product maximum = 4900 at N=9.")


def powers():
    n,y = 1,1
    for t in range(1,257):
        n,y = 17*n+24*y,12*n+17*y
        require(n*n + 1 == 2*y*y and y % 41)
        require((n-1) & -(n-1) == 8*(t & -t))
        require((n % 41 == 0) == (t % 5 == 1))
        if t % 5 == 1:
            a,b = n,4*t+1
            require(a % 41 == 0)
            a //= 41
            while b % 41 == 0:
                a,rem = divmod(a,41)
                require(rem == 0)
                b //= 41
            require(a % 41)
        if t <= 3:
            print("Pell", t, "N", n, "k", (n-1)//8, "y", y)
    # Nontrivial check at a valuation higher than in the first 256 examples.
    for s in (1,2,3,4,5):
        m = 5*41**s
        mod = 41**(s+2)
        def mul(x,y):
            a,b = x
            c,d = y
            return (a*c+2*b*d)%mod,(a*d+b*c)%mod
        v,w = (1,0),(1,1)
        while m:
            if m % 2:
                v = mul(v,w)
            w = mul(w,w)
            m //= 2
        require(v[0] != 0 and v[0] % 41**(s+1) == 0)
    require([k for k in range(41) if ((8*k+1)**2+1) % 41 == 0] == [1,9])
    print("Pell valuations: t=1..256 and orders 2..6. Roots for k mod 41 = 1, 9.")

def table(h,k,sign):
    return [z for z in product((-1,1),repeat=h) if prod(z)==sign]*k + [(-1,)*h]


def charges(cols,s):
    return tuple(sum(x*y for x,y in zip(col,s)) for col in cols)


def d_shift(cols):
    h,n = len(cols[0]),len(cols)
    layers = []
    for r in (h//2,h//2-1):
        ps = []
        for plus in combinations(range(h),r):
            s = tuple(1 if i in plus else -1 for i in range(h))
            ps.append(sum(Q(1, 2*(n-1+q)) for q in charges(cols,s)))
        layers.append(sum(ps)/len(ps))
    return Q(1,4) + (layers[0]-layers[1])/2


def path(q,eta):
    # Subset recursion with distinct labels. No merging of equal charges.
    n = len(q)
    @lru_cache(None)
    def f(js):
        t = len(js)
        if not t:
            return Q(1)
        value = sum(f(js[:i]+js[i+1:]) for i in range(t))/t
        b = t*(n-t)
        return value*b/(b+eta*sum(q[j] for j in js)) if b else value
    return f(tuple(range(n)))


def direct(q,eta):
    # All distinct orders of the three-valued list, each equally likely.
    n = len(q)
    w = max(q)
    h = q.count(w)
    value, orders = Q(0), 0
    for p in combinations(range(n),h):
        for m in combinations([i for i in range(n) if i not in p],h):
            acc, num, den = 0, 1, 1
            for i in range(n-1):
                acc += w*((i in p)-(i in m))
                b = (i+1)*(n-i-1)
                num *= b*eta.denominator
                den *= b*eta.denominator + eta.numerator*acc
            orders += 1
            value += Q(num,den)
    return value/orders


def example():
    for h,k in ((2,4),(4,1),(4,2),(4,5),(6,1),(8,1)):
        n = k*2**(h-1)+1
        a,b = [d_shift(table(h,k,sgn)) for sgn in (1,-1)]
        c = Q((-1)**(h//2)*factorial(h)*k*2**h,2*prod(n-1+2*i-h for i in range(h+1)))
        alpha = (a+b)/2
        require(a-b==c and alpha==Q(n*n+1,4*(n*n-1)))
        require(alpha.numerator==(n*n+1)//2)
        print("h", h,"k", k,"N",n,"alpha",alpha)
        if h==4 and n==9:
            require((a,b,c)==(Q(25,96),Q(121,480),Q(1,120)))
            require(c*alpha==Q(41,19200))
    n = 9
    for eta in (Q(1,10),Q(1,2),Q(1)):
        vals = []
        for side in (1,-1):
            cols = table(4,1,side)
            lists = {tuple(sorted(charges(cols,s))) for s in product((-1,1),repeat=4)
                     if sum(s)==0}
            require(len(lists)==1)
            q = lists.pop()
            u = direct(q,eta)
            require(u == path(q,eta))
            vals.append(u)
        a,b = vals
        require((a-b)*n**4>48*eta**4)
        print("eta", eta, "F+,F-",a,b)
    require(a/b == Q(48547267998125,46324644585351))
    amp = Q(n,2**(n-1)*factorial(n-1))
    print("ratio",a/b)
    print("N^4*Delta F/48", (a-b)*n**4/48)
    print("separation divided by sqrt(6) g^8 at zero",120*amp*(a-b))


if __name__ == "__main__":
    moments()
    sizes()
    powers()
    example()
