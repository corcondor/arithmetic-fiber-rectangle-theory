"""Verify saved logs and final witnesses. Only C++ reruns the whole range."""
from math import comb, prod, isqrt
from pathlib import Path
from sys import argv

if not __debug__:
    raise SystemExit("Enable assertions")


def adjoint(a, b, m, q):
    """Actual m, no reduction of indices. q can be composite."""
    d, e = a - 1, b - 1
    s, t = a + 1, b - a - 2
    D = [pow(i, d, q) for i in range(m+1)]
    g = [0, 1]
    for n in range(2, m+1):
        t0, c = 0, 1
        for i in range(1, n):
            l = n-i
            t0 += c * D[i] * (2*l-s*i) * g[i] * g[l]
            c = (c * (l-1)) // i
        g.append((2*t0) % q)
    y = [0]*m + [1]
    for i in range(m-1, 0, -1):
        t0, c = 0, 1
        for l in range(1, m-i+1):
            w = (s*i+t*l)*D[i+l] - (2*i+t*l)*D[l]
            t0 += c * w * g[l] * y[i+l]
            c = (c * (m-i-l)) // l
        y[i] = 2*t0 % q
    return sum(comb(m-1, i-1) * pow(i, e, q) * g[i] * y[i]
               for i in range(1, m+1)) % q


def read(path):
    # GNU builds under a shell, PowerShell 5 and PowerShell 7.
    raw = Path(path).read_bytes()
    enc = "utf-16" if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else "utf-8-sig"
    return raw.decode(enc).splitlines()


def check(log1, log2):
    x, y = read(log1), read(log2)
    expected = sum(sum(6*m-2+a for a in range(1, (m+1)//2))
                   for m in range(2, 1025))
    assert x[-1]=="all certified" and y[-1]=="unresolved 0"
    assert y[2]==f"tested {expected}" and f"triples {expected}," in x[0]
    assert x[2:-1]==y[3:-1]
    primes = [p for p in range(5, 74) if all(p%j for j in range(2, isqrt(p)+1))]
    left = expected
    assert len(x[2:-1])==len(primes)==19
    for prime, line in zip(primes, x[2:-1]):
        p, removed, count = map(int, line.split())
        assert prime==p and 0<=removed<=left and left-removed==count
        left = count
    assert left==0
    print("triples", expected, "identical rows", len(primes), "remaining", left)
    for a, b, m in ((419,11885,986), (421,2873,589)):
        assert f"to 73: a={a} b={b} m={m}" in y[:2]
        L = adjoint(a,b,m,prod(primes))
        assert all(L%p==0 for p in primes[:-1]) and L%73
        print("direct check",a,b,m,"L mod 73",L%73)


if __name__=="__main__":
    if len(argv) not in (1, 3):
        raise SystemExit("Usage: python verify.py [sieve.out forward.out]")
    check(*(argv[1:] or ("sieve.txt","forward.txt")))
