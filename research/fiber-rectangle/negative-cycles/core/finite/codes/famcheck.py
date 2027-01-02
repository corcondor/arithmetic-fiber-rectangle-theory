"""Independent check of family.py: evaluate P_r on (a+1)-th roots of an arithmetic progression
by exact series (symbol.sample) and compare the lowest coefficient with L_r(a)."""
from fractions import Fraction
import sys
from symbol import sample
from jets import order
from family import family

R = int(sys.argv[1])
_, res = family(R)
for a in (Fraction(2), Fraction(-1, 2), Fraction(1, 3), Fraction(-1)):
    # psi(s) = (1 - (1 - 2(a+1)s)^(1/(a+1)))/2 = s + c_2 s^2 + ...   (a = -1: (1 - exp(-2s))/2)
    c, fact = {}, 1
    for k in range(2, R + 1):
        fact *= k
        if a == -1:
            c[k] = Fraction((-1) ** (k + 1) * 2 ** (k - 1), fact)
        else:
            e = 1 / (a + 1)
            binom = Fraction(1)
            for m in range(k):
                binom *= (e - m)
            binom /= fact
            c[k] = -binom * (-2 * (a + 1)) ** k / 2
    for r in range(2, R + 1):
        ser = sample(r, {k: c[k] for k in range(2, r + 1)}, r - 1)
        low = ser[r - 1]
        want = sum(Fraction(co) * a ** i for i, co in enumerate(res[r]))
        print("a =", a, " r =", r, " lower orders vanish:", all(x == 0 for x in ser[:r - 1]),
              " series value = L_r(a):", low == want, flush=True)
