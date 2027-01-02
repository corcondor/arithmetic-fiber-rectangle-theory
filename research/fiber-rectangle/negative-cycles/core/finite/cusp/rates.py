"""Check the scaled separation at selected primes by nearest neighbours.
This table illustrates the arithmetic bound. The proof for all primes
uses the three cases in the text, without a search.
"""
from fractions import Fraction as Q
from math import isqrt


def rates(p):
    assert p >= 1009 and all(p % j for j in range(2, isqrt(p)+1))
    # The grid for weight w is (w(p-1)+1)/((p-1)j), j a multiple
    # of p^(w-1). Include all such rates at least 2/p^2.
    def A(w):
        return w*(p-1)+1

    def bound(w):
        step = p**(w-1)
        return A(w)*p*p//(2*(p-1)*step)*step

    assert bound(3) == p*p
    assert 5*(p+2)*(p+3)-6 < Q(42, 100)*12*p*p
    best = None
    for w in (1, 2, 3):
        for v in range(1, w+1):
            u, d = p**(w-1), p**(v-1)
            # The smaller of the two scaled gaps is monotone on
            # each side of rate equality. Same-weight nearest
            # neighbours have their minimum at their largest index.
            indices = (bound(w),) if w == v else range(u, bound(w)+1, u)
            for j in indices:
                m = (j*A(v)//(A(w)*d))*d
                for k in {max(d, min(bound(v), m+i*d)) for i in (-1, 0, 1)}:
                    if v == w and k == j:
                        continue
                    gap = Q(abs(A(w)*k-A(v)*j)*p*p, (p-1)*max(j, k))
                    assert 200*gap >= 1
                    val = (gap, w, j, v, k)
                    if best is None or val < best:
                        best = val
    return best


if __name__ == '__main__':
    print('p   minimum scaled gap times p^2    (w,j) (v,k)')
    for p in (1009, 1013, 1019, 1021, 1031, 1063, 1091, 1223, 4099,
              5003, 9043, 10007, 16381, 32771):
        g, w, j, v, k = rates(p)
        print(f'{p:5} {str(g):30} ({w},{j}) ({v},{k})')
