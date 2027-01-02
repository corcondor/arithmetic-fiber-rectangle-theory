"""Small-prime and interval certificates in the two quadratic cases."""
from math import isqrt
if not __debug__:
    raise RuntimeError('Use python without -O.')

def prime(n):
    return n >= 2 and all(n%j for j in range(2,isqrt(n)+1))


def cert(m,first,witnesses):
    Q=lambda t:t*t+(m==3)*t+1
    n=first
    for a,b,t,p in witnesses:
        assert a==n and 2<=t<=a and prime(p) and p>2*b+1
        assert Q(t)%p==0 and not (m==3 and a<=2*t-1<=b)
        n=b+1
    assert n>2**18
    # Round each term DOWN to a multiple of 2^-24.
    cap=1<<16
    B=1<<24
    w=sum((p.bit_length()-1)*B//p for p in range(2,cap+1)
          if p%m==m-1 and prime(p))
    assert w*5>32*B
    print('m, covered N, intervals, certified lower sum numerator over 2^24',
          m,(first,n-1),len(witnesses),w)

if __name__=='__main__':
    cert(4,4,[[4,7,4,17],[8,17,6,37],[18,127,16,257],
              [128,7937,126,15877],[7938,307327,784,614657]])
    cert(3,3,[[3,4,3,13],[5,8,5,31],[9,14,8,73],
              [15,28,15,241],[29,104,14,211],[105,1274,50,2551],
              [1275,201929,635,403861],[201930,318800,798,637603]])
