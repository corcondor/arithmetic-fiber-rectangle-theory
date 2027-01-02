"""Reconstruct both marked degrees on the unexpanded Catalan grid."""
from math import factorial
from pathlib import Path
import sys
from rational import calc
sys.path.append(str(Path(__file__).resolve().parents[1] / 'onebracket'))
from grid import ev, power, gap, mark, value, diff


def run(D,E,r):
    k=r-1
    F=E
    for _ in range(k):
        F=(D,F)
    L=value(F)
    J=[mark(F,1,j) for j in range(k+2)]
    top,lower=calc(k,D,E)
    assert diff(J,k+1)==[0] and diff(J,k)[0]==factorial(k)*top
    if not top:
        assert factorial(k-1)*lower==diff(J,k-1)[0]
    M=k*(D+2)+E
    for j in range(-1, r+1):
        W=value((2*j+2,F))
        a=mark(F,1,2*j)
        assert W==2*L*(M*(r+1)**(2*j+2)+r*(2*j+2)-M)-2**r*(2*j+2)*a
    print(D,E,r,'L =',L,'degree =',k-(top==0))
    for z in (ev,power,gap):
        z.cache_clear()


if __name__=='__main__':
    for D,E in [(2,4),(4,2),(4,8),(6,4),(6,8),(6,10),(8,4)]:
        for r in (2,4,6):
            run(D,E,r)
    for D,E in [(2,4),(4,8),(6,12)]:
        run(D,E,8)
    print('24 direct grid tests passed.')
