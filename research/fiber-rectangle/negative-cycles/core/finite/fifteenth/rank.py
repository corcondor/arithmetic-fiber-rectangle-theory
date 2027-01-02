"""Exact leading row coefficients and their ranks for the original recursion."""
from math import comb
from obstruction import ode
if not __debug__:raise ValueError('enable assertions')
N=32
data=[ode(r,N)[0] for r in range(2*N+3)]
for n in range(1,N+1):
    col=[u[n] for u in data]
    deg=2*n-2
    for i in range(deg):
        col=[b-a for a,b in zip(col,col[1:])]
    from math import factorial
    target=(-2)**(n-1)*comb(3*n,n)//(2*n+1)
    assert set(col)=={factorial(deg)*target}
print('finite differences for leading coefficients through n',N)
print('a_n through n=8',*[(-2)**(n-1)*comb(3*n,n)//(2*n+1) for n in range(1,9)])
for p in (41,167,193,727,32009,199999):
    d=(p-1)//3
    assert 2*d-2<p-2 and 3*d<p
    print('p',p,'minimal dimension at this truncation at least',d+1)

