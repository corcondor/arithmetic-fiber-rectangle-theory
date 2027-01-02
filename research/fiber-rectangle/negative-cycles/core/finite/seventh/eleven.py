"""Characteristic 11 certificate. Python 3.10+, standard library only."""
from pathlib import Path

p = 11


class Poly:
    """Sparse F_11[x,y]. Keys are exponent pairs, with no truncation."""
    def __init__(self, terms):
        self.t = {a:c%p for a,c in terms.items() if c%p}

    def __add__(self,b):
        ans = self.t.copy()
        for a,c in b.t.items():
            ans[a] = ans.get(a,0)+c
        return Poly(ans)

    def __sub__(self,b):
        return self+(-1)*b

    def __rmul__(self,c):
        return Poly({a:v*c for a,v in self.t.items()})

    def __mul__(self,b):
        ans = {}
        for (i,j),u in self.t.items():
            for (k,l),v in b.t.items():
                e = (i+k,j+l)
                ans[e] = ans.get(e,0)+u*v
        return Poly(ans)

    def dx(self):
        return Poly({(i-1,j):i*c for (i,j),c in self.t.items() if i})

    def expand(self,r=0):
        return Poly({(p*i+r,j):c for (i,j),c in self.t.items()})

    def cartier(self):
        return Poly({(i//p,j//p):c for (i,j),c in self.t.items()
                     if i%p == j%p == 0})

    def quotient(self,b):
        """Require exact polynomial divisibility, lexicographic order."""
        left = self.t.copy()
        m,n = max(b.t)
        inv = pow(b.t[m,n],-1,p)
        ans = {}
        while left:
            i,j = max(left)
            assert i>=m and j>=n
            c = left[i,j]*inv%p
            ans[i-m,j-n] = c
            for (k,l),v in b.t.items():
                e = (i-m+k,j-n+l)
                d = (left.get(e,0)-v*c)%p
                if d:
                    left[e] = d
                else:
                    left.pop(e,None)
        q = Poly(ans)
        assert (q*b).t == self.t
        return q


def load():
    rows = Path(__file__).with_name("eleven.cert").read_text().splitlines()
    out = {}
    for row in rows:
        name,*strings = row.split()
        out[name] = Poly({(i,j):int(c,11) for i,s in enumerate(strings)
                          for j,c in enumerate(s)})
    return out


def check():
    data = load()
    P = data['P']
    x = Poly({(1,0):1})
    y = Poly({(0,1):1})
    assert (0,0) not in P.t and P.t[0,1] == 3
    Q = data['Q'].expand()
    assert Q.t[0,0] == 9
    R = sum((data['R'+str(i)].expand(i) for i in range(p)),Poly({}))
    H = sum((data['H'+str(i)].expand(i) for i in range(p)),Poly({}))
    assert data['H0'].expand().t == (Q*y).t
    assert (0,0) not in R.t and R.t[1,0] == 9
    print("P, Q, R, H terms",*(len(z.t) for z in (P,Q,R,H)))
    F = Q*Q*(R-x*Q)-R*R*R.dx()+2*x*R*(R*R.dx()).dx()
    B = R
    for _ in range(3):
        B = R*B.dx()
    G = Q*Q*Q*H+2*(R*R*R*H.dx()).dx()-B
    for name,z in (('W',F),('C',G)):
        q = z.quotient(P.expand())
        print(name,"identity verified, quotient terms",len(q.t))
    # The diagonal of A/D is Y(X) with P(X,Y(X))=0 and Y(0)=0.
    D = Poly({(i,i+j-1):v for (i,j),v in P.t.items()})
    A = Poly({(i,i+j):j*v for (i,j),v in P.t.items()})
    assert D.t[0,0] == 3
    E = D
    for _ in range(p-2):
        E = E*D
    states = [A]
    for _ in range(3):
        states.append((states[-1]*E).cartier())
    print("Cartier state sizes",*(len(a.t) for a in states))
    assert states[1].t == states[3].t
    print("State 1 = state 3")
    # Check the first two diagonal coefficients of each periodic state.
    for r,a in ((1,states[1]),(2,states[2])):
        t = {}
        for i in range(3):
            for j in range(3):
                v = a.t.get((i,j),0)
                for (u,w),s in D.t.items():
                    if 0 < u+w and u<=i and w<=j:
                        v -= s*t[i-u,j-w]
                t[i,j] = v*pow(D.t[0,0],-1,p)%p
        print('a =',r+1,'mod 2, a >= 2, k = 1, 2:',t[1,1],t[2,2])
        assert (t[1,1],t[2,2]) == ((10,1) if r==1 else (5,1))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    check()
