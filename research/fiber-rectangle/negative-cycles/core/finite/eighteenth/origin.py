"""Exact checks for the original exchange Hamiltonian, with no cycle formula for Q."""
from fractions import Fraction
from itertools import combinations, permutations
from math import prod
if not __debug__:
    raise RuntimeError("enable assertions")
tables = [('++++++++','+++----+','++-+--+-','++----++'),
          ('++++++++','++++--++','++---+-+','++---++-')]
def analyze(table):
    S=[[1 if t=='+' else -1 for t in row] for row in table]
    rows=range(4); cols=range(8)
    neg=[]
    # Unoriented simple alternating cycles. Root at smallest row,
    # and orient toward the smaller of the two adjacent column labels.
    for k in (2,3,4):
        count=0
        for r in permutations(rows,k):
            if min(r)!=r[0]: continue
            for c in permutations(cols,k):
                if c[0]>c[-1]: continue
                if prod(S[r[i]][c[i]]*S[r[i]][c[i-1]]
                        for i in range(k))<0:
                    count+=1
        neg.append(count)
    rect=[(set(r),set(c)) for r in combinations(rows,2) for c in combinations(cols,2)
          if prod(S[i][j] for i in r for j in c)<0]
    D=sum(a.isdisjoint(b) and u.isdisjoint(v) for (a,u),(b,v) in combinations(rect,2))
    G=[[sum(x*y for x,y in zip(s,t)) for s in S] for t in S]
    det=sum((-1)**sum(a>b for a,b in combinations(P,2))*prod(G[i][P[i]] for i in rows)
            for P in permutations(rows))
    psi={J:prod(S[i][J[i]] for i in rows) for J in permutations(cols,4)}
    def swap(J,i,j):
        u=list(J)
        u[i],u[j]=u[j],u[i]
        return tuple(u)
    q={J:sum((x-psi[swap(J,i,j)])//2 for i,j in combinations(rows,2)) for J,x in psi.items()}
    L=Fraction(sum(q[J]*psi[J] for J in psi),len(psi))
    T=L*L-Fraction(sum(v*v for v in q.values()),len(psi))
    assert neg==[88,672,2512] and det==4*neg[2]+16*D-20*neg[1]
    assert T==L*L-5*L+Fraction(3*neg[1],336)-Fraction(8*D,1680)
    print("counts",*neg,"disjoint pairs",D,"det",det,"linear",L,"quadratic",T)
    return T

if __name__=="__main__":
    a,b=map(analyze,tables)
    assert a-b==Fraction(8,105)
    print("quadratic difference",a-b)

