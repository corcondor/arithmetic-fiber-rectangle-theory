"""Check that every nontrivial polynomial of bounded total degree
gives a nonzero function. Only pivots which are units mod 5 are used.
"""
from flint import nmod_poly
def certificate(data, degree, e, verbose=True):
    M=5**e
    N=len(data)
    m=(degree+1)*(degree+2)//2
    assert N==m and not data[0]
    A=lambda u:nmod_poly(u,M)
    d=A([x%M for x in data])
    t=[A([1])]
    for i in range(degree):
        t.append((t[-1]*d).truncate(N))
    rows=[t[j].left_shift(i-j).truncate(N)
        for i in range(degree+1) for j in range(i+1)]
    pivots={}
    loss=0
    ranks=[]
    for precision in range(e,0,-1):
        rest=[]
        for v in rows:
            for j in range(N):
                c=int(v[j])
                if j in pivots:
                    if c:
                        v-=c*pivots[j]
                elif c%5:
                    pivots[j]=v*pow(c,-1,M)
                    break
            else:
                coeff=list(map(int,v.coeffs()))
                assert not any(x%5 for x in coeff)
                rest.append(A([x//5 for x in coeff]))
        rows=rest
        ranks.append(len(pivots))
        assert len(rows)+len(pivots)==m
        loss+=len(rows)
        if not rows:
            break
    if verbose:
        print('degree',degree,'rows',m,'columns',N,'ranks',*ranks)
        if not rows:print('last pivot',max(pivots),'determinant valuation',loss)
    return len(pivots),loss if not rows else None

def parse(text):
    data=[0]
    for row in text.splitlines():
        if not row.strip():continue
        i,y=map(int,row.split()[:2])
        if i==0:
            assert not y
            continue
        assert i==len(data) and y%5==0
        data.append(y//5)
    return data

if __name__=='__main__':
    from pathlib import Path
    data=parse(Path(__file__).with_name('jets.txt').read_text(encoding='ascii'))
    assert len(data)==496 and all(0<=x<5**25 for x in data)
    assert [x%5 for x in data[:4]]==[0,1,3,4]
    pivots,val=certificate(data,30,25)
    assert (pivots,val)==(496,4237)
