"""Intersect the 2-adic slope and the odd-prime tests for the two depths."""
from pathlib import Path
from jets import parameters
from gap import slope
import sys

if not __debug__:
    raise SystemExit("Assertions are required")

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"hamming"/"escape"))
from separation import P, PERIODS


def bad_table():
    folder=Path(__file__).resolve().parents[1]/"hamming"/"escape"
    from ast import literal_eval
    rows=(folder/'separation.txt').read_text("utf-8").splitlines()
    table={int(x):literal_eval(y) for x,y in
           (s.split(' ',1) for s in rows[:len(P)])}
    assert tuple(table)==P
    return table


def masks(p,R,Q):
    order=next(j for j in range(1,p) if pow(4,j,p)==1)
    # 4^b*(Q/2)*B = y-Q*x for x,y in R.
    inv=pow(Q//2,-1,p)
    targets={(y-Q*x)*inv%p for x in R for y in R}
    t=[0]*p
    for a in range(order):
        for h in targets:
            t[h*pow(4,-a,p)%p]|=1<<a
    return {c:[((1<<c)-1)//((1<<order)-1)*a for a in t]
            for c in PERIODS if c%order==0}


def check_bad(T,info):
    # B = B0 + mod j, 0<=j<T. The tables below index j.
    # Cumulative CRT combines residues with a common b in the first group.
    m=1
    parts=[(0,(1<<PERIODS[0])-1)]
    rest=info[PERIODS[0]][:]
    for p,y in info[PERIODS[0]]:
        if p*m>T: break
        rest.pop(0)
        u=pow(m,-1,p)
        rules=[(i,c) for i,c in enumerate(y) if c]
        parts=[(a+m*((x-a)*u%p),mask&c)
               for a,mask in parts for x,c in rules if mask&c]
        m*=p
    for r,free in parts:
        for j in range(r,T,m):
            h=free
            for p,y in rest:
                h&=y[j%p]
                if not h: break
            if not h: continue
            for d in PERIODS[1:]:
                h=(1<<d)-1
                for p,y in info[d]:
                    h&=y[j%p]
                    if not h: break
                if not h: break
            if h:
                return j
    return None


def threshold(bits,limit,U,bad,top=48):
    mod=1<<bits
    tried=mass=0
    for t in range(1,limit+1):
        for sign in (1,-1):
            Q=sign<<t
            l=min(40*Q,top*Q)-top
            h=max(40*Q,top*Q)-40
            start=l+1+((Q-1)*U-l-1)%mod
            if start>=h: continue
            n=(h-1-start)//mod+1
            tried+=1
            mass+=n
            info={d:[] for d in PERIODS}
            for p,R in bad.items():
                for d,y in masks(p,R,Q).items():
                    a,k=start%p,mod%p
                    info[d].append((p,[y[(a+k*j)%p] for j in range(p)]))
            r=check_bad(n,info)
            if r is not None:
                return t,sign,tried,mass
    return limit+1,0,tried,mass


if __name__=='__main__':
    r,e,_=parameters()
    U=slope(r,e,8191)
    bad=bad_table()
    for bits in (16,64,8191):
        first,sign,tested,mass=threshold(bits,bits+20,U,bad)
        assert first==bits+21 and sign==0
        print("bits",bits,"gap at least",first,
              "nonempty sign cases",tested,"integers before odd tests",mass)
    # The wider critical window from hamming/words.
    from json import loads
    digits=loads((Path(__file__).resolve().parents[1]/"hamming"/"words"/"digits.json").read_text("ascii"))
    modulus=1<<2051
    assert digits["R"]==r%modulus and digits["R1"]==e%modulus
    print("R and R' match the 2051-bit calculation of hamming/words")
    p0,p1=r//4,(r+e)//4
    # At b=9, the only possible large factor is i=40D^2.
    D=512
    mx=0
    survived=[]
    for k in range(20*D+1,40*D,2):
        z=(k*k*(p0+p1*D*k)-5)%(1<<12)
        if not z:
            survived.append(k)
            assert any(D*k%p not in R for p,R in bad.items())
            continue
        mx=max(mx,(z&-z).bit_length()-1)
    print("b=9: 10,240 odd multipliers, largest v<12, lifts excluded by at least one odd prime",mx,survived)
    result=threshold(8191,8211,U,bad,top=80)
    print("wide window 20..40: first unexcluded lower bound, sign, cases, count",result)
    assert result==(8212,0,56,167772160)
