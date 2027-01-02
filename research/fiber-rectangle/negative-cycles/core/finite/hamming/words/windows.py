"""Bit certificates. Everything except reported logarithms uses integers."""
from collections import Counter
import json
from math import log2
from pathlib import Path
if not __debug__:
    raise SystemExit("Enable assertions")
here = Path(__file__).resolve().parent
raw=json.loads((here/'digits.json').read_text())
P,R,R1,g=(raw[t] for t in ('precision','R','R1','g'))
assert P==2048 and R%65536==33940 and R1%1024==832
assert 0<=g<2**P and g%4==1 and (g*g*R-20)%(1<<(P+3))==0
assert [R1,R]==[int(row.split()[-1],16) for row in (here/'primary.txt').read_text().splitlines()]
c=R//4
Y=(-5*(c+R1//4)*pow(c,-2,2**P))%2**P
assert Y%128==15
J=(-(Y>>7))%(1<<(P-7))
print('Two calculations agree modulo 2^2051. The root has 2048 certified bits.')
print('Y mod 2^2048 (ordinary hexadecimal)',hex(Y))
print('J mod 2^2041 (ordinary hexadecimal)',hex(J))
def val(x):
    assert x
    return (x&-x).bit_length()-1

def stats():
    s=format(g,'02048b')[::-1]
    print('g, low bits first, offset shown on left')
    for i in range(0,P,64):
        print(f'{i:4d}',s[i:i+64])
    print('prefix, ones, w, words, normalized empirical block entropy')
    for n in (128,256,512,1024,2048):
        for w in (1,2,4,6,8,9,10,11,12,14,16,18,19,20):
            N=n+1-w
            B=Counter(s[i:i+w] for i in range(N))
            H=-sum((d/N)*log2(d/N) for d in B.values())/w
            print(n,s[:n].count('1'),w,len(B),f'{H:.6f}')
            if n==P and w==9:
                print('length-nine words absent from this prefix only:',
                      [f'{i:09b}' for i in range(512) if f'{i:09b}' not in B])
    u,t=min(((((g^(g>>t))%(1<<(P-t))).bit_length()+t),t) for t in range(1,P+1))
    print('minimum preperiod plus period, witness preperiod and period',u,u-t,t)
    assert (u,t)==(2038,245)
    assert s.count('1')==1011 and len({s[i:i+8] for i in range(P-7)})==256
    assert len({s[i:i+20] for i in range(P-19)})==2029

def inspect():
    possible=[];hist=Counter();records=[];early=[]
    for b in range(9,2045):
        D=1<<b
        for sigma in [1,-1]:
            low=(sigma*g-D//2)%(4*D)
            for q in range(5,10):
                if b>2037 and q!=5:
                    continue
                k=sigma*(q*4*D+low)
                assert k%4==1 and (k-g)%(D//2)==0
                C=k>>(b-1)
                assert (40<=C<=79) if sigma==1 else (-80<=C<=-41)
                e=(k-g-sigma*(D//2)*Y)%(1<<P)
                l=val(e) if e else P
                assert l>=b+2
                if b==9: early.append(l)
                if l>=min(2*b-3,P):
                    possible.append((b,sigma,q,k,l))
                if q==5:
                    assert l<min(P,2*b-3)
                    hist[l-b]+=1
                    if l-b>=13:records.append((b,sigma,l))
    assert max(early)==14
    assert possible==[(11,1,6,50737,20)]
    assert sum(hist.values())==4072
    print('b=9, max linear valuation',max(early))
    print('Reached the quadratic level at b<=2037:',possible)
    print('The necessary exact valuation there is 19, not 20.')
    print('original two branches b=9..2044, valuation excess and count',sorted(hist.items()))
    print('largest excess, b, sign and valuation',max(hist),records)
    pairs=[]
    for h in range(1,2026):
        tail=J>>h
        test=(tail^(J if (tail^J)&1==0 else ~J))%(1<<(P-7-h))
        assert test
        w=val(test)
        pairs.append((h+9+w,h,w))
    assert max(pairs)[0]<2038
    print('largest forced b for gaps 1..2025 (b,h,w)',max(pairs))
    print('largest prefix match among these gaps',max(w for b,h,w in pairs))

if __name__=='__main__':
    stats()
    inspect()
