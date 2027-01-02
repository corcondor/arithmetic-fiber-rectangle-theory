"""Finite decoder for the binary valuation offset (decoder.md).
Uses sibling laurent.py from the Syndromes note. Python >=3.10.
"""
from math import factorial
from laurent import expand,Poly
import laurent


def val(x):
    assert x
    return (x&-x).bit_length()-1


def divide(a,d,bits):
    """Divide a residue known to have enough precision for an integral quotient."""
    p=val(d)
    assert not a% (1<<p)
    return (a>>p)*pow(d>>p,-1,1<<bits)%(1<<bits)


def coeff(m,bits):
    # H_j/j loses at most floor(log2(abs(j))) bits.
    prec=bits+8
    while prec-bits<(5*prec).bit_length():prec+=1
    H,z,w,U,dx=expand(prec,m)
    modulus=1<<bits
    assert prec-bits>=(5*prec).bit_length()
    F=2*m*m*(m+1)
    lam=(F*H.get(0,0))%(1<<prec)
    J=Poly({i:divide(F*h,i,bits) for i,h in H.items() if i})
    J=J-sum(J.values())
    Q=Poly({-2:1})-1
    laurent.mod=modulus
    J=Poly(J)
    factor=Poly(1)
    if m%4==1:
        factor=1+2*Q
        power=Poly(1)
        for i in range(1,2*bits+1):
            power=power*Q
            if i-val(i)<bits:
                J=J+power*divide((-2)**i,i,bits)
    assert all(not v%4 for v in J.values())
    quarter=Poly({i:v//4 for i,v in J.items()})
    exp=Poly(1)
    power=Poly(1)
    for i in range(1,bits):
        power=power*quarter
        exp=exp+power*divide(4**i,factorial(i),bits)
    exp=factor*exp
    W=Poly(w)*Poly(z)
    f=W
    for _ in range(3):f=W*dx(f)
    C=f
    W3=W*W*W
    for _ in range(bits):C=f-2*dx(W3*dx(C))
    assert C+2*dx(W3*dx(C))==f
    assert min(C)>=0
    B={}
    partial=0
    for i in range(max(C)+1):
        partial=(partial+C.get(i,0))%modulus
        B[i]=partial
    assert not partial
    A=Poly(B)*(1-2*z)
    assert z*A==(1-2*z)*C
    M=A*(1-2*m*(m+1)*U)*exp
    assert M.get(0,0)%2==1
    assert all(30*val(h)>=abs(i) for i,h in M.items())
    return lam,prec,M


def solve(m,n=1500,validate=False):
    assert n>=100
    label=m%(1<<(2*n))
    cutoff=(n+49)//50
    loss=n//100
    bits=cutoff+loss
    # Use at least cutoff+2*loss bits for ratios. The denominator
    # product has valuation at most v(j!)+loss, and changing any one
    # interval product by a parameter perturbation of order P produces
    # valuation >=P+v(j!)-floor(log2 j), by splitting at the changed
    # factor. For the denominator use relative precision P-loss.
    lam,prec,M=coeff(label,bits+max(loss,n.bit_length()))
    T=(label-lam)%(1<<prec)
    N=(T+label-1)%(1<<prec)
    p=max(val(v) if v else prec for d in range(1,n+1) for v in (T+d,N+1-d))
    if p>loss:return None
    b=1<<bits
    result=M.get(0,0)<<loss
    for sign in (1,-1):
        shift=loss
        unit=1
        for i in range(1,n+1):
            a,d=(T-i+1,N-i+1) if sign==1 else (N+i,T+i)
            if a==0:break
            va,vd=val(a),val(d)
            shift+=va-vd
            assert shift>=0
            unit=unit*(a>>va)*pow(d>>vd,-1,b)%b
            result+=M.get(sign*i,0)*(unit<<shift)
    result%=b
    if result==0:return None
    offset=val(result)-loss
    if not validate:return offset
    # Here m is the actual depth. Return None whenever the allocated
    # precision cannot certify h or its extra denominator guard.
    if not 1<=m<1<<min(prec,2*n) or T+m-1>=1<<prec:return None
    h=(m-1).bit_count()+T.bit_count()-(T+m-1).bit_count()
    if h>=prec:return None
    for j in range(n+1,100*h+1):
        if max(val(v) if v else prec for v in (T+j,N+1-j))>j//100:
            return None
    return h,offset,h+offset



if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    from verify import dual
    expected={9:(9,-6,3),41:(3,1,4),89:(5,0,5),(1<<42)+41:(4,1,5)}
    for m,target in expected.items():
        result=solve(m,validate=True)
        assert result==target
        print(m,result)
    for m,_,terms in dual(89):
        if m in expected:
            c=sum(terms)
            assert c.denominator%2 and val(c.numerator)==expected[m][2]
    print("Direct rational check at depths 9, 41 and 89 PASS")
