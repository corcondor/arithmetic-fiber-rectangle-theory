"""Direct polynomial certificates for the five infinite CM norm families."""
from lift16 import red, add, mul, p, jet, kernel, cases
from norms import direct, multiplier
pairs={
    1: ([1], []),
    3: ([0,3], [1]),
    9: ([31,34,40,14,35], [13,17,4,18,9]),
    27: ([8,34,23,17,34,25,23,1,12,39,3,29,14],
         [30,31,25,25,11,26,39,20,25,35,24,1,27,21]),
    39: ([28,31,33,13,2,33,4,31,21,15,37,36,35,7,19,38,24,10,14,19],
         [40,35,15,20,37,33,35,34,14,29,1,19,5,23,21,37,8,19,13,36])
}
if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    assert pairs.keys()==cases.keys()
    L,*_=direct(39)
    K,B=kernel(285)
    for r,(a,b) in pairs.items():
        M=multiplier(r,K,p)
        print('r',r,'A',a,'B',b)
        print('M',M)
        assert red(add(mul(a,a),mul(b,b),-3))==red(L[r])
        values=[]
        for i in range(4):
            m=r+82*i
            N=red(add(mul(a,a),mul(b,b),-3))
            assert N==jet(m,1,K,B)
            values.append(sum(N)%p)
            a,b=red(mul(a,M)),red(mul(b,M))
        assert all(values)
        print('L_r(1), M_r(1)^2:',values[0],sum(M)**2%p,'first four values:',values)

