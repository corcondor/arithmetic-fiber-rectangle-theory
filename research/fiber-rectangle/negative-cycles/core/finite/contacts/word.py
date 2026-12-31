"""Compare the angular component with the original word, evaluated in F_p.

No division by factorials. No elliptic input is used to compute L_m.
"""
from contact import mul


def word(n,p):
    w,v=[0,1],[0]
    for j in range(1,n+1):
        v.append(sum(i*w[i]*w[j+1-i] for i in range(1,j+1))%p)
        if j<n:
            w.append(sum((1-2*i)*v[i]*w[j+1-i] for i in range(1,j+1))%p)
    K=mul(mul(w,w,p),w,p)[2:]
    K += [0]*(n+1-len(K))
    a=w
    for _ in range(3):
        a=[sum(w[r+1-i]*i*a[i] for i in range(1,r+1))%p
           for r in range(n+1)]
    ans=[None,a[1]]
    for j in range(1,n):
        a=[((r-j)*a[r]+2*(r+1)*sum(i*i*K[r-i]*a[i] for i in range(j,r)))%p
           for r in range(n+1)]
        assert not any(a[:j+1])
        ans.append(pow(4,j,p)*a[j+1]%p)
    return ans


def main():
    L=word(206,41)
    assert L[1:4]==[1,(-36)%41,1728%41]
    print('L_1,L_2,L_3 modulo 41',L[1:4])
    ans=L[1::41]
    assert ans==[pow(ans[1],i,41) for i in range(len(ans))]
    print('L_(1+41n) modulo 41',ans)
    assert ans[2]==36==L[3]**2
    print('L_(1+82n) modulo 41',ans[::2])
    print('p L_3 L_(p+1) L_(2p+1)')
    for p in (13,17,19,23,29,31,41,43):
        v=word(2*p+1,p)
        assert v[-1]==v[p+1]**2%p
        print(p,v[3],v[p+1],v[-1])


if __name__=='__main__':
    main()
