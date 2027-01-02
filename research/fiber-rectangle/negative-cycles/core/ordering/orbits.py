"""CM certificate for the displacement at 41 block spins.
Original questions by Yuta Shibahara (corcondor).
Joint work by Yuta Shibahara and AI, research draft.
Pure Python integers. All error bounds are absolute complex l1 radii.
"""
from math import isqrt, gcd


S = 10**550
CUT = 400
P = 841
D = 1-4*P


def require(ok):
    if not ok:
        raise ArithmeticError('inconsistent CM certificate')


def ceil(a,b):
    return -((-a)//b)


def whole(n):
    return n*S,0,0


def add(a,b):
    return (a[0]+b[0],a[1]+b[1],a[2]+b[2])


def times(a,n):
    return a[0]*n,a[1]*n,a[2]*abs(n)


def mul(a,b):
    x,y,r = a
    u,v,s = b
    e = (abs(x)+abs(y))*s+(abs(u)+abs(v))*r+r*s
    return (x*u-y*v)//S,(x*v+y*u)//S,2+ceil(e,S)


def div(a,n):
    require(n > 0)
    return a[0]//n,a[1]//n,2+ceil(a[2],n)


def widen(a,r):
    return a[0],a[1],a[2]+r


def atan_inverse(n):
    x = 0
    for j in range(401):
        x += ((-1)**j*S)//((2*j+1)*n**(2*j+1))
    require(803*n**803>S)
    return x,0,402


PI = add(times(atan_inverse(5),16),times(atan_inverse(239),-4))


def exp_ball(a):
    b = div(a,2048)
    require(5*(abs(b[0])+abs(b[1])+b[2]) < S)
    p = whole(1)
    den = 1
    for k in range(321,0,-1):
        p = add(whole(1),div(mul(b,p),k))
        den *= k
    require(2*S < 5**322*den*322)
    p = widen(p,1)
    for _ in range(11):
        p = mul(p,p)
    return p


def convolution(a,b):
    return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(CUT+1)]


def qj_coefficients():
    s1,s3 = [0]*(CUT+1),[0]*(CUT+1)
    for d in range(1,CUT+1):
        for n in range(d,CUT+1,d):
            s1[n] += d
            s3[n] += d**3
    h = [1]
    for n in range(1,CUT+1):
        t,r = divmod(24*sum(s1[d]*h[n-d] for d in range(1,n+1)),n)
        require(r==0)
        h.append(t)
    e = [1]+[240*m for m in s3[1:]]
    out = convolution(convolution(e,e),convolution(e,h))
    require(out[:4] == [1,744,196884,21493760])
    return out


COEFFS = qj_coefficients()


def j_ball(a,b,D=D):
    v = isqrt((-D)*S*S)
    arg = div(mul(PI,(v,b*S,1)),a)
    q = exp_ball(times(arg,-1))
    require(200*(abs(q[0])+abs(q[1])+q[2]) < S)
    w = whole(0)
    for x in COEFFS[::-1]:
        w = add(whole(x),mul(q,w))
    # |W| < 10**9 on the circle of radius 1/8.
    # For complex w, the l1 norm is at most twice the modulus.
    tail = ceil(2*S*10**9*25,24*25**(CUT+1))
    return mul(widen(w,tail),exp_ball(arg))


def exact_integer(a):
    x,y,r = a
    t = (x+S//2)//S
    require(abs(x-S*t)+abs(y) <= r and 2*r<S)
    return t


def reduced(D=D):
    out = []
    for a in range(1,isqrt((-D)//3)+1):
        for b in range(-a+1,a+1):
            c,t = divmod(b*b-D,4*a)
            if not t and (c>a or (a==c and b>=0)) and gcd(a,gcd(b,c))==1:
                out.append((a,b,c))
    return out


def reduce_form(a,b):
    while True:
        b = (b+a-1)%(2*a)-a+1
        c,t = divmod(b*b-D,4*a)
        require(t==0)
        if a<c or (a==c and b>=0):
            return a,b,c
        a,b = c,-b


def lift(p,r,j):
    a = 1
    x = 0
    for i in range(j):
        xs = [x+k*a for k in range(p) if (x+k*a)%p == r and
              ((x+k*a)**2-(x+k*a)+P)%(a*p) == 0]
        require(len(xs)==1)
        x, = xs
        a *= p
    return a,x


def marked(j,u):
    a,r = lift(11,3,j)
    if u:
        r += (-r*pow(a,-1,29))%29 * a
        a *= 29
    return reduce_form(a,1-2*r)


def modmul(a,b,p):
    v = [0]*(len(a)+len(b)-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            v[j+k] = (v[j+k]+x*y)%p
    return v


def evalmod(a,x,p):
    r = 0
    for v in a[::-1]:
        r = (r*x+v)%p
    return r


def trim(a):
    r = list(a)
    while r and not r[-1]:
        r.pop()
    return r


def rem(f,g):
    a = trim(f)
    b = trim(g)
    inv = pow(b[-1],-1,41)
    while len(a)>=len(b):
        v = a[-1]*inv
        for i,z in enumerate(b):
            a[len(a)-len(b)+i] = (a[len(a)-len(b)+i]-v*z)%41
        a = trim(a)
    return a


def monic_gcd(f,g):
    while g:
        f,g = g,rem(f,g)
    return [x*pow(f[-1],-1,41)%41 for x in f]


def plus(f,g,m=1):
    a = [0]*max(len(f),len(g))
    for i,v in enumerate(f):
        a[i] += v
    for i,v in enumerate(g):
        a[i] += v*m
    return trim([v%41 for v in a])


def four_orbits(h):
    f = [t%41 for t in h]
    x = [0,1]
    y = x
    orbit = []
    for n in range(4):
        orbit.append(y)
        y0 = y
        for _ in range(40):
            y = rem(modmul(y,y0,41),f)
    require(y == x and monic_gcd(f,plus(orbit[2],x,-1)) == [1])
    trace = []
    alt = []
    for j,q in enumerate(orbit):
        trace = plus(trace,q)
        alt = plus(alt,q,(-1)**j)
    factors = []
    for t in range(41):
        g = monic_gcd(f,plus(trace,[t],-1))
        if len(g)==1:
            continue
        w = rem(modmul(alt,alt,41),g)
        factors.append(g)
        print('trace',t,'factor',g,'alternating square',w)
    print('orbit count',len(factors))
    require(len(factors)==4 and all(len(g)==5 for g in factors))
    return factors


def rmono(f,g,p):
    require(g[-1] == 1)
    a = list(f)
    for i in range(len(a)-len(g),-1,-1):
        z = a[i+len(g)-1]
        for j,x in enumerate(g):
            a[i+j] = (a[i+j]-z*x)%p
    return a[:len(g)-1]


def solve(A,b):
    n = len(b)
    m = [list(u)+[v] for u,v in zip(A,b)]
    for i in range(n):
        j = next(j for j in range(i,n) if m[j][i]%41)
        m[i],m[j] = m[j],m[i]
        inv = pow(m[i][i],-1,41)
        m[i] = [(x*inv)%41 for x in m[i]]
        for j in range(n):
            if j!=i:
                m[j] = [(x-m[j][i]*y)%41 for x,y in zip(m[j],m[i])]
    return [row[n] for row in m]


def lift_poly(h,g,s):
    p = 41
    for e in range(1,s):
        b = rmono(h,g,p*41)
        require(all(z%p==0 for z in b))
        ds = []
        for i in range(len(g)-1):
            f = g.copy()
            f[i] += p
            ds.append([(x-y)//p for x,y in zip(rmono(h,f,41*p), b)])
        d = solve(zip(*ds),[-t//p for t in b])
        g = [w+p*v for w,v in zip(g,d+[0])]
        p *= 41
        require(not any(rmono(h,g,p)))
    return g


def quartic_square(h,g,s):
    d,c,b,a,_ = lift_poly(h,g,s)
    poly = [4*b*d-a*a*d-c*c,a*c-4*d,-b,1]
    roots = [t for t in range(41) if evalmod(poly,t,41)==0]
    require(len(roots)==1)
    z = -lift_poly(poly,[(-roots[0])%41,1],s)[0]
    return (a*a-4*(b-z))%41**s


def lifts(h,gs):
    squares = []
    for g in gs:
        b = quartic_square(h,g,5)
        w = pow(b,-1,41**5)
        squares.append(b%41)
        if b%41==14:
            require(g==[38,25,11,32,1] and w%1681==946)
        print((-g[-2])%41,b,[w%41**i for i in range(1,6)], (w-3)//41%41)
    require(squares==[14,19,30,6])


def small_degrees():
    # All possibilities for anti-invariant orbits of length <= 4.
    # A principal power would have primitive norm 41^d = u^2+uv+Pv^2.
    # Reject divisibility of both coordinates by 41 (the opposite prime).
    ans = {}
    for d in range(1,5):
        q = 41**d
        for n in range(9,isqrt(2*q-1)+1,8):
            p = (n*n+1)//2
            w = 4*p-1
            if n in ans or pow(-w,20,41) != 1:
                continue
            for v in range(1,isqrt(4*q//w)+1):
                t = 4*q-w*v*v
                z = isqrt(t)
                if z*z == t and ((z-v)//2 % 41 or v%41):
                    u = (z-v)//2
                    require(u*u+u*v+p*v*v == q)
                    ans[n] = d
                    print("principal power: N,d,u,v",n,d,u,v)
                    break
    require(ans=={9:1,57:2,25:4,41:4})


def check_other(n,d,expected):
    D=-2*n*n-1
    hh = [whole(1)]
    for a,b,c in reduced(D):
        v = j_ball(a,b,D)
        hh = [add(x,times(mul(v,y),-1)) for x,y in
              zip([whole(0)]+hh,hh+[whole(0)])]
    h = [exact_integer(x) for x in hh]
    f = [t%41 for t in h]
    x = rem([0,1],f)
    y = x
    trace,alt=[],[]
    for j in range(d):
        if j==d//2 and d>1:
            require(monic_gcd(f,plus(y,x,-1))==[1])
        trace = plus(trace,y)
        alt = plus(alt,y,(-1)**j)
        t = y
        for _ in range(40):
            y = rem(modmul(t,y,41),f)
    require(y==x)
    print("N",n,"degree",d,"H",f)
    if d==1:
        return
    w = rem(modmul(alt,alt,41),f)
    obs = []
    for i in range(41):
        g=monic_gcd(f,plus(w,[i],-1))
        if len(g)>1:
            tr = rem(trace,g)
            require(len(g)==d+1 and len(tr)==1)
            print("trace",tr[0],"factor",g,"alternating square",i)
            obs.append(i)
            if i==14:
                require(g==[7,1,1])
                pp = 41**5
                c,b,_ = lift_poly(h,g,5)
                sig = pow(b*b-4*c,-1,pp)
                require(sig%1681==823)
                print("Quadratic inverse square", [sig%41**i for i in range(1,6)])
    require(obs == expected)


def marked_eight():
    n = 17
    p = 41
    w = (n*n+1)//2
    disc = 1-4*w
    fs = reduced(disc)
    require(disc==-579 and len(fs)==8 and -32231==disc-4*193*p)
    for y in (w,8058):
        require([i for i in range(p) if (i*i-i+y)%p==0]==[18,24])
    print("N=17, forms",fs)
    t = whole(0)
    poly = [whole(1)]
    for a,b,c in fs:
        v = j_ball(a,b,disc)
        # The leading or trailing coefficient gives a representative prime to 3.
        m = a if a%3 else c
        require(m%3)
        t = add(t,times(v,1 if m%3==2 else -1))
        poly = [add(x,times(mul(v,y),-1)) for x,y in
                zip([whole(0)]+poly,poly+[whole(0)])]
    h = [exact_integer(x) for x in poly]
    f = [z%p for z in h]
    require(f == [20,34,2,0,23,12,4,13,1])
    # Verify full orbit and its alternating square also by finite-field arithmetic.
    x = [0,1]
    v = x
    b = []
    for i in range(8):
        if i==4:
            require(monic_gcd(f,plus(v,x,-1))==[1])
        b = plus(b,v,(-1)**i)
        v0 = v
        for _ in range(40):
            v = rem(modmul(v,v0,p),f)
    require(v==x and rem(modmul(b,b,p),f)==[34])
    s = exact_integer(mul(t,t))
    k = isqrt(s//193)
    require(t[0]>t[2] and s==193*k*k and k%1681==453)
    print("H_-579 mod 41, low first",f)
    print("8-point sum divided by sqrt(193):",k)
    print("8-point square mod 41^2, scaled square mod 41^2",s%1681,64*s%1681)
    return k


def compare(k,C):
    p = 41
    require((C+8*k)%(p*p)==10*p)
    require(C*pow(k,-1,p*p)%(p*p)==197)
    z = 64*193*(3*C+8*k)**2
    require((z-481)%(p**4)==p*p*(1+14*p))
    # Solve 256*193*(C+u*(-8*k-C))^2=481 for a p-adic integer u.
    def error(a):
        return 256*193*(C-a*(8*k+C))**2-481
    n = 9
    u = 0
    for j in range(n):
        a, = [v for i in range(p) if error(v:=u+i*p**j)%p**(j+2)==0]
        u = a
    require((2*u+1)%p==0)
    print("u modulo 41^j for j=1,...,9",[u%p**j for j in range(1,n+1)])
    print("256 Y^2 - 481 divided by 41^2 mod 1681:",((z-481)//p**2)%p**2)
    # Scale by 16. Trace of the nth power from x^2-82*x+1681-delta.
    def fastpow(x,n,M,delta):
        w = (1,0)
        v = (x,1)
        def prod(a,b):
            return ((a[0]*b[0]+delta*a[1]*b[1])%M,(a[1]*b[0]+a[0]*b[1])%M)
        while n:
            if n&1:
                w = prod(w,v)
            n //= 2
            v = prod(v,v)
        return 2*w[0]%M
    def val(n):
        require(n)
        v = 0
        while n%p==0:
            v += 1
            n //= p
        return v
    tests = sorted(set(range(1,151))|{j*p**a+x for j in (1,2,3)
                                      for a in range(1,10) for x in (-1,0,1)})
    M = p**24
    for n in tests:
        values = []
        for d in (481,z):
            delta = d%M
            values.append(fastpow(41,n,M,delta))
        require(val(values[0])==(1+val(n) if n%2 else 0))
        if n==1:
            require(values[0]==values[1])
        else:
            req = (3+val(n*(n-1))) if n%2 else (2+val(n))
            require(val(values[0]-values[1])==req)
    print("Power traces verified",len(tests),"largest n",max(tests))
    require(pow(75*pow(16,-1,p*p),40,p*p)==1-2*p+p*p)
    unit = 16
    row = []
    for a in range(10):
        n = p**a
        delta = 481
        raw = fastpow(41,n,M,delta)
        value = (192*(-1)**a*(raw//n)*pow(pow(unit,n,M),-1,M))%(p**13)
        row.append(value)
        require(value%p**2==984)
        if a:
            require(val(row[a]-row[a-1])==a+1)
    print("Signed traces times 192/n, mod 41^13:",row)


def pell():
    for b in (17,41):
        m = (2*b*b+1)//3
        def prod(a,c):
            return (a[0]*c[0]+6*m*a[1]*c[1],a[1]*c[0]+a[0]*c[1])
        u = (4*b*b+1,2*b)
        v = (1,0)
        e = []
        for i in range(1,41):
            v = tuple(x%41 for x in prod(v,u))
            if v==(1,0):
                e.append(i)
        print("N base",b,"unit order at 41",e[0])
        require(e[0]==(20 if b==17 else 1))
        # (2N+y*sqrt(6M)) advances by u for each increase of 2 in the odd index.
        v = (2*b,1)
        for j in range(1,410,2):
            n,y = v[0]//2,v[1]
            require(2*n*n+1==3*m*y*y and y%41!=0)
            require(n%8==j%8 and n%3)
            if b==41:
                a = 1
                t = j
                while not t%41:
                    t //= 41
                    a += 1
                require(not n%41**a and n%41**(a+1))
            else:
                require(n%41 and ((n*n-2)%41==0)==(j%20 in (1,19)))
            v = prod(v,u)
        print("Pell points through odd index 409 OK")


def local_checks():
    p = 41
    q = p*p
    # Part XV integer coefficient of the signed sum (genus41.txt).
    C = -6362513747326635128644057446645015821571607786938656575279273581755017818751982817232841858430341322539642834042069792330824254182175053425686041804842052449131108680544773366052319080598338624597515790132686470918872753076099259678689203553347
    require(C%q == 148)
    compare(marked_eight(),C)
    pell()
    # Division of E_4^2 (= E_8) by E_6, modulo 41^2.
    def sigma(i,h):
        return sum(j**h for j in range(1,i+1) if not i%j)
    v = [1]
    for n in range(1,p+1):
        v.append((480*sigma(n,7)+504*sum(v[n-i]*sigma(i,5) for i in range(1,n+1)))%q)
    require((v[1],v[2]%p,v[p])==(984,37,287))
    # x^2=(3-s)/(2s). Display x^2/p modulo p at the four ramified values.
    a0 = 193*C*C
    t0 = 481*pow(256,-1,q)%q
    sq = [a0%q,t0,946,823]
    residues = [((3-s)//p)*pow(2*s,-1,p)%p for s in sq]
    print("Squares mod 41^2",sq,"inverse coordinates / 41 mod 41",residues)
    require(sq==[1438,1151,946,823] and residues == [1,9,3,24])
    require(256*(3-t0)%q==v[p] and (3-a0)%q==v[1]//4)
    # Select the sign agreeing with 3 in the residue field.
    ratio = 7*2*a0*pow(962*((3-a0)//p),-1,p**7)%(p**7)
    root = 3
    for j in range(1,7):
        unit = p**j
        root += (((ratio-root*root)//unit)*pow(2*root,-1,p)%p)*unit
    require((root*root-ratio)%(p**7)==0)
    print("Ratio with first digit 3, mod 41^2 and mod 41^7:",root%q,root)
    require(root%q == 3-2*p+q)
    for m in (1,2,3,4,5):
        n = p**m
        require(n%8==1 and n%3)
        z = (2*n*n+1)//3
        require(3*z == 2*n*n+1)
        den = pow(z,-1,p**(2*m+1))
        require((den-3)%(p**(2*m+1)) == (p-6)*p**(2*m))
    require(1121==19*59 and 1-4*841==-3*1121)
    require(pow(1121,-1,q)==3)
    print("Signed trace at N=41: primitive inverse square 3 mod 41^2.")
    print("v1 mod 41^2, v2 mod 41, v41 mod 41^2:",v[1],v[2]%p,v[p])


def main():
    fs = reduced()
    forms = {(j,u):marked(j,u) for j in range(8) for u in range(2)}
    require(len(fs)==16 and sorted(forms.values())==fs)
    require(marked(8,0)==marked(0,0))
    for j in range(1,5):
        a,r = lift(41,5,j)
        require(reduce_form(a,1-2*r)==forms[(2*j%8,j%2)])
    roots = {key:j_ball(a,b) for key,(a,b,c) in forms.items()}
    hh = [whole(1)]
    for v in roots.values():
        hh = [add(x,times(mul(v,y),-1)) for x,y in
              zip([whole(0)]+hh,hh+[whole(0)])]
    h = [exact_integer(x) for x in hh]
    print('Class polynomial, constant first modulo 41:')
    print([x%41 for x in h])
    print("H(0), H(1728), H(54000) mod 41:",*(evalmod(h,x,41) for x in (0,1728,54000)))
    print("Class labels and forms:", sorted(forms.items()))
    for a,b in ((0,1),(1,1),(1,0)):
        value = whole(0)
        for (j,u),v in roots.items():
            value = add(value,times(v,(-1)**(a*j+b*u)))
        square = exact_integer(mul(value,value))
        rad = [d for d in (57,177,1121) if d*isqrt(square//d)**2==square]
        require(len(rad)==1)
        c = isqrt(square//rad[0])
        require(value[0]+value[2]<0)
        require((rad[0],square%41,c%41)=={(0,1):(177,15,11),(1,1):(1121,24,20),(1,0):(57,36,22)}[(a,b)])
        print("Character",a,b,"square =",rad[0],"*",c,"^2; residue",square%41,c%41)
    lifts(h,four_orbits(h))
    small_degrees()
    check_other(9,1,[])
    check_other(25,4,[11,22,27])
    check_other(57,2,[13,14,22,24,26,30,34])
    local_checks()
    return h


if __name__=="__main__":
    main()
