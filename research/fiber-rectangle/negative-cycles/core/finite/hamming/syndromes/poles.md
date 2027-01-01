# Positive Laurent shifts and a finite sum with fixed residues

Yuta Shibahara (corcondor) proposed the information-theoretic use of tests on the differential recurrence, with particular attention to the sum after carries. This unrefereed continuation and the accompanying arithmetic checks were developed by ChatGPT. It leaves the all-depth conjecture open.

**Normalization.** In [the sharper estimate](sharp.md) and [the disk argument](disks.md), $N-(2a-1)=2(S-a)$, so the corresponding residue there equals $\rho_{2a-1}/2$ in this note's notation.

## 1. Notation and result

Use [the manuscript](Syndromes_JA.pdf), [the adjoint argument](branch.md) and [the normalized digit formula](window.md). Write $v=v_2$, $v(0)=+\infty$. For $m\ge1$ put

$$
 r=m-1,\quad T=m-\lambda(m),\quad N=r+T,\quad
 b_i=\binom{N-i}{r},\quad h=v(b_0),\quad
 c_m=\sum_{i\in\mathbb Z}M_i(m)b_i .
$$

Here $\lambda(m)=2m^2(m+1)R(m)$ and $R$ has even coefficients. In this note $N$ is a scalar. The multiplier called $N$ in the adjoint note is not needed.

There exist constants $\rho_d\in\mathbb Z_2$ indexed by positive odd integers $d$, **independent of the depth**, and a unit $E(m)\in1+2\mathbb Z_2$ such that

$$
 \boxed{\displaystyle
 c_m=E(m)b_0+
   \sum_{\substack{1\le d<r\\ d\ {\rm odd}}}
   \rho_d\, B_{r,d}(N),\qquad
 B_{r,d}(X)=\frac{1}{r!}\prod_{\substack{0\le j<r\\j\ne d}}(X-j).
 } \tag{1}
$$

The polynomials $B_{r,d}$ define the terms even if $N=d$. For $b_0\ne0$ one has $B_{r,d}(N)=b_0/(N-d)$. The constants satisfy

$$
 v(\rho_d)\ \ge\ v(d+1)+
 \left\lceil\min\left(\frac{d+2}{2},\,1+\frac{2(d+1)}5\right)\right\rceil.
 \tag{2}
$$

In particular the positive terms capable of cancelling the unit are controlled by a sparse set of near coincidences of a single two-adic number with odd integers. The first exact valuations are

| $d$ | 1 | 3 | 5 | 7 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| $v(\rho_d)$ | 6 | 7 | 13 | 12 | 11 | 14 |

## 2. A steeper bound on the positive side

For every $i\ge1$ and all $m\in\mathbb Z_2$,

$$
 \boxed{\displaystyle v(M_i(m))\ge
 a_i:=\left\lceil\min\left(\frac{i+1}{2},1+\frac{2i}{5}\right)\right\rceil.} \tag{3}
$$

The proof starts by clearing the denominators of the original nonlinear equation. Put $x=z(1-z)$, $y=1-z$ and $s=1-2z$. Writing subscripts for differentiation in $z$ gives

$$
 s^3(W-x)=(1-8x)W^2W_z-2xsW(W_z^2+WW_{zz}).
 \tag{4}
$$

In fact $s^2-4x=1-8x$. In the binary expansion $W=z+\sum_{a\ge1}2^a W_a(z)$ the digit polynomials satisfy

$$
 \deg W_a\le 2a\qquad(a\ge1).
$$

To see this, use the lift modulo two with linearized operator $L=z^2\partial_z$ on the right and identity on the left. The inverse of $1-L$ is $1+L$ because $L^2=0$ in characteristic two. It preserves the space of polynomials of degree at most **the even number** $2a$, since the derivative of the highest possible monomial then vanishes.

For the first correction, the right side of (4) minus the left side at $W=z$ is $-2z^2\bmod 4$, giving $W_1=z^2$. Suppose $a\ge2$ and substitute the lift through $a-1$. The coefficient of $z^j$ in $s^3$ has valuation $j$ for $0\le j\le3$. The left side has degree at most $2a$ modulo $2^{a+1}$, including its base $s^3z^2$ since $2+j\le2a$ for $j\le a$. In the cubic terms write $l$ for the sum of the three input digit indices and $p$ for the number of positive input indices. A term in $W^2 W_z$ has degree at most $2+2l-p$. If $l=a$, necessarily $p\ge2$. Thus the degree is at most $2a$, and the extra factor $-8x$ costs three digits for at most two more degrees. A term in the last summand of (4) has degree at most $3+\delta+2l-p$ with $\delta=0,1$ from $s$ and $1+\delta+l\le a$. This is at most $2a$ for $p+\delta\ge1$. Otherwise the degree is at most $3\le2a$. These bounds also cover carries from lower digits. Applying $1+L$ finishes the lift.

The same bounds (degree at most one at digit zero and at most $2a$ at digit $a>0$) hold for $f=(W\partial_x)^3W$ and for $C$ satisfying $C+2\partial_x(W^3\partial_x C)=f$. Indeed $\partial_x=s^{-1}\partial_z$ increases degree at digit cost $j$ by at most $j-1$. In $W\partial_x$ applied to such a series the degree at total cost $a$ is at most $1+2a-p-j$ with $p$ positive input indices and cost $j$ from $s^{-1}$. If $a>0$ then $p+j\ge1$. For $2\partial_x W^3\partial_x$ the two derivatives lower the degree of the four inputs by two, and the factor 2 costs one digit, giving degree at most $2+2(a-1)=2a$. The inverse defining $C$ converges by this factor of 2. Consequently the upper exponents of $w=W/z$ and $A=s C/z$ in $y$ are at most $2a-1$ for $a>0$, and at most zero at digit zero.

For $K=zw^3y^{-2}$, $U=KG$, $G=1+\phi(D+FU)U$, $H=-sw^3Gy^{-2}$, use the same definitions as on p. 5 of the manuscript. The upper exponents at digit $a$ satisfy

| | $G$ | $K,U$ | $H$ |
|---|---:|---:|---:|
| $a=0$ | $0$ | $-1$ | $-2$ |
| $a>0$ | $2a-1$ | $2a-2$ | $2a-3$ |

Indeed $D=-zy s^{-1}\partial_y$ raises the upper exponent by at most $1+j$ at cost $j$. Each term of $G-1$ with $l=1,2,3$ factors $U$ costs at least $l$ digits and uses at most $3-l$ derivatives $D$. Using even the weaker upper bound $2b-1$ for $U$ at all preceding digits $b$, the upper exponent is at most $2(a-l)-l+3-l\le2a-1$. This proves the table by induction. All bounds here apply to the coefficients before specializing the parameter.

Use the logarithm correction $J$ on p. 6 of the manuscript. For $i>0$ the correction has no positive exponents, so

$$
 v([y^i]J)\ge 2+(i+3)/2-v(i)\ge 1+2i/5 .
$$

The last inequality follows from $v(i)\le i/10+5/2$. For $b=v(i)$ check $b\le 2^b/10+5/2$ through $b=4$, then use increasing differences. For $i\le0$ the same bound holds from $4\mid J$. Since $v(l!)\le l-1$ for $l\ge1$, the coefficients of $\exp(J)-1$ have this bound too. For $M\exp(-J)$ the factors are $A$, $1-2m(m+1)U$ and possibly $1+2(y^{-2}-1)$. Each is integral and has valuation at least $(i+1)/2$ at positive index $i$. The product has the same property by convolution. Multiplication by $\exp(J)$ now proves (3) because the slope $1/2$ of the first bound exceeds $2/5$. All convolutions converge by the original two-sided estimates.

## 3. Partial fractions and exceptional upper entries

For a general parameter $x\in\mathbb Z_2$ set $r_x=x-1$, $N(x)=2x-1-\lambda(x)$ and, for $d\ge0$,

$$
 K_d(x)=\sum_{l\ge0}M_{d+1+l}(x)\binom{r_x+l}{l},
 \qquad D_d(x)=(d+1)\binom{r_x}{d+1}K_d(x).
 \tag{5}
$$

The sum converges uniformly, and $v(K_d(x))\ge a_{d+1}$ by (3). For fixed integer $m\ge1$ and $r=m-1$, consider the rational function

$$
 \frac{\binom{X-i}r}{\binom Xr}
 = 1+\sum_{0\le d<\min(i,r)}
 \frac{(-1)^{d+1}(d+1)\binom r{d+1}\binom{r+i-d-1}{i-d-1}}{X-d}
 \qquad(i\ge1). \tag{6}
$$

Its constant part at infinity is 1. At $X=d$, $0\le d<r$, the denominator has simple derivative $(-1)^{r-1-d}/(r\binom{r-1}d)$. The numerator is zero for $i\le d$ and equals $(-1)^r\binom{r+i-d-1}{i-d-1}$ for $i>d$. This gives exactly (6). The case $r=0$ is immediate.

Multiply (6) by $\binom Xr$ **before** evaluating at $X=N$. Sum the resulting polynomial identities against $M_i(m)$ over $i\ge1$. For the negative terms invoke [the adjoint argument §5](branch.md), which places their sum in $2b_0\mathbb Z_2$, even when $b_0=0$. In this way we obtain

$$
 c_m = b_0 E_0(m)
 +\sum_{\substack{1\le d<r\\d\ {\rm odd}}}D_d(m) B_{r,d}(N),
 \qquad E_0(m)\in1+2\mathbb Z_2 .
 \tag{7}
$$

Indeed $M_0$ is odd, $\sum_{i>0}M_i$ is even, and when $d$ is even the factor $N-d$ is odd while $D_d(m)$ is even. There is no division by a potentially zero two-adic number.

## 4. Freezing every residue

Let $x,x'\in\mathbb Z_2$ be distinct, and put $e=v(x-x')$. For all $i>0$ the argument of [the variation estimate (C)](branch.md) actually gives

$$
 v(M_i(x)-M_i(x'))\ge e+1. \tag{8}
$$

For $e=0$ use $M\equiv1\bmod2$. For $e=1$, the change in the exponential divided by 2 modulo 2 is either zero or $Q=y^{-2}-1$. For $e\ge2$ the change divided by $x-x'$ modulo 2 is either zero or $Q+Q^2$. None of these expressions has a positive exponent. All other factors are 1 modulo 2 with changes divisible by $2(x-x')$, proving the claim.

For $j\ge1$ and $u\in\mathbb Z_2$, Vandermonde's identity gives

$$
 v\left(\binom{u+x}j-\binom{u+x'}j\right)
 \ge e-\lfloor\log_2 j\rfloor,
$$

since $v\binom{x-x'}k\ge e-v(k)$ for $1\le k\le j$. Also $a_i\ge1+\lfloor\log_2 i\rfloor$ for $i\ge1$. By monotonicity of $a_i$ it suffices to check powers of two, which follows at once for $i=1,2,4,8$ and then by doubling. Taking differences in (5), the change in $M_{d+1+l}$ is covered by (8), and its absolute valuation $a_{d+1+l}$ more than offsets the possible $\lfloor\log_2 l\rfloor$ loss when $l>0$. Thus

$$
 v(K_d(x)-K_d(x'))\ge e+1,\qquad
 v(D_d(x)-D_d(x'))\ge e+1+v(d+1). \tag{9}
$$

For the second inequality use $v(K_d)\ge a_{d+1}$ once more.

Now $S(x)=(N(x)+1)/2=x-x^2(x+1)R(x)$ is the identity plus a restricted series with even coefficients. Hence $S$ is an isometric bijection of $\mathbb Z_2$. Solve $S(m_d)=(d+1)/2$ for each odd $d$, and put

$$
 \rho_d=D_d(m_d).
$$

The subscript here denotes the preimage of $N=d$, distinct from the convention used for the inverse of $T$ in the adjoint note. When $N(m)\ne d$ one has $v(m-m_d)=v(N(m)-d)-1$, giving

$$
 \frac{D_d(m)-\rho_d}{N(m)-d}\ \in\
 2^{v(d+1)}\mathbb Z_2\ \subseteq\ 2\mathbb Z_2 . \tag{10}
$$

For $N(m)=d$ the change in the coefficient of $B_{r,d}$ is exactly zero. Absorb the remaining corrections into $E_0$ to obtain (1). Formula (2) follows from (3) and (5). For any odd $d\ge r$, $D_d(m)=0$. Thus if $\rho_d\ne0$, (10) implies $v(\rho_d)>v(N(m)-d)$ there. In particular a nonzero frozen residue does not create a spurious active index beyond the finite range.

## 5. The first two residues

A small calculation using the original recurrence gives $R(x)\equiv4\bmod8$ and, modulo 16, all positive Laurent coefficients as follows.

| $x\bmod4$ | $M_1$ | $M_2$ | $M_3$ | $M_4$ | $M_5$ |
|---|---:|---:|---:|---:|---:|
| $1$ | 12 | 12 | 12 | 8 | 8 |
| $0,2,3$ | 12 | 4 | 4 | 8 | 8 |

All $i\ge6$ vanish modulo 16 by (3). For the first five entries it suffices to use the 16 classes modulo 16 by (8). See [poles.py](poles.py), [the output](poles.txt), and the precision justification in [decoder §4](decoder.md). At working precision 4, $H$ is computed to 12 bits. Dividing $FH_i$ by $i$ is safe for $0<|i|\le60$ as $v(i)\le5$ and $v(F)\ge2$. Beyond 60 the bound $2+(|i|-2)/5-\log_2|i|>4$ suffices.

From (5),

$$
 K_1(x)\equiv M_2+xM_3+\binom{x+1}2M_4+
 \binom{x+2}3M_5,\qquad K_3(x)\equiv8(1+x)\pmod{16}.
$$

For $x\equiv1\bmod4$, both displayed binomials are odd, so $K_1(x)\equiv8\bmod16$. The point $m_1$ satisfies $m_1-1=m_1^2(m_1+1)R(m_1)$, giving $m_1\equiv1\bmod4$ and $v(m_1-1)=3$. Consequently

$$
 v(\rho_1)=v((m_1-1)(m_1-2))+v(K_1(m_1))=3+3=6 .
$$

Similarly $m_3-2=m_3^2(m_3+1)R(m_3)$, so $m_3\equiv2\bmod4$ and $v(m_3-2)=4$. Hence $v(K_3(m_3))=3$ and

$$
 v(\rho_3)=v\left(\frac{(m_3-1)(m_3-2)(m_3-3)(m_3-4)}6\right)+3
 =4+3=7 .
$$

The program also computes $\rho_d\bmod 2^{15}$ for $d=1,3,5,7,9,11$. It lifts $m_d$ one bit per contraction step and uses (9) to replace $m_d$ by its 15-bit representative. Working precision 15 is sufficient in (5) because all binomial factors are integral. This checks a fixed set of Laurent residues, without testing a range of depths.

## 6. What still has to cancel

For $b_0\ne0$ let $w_d=v(N-d)$ and call $d$ active when $w_d\ge v(\rho_d)$ and $1\le d<r$ is odd. Then

$$
 c_m=0\quad\Longrightarrow\quad
 v\left(\sum_{d\ {\rm active}}\frac{\rho_d}{N-d}\right)=0. \tag{11}
$$

Indeed the other terms in (1) combine to a unit after division by $b_0$. In particular, if the active set is empty, $v(c_m)=h$. If there is a unique active index $d$ with $w_d>v(\rho_d)$ and all other active indices have equality, then $v(c_m)=h+v(\rho_d)-w_d$. More generally the same argument applies whenever the lowest negative valuation in (11) is attained only once.

For example, if there are no active indices beyond 3, the possible first ties are precisely $v(N-1)=6$ or $v(N-3)=7$ with the corresponding index in range. These occur respectively at $m\equiv41\bmod64$ and $m\equiv50\bmod128$, since $m_1\equiv9\bmod64$, $m_3\equiv114\bmod128$ and $w_d=1+v(m-m_d)$. The corresponding index is isolated from the other small pole since $1$ and $3$ differ by two.

Successive active indices $d<e$ satisfy the separation

$$
 e\ \ge\ d+2^{\,1+a_{d+1}} .
$$

Indeed both $w_d,w_e$ are at least $1+a_{d+1}$ by (2). In particular the active set has size $O(1+\log^*m)$, where $\log^*$ counts iterated binary logarithms to reach at most 1. For instance once $d\ge20$, $e\ge2^{2d/5}$ and two steps grow past $2^d$. There can be at most ten initial odd indices below 20.

For the complementary case $b_0=0$ one has $N=d$ for an odd $1\le d<r$. Then exactly one polynomial factor $B_{r,d}(d)$ is nonzero, and (1) gives $c_m=\rho_d B_{r,d}(d)$. Even a possible exact pole therefore cannot give a zero if its frozen residue is nonzero. This argument does not prove that all residues are nonzero, or that the remaining unit in (11) cannot cancel the active sum.

