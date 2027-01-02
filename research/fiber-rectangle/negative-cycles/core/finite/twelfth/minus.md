# At most 33 integer zeros in every twenty layers of m+1

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. Unrefereed.

Let $L_m$ be the integer for the original repeated word $G_m$ in the [interval convention](../fourth/intervals.md). Write $p=11$ and $h=\nu_p(m+1)$. This note treats the entire side $h\ge1$.

**Theorem.** For every fixed $h\ge1$ the number of positive integer zeros $L_m=0$ at that value of $h$, with **no size limit** on $m$, is at most the following entry. The bounds have period 20.

| $h\bmod20$ |1|2|3|4|5|6|7|8|9|10|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Upper bound |3|0|0|0|5|3|1|0|2|1|
| $h\bmod20$ |11|12|13|14|15|16|17|18|19|0|
| Upper bound |0|2|0|2|2|10|1|0|0|1|

Thus eight infinite collections of layers are entirely zero-free. Summing the bounds gives

$$
\#\{1\le m\le X:11\mid m+1,\ L_m=0\}
\le 33\left\lceil\frac{\log_{11}(X+1)}{20}\right\rceil .
$$

The earlier [size argument](../eleventh/layers.md) on this side alone gave $O(\sqrt{X\log(2X)})$. None of the upper bounds asserts the existence of an integer zero. The side $11\mid m$ requires a separate argument.

## 1. Fixed series and their period

Use $D=x\partial_x$, $W=x+W^2 W'-2xW(WW')'$ with $W(0)=0$, $K=W^3/x^2$, $V=WW'$ and $\beta=(W^2V'-V^2/2)/x$. Define

$$
C=\beta-2K D^2 C,\qquad H=K-2K(D-1)^2H .
$$

The equations are triangular. With $d=p^h$ and $P=pd$ put

$$
C_i=[x^{id-1}]C,\qquad H_i=[x^{id}]H
$$

over $\mathbb F_{11}$, taking $C_0=0$. We need $0\le i\le33$. For $H$ use the [previous algebraic equation at $t=-1$](../eleventh/all11.md). We give the additional certificate for $C$ below. Both coefficient lists repeat after twenty steps for all $h\ge1$.

Write $X=x^{11}$ and $Z(X)=\sum_{j\ge0}[x^{11j}]\left(xC\right)\,X^j$. The polynomial $P_-(X,y)$ with the following rows in ascending $X$-degree, each digit the coefficient in ascending $y$-degree (A is ten), satisfies $P_-(X,Z)=0$.

~~~text
0000000000003
000A286202350
006370016676A
02A70389369A4
58904375A7163
9054A2AA998A8
A470181A83179
98628345A21A9
0000000000001
~~~

**Certificate.** In the notation of [the 11-adic input certificate](../seventh/eleven.md), $W=R/Q$ with $R=\sum_{i=0}^{10}x^i R_i(X,Y)$ and $Q=Q(X,Y)$, where $Y$ satisfies a polynomial of bidegree $(5,12)$. All $R_i,Q$ have bidegrees at most $(4,11)$. Differentiation fixes $X,Y$. Setting $J=xC$ gives

$$
\big(x^2 Q^3+2R^3(D-1)^2\big)J
=\frac{x^2}Q\left(R^2(R R')'-(R R')^2/2\right).
$$

On the basis $1,x,\ldots,x^{10}$ over Laurent series in $X$, the matrix has bidegree at most $(15,33)$, since powers of $x$ through $40$ add at most three to the $X$-degree. On removing $1/Q$ the right side has bidegree at most $(20,44)$ by the same count. The matrix is invertible on the branch since $2K(D-1)^2$ raises order and $x^2Q^3$ is invertible over Laurent series. Cramer's rule gives $Z=N/M$ with bidegrees at most $(170,374)$ for both, including $Q$ in $M$. The denominator is nonzero on the branch.

If $M^{12}P_-(X,N/M)$ did not vanish on the branch, its resultant in $Y$ with an irreducible factor of the input polynomial vanishing there would be nonzero. The degree in $X$ is bounded by

$$
12(8+12\cdot170)+5\cdot12\cdot374=47016.
$$

The resultant belongs to the ideal of the two polynomials by the Sylvester adjugate. After substituting $Y(X)$ its order at zero is at least the order of $P_-(X,Z)$. The [exact computation](minus.py) checks vanishing through $X^{47016}$ using $W$ through degree $517176$. This proves the equation.

We have $Z=9X+O(X^2)$. Put $P^*(X,y)=X^{-4}P_-(X,X(9+y))$. It is polynomial with $P^*(0,0)=0$, $P^*_y(0,0)=10$. For $B=P^*(uy,y)/y$ the diagonal of

$$
A/B,\qquad A=uy\big(9B+yP^*_y(uy,y)\big)
$$

is $Z$ by the [diagonal identity](../seventh/eleven.md). Iterate $A\mapsto\mathcal T(AB^{10})$, where $\mathcal T$ retains exponents both divisible by 11 and divides them by 11. Since $B^{11}=B(u^{11},y^{11})$, the diagonal coefficients at indices $i$ after $h-1$ steps give $C_i$. For each of $C,H$ the entire numerator at $h=22$ equals that at $h=2$. At $h=1,21$ we additionally verify equality of the 34 required coefficients. This proves the stated periodicity. In particular $H_p-H_1\ne0$ except at $h\equiv16\pmod{20}$.

## 2. An integral expansion on the whole layer when $H_p\ne H_1$

For $1\le b< p$ write $r=bd-1$, $m=r+qP$. We use the [reversed path formula](../eighth/method.md) with $f(j)=2j^2(j+1)$ and $S_m=L_m/(4^{m-1}(m-1)!)$. Write $z_0=1$ and $z_a=f(m-a)[x^a]\left(Kz\right)/a$ at positive distances. Then $S_m/(m+1)=[x^m]\beta z$.

We detail the tail convention of the [local interpolation](../eighth/lift.md). Paths in distance have positive jumps of length $u$ weighted by $[x^u]K$. Split them at **visited** multiples of $P$. A jump may cross such a multiple without visiting it. Define the following functions in $J,q$.

* $A_l(J,q)$ sums all paths from $(J-l)P$ to $JP$ with no intermediate multiple visited. At each positive partial distance $a< lP$ from the start use the factor

$$
\frac{f(r+(q-J+l)P-a)}{(J-l)P+a}.
$$

  At the end use $f(r+(q-J)P)/d$.
* $D_l(q)$ sums all paths starting at $(q-l)P$ of lengths $0\le a\le r+lP-1$ having **no positive partial distance divisible by $P$**, with factor $f(r+lP-u)/((q-l)P+u)$ at each positive partial distance $u$ including the end, and final weight $\beta_{r+lP-a}=[x^{r+lP-a}]\beta$. The empty path is allowed. There is no additional restriction $a< P$.

These are integral formal series in $pJ,pq$. Indeed cancellation of $p^{\nu_p(u)}$ at an interior distance $u$ leaves unit constant denominator since $\nu_p(u)\le h$, and the numerator is divisible by the same power coefficientwise. The endpoint in $A_l$ is integral as well.

Set

$$
R(J,q)= A_1(J,q)+\sum_{l\ge2}
\frac{p^{l-1}(J-1)_{\underline{l-1}} A_l(J,q)}
{\prod_{i=1}^{l-1}R(J-i,q)},\qquad
F(q)=\sum_{l\ge0}
\frac{p^l q_{\underline l} D_l(q)}
{\prod_{i=0}^{l-1}R(q-i,q)}.
$$

The subscript denotes a falling factorial. Provided the constant of $A_1$ is a unit, the first equation is a contraction in the $(p,pJ,pq)$-adic topology on integral series congruent to $A_1$ modulo this ideal. Each substitution $pJ\mapsto pJ-pi$ preserves the ideal, and the $l$-th prefactor lies in its $(l-1)$st power. Thus $F\in\mathbb Z_p[[pq]]$. At integer $q\ge0$ the sums terminate on the required indices. Splitting paths at the penultimate visited multiple shows $R(j,q)=Y_j/Y_{j-1}$ for $1\le j\le q$, where $Y_j=p^j j! z_{jP}$ and $Y_0=1$. In particular each $Y_j$ is a unit. The last visited multiple then gives

$$
F(q)=\frac{S_m}{(m+1)z_{qP}}.
$$

Consequently $L_m=0$ if and only if $F(q)=0$.

### Recovering the reduced coefficients after dividing by their minimum powers of 11

Reduce coefficients modulo $p$ with $pJ=pq=Z_0$ as formal indeterminates. In particular $p(J-i)$ also reduces to $Z_0$. For $u$ not divisible by $d$, the factor at distance $u$ reduces to $-2i^2$, where $i\equiv-1-u\pmod p$ is the index in forward order. This follows from $f(i)=2i^2(i+1)$ by cancelling the $p$-part of $u$. At distances $u=jd$ with $p\nmid j$ the true factor reduces to $2(b-j)/(Z_0+j)$, whereas the base factor $-2i^2$ is $-2$. At positive multiples of $P$ forbidden as internal points, the desired factor is zero. Hence the **corrections** to the base factor are

$$
B_j(Z_0)=\begin{cases}
2(b+Z_0)/(j+Z_0)&p\nmid j,\\
2&p\mid j .
\end{cases}
$$

The reduced endpoint factor for $A_l$ is $2b$.

To sum paths, expand the factors into the base term plus the correction. Between two successive selected corrections the sum with base factors at interior points is $H_i$ for length $id$, since the forward starting index is $-1\bmod p$. The tail from the final selected correction to the seed gives $C_i$ when the remaining index is $id-1$. This follows directly by expanding the two triangular equations of Section 1, reading the paths in forward order. Thus put

$$
V_0=1,\qquad V_j=B_j\sum_{u<j}H_{j-u} V_u.
$$

The reductions of the block and tail sums are

$$
\bar A_l=2b\sum_{u<lp} H_{lp-u}V_u,\qquad
\bar D_l=\sum_{u=0}^{b+lp}C_{b+lp-u}V_u .
$$

The last summand of $\bar D_l$ has $C_0=0$. The calculation checks $\bar A_1(0)=2b(H_p-H_1)\ne0$. In the reduction all shifted arguments coincide, giving

$$
\bar R=\sum_{l\ge1}(Z_0/\bar R)^{l-1}\bar A_l,\qquad
\bar F=\sum_{l\ge0}(Z_0/\bar R)^l\bar D_l.
$$

Only $\bar A_1,\bar A_2,\bar A_3$ and $\bar D_0,\bar D_1,\bar D_2$ are needed through degree two. These are precisely the jets calculated by [minus.py](minus.py).

If $[Z_0^i]\bar F$ is the first nonzero coefficient, then $[q^i]F$ has valuation $i$ and all coefficients of higher degree have larger valuation. There are at most $i$ distinct roots in $\mathbb Z_p$. Indeed if $i+1$ distinct roots could be divided out, each division would raise the lower bound $\nu_p([q^j]F)\ge j$ by one at all indices using the convergent quotient formula of [Section 4](../eleventh/layers.md). Multiplying the resulting series back by the integral factors would contradict valuation $i$ at degree $i$. The computation always finds $i\in\{0,1,2\}$. This proves the bound for every nonexceptional layer, including the cases of zero linear slope.

## 3. Exceptional layers $h\equiv16\bmod20$

Now $H_p=H_1$ and $\delta_j=H_{jp}-H_j$ has $\delta_2\ne0$. Write $a=2P$, $r=ud-1$ where $u=b$ or $u=p+b$, $1\le b< p$, and $m=r+a q$. Use the [exponential factorization and its notation](../eleventh/layers.md) with $s=h$, keeping $q$ as the variable. In detail, with $\phi_m(y)=(f(m-y)-f(m))/y$, set

$$
G=1+\phi_m(D+f(m)U)U,\quad U=KG,\quad N_i(m)=f(m)[x^i]U.
$$

The earlier identity is $z=G\exp(\sum_{i\ge1}N_i(m)x^i/i)$ and $U,G$ are integral polynomials in $m$ coefficientwise. Reversal of compositions shows $[x^{jd}]U=H_j$ modulo $p$ since each interior distance $v$ uses $\phi_{-1}(v)=-2(v+1)^2$ and reversal takes $v$ to $-v\bmod p$. In particular the discrepancy in that factorization is $\delta_j$.

Use the integral Artin–Hasse product $C_*(x)$ of the preceding proof at $m_0=r$, truncating its factors to indices $i< a$. For $h_i=[x^i]D\log C_*$ one has $h_i=N_i(r)$ at $i< a$, $h_a=N_{a/p}(r)$ and $h_{3P}=N_{3d}(r)$ by telescoping. All $h_i$ are multiples of $d$. Put

$$
\sigma(q)=\frac{N_a(m)-h_a}{2d},\qquad
E=\beta G C_*\exp\left(\sum_{i\ne a,\ i\ge1}\frac{N_i(m)-h_i}{i}x^i\right).
$$

Then $\sigma\equiv w\delta_2/2\pmod p$ coefficientwise for $w=2b$. This is a unit. Define

$$
F_*(q)=\sum_{l\ge0} p^l q_{\underline l}\sigma(q)^{-l}[x^{r+al}]E.
$$

For integer $q\ge0$ it equals $p^q q!\sigma(q)^{-q}S_m/(m+1)$ by coefficient extraction.

We justify reducing this series in the variable $q$ without subdivision. For $i< a$ the residual logarithm coefficients $e_i=(N_i(m)-h_i)/i$ are multiples of $p$ coefficientwise, with the sole possible exception $i=P$, where they are integral. For $i>a$ their valuations are at least $h-\nu_p(i)$. Consequently the valuation of each coefficient of $[x^n]E$ in $q$ is at least $-n/(30d)$. Indeed $\nu_p(j!)\le j/10$, and at $i=P$ the cost per $P$ is at most $1/10$. For $i>2P$ the bound $(\nu_p(i)-h+1/10)/i\le1/(30d)$ follows by separating $\nu_p(i)\le h$, $\nu_p(i)=h+1$ with $i\ge3P$, and $\nu_p(i)\ge h+2$. Thus the bound for term $l$ is $l-(r+al)/(30d)$, tending to infinity and positive at $l\ge3$. Every term is a restricted series since $\sigma$ is a unit with constant reduction. This proves convergence on $\mathbb Z_{11}$.

Through degree $r+2a<6P$ the only possible losses are single terms at $3P,4P,5P$. These have valuation at least $-1$ and no two can occur together. Multiplicities at $i\ge P$ are below 11, and the exponential terms with $i< P$ are integral by the divisibility just shown. Thus $l=2$ contributes zero modulo 11.

For $u=b$, degree $r< P$ gives the constant $d_b=\bar D_0(0)$ from Section 2. This calculation of $D_0$ at $q=0$ needs no invertibility hypothesis. All ten $d_b$ are nonzero in these layers. The term $l=1$ cannot reach degree $3P$, so $F_*$ has constant nonzero reduction for all ten lower branches.

For $u=p+b$ the $l=0$ term is affine modulo $p$. In fact $\beta G C_*$ is constant in $q$ modulo $p$ and only

$$
e_P=(N_P(m)-N_P(r))/P\equiv 4 H_1 q\pmod p
$$

contributes there, at most once because $r<2P$. The identity follows by Taylor expansion of the integral polynomials $N_P$ with $m-r=2Pq$, since $f'(-1)=2$. The remaining coefficient at $x^{bd-1}$ is $d_b$ calculated with the same $C_*$ at $r=(p+b)d-1$: for every partial distance $v< bd$ its path factor $f((p+b)d-1-v)/v$ reduces to $f(bd-1-v)/v$ since $\nu_p(v)\le h$. Thus the whole coefficient reduces to the expression for $D_0(0)$ at lower residue $bd-1$. Hence the slope is $4H_1d_b$. At $l=1$ only the loss at $3P$ survives and $p e_{3P}\equiv w\delta_3/3$. The remaining degree is again $bd-1$. The total slope modulo 11 is therefore

$$
\left(4H_1+\frac{2\delta_3}{3\delta_2}\right)d_b\ne0,
$$

checked in all ten cases. The divided difference of a restricted integral series with nonzero affine slope modulo $p$ is always a unit. Thus each upper branch has at most one integer root. This proves the remaining entry 10 in the table.

## 4. Reproduction and scope

Run `python3 -B minus.py` with assertions enabled. [The output](minus.txt) displays all nonunit progressions as $b:i,c$ for the first nonzero reduced coefficient $c$ at index $i$. At $h=16$ the ten upper progressions give the slope, using $p+b$ for the label. At $h=1$ the slopes and quadratic terms are independently checked by the path evaluations at $q=0,1,2$ modulo $11^3$. Run `python3 -B minus.py --long` to reprove the algebraic equation for $Z$ via the degree bound. The input equation for $H$ is certified by [all11.py](../eleventh/all11.py). All arithmetic is exact. The test of infinitely many layers uses polynomial recurrence of the Cartier states, not extrapolation from numerical prefixes.
