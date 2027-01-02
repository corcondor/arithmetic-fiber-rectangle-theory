# Fixed precision and a moving degree

Original idea by Yuta Shibahara (corcondor). Joint work of Yuta Shibahara and AI. 31 December 2026. Unrefereed.

Work at $p=41$. Say that $F(t)$ is a **primitive norm modulo $p^k$** from the unramified extension of degree $d$ if its reduction modulo $p$ is a nonzero polynomial and $F\equiv N(H)\bmod p^k$ coefficientwise for an integral polynomial $H$ over that extension. There is no degree restriction. In degree two this means

$$
F\equiv a^2-3b^2\pmod{p^k}.
$$

Indeed 3 is nonsquare modulo 41. The choice of a lift of the quadratic generator here does not assert that the CM alternating sum squares to 3 in higher precision.

**Quadratic theorem.** Write $m=r+pq$, $1\le r\le p$, $q\ge0$. For $L_m(t)$ the exact conditions through the first three precisions are as follows.

| $k$ | Required $r$ | Required $q$ |
|---|---|---|
|1|$1,3,9,27,39$|even|
|2|same|even and $q\ne2$|
|3|same|even and $q\notin\{2,6\}$|

For every $k\ge1$, $q=0$ and all even $q\ge4(k-1)$ work in the five rows. For **each fixed positive even** $q$ the construction must fail at some higher precision, by [the scale obstruction](scales.md). For instance $m=3+82=85$ passes only the first digit, and $m=3+246=249$ passes exactly two. The set of indices passing any fixed finite precision has natural density $5/82$. Its intersection over all precisions consists of five indices.

**General sufficient bound.** Suppose $d>1$, $p\nmid d$, and the pair $(r,d)$ is on [the list at $q=0$](scales.md). Then

$$
\boxed{d\mid q,\qquad q\ge 2d(k-1)\quad\Longrightarrow\quad
L_{r+pq}(t)\text{ is a primitive norm modulo }p^k.}
$$

In particular it applies to the degree 242 of the [full CM orbit](../fifteenth/orbit41.md) with $r=1$. This asserts existence of a polynomial norm in the specified extension. It does not specify the generator of a CM class field.

## 1. A filtered expansion over the polynomial ring

Use [the reversed formula](../eleventh/layers.md) with the [deformed inputs](norms.md). Write $D=x\partial_x$, $f(m)=2m^2(m+1)$, $\phi_m(u)=(f(m-u)-f(m))/u$, $K_t=W_t^3/x^2$, $V=W_t W_t'$, $\beta_t=(W_t^2 V'-V^2/2)/x$. Set

$$
G=1+\phi_m(D+f(m)U)U,\quad U=K_tG,\quad N_i=f(m)[x^i]U.
$$

The coefficients of $G,U,\beta_t$ belong to $\mathbb Z_p[t]$ by triangular recursion. The reversed formula is

$$
L_m(t)=4^{m-1}(m-1)!(m+1)[x^m]\beta_t G
\exp\left(\sum_{i\ge1}N_i(t)x^i/i\right).
$$

Use the integral Artin–Hasse series

$$
\mathcal E(X)=\exp\sum_{j\ge0}X^{p^j}/p^j
=\prod_{p\nmid l,\ l\ge1}(1-X^l)^{-\mu(l)/l}.
$$

The product follows by taking formal logarithms and summing the Möbius function on divisors of the prime-to-$p$ part. Binomial coefficients of $p$-adic integers are integral by continuity from nonnegative integers. Put

$$
B_*=\beta_t G\prod_{\substack{l\ge1\\p\nmid l}}\prod_{a\ge0}
\mathcal E(x^l t^a)^{[t^a]N_l(t)/l},
\qquad V_i=N_{ip}(t)-N_{i^\circ}(t^{p^{1+v_p(i)}}),\quad i^\circ=i/p^{v_p(i)}.
$$

The product is coefficientwise finite. The substitution on $t$ is essential. The original integrand equals $B_*\exp\sum_{i\ge1}V_i x^{ip}/(ip)$, by comparing logarithms of the exponential factors.

All surviving rows have $1\le r\le39$. Set

$$
C=\frac{4^{m-1}(m-1)!(m+1)}{p^q q!},\qquad u=V_1.
$$

The factorial valuation formula makes $C$ a unit. Expanding gives

$$
L_m=C\sum_{b+\sum i n_i=q}
\frac{q!}{\prod i^{n_i}n_i!}\,
p^{q-\sum n_i}\,[x^{r+pb}]B_*\,\prod V_i^{n_i}.
\tag{1}
$$

The integer coefficient counts permutations on a selected set of $q-b$ letters with the given cycle counts, times $b!$. Set $h=q-\sum n_i=b+\sum(i-1)n_i$. Then $n_1\ge q-2h$. For $q\ge2(k-1)$,

$$
L_m\equiv A_0 u^q+\sum_{h=1}^{k-1}p^h u^{q-2h}R_h\pmod{p^k},
\qquad A_0=C[x^r]B_*.
\tag{2}
$$

Modulo $p$, $A_0$ is a unit scalar times $A=\bar L_r$ since $m\equiv r$ and only degrees below $p$ are used. Also $u\bmod p=-M_{p,r}/4$ by [the path formula](../fifteenth/pencils.md). Thus $\gcd(\bar A_0,\bar u)=1$ by [the finite table](norms.txt).

## 2. Constructing the norm

In $(\mathbb Z/p^k)[t]$, $A_0$ and $u^{2h}$ generate the unit ideal: a Bézout combination modulo $p$ lifts to $1+pR$, a unit by the finite geometric series. With a bookkeeping variable $Z$ in place of $p$ in (2), factor modulo $Z^k$ as

$$
\left(A_0+\sum_{h=1}^{k-1}Z^h A_h\right)
\left(u^q+\sum_{h=1}^{k-1}Z^h u^{q-2h}D_h\right).
$$

At step $h$ solve

$$
A_h u^{2h}+A_0 D_h=R_h-\sum_{i=1}^{h-1} A_i u^{2i}D_{h-i}.
$$

This works by the preceding Bézout identity. Now set $Z=p$.

The first factor is a norm. Its reduction is a product of coprime conjugates by [the base-row proof](scales.md). Even when higher digits increase its degree, the norm can be corrected one digit at a time. For reduced preimage $H$ write $J=\prod_{\sigma\ne1}\sigma H$. A change $p^j Y$ in the preimage adds $p^j\operatorname{Tr}(JY)$ modulo $p^{j+1}$. To prescribe an invariant error $R$, solve $JY\equiv R\bmod H$. Then $\operatorname{Tr}(JY)-R$ vanishes modulo every conjugate of $H$, hence is a multiple of $N(H)$. Eliminate this multiple by adding $H$ times a polynomial with prescribed coefficientwise trace. This argument includes nonzero constants.

The second factor is a $d$th power of a base-ring polynomial, hence also a norm. Expand

$$
u^{q/d}\left(1+\sum_{h=1}^{k-1}Z^h D_h/u^{2h}\right)^{1/d}\bmod Z^k .
$$

Its binomial coefficients are integral since $p\nmid d$. A term of weight $h$ has exponent $q/d-2h\ge0$ on $u$. Thus the apparent denominators cancel before setting $Z=p$. Formally one may work first with an indeterminate in place of $u$, then specialize the polynomial identity. This proves the sufficient bound. For $q=0$ use the exact lift in [scales.md](scales.md).

## 3. The three small positive even quotients

By [the classification at the first digit](norms.md) and the bound, only $q=2,4,6$ need checking through precision 3. All finite computations here use [lift16.py](lift16.py) with [this output](lift16.txt).

For $q=2$ the third column below is nonzero. Since $3$ is nonsquare modulo $p$, a value $a^2-3b^2$ divisible by $p$ is divisible by $p^2$. This excludes precision 2.

For $q=6$ put $g_j=[X^j]L_{r+6p}(t_0+X)$. The verifier checks $v_p(g_j)\ge3-\lfloor j/2\rfloor$ for $0\le j\le5$ and $g_6$ a unit. The last three columns use $S=g_4/(pg_6)$, $P=g_2/(p^2g_6)$, $D=S^2-4P$ modulo $p$.

| $r$ | $t_0$ | $L_{r+2p}(t_0)/p\bmod p$ | $S$ | $P$ | $D$ |
|---:|---:|---:|---:|---:|---:|
|1|3|15|10|20|20|
|3|6|26|38|10|10|
|9|28|17|28|1|1|
|27|14|7|38|10|10|
|39|30|40|34|18|18|

If $L\equiv H\overline H\bmod p^3$ with conjugation over the unramified quadratic extension, the reduction of $H(t_0+X)$ starts at $cX^3$, $c\ne0$. Its constant term is divisible by $p^2$ by the valuation of $g_0$. Comparing degrees 4 and 2 gives

$$
\operatorname{Tr}(y)=S,\quad N(y)=P,\qquad
y=([X]H(t_0+X)/p)/c\bmod p .
$$

But $(y-\overline y)^2$ is zero or nonsquare in the base field. Every displayed $D$ is a nonzero square, with square roots $15,16,1,16,10$. This excludes precision 3.

For $q=4$, take the least nonnegative lifts $A=\bar L_r$, $U=M_{p,r}$. The verifier constructs

$$
L_{r+4p}\equiv (A+pD+p^2J)\big((U^2+pb+p^2c)^2-3p^2 h^2\big)\pmod{p^3}.
$$

The first factor lifts by Section 2. For reproducibility, first divide the residual after $AU^4$ by $p$, solve the correction $DU^4+2AU^2 b$ by reducing modulo $A$ and dividing exactly, and call the next residual divided by $p^2$ the polynomial $R$. Solve $h^2=-R/(3A)\bmod U^2$. With $H=U/t^2$ the script tries $7b/6\bmod H$, lifts once by a linear equation modulo $H^2$, and combines with $0\bmod t^4$. The square congruence is checked explicitly, so no general square-root assumption is needed. Solve $JU^4+2AU^2c=R+3Ah^2$ modulo $p$ in the same way as before. A final multiplication verifies every coefficient modulo $41^3$.

**Computation.** The script uses the integer $K_i,B_i$ from [the original ODE](../eleventh/layers.py) and the reversed recurrence $jz_j=f(m-j)[x^j](K_tz)$. It stores $p^{v_p(j!)}z_j$ so division uses only the unit part of $j$. Coefficients packed in integer slots of width greater than $\log_2(m p^{2k})$ cannot carry between slots in the dot products. Unpacking and reducing before each new row preserves exactness. [A second check](scales.py) uses the matrix blocks to verify 198 initial polynomials independently.
