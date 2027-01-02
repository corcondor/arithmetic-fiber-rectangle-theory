# A simultaneous coefficient bound at the original point

For Yuta Shibahara's single-bracket problem. Argument developed by ChatGPT. Unrefereed. We deduce restrictions on the entire polynomial $L_m(1+V)$ from a string of vanishing ordinary discrepancies at a prime. These apply to the original integer index even when $p$ divides the smaller seed. The letter $V$ here denotes a deformation variable.

## 1. The bound and the root count

Let $p\ge5$ be prime, $m=r+pq$ with $1\le r\le p-2$ and $q\ge1$, and $\nu=\nu_p$. Suppose

$$
1\le k,\quad p>3k+1,\qquad
\delta_1(p,r)=\cdots=\delta_k(p,r)=0 .
$$

Write $h=k+1$, $F(n)=n+\nu(n!)$, $B_b=b+\lfloor(q-b)/h\rfloor$ for $0\le b\le q$. Then

$$
\boxed{\nu([V^b]L_m(1+V))\ge F(q)-F(B_b)
\ge \left\lceil(1-1/h)(q-b)\right\rceil.} \tag{1}
$$

Higher coefficients are integral. For example the derivative is divisible by $p^{F(q)-F(B_1)}$. At $b=0$ with $h\mid q$ and $p\nmid L_r$, equality in the first inequality when $\delta_h\ne0$ also follows from [the earlier sampling formula](../fourteenth/sampling.md).

Use the integral polynomials $N_i(m,t)$ of [the deformation identity, equation (3)](../kernel/roots/README.md). At the right endpoint one has

$$
[V^q]L_m(1+V)\not\equiv0\bmod p
\quad\Longleftrightarrow\quad
L_r\cdot\partial_t N_p(r,1)\not\equiv0\bmod p. \tag{2}
$$

When (2) holds, exactly $q$ roots counted with multiplicity in the algebraic closure satisfy $\nu(t-1)>0$, and all of these satisfy $\nu(t-1)\ge 1-1/h$. Indeed the polynomial has unit coefficient at $V^q$, integral higher coefficients and the lower bound (1) at earlier degrees. Apply the Newton polygon theorem, including any zero roots in the variable $V$. If also $q< p$, $h\mid q$ and $\delta_h\ne0$, all $q$ roots have valuation **exactly** $1-1/h$ in $V$ since the constant coefficient attains this line.

## 2. Integer accounting in the exponential

The deformation identity holds over the rationals. At each odd prime its seed $\beta_t$ is integral by $\beta=(W^2(WW')'-(WW')^2/2)/x$ at $t=1$ and scaling. Write $N_i^0=N_i(m,1)$ and $\Delta_i=N_i(m,1+V)-N_i^0\in V\mathbb Z_p[V]$. Let $j^\circ=j/p^{\nu(j)}$. With $\mathcal A(z)$ the integral Artin–Hasse exponential, remove the fixed integral product

$$
\prod_{p\nmid i}\mathcal A(x^i)^{N_i^0/i}
$$

from the exponential of the deformation identity. For the integrality one may use [the exponent factorization](../eleventh/layers.md). Together with $\beta_{1+V} G(m,1+V)$ the removed product gives a factor $H$ integral in $x,V$ starting in $x$-degree one. Telescoping the logarithm leaves precisely

$$
\frac{L_m(1+V)}{4^{m-1}(m-1)!(m+1)}=
[x^m]H
\exp\left(\sum_{j\ge1} c_j x^{pj}+\sum_{i\ge1}\frac{\Delta_i}{i}x^i\right),
\quad c_j=\frac{N^0_{pj}-N^0_{j^\circ}}{pj}.
$$

For $j\le k$ the constant $c_j$ is integral by the discrepancy assumption, since $N_i(m,1)$ reduces at $m\bmod p$ and $p\nmid j$. For other $j$ its loss of valuation is at most $1+\nu(j)$.

In a term of the expansion at $x^mV^b$ sort the individual uses of logarithm coefficients as follows.

* Let $e$ count uses of $c_j$ with $j\le k$.
* Let $c$ count uses of $\Delta_i/i$ with $p\nmid i$.
* Group together all other uses, namely $c_j$ for $j\ge h$ and $\Delta_{pj}/(pj)$ for arbitrary $j$. Let $b'$ count the variable uses in this group. Set $D$ equal to the sum of $1+\nu(j)$ over the group, with multiplicity.

The total valuation lost is at most

$$
D+\nu(D!)+\nu(e!)+\nu(c!).
$$

Indeed each group of exponential multiplicity factorials divides the factorial of its number of uses, and the last group has at most $D$ uses. A constant use in this last group consumes $j\ge h(1+\nu(j))$ units of $p$ in degree. A variable use consumes $j\ge 1+h\nu(j)$ such units. Both estimates follow from $p\ge 2h$ and $p^a\ge h(a+1)$ for $a\ge1$. Since $H$ starts in degree one,

$$
q\ge h(D-b')+b'+e,\qquad b\ge b'+c.
$$

Consequently

$$
B_b\ge D+\left\lfloor\frac{e+kc}{h}\right\rfloor
\ge D+\nu(e!)+\nu(c!).
$$

The last step uses $h\le p-1$ and $\nu(n!)\le n/(p-1)$. Thus the total loss is at most $F(B_b)$. The scaling factor on the left has valuation $F(q)$, proving (1).

For $b=q$ let $a=q-b'$. If $a>0$, one has $q-D\ge a(1-1/h)\ge a/2$, whereas $c,e\le a$ and $\nu(c!)+\nu(e!)<2a/(p-1)\le a/2$. In this case the loss is strictly smaller than $F(q)$. Equality therefore requires $b'=q$, so all $q$ uses are the linear term of $\Delta_p/p$ with no other logarithm terms. The remaining factor is $[x^r]H(x,0)$, which modulo $p$ equals $L_r/(4^{r-1}(r-1)!(r+1))$ by the same identity through degree $r< p$. The denominator of the $q$ uses is $p^q q!$, of valuation $F(q)$. This proves (2).

## 3. A constraint on the nonzero derivative on either isolated branch

Suppose $m=r_0+49\kappa_{r_0}$ is a positive integer on either of the [two isolated branches](../kernel/roots/README.md), $r_0=13,29$. Then $L_m(1)=0$ but $L'_m(1)$ is a nonzero integer of exact 7-adic valuation

$$
M=\lfloor(m-1)/7\rfloor+\nu_7(m+1)+1-e_{r_0}.
$$

For a sufficiently large such $m$, take any finite set $\mathcal P$ of distinct primes supplied by [the simultaneous shift theorem](quartic.md), using a common $k$. With $q_p=\lfloor m/p\rfloor$ and $F_p(n)=n+\nu_p(n!)$, we obtain

$$
\boxed{7^M\prod_{p\in\mathcal P}
p^{F_p(q_p)-F_p(1+\lfloor(q_p-1)/(k+1)\rfloor)}
\ \mid\ L'_m(1)\ne0 .}
$$

All these primes exceed 7 and divide a positive difference $m-u< m$. This test uses a nonzero derivative even under exact cancellation of the value. For $q_p=1$ the local exponent is zero. The divisibility alone does not give an incompatible archimedean bound or exclude a simple zero at 1.
