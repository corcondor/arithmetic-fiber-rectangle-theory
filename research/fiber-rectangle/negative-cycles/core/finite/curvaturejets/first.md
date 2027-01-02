# Uniform lower bounds at every exact 7-adic depth

Yuta Shibahara's single-bracket problem. This AI-assisted proof draft uses the [first-digit formula](../kernel/layers/README.md), the [local residue at minus one](../zetabridge/fixed.md), and the [seven-way splitting argument](../zetabridge/branching.md). It transfers the splitting argument to the first digit in both full divisibility families, including the shallow levels. The result counts nonzero terms, leaving individual untested indices open.

## 1. Statement

Put $v=\nu_7$ and

$$
T_m=L_{G_m}/(4^{m-1}(m-1)!(m+1)).
$$

Choose $t,h$ and a nonzero digit $i$ as follows:

$$
\begin{array}{ccc}
t&h&i\\ \hline
0&h\ge1&1,2,3,4,5,6\\
-1&h\ge2&1,2,3
\end{array}
$$

For every $d\ge1$, put $N=7^d$. Then

$$
\boxed{\#\{N\le k<17N:\ k\equiv i\bmod7,\quad v(T_{t+7^h k})=0\}
\ \ge\ 4^{d-1}.} \tag{1}
$$

The terms counted can be chosen pairwise distinct modulo $N$ in the multiplier $k$. Their indices $m$ satisfy $v(m-t)=h$ exactly. Each has $v(L_{G_m})=v((m-1)!)+v(m+1)$. The constants do not depend on $h$, including when the multiplier is much longer than the trailing string of zeros. For $t=-1$ and $i=4,5,6$, the first digit is identically zero. The previous [second-digit test](../zetabridge/branching.md) applies to those three digits at $h\ge4$.

The partition can also be read off from the [elliptic invariant](../zetabridge/cubic.md) of the first variation. On the first line $v(j_m'(0))=-h$, and on the second line $v(j_m'(0))=2h$. The count in (1) therefore applies separately to each indicated valuation and each permitted leading unit digit.

## 2. The series to split

Use the notation of the first-digit formula. Over $\mathbb F_7$ let $D=z\,d/dz$, $\mathcal B=\{1,-1,2,-2,3\}$, $\ell_b=1-z/b$, $C=-81/8$ and

$$
X=Cz\prod_b\ell_b^{d_b^X},\qquad (d_b^X)=(-3,1,0,-4,5).
$$

Write $m=t+7^h k$, $f(m)=2m^2(m+1)$ and

$$
g_b(k)=k d_b^X+7^{-h} f(m)c_b(m),\qquad
\chi_k=C^k z^k\prod_b\ell_b^{g_b(k)}.
$$

The exponents are 7-adic integers, interpreted by reduction of integral binomial series. Put $\chi_0=1$. For $t=0$ take $F=X$, and for $t=-1$ take $F=Cz(1-z)/(1+z/2)^2$. Write $F=Cz\prod_b\ell_b^{d_b}$ and $J=DF/F$. Then

$$
g_b(k)-g_b(l)\equiv (k-l)d_b\bmod 7(k-l)\mathbb Z_7.
$$

Indeed $f(m)/7^h$ reduces to zero on the first line and to $2k$ on the second with the same divisibility for differences. The residues $c_b(m)$ preserve congruences and their reductions are given in the first-digit formula. On the second line $g_{-1}(k)=0$ exactly by the local identity $c_{-1}(m)=-1/(2m^2)$, also at $k=0$ by convention.

Use the rational function $\psi=\psi_{t,h}$ given by the first-digit formula, namely

$$
\psi=\begin{cases}
z(z-2)/(2(z-3)^2(z+1)(z+2))&t=0,\ h=1,\\
-3z^2/((z-3)(z+1)(z+2))&t=0,\ h\ge2,\\
-2z/((z-1)(z+2))&t=-1.
\end{cases}
$$

By the formula, $\tau_k=\overline{T_m}=\operatorname{CT}(\psi/\chi_k)$ for $k\ge1$. Define $\tau_0=0$. The pairing in Section 2 of [the fixed-depth proof](../zetabridge/fixed.md) applies verbatim, since $\mathcal C J=J$ for seventh-coefficient selection $\mathcal C$ and the congruence above holds. Thus

$$
R=\psi/J=\sum_{k\ge0}\tau_k\chi_k .
$$

For $0\le u< N$ put $\phi_{d,u}=C^u z^u\prod_b\ell_b^{[g_b(u)]_N}$, with least nonnegative residues. The argument of [the splitting proof, Section 2](../zetabridge/branching.md) gives rational functions

$$
W_{d,u}=\sum_{k\equiv u\bmod N,\ k\ge0}\tau_k(\chi_k/\phi_{d,u})^{1/N}
=\mathcal C^d(\psi/\phi_{d,u})/J. \tag{2}
$$

In particular the summand for $k=u+Nl$ has order $l$ if its coefficient is nonzero.

## 3. Poles on individual digit classes

For $t=0$ take a root $\lambda$ of the irreducible quadratic $Q=z^2-2z-2$. For $t=-1$ set $\lambda=-1$. In each case $J$ has a simple zero there, $F$ and all $\phi_{d,u}$ are units there, and $R$ has a simple pole. The rational expressions of $J$ are

$$
J=\frac{5(z-2)Q}{(z-1)(z+1)(z+2)(z-3)}
\quad\text{or}\quad J=\frac{2(1+z)}{(1-z)(z+2)} .
$$

At the first split the possible nonzero values at $\lambda$ of $\mathcal C(\psi/\phi_{1,i})$ are equivalent to the nonzero values of $\mathcal C(\psi/F^i)$ there. This is because the ratio of the two divisors is a seventh power of a rational unit there. For the three displayed $\psi$ in order, the nonzero lists are

$$
\{0,1,2,3,4,5,6\},\qquad \{0,1,2,3,4,5,6\},\qquad \{0,1,2,3\}.
$$

The [rational check](first.py) computes $\mathcal C(A/B)=\mathcal C(AB^6)/B$, cancels factors, and reduces the numerator and denominator modulo the quadratic or $z+1$. It also verifies the omitted three cases are identically zero. See [output](first.txt). The scalar $C$ in the second $F$ can be dropped for this test.

At all positive depths $W_{d,u}$ is regular at zero, and has at most a simple pole at $\lambda$. In fact $\psi/\phi$ has no pole at $\lambda$ or its conjugate, so neither does its Cartier image. Also its pole orders on $\mathcal B$ before Cartier are at most $N+1$, hence at most 2 after applying $\mathcal C^d$, by clearing to powers divisible by $N$. On the first line the only orders after dividing by $J$ which could be positive are at most 1 at 3, at most 2 at 2, and at most 1 at each root of $Q$. At 2 the initial pole order is at most $N-1$. On the second line the possible orders are at most 1 at $-1,2,3$. The functions are regular at infinity since $\psi$ is proper, $\phi$ is polynomial and $1/J$ has at most a simple pole at infinity. Thus total pole degree is at most 5, in particular at most 9.

Each allowed first digit therefore starts with a pole. By Section 4 of [the splitting proof](../zetabridge/branching.md), each node with such a pole has at least four children with poles. The only inputs there are the exponent congruence, units at $\lambda$, and $\operatorname{ord}_\lambda(F-F(\lambda))=2$ from the simple zero of $J$. At depth $d$ there are at least $4^{d-1}$ pole nodes above the chosen first digit. Section 5 of the same proof gives a nonzero $\tau_{u+Nl}$ with $1\le l\le16$ for each of them. Its logarithmic derivative comparison applies because the tail exponents at $-1$ on the second line vanish exactly, every finite pole lies on $\mathcal B$ or $Q=0$, and total pole degree is at most 9. This proves (1).
