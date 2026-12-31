# A uniform lower count from a pole under seven-way splitting

For Yuta Shibahara's conjecture. Proof developed by ChatGPT, unrefereed. This strengthens [the fixed-depth result](fixed.md). We use its expansion (1) and the exact local residue (2). No restriction on the length of the multiplier is imposed.

## 1. The count

Choose **any** of the eight triples $(t,a,e)$ in [the second-digit theorem](seven.md). Fix $h\ge4$ and write $m_j=t+7^h(e+7^a j)$ and
$$
 \tau_j=\overline{T_{m_j}/7}\in\mathbb F_7 .
$$
For every $d\ge1$, with $N=7^d$, one has
$$
 \boxed{\#\{N\le j<17N:\ \nu_7(T_{m_j})=1\}\ \ge\ 3\cdot4^{d-1}.} \tag{1}
$$
In fact the successes can be taken in distinct residue classes modulo $N$. Thus for every $n\ge1$ there is a success with $n<j<119n$, by taking the least power of 7 strictly greater than $n$. This conclusion holds for **each** fixed $h$, and the successful indices may depend on $h$. The bound is uniform in $h$.

## 2. Separating the first digits

Use $C,\ell_b,\mathcal B,\chi_j,g_b(j),F_0,J,R$ from [the expansion](fixed.md). In particular $J=zF_0'/F_0$ and
$$
 R=\sum_{j\ge0}\tau_j\chi_j,\quad
 \chi_j=C^j z^j\prod_{b\in\mathcal B}\ell_b^{g_b(j)},\qquad
 g_b(i)-g_b(j)\equiv d_b(i-j)\pmod{7(i-j)\mathbb Z_7}.
$$
For $N=7^d$ including $d=0$, let $[\,\cdot\,]_N$ denote least nonnegative residue and, for $0\le u<N$, put
$$
 \phi_{d,u}=C^u z^u\prod_b\ell_b^{[g_b(u)]_N},\qquad
 W_{d,u}=\sum_{j\equiv u\bmod N,\ j\ge0}
 \tau_j(\chi_j/\phi_{d,u})^{1/N}.
$$
All indicated roots exist as power series over $\mathbb F_7$ by the congruence. Their orders are $(j-u)/N$. In particular $W_{0,0}=R$ and $R=\sum_{u<N}\phi_{d,u} W_{d,u}^N$.

Every $W_{d,u}$ is rational. More precisely, with $\mathcal C$ the seventh-coefficient operator of the preceding notes,
$$
 J W_{d,u}=\mathcal C^d(J R/\phi_{d,u}). \tag{2}
$$
For a matching index this follows from $\mathcal C J=J$ and $\mathcal C(H A^7)=A\mathcal C(H)$. Otherwise put $v=\nu_7(j-u)<d$. Then $\chi_j/\phi_{d,u}=H^{7^v}$ and
$$
 zH'/H=((j-u)/7^v)J .
$$
After $v$ applications we obtain $JH$, a scalar multiple of $zH'$, which the next application kills. This proves (2). The rationality follows either by clearing denominators to seventh powers or by the rational partial fractions below.

## 3. The pole that persists

For $t=0$ write $Q=z^2-2z-2$ and take $\lambda$ to be one of its roots in $\overline{\mathbb F}_7$. For $t=-1$ take $Q=z+1$ and $\lambda=-1$. In both cases $R$ has a pole of order three at $\lambda$. The [rational checks](poles.py) give, respectively,
$$
\begin{aligned}
 &J=\frac{5(z-2)Q}{(z-1)(z+1)(z+2)(z-3)},\qquad
     \operatorname{den} R\mid (z-3)^4(z-2)^3Q^3,\\
 &J=\frac{5Q}{(z-1)(z+2)},\qquad
     \operatorname{den} R\mid (z+2)^{16}Q^3 .
\end{aligned} \tag{3}
$$
All eight functions $R$ are regular at infinity. All $\phi_{d,u}$ and $F_0$ are units at $\lambda$. For $t=0$ this uses $Q$ irreducible and $\lambda\notin\mathcal B$. For $t=-1$ this is precisely where we need $g_{-1}(j)=d_{-1}=0$ from the [local residue identity](fixed.md). Since $J$ has a simple zero at $\lambda$ and the characteristic is 7,
$$
 \operatorname{ord}_\lambda(F_0-F_0(\lambda))=2 .
$$

We record pole bounds for (2) at $d\ge1$. At a finite nonzero pole of order $l$ a rational function under $\mathcal C^d$ has order at most $\lceil l/N\rceil$ as a pole, at the $N$-th power of that point. Indeed for a term $(1-z/b)^{-l}$ clear to the power $N\lceil l/N\rceil$ and apply coefficient selection to the numerator. This also shows that proper fractions remain proper. The poles considered as a set are Frobenius stable, with the same bounds at conjugate points.

For $t=0$ the pole orders of $W_{d,u}$ at $3,2$ and each root of $Q$ are at most $1,3,2$, respectively, and at infinity at most 1. For example, $J R/\phi_{d,u}$ has order as a pole at most $N+4$ at 3 and at most $N+1$ at 2, then division by $J$ subtracts one at 3 and adds one at 2. At $1,-1,-2$ the initial bound is $N$, so division by $J$ removes any pole there. At either root of $Q$ the initial bound is 2. For $t=-1$ the bounds at $-2,-1,2,3,\infty$ are respectively $3,2,1,1,1$ since at $-2$ the initial bound is $N+16$ and at 1 the possible pole is removed. At zero the series definition gives regularity. In both cases the total pole degree is at most 9, and the pole at $\lambda$, when present, has order 1 or 2.

## 4. At least four descendants

At a node $(d,u)$ put $W=W_{d,u}$ and $W_i=W_{d+1,u+Ni}$ for $0\le i\le6$. Regrouping the series gives
$$
 W=\sum_{i=0}^6 B_i W_i^7,\qquad B_i=(\phi_{d+1,u+Ni}/\phi_{d,u})^{1/N}.
$$
Here $B_i$ is $C^i z^i$ times powers of $\ell_b$ with exponents in $[0,6]$. The exponent difference from $B_0$ is $i d_b$ modulo 7. Thus $B_i=B_0 F_0^i A_i^7$ with $A_i$ rational and a unit at $\lambda$. Set $Y_i=A_i W_i$. Expanding about $c=F_0(\lambda)\ne0$ gives
$$
 W/B_0=\sum_{l=0}^6 (F_0-c)^l Z_l^7,\qquad
 Z_l^7=\sum_{i=l}^6\binom{i}{l}c^{i-l}Y_i^7.
$$
Take seventh roots of constants in the algebraic closure. The transformation between the $Z_l$ and $Y_i$ is an invertible triangular matrix over that field.

Suppose $W$ has a pole of order $s\in\{1,2,3\}$ at $\lambda$. The finite orders $2l+7\operatorname{ord}_\lambda Z_l$ are distinct modulo seven. Their minimum is $-s$, attained at the unique index
$$
 l_* = 3,\ 6,\ 2\quad\text{for }s=1,\ 2,\ 3\text{ respectively}.
$$
Consequently $Z_{l_*}$ has a pole of order $b_*=(2l_*+s)/7$, and all $Z_l$ with $l<l_*$ have smaller pole order. Take the coefficients of $(z-\lambda)^{-b_*}$ in the triangular transformation. The resulting vector on the $Y_i$ side is nonzero and is annihilated by the first $l_*$ rows. Every $l_*$ columns in these rows are independent. Indeed, before taking seventh roots and up to nonzero row and column factors, the entries are $\binom{i}{l}$, a polynomial basis of degrees $0,\ldots,l_*-1$ evaluated at distinct elements of $\mathbb F_7$. Hence at least $l_*+1$ of the $Y_i$ have a pole. The same holds for the corresponding $W_i$.

The root therefore has at least three children with poles, and every later node with a pole has at least four such children. There are at least $3\cdot4^{d-1}$ nodes with a pole at depth $d\ge1$.

## 5. From a pole to a nonzero coefficient

Fix such a node $(d,u)$. The term for $j=u$ in $W_{d,u}$ is $\tau_u U$, where $U=(\chi_u/\phi_{d,u})^{1/N}$ is a binomial product of constant one. If $\tau_u=0$, then $W_{d,u}$ has order at most 9 at zero since it has total pole degree at most 9. If $\tau_u\ne0$, consider the rational function
$$
 zW_{d,u}'/W_{d,u}-zU'/U .
$$
The second term is a sum of scalar multiples of $z/(b-z)$ and is regular at $\lambda$ by the vanishing exponent there when $t=-1$. The first term has a genuine simple pole there since its pole order in $W_{d,u}$ is 1 or 2. The difference is regular at infinity. Its finite poles are simple and confined to the at most nine zeros of $W_{d,u}$ and the set $\mathcal B\cup\{Q=0\}$ of size at most seven. Its order at zero is therefore at most 16.

If $W_{d,u}-\tau_u U$ had order greater than 16 in the unit case, the logarithmic derivative difference would also vanish to order greater than 16. This is impossible. In either case one of the terms with $j=u+Nb$, $1\le b\le16$, is nonzero because their orders are exactly $b$ for nonzero coefficients. This proves (1) by summing over the distinct prefixes $u$.

The argument counts successes of a sufficient test. It neither forces the other coefficients to vanish nor rules out a zero of $L_m$ at indices for which the test fails.
