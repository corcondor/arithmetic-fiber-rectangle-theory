# Transcendence of the digit series at fixed depth

For Yuta Shibahara's single-bracket problem. AI-assisted proof draft. The argument uses the [exact cubic](exponent.md) and the rational states of the [first](first.md) and [second](../zetabridge/branching.md) digit splittings on the side $7\mid m$. It does not rely on a finite bound on the order of the bracket.

## 1. Results

For every fixed $h\ge1$ the following power series over $\mathbb F_7$ is transcendental over $\mathbb F_7(x)$:

$$
\boxed{\sum_{k\ge1}\overline{T_{7^h k}}\,x^k.}
$$

For every fixed $h\ge4$ and every $e\in\{29,37,38,39,43\}$ the same conclusion holds for

$$
\boxed{\sum_{j\ge0}\overline{T_{7^h(e+49j)}/7}\,x^j.}
$$

In both cases the full sequence of digits has infinite 7-kernel. In particular no finite automaton reading the base-7 digits of the multiplier index can produce the exact indicated residues for all multipliers at that fixed depth. The previous [finite-state count](../zetabridge/graph7.md) uses a depth growing with the number of digits. There is no conflict. Here the output is the digit value itself. We make no assertion about automaticity of its zero set.

More precisely, take either sequence $(\tau_j)$ of Section 3 of [the exponent proof](exponent.md). Fix $u$ with $\tau_u\ne0$ for which the cubic obstruction

$$
3m_u=r^3-3r^2-r,\qquad r\in7\mathbb Z_{>0}
$$

has no solution. Then at least one of the five sequences

$$
\big(\tau_{u+l\cdot7^d}\big)_{d:\,7^d>u},\qquad l=1,2,3,4,5,
$$

is not eventually periodic. In particular some single $l$ gives infinitely many nonzero digits. Starting at such a witness, one can therefore return to the same exact valuation of $T$ by changing just one arbitrarily distant base-7 digit of its multiplier index, along infinitely many positions. This does not yet prove nonvanishing at the intervening indices.

## 2. Recovering the next exponent digits

Write $N=7^d>u$, $d\ge1$, and use $W_{d,u}$, $\phi_{d,u}$, $\mathcal B$, $\ell_b$, $C$, $F=Cz\prod_b\ell_b^{d_b}$ and $\chi_j=C^j z^j\prod_b\ell_b^{g_b(j)}$ as in the two splittings. Here $F=X$ on this side. In both settings

$$
\begin{aligned}
g_b(u+Nl)-g_b(u)&\equiv Nl d_b\pmod{7N},\\
W_{d,u}&=\sum_{l\ge0}\tau_{u+Nl}(\chi_{u+Nl}/\phi_{d,u})^{1/N},\\
\alpha_{b,d}&=(g_b(u)-[g_b(u)]_N)/N .
\end{aligned}
$$

All $W_{d,u}$ have uniformly bounded total pole degree (at most 9). Hence they belong to a fixed finite set of rational functions over the finite field. Put $s_{b,d}=[\alpha_{b,d}]_7$. As $\ell_b^{7\lambda}\equiv1\bmod z^7$ for $\lambda\in\mathbb Z_7$ after reduction, the congruence on the exponents gives

$$
W_{d,u}\equiv
\left(\prod_{b\in\mathcal B}\ell_b^{s_{b,d}}\right)
\left(\sum_{l=0}^{5}\tau_{u+Nl} F^l\right)
\pmod{z^6}.
$$

The second factor has nonzero constant term $\tau_u$. Divide the truncated series to obtain the first factor through degree five. Its logarithmic derivative under $D=z\,d/dz$ has coefficient of degree $i$ equal to

$$
-\sum_{b\in\mathcal B}s_{b,d}b^{-i}\qquad(1\le i\le5).
$$

The five-by-five matrix is invertible by the Vandermonde determinant on the five distinct nonzero $b^{-1}$. Thus $W_{d,u}$, $\tau_u$ and the five digits $\tau_{u+Nl}$ determine the five numbers $s_{b,d}$.

Moreover, the Cartier formulas for the split give

$$
J W_{d+1,u}
=\mathcal C\left(J W_{d,u}/\prod_b\ell_b^{s_{b,d}}\right),\qquad J=DF/F.
$$

Indeed $\phi_{d+1,u}/\phi_{d,u}=(\prod_b\ell_b^{s_{b,d}})^N$. Thus a finite state with those five input digits produces the next state and all five next exponent digits.

If all five input sequences were eventually periodic, the state together with the phase of the input would evolve deterministically on a finite set after the transient. Every output sequence $s_{b,d}$ would be eventually periodic. Consequently each $g_b(u)$ would be rational, by summing the geometric series for the repeating 7-adic digits. At $b=1$ the exponent proof gives

$$
\rho=7^{h+a}g_1(u)-3e\,7^h .
$$

This would be a rational root of the monic integral cubic (1) there, hence an integer. Its reduction modulo 7 is zero and $m_u>0$ forces it to be positive. This contradicts the chosen obstruction. This proves the claim about the five sequences.

## 3. Witnesses in every layer

For the first-digit series take $u=1$ at $h=1$, and $u=2$ at $h\ge2$. The respective digits are $4$ and $2$ from the first nonzero coefficients of $\psi$ in [the splitting formula](first.md) and $C^{-1}=5\bmod7$. For the second-digit series take $u=0$. The five digits in the stated order are $4,1,2,1,1$ by the [second-digit calculation](../zetabridge/seven.md). All these indices satisfy $m_u<7^{3h}/6$ and $\nu_7(m_u)=h$, so the integer cubic obstruction is absent by the exponent proof.

## 4. Why algebraicity is impossible

We give the needed implication directly. For a Laurent series over $\mathbb F_7$ let $\mathcal C_i$ take coefficients with indices $7n+i$ to index $n$, $0\le i\le6$. These operators satisfy $\mathcal C_i(A B^7)=\mathcal C_i(A)B$. They preserve rationality because $\mathcal C_i(P/Q)=\mathcal C_i(PQ^6)/Q$ for polynomials $P,Q$ with $Q\ne0$.

If a nonzero series $G$ is algebraic over $\mathbb F_7(x)$, the powers $G,G^7,G^{7^2},\ldots$ are linearly dependent over that field. Choose a relation with smallest possible largest index. Its coefficient of $G$ must be nonzero. Otherwise applying a suitable $\mathcal C_i$ to the relation gives a nontrivial one with smaller largest index, by selecting a nonzero section of a nonzero coefficient. Thus

$$
G=\sum_{i=1}^r B_i G^{7^i}
$$

with rational $B_i$. For a common polynomial denominator $P$ put $H=G/P$. Then $H=\sum_{i=1}^r A_i H^{7^i}$ with polynomial $A_i=B_iP^{7^i-1}$. Take $D_0\ge\deg P$ with $6D_0\ge\deg A_i$ for all nonzero $A_i$. The $\mathbb F_7$-span of

$$
x^jH^{7^l},\qquad 0\le j\le D_0,\quad 0\le l<r,
$$

contains $G$ and is preserved by every $\mathcal C_i$. For $l=0$ substitute the polynomial relation first, after which the degrees of the coefficient polynomials under section are at most $(D_0+\max_i\deg A_i)/7\le D_0$. For $l>0$ the claim follows directly. Hence the set of iterated sections, the 7-kernel, is finite.

For a fixed $u$, selecting its digits starting with the least significant and then padding by zeros gives the sequence of sections with coefficients $\tau_{u+7^d l}$ at position $l$. A finite kernel makes these sections eventually periodic in $d$ by repetition of the same transition $\mathcal C_0$. This contradicts Sections 2–3. A finite automaton reading the digits would also give eventual periodicity on each word formed by fixed digits around a growing string of zeros, in either reading direction. Both claimed transcendence results follow.
