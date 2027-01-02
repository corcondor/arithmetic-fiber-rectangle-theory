# The cubic at the pole of order three and recurrence of nonzero digits

For Yuta Shibahara's conjecture. This AI-assisted proof draft uses the [integral pullbacks](../kernel/layers/README.md), the [first-digit splitting](first.md), and the [second-digit splitting](../zetabridge/branching.md). The cubic in this note comes from an indicial equation at another branch of the original differential system. Its relation to the first-variation curve below concerns specified coefficients and invariants.

## 1. An exact residue on the entire disk

Let $m\in7\mathbb Z_7$, $f(m)=2m^2(m+1)$, and use $U(m),W,X$ from the integral pullback. Set

$$
c_1(m)=-\operatorname{Res}_{z=1} U(m)\,d\log X,\qquad
\rho=f(m)c_1(m)-3m.
$$

Then

$$
\boxed{\rho^3-3\rho^2-\rho=3m,\qquad \rho\in7\mathbb Z_7.} \tag{1}
$$

This uniquely specifies $\rho$ since the derivative at zero is a unit and the reduction there is zero. For $m\ne0$, $\nu_7(\rho)=\nu_7(m)$. The exponent at $z=1$ in the multiplier series $F_m$ on this disk is

$$
-3+f(m)c_1(m)/m=\rho/m .
$$

**Regularity at the other branch.** Put $s=z-1$ and $x=X(z)=s^{-3}$ times a unit. Let $E=x\,d/dx$. It is a multiple of $s\,d/ds$ with leading multiplier $-1/3$. As in [the local analysis at minus one](../zetabridge/fixed.md), we work in the inverse limit of $(\mathbb Z/7^j)((s))$ and check regularity at every precision. Write $w=W(X)$, $K=w^3/x^2$ and $\gamma=Ew/w$. The known reduction of $s^2 w$ is a unit of $\mathbb F_7[[s]]$. The equation

$$
w-x-w^2\partial_x w+2xw\partial_x(w\partial_xw)=0
$$

divided by $x$ becomes

$$
w/x-1+K\big(4\gamma^2-3\gamma+2E\gamma\big)=0.
$$

For a lift with $s^2 w$ an integral unit, $\gamma(0)=2/3$ and the constant coefficient of the expression in parentheses is $-2/9$. Thus $K(0)=-9/2$ at a solution. For the multiplicative linearization $\delta w=wH$, one has $\delta\gamma=EH$. At the reduction, the diagonal coefficient on $s^n$ of the linearization is

$$
3-\frac92\left(\frac73(-n/3)+2(-n/3)^2\right)
\equiv3-n^2\bmod7 .
$$

This is nonzero for every integer $n$. The linearization is triangular and bijective both on Laurent series and on power series over the residue field. Lifting one digit at a time from the given reduction, each residual is regular, hence so is every correction. Uniqueness on the Laurent field identifies the lift with the pullback at each precision. In particular $K(0)=-9/2$ exactly.

At $m\equiv0\bmod7$ the reduced equation for $U$ is

$$
(1+2K(E^2-E))U=K .
$$

The same operator gives the linearization at every lifting step since the nonlinear terms contain $f(m)$. Its diagonal entries are $1-n^2-3n$ modulo 7, nonzero because $13\equiv6\bmod7$ is a nonsquare. It follows by the same argument that $U$ is regular. Hence $c_1(m)=3U|_{s=0}$ since $X$ has order $-3$ here.

Put $S=f(m)U$ and $q=x^2/(2w^3)$. The exact third-order equation of [the preceding local analysis](../zetabridge/fixed.md) is

$$
(E+S-m)^2(E+S-m-1)\,1+q S=0.
$$

Evaluating at $s=0$, where $q=-1/9$, gives $\lambda^2(\lambda-1)-(\lambda+m)/9=0$ for $\lambda=S(0)-m=\rho/3$. This proves (1) including $m=0$. The unmultiplied equation at zero also gives $c_1(0)=-27/2\equiv11\bmod49$.

## 2. Two elliptic invariants and the minus branch

With $u=\rho-1$ the cubic is

$$
u^3-4u-3(m+1)=0 .
$$

The term $u^3-4u$ is also the right side of the differential identity $D_x\phi=(\phi-2)^3-4(\phi-2)$ in the [minus-branch first-digit proof, Section 6](../kernel/layers/README.md). The new cubic can be formed for every integer $m$. For $m\ge1$ its discriminant $256-243(m+1)^2$ is negative. The associated elliptic curve $v^2=u^3-4u-3(m+1)$ has invariant

$$
J_m=1728\frac{256}{256-243(m+1)^2}.
$$

The discriminant is a unit modulo 7 whenever $7\mid m(m+1)$. Thus on both structural families, writing $j_m$ for the [first-variation invariant](../zetabridge/cubic.md),

$$
\boxed{\nu_7(J_m-1728)=2\nu_7(m+1),\qquad
\nu_7(j'_m(0))=\nu_7(J_m-1728)-\nu_7(m).}
$$

More precisely the rational identity

$$
\frac{J_m-1728}{J_m}
=\frac{243}{256\cdot235224}\,m j'_m(0)
$$

holds at every positive integer. The local cubic modulo 7 has one linear and one irreducible quadratic factor on $7\mid m$ and splits with three distinct roots on $7\mid m+1$. On the two isolated candidate classes $13,29\bmod49$ the valuations of $J_m-1728$ are respectively 2 and 0, since the discriminant reduces to a unit also at $m\equiv1\bmod7$. We only identify the residue $c_1$ by (1) on $7\mid m$. The linearization of the other disk is different and the same regularity argument there would not be justified.

## 3. Local recurrence of a successful digit

Use either of the following settings, writing $m_j=7^h(e+7^a j)$.

* First digit: $h\ge1$, $a=e=0$, $j\ge1$, $\tau_j=\overline{T_{m_j}}$.
* Second digit: $h\ge4$, $a=2$, $e\in\{29,37,38,39,43\}$, $j\ge0$, $\tau_j=\overline{T_{m_j}/7}$. Here the first digit vanishes on the entire progression.

Suppose $\tau_u\ne0$ and choose any $N=7^d>u$, $d\ge1$. Put $B=7^{h+a}N$. Unless

$$
3m_u=r^3-3r^2-r,\qquad r\in7\mathbb Z_{>0}, \tag{2}
$$

there exists an integer $l$ with

$$
1\le l\le23\cdot 7^4 B^2,\qquad \tau_{u+Nl}\ne0. \tag{3}
$$

Consequently every such nonzero digit outside (2) recurs in the sense of another success of the same valuation in each 7-adic neighborhood of its index. The actual nonzero digit may change. The new index equals $m_u+Bl$. The bound is effective and requires no estimate for the other four 7-adic residues. The exceptional set (2) has $O(Y^{1/3})$ possible indices up to $Y$ and is empty for $m_u<7^{3\nu_7(m_u)}/6$, since $r\ge7^{\nu_7(m_u)}$ and $r^3-3r^2-r>r^3/2$ for $r\ge7$.

**Proof.** Take $W_{d,u}$ and $g_b$ from the respective [first-digit](first.md) or [second-digit](../zetabridge/branching.md) split. The total pole degree of $W_{d,u}$ is at most 9. The summand for $u$ is $\tau_u U_*$, where

$$
U_*=\prod_b\ell_b^{\alpha_b},\qquad
\alpha_b=(g_b(u)-[g_b(u)]_N)/N .
$$

The exponent at 1 is determined by (1) in both cases:

$$
g_1(u)=\rho/7^{h+a}+3e/7^a .
$$

For the second-digit split this follows from its definition $g_1(u)=-3u+(e+7^a u)(\rho/m_u+3)/7^a$.

Suppose (3) fails, and set $M=7^4 B^2$. Then $W=W_{d,u}/\tau_u$ satisfies $W-U_*=O(z^{23M+1})$. We claim

$$
\alpha_b\equiv n_b=\operatorname{ord}_{z=b}W\pmod M\quad\text{for each }b .
$$

Divide $W$ and $U_*$ by $\prod_b\ell_b^{n_b}$. The resulting rational function has order zero at every $b$ and still approximates the binomial product to that precision. The difference of the two logarithmic derivatives under $D=z\,d/dz$ is rational with at most 23 simple poles, because the finite support is contained in the original zeros and poles of $W$ together with $\mathcal B$. It is regular at infinity. Since it vanishes to order greater than 23 at zero, it is identically zero. Comparing residues at $b$ shows all remaining exponents divisible by 7. The rational function now has derivative zero and is a seventh power in $\mathbb F_7(z)$. Take seventh roots on both sides. The new rational function still has order zero at every $b$, with no additional zeros or poles. The order of approximation is still greater than $23M/7$. Iterating $\log_7 M$ times proves the claim.

Set $r_*=7^{h+a}([g_1(u)]_N+Nn_1)-3e7^h$. This is an ordinary integer divisible by 7 with $|r_*|\le11B$ and $r_*\equiv\rho\bmod BM$. Thus $BM$ divides

$$
r_*^3-3r_*^2-r_*-3m_u .
$$

Its absolute value is at most $(11B)^3+3(11B)^2+11B+3B<7^4 B^3=BM$. It vanishes, and $m_u>0$ forces $r_*>0$. This proves (3).

Neither the existence of a successful digit nor irrationality of a local exponent is equivalent to the original nonvanishing conjecture. The argument propagates successes, and does not test the vanishing of every remaining term.
