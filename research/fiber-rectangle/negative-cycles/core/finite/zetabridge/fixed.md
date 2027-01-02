# Unbounded multipliers at fixed 7-adic depth

A follow-up to [the second-digit formula](seven.md) for Yuta Shibahara's single-bracket problem. AI-assisted proof draft, unrefereed.

## 1. Result

Write $T_m=L_m/(4^{m-1}(m-1)!(m+1))$. Use the parameters $(t,a,e)$ in [the table](seven.md), $r=7^a$, $k=e+rj$ and $m=t+7^h k$. Thus $t$ is $0$ or $-1$ in this note. For each of the eight classes and **each fixed** $h\ge4$, infinitely many $j\ge0$ satisfy

$$
\nu_7(T_m)=1,\qquad
\nu_7(L_m)=\nu_7((m-1)!)+\nu_7(m+1)+1 .
$$

The statement allows $k$ to exceed $7^h$ by an arbitrarily large factor. The [uniform count](branching.md) gives a multiplicative gap bound. Neither result bounds the valuations at all other indices.

## 2. A basis with exponents depending on the index

Use $\ell_b=1-z/b$, $b\in\mathcal B=\{1,-1,2,-2,3\}$. All products of $\ell_b$ with 7-adic exponents in this proof are reduced in $\mathbb F_7[[z]]$ from the integral binomial series. Write $F_0,F_m,V_m,J,R$ as in Section 3 of [the second-digit formula](seven.md), so

$$
F_0=Cz\prod_b\ell_b^{d_b},\qquad
F_m=Cz\prod_b\ell_b^{d_b(m)}=F_0V_m^{7r},\qquad
J=\frac{zF_0'}{F_0},\qquad C=-81/8.
$$

Define $\chi_j=F_m^j V_m^{7e}$, using $m=t+7^h(e+rj)$ separately at each $j$. Thus

$$
\chi_j=C^j z^j\prod_b\ell_b^{g_b(j)},\qquad
g_b(j)=d_b j+\frac{e+rj}{r}(d_b(m)-d_b).
$$

The quantity $d_b(m)-d_b$ is divisible by $7r$, and changes by a multiple of $7^{h+a}(i-j)$ when $j$ is replaced by $i$. This follows from the congruence property of the residues in the [first-digit proof](../kernel/layers/README.md), as $f(m)/(m-t)$ is an integral polynomial in $m$. Therefore

$$
g_b(i)-g_b(j)\equiv d_b(i-j)\pmod {7(i-j)\mathbb Z_7}.
$$

For $i\ne j$ put $i-j=7^v q$ with $7\nmid q$. Then $\chi_i/\chi_j=H(z)^{7^v}$ for a Laurent series $H$ with $zH'/H=qJ$ over $\mathbb F_7$. The constant $C^{i-j}$ poses no problem over the prime field. If $\mathcal C$ selects every seventh coefficient, $\mathcal C J=J$ since $J$ is a sum of a constant and multiples of $z/(b-z)$ with $b\in\mathbb F_7^\times$. Hence

$$
\operatorname{CT}J\,\chi_i/\chi_j
=\operatorname{CT}J\,H
=q^{-1}\operatorname{CT} zH'=0 .
$$

For $i=j$ the same pairing is one. Each $\chi_j$ has order $j$ with nonzero leading coefficient. The triangular expansion of $R$ in this basis thus has the exact form

$$
\boxed{R(z)=\sum_{j\ge0}\overline{T_{t+7^h(e+rj)}/7}\ \chi_j(z).} \tag{1}
$$

Indeed the coefficient of $\chi_j$ is $\operatorname{CT}JR/\chi_j$ by the pairing, exactly formula (2) of the second-digit proof after substituting $x=F_m(z)$. This changes variables separately at each $j$ and requires no independence of $F_m$ from the index.

## 3. Finite expansions of rational functions

The binomial products $M_\alpha=\prod_b\ell_b^{\alpha_b}$ in different classes of $\mathbb Z_7^{\mathcal B}/\mathbb Z^{\mathcal B}$ are linearly independent over $\mathbb F_7(z)$. First, a product is rational only when all exponents are ordinary integers. If $M_\alpha$ is rational, then for every $s$ remove the factors with exponents equal to the least nonnegative residues modulo $7^s$. The resulting rational function is a $7^s$-th power in the Laurent series field, hence also in the rational function field. To see the last claim for $s=1$, the derivative is zero and the kernel of $d/dz$ in $\mathbb F_7(z)$ is $\mathbb F_7(z^7)$ by the basis $1,z,\ldots,z^6$. Iterate, using uniqueness of the seventh root. Taking orders at $z=b$ for each $s$ gives $\alpha_b=\operatorname{ord}_b M_\alpha$ in $\mathbb Z_7$.

Now take a relation of minimal length among representatives of different classes. Divide by its first term to write it as $1+\sum_i f_i M_{\alpha_i}=0$ with rational nonzero $f_i$ and all $\alpha_i$ in nonzero classes. Substitute $z+u$ for $z$ and subtract the original relation. The ratios

$$
\frac{f_i(z+u)M_{\alpha_i}(z+u)}{f_i(z)M_{\alpha_i}(z)}
=\frac{f_i(z+u)}{f_i(z)}
\prod_b\left(1-\frac u{b-z}\right)^{\alpha_{i,b}}
$$

are power series in $u$ with rational function coefficients. Substitution is coefficientwise formal, also for Laurent series with finite negative part. Minimality forces every ratio to equal one, by comparing each positive degree of $u$. It follows that each $f_i M_{\alpha_i}$ is constant. Indeed the coefficient of $u^j$ in a shifted Laurent series has distinct powers of $z$ from different input terms, and for any nonzero integer exponent $l$ the coefficient $\binom l{7^{\nu_7(l)}}$ is nonzero modulo 7, by factoring $(1+u)^l$ in characteristic 7. This contradicts the rationality criterion.

If (1) were finite, collect it by classes and include the rational function $R$ in the zero class. In every other class the sum must vanish. Nonzero terms with different $j$ have different orders at zero and cannot cancel identically. Thus **each term present must itself be rational**, with integer exponents $g_b(j)$.

For $t=0$, the five rational functions $R$ have a pole at the irreducible quadratic $z^2-2z-2$ by [the pole check](poles.py). No rational term just described has such a pole. This proves the assertion for all $h\ge4$ on this side.

## 4. The pole above $-1$

For $t=-1$, all three $R$ have order $-3$ at $z=-1$ by the same [pole check](poles.txt). We prove the exact local identity

$$
\boxed{c_{-1}(m)=-\frac{1}{2m^2}\quad(m\in-1+7\mathbb Z_7).} \tag{2}
$$

Here $c_b$ is the negative residue from [the first-digit proof](../kernel/layers/README.md). Thus $d_{-1}(m)=1+2m^2c_{-1}(m)=0=d_{-1}$, and $g_{-1}(j)=0$. Every rational term in a finite expansion (1) would be regular at $-1$. This contradicts the pole of $R$ and proves the result for every fixed $h\ge4$ also on this side.

## 5. Two local inverses

We establish (2) keeping track of the completion. Work near $z=-1$, where $x=X(z)$ is a local coordinate with unit derivative. Write

$$
\mathcal A=\varprojlim_s (\mathbb Z/7^s)((x)),\quad
O=\mathbb Z_7[[x]],\quad \bar O=\mathbb F_7[[x]],\quad E=x\partial_x .
$$

The completed Laurent ring allows the pole order to increase with the precision. All reductions of the rational representatives in Sections 2 and 3 of the first-digit proof expand in this ring. The order of a determinant over $\mathbb F_7((x^7))$ below is measured in $x$, so is a multiple of seven. Multiplication by a Laurent series $b$ has determinant $b^7$.

First $w=W(X)$ belongs to $O^\times$ on this branch. Indeed, the given reduction $w_0$ is a unit at $-1$. Use

$$
w-x-w^2\partial_x w+2xw\partial_x(w\partial_xw)=0 .
$$

The linearization modulo 7 is $(x/w_0^2)\mathcal D\circ w_0$, where the final $w_0$ denotes multiplication. The table in Section 2 of the first-digit proof gives determinant order $-7$ for $\mathcal D$ at $z=-1$ (the numerator is a unit and the clearing factor has a simple zero). Thus the linearization has determinant order zero. It preserves $\bar O$ and is linear over $\mathbb F_7[[x^7]]$. Its matrix on the seven-element basis has unit determinant, so it is invertible on $\bar O$. Lifting an integral approximation one digit at a time now gives a regular solution. It agrees with the given one in $\mathcal A$ by uniqueness at every digit in the Laurent field.

Next put $q=x^2/(2w^3)$ and define

$$
\mathcal L=(E+1)^2+q .
$$

Modulo 7 this operator equals $q\mathcal P_{-1}$ from the same table. The determinant order of $\mathcal P_{-1}$ is $-7$ (the numerator has order 7 and the clearing determinant has order 14). Hence $\mathcal L$ has determinant order 7. It maps $x^{-1}\bar O$ into $\bar O$, since $(E+1)x^{-1}=0$ and $q$ vanishes to order two. On the source basis $x^{-1},1,\ldots,x^5$ and target basis $1,x,\ldots,x^6$ its determinant has order zero, as the change of source basis has determinant of order $-7$. This gives an isomorphism. The same containment over $\mathbb Z_7$ and uniqueness of the Laurent inverse modulo 7 give, by successive lifting,

$$
F\in\mathcal A[1/7],\quad \mathcal L F\in O[1/7]
\quad\Longrightarrow\quad F\in x^{-1}O[1/7]. \tag{3}
$$

One first clears constant denominators. Each digit can be lifted within the indicated source since the exact operator preserves the containment. The difference of two solutions is zero by reduction at every precision.

## 6. The residue from the equation with parameter

Let $y=m+1$. The solution $U(-1+y)$ from [the second-digit proof](seven.md) has a coefficientwise interpretation in $\mathcal A[[y]]$. To see this, start at $y=0$. For higher coefficients in $y$ the unknown enters linearly through $\mathcal P_{-1}$ at the parameter $-1$, as $f(-1)=0$. At each new precision the reduced operator is the same. Its rational inverse over $\mathbb F_7(z^7)$ has no additional pole locations by the table. Induction first on the degree in $y$, then on the digit, gives rational representatives in the same localization. Lifts can use the fixed pole factors since their reductions are distinct and monic up to units. Uniqueness at $z=0$ identifies the representatives with the original triangular solution. Their expansions at $z=-1$ give the asserted coefficients. For $y\in7\mathbb Z_7$ the specialization agrees at each precision with the given $U(m)$, because only finitely many degrees in $y$ contribute and expansion at zero is injective on the localization.

Put $S=f(m)U(m)$, where $f(m)=2m^2(m+1)$. Then $S\in y\mathcal A[[y]]$ and the equation for $U$ gives

$$
\mathcal N(S)=
(E+S-m)^2(E+S-m-1)\,1+q S=0 .
$$

Indeed the cubic polynomial in the operator $E+S$ has coefficients $1,-(3m+1),3m^2+2m,-m^2(m+1)$. At $y=S=0$ the linearization in $S$ is exactly $\mathcal L$.

We claim that, coefficientwise in $y$, there exists

$$
H=1+\sum_{n\ge1} H_n y^n,\qquad H_n\in x^{-1}\mathbb Q_7[[x]],
\qquad S=y+EH/H . \tag{4}
$$

Here the right side lies initially in $\mathbb Q_7((x))[[y]]$. The claim includes proving that each coefficient of $S$ has finite pole order. We do not assume that the two Laurent rings embed into one another.

Suppose (4) holds below degree $n$, and take $H_*$ truncated before that degree. For $S_*=y+EH_*/H_*$, conjugation gives

$$
H_*\,\mathcal N(S_*)=\big((E+1)^2 E+q(E+y)\big)H_* .
$$

This vanishes below degree $n$. Its coefficient in degree $n$ is $qH_{n-1}\in x\mathbb Q_7[[x]]$, with $H_0=1$. The same is true of $\mathcal N(S_*)$ in that degree. Set $P=[y^n]S_*$ and retain just its terms of $x$-degree at most zero in $P_{\le0}$. In degree $n$ of $\mathcal N$ the unknown enters by $\mathcal L$, which preserves strictly positive powers. Consequently

$$
\mathcal L\big([y^n]S-P_{\le0}\big)\in xO[1/7].
$$

Indeed all terms involving lower coefficients belong to both rings by induction, and replacing $P$ by $P_{\le0}$ leaves the nonpositive coefficients unchanged. The polynomial $P_{\le0}$ in $x^{-1}$ has bounded denominators. By (3) the difference on the left inside the parentheses has at most a simple pole. Its constant term vanishes since $q$ has order two. Thus $[y^n]S-P$ has at most a simple pole and no constant term. Integrating it coefficientwise against $dx/x$ over $\mathbb Q_7$ gives $H_n$ with at most a simple pole, as required. No bound on denominators of the positive coefficients of $H_n$ is needed. This proves (4).

Finally $EH/H=E\log H$ has constant term zero in $x$ in each $y$-degree, by the formal logarithm in $y$. Hence

$$
f(m)\operatorname{Res}_{z=-1}U(m)\,d\log X
=[x^0]S=y.
$$

Cancelling $y$ in the formal series identity before specializing proves (2), including $m=-1$. The argument also explains why the two coincident exponents at this point do not cause a loss in the fixed-depth result. It does not imply nonvanishing of every coefficient of (1).
