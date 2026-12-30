# Which norm identities extend to all orders?

Original idea and the question on 41 by Yuta Shibahara (corcondor). Research developed jointly by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

The [degree-three identity](../fifteenth/norm41.md) suggests three questions with different answers. We keep the original deformation throughout. The variable $t$ is fixed by every coefficient-field automorphism. In particular a polynomial norm means an identity of polynomials, much stronger than membership in the norm image after evaluation at $t=1$.

* There is a canonical norm in a finite rational algebra at **every** $m\ge2$. Its rank is $m-1$. The matrix is built directly from the ODE, before computing $L_m$.
* Modulo 41, the nonzero reductions of $L_m(t)$ that are polynomial norms from $\mathbb F_{41^2}$ occur **exactly** for $m\equiv1,3,9,27,39\bmod82$. We classify all extension degrees, including 242.
* Over the rationals, among all 3040 quadratic fields with absolute discriminant at most 5000, the only nonconstant case of a norm, even up to scalar, is $m=3$ over $\mathbb Q(\sqrt{481})$. This includes an exclusion of $\mathbb Q(\sqrt{193})$ at every $m\ge2$. For each fixed quadratic field of arbitrary discriminant, at most finitely many orders can work.

In all three statements $L_m(t)$ is the polynomial for the unchanged single bracket. The original integer is $L_m(1)$. The results do not establish $L_m(1)\ne0$ for all $m$.

## 1. A natural matrix from the ODE

Use the [triangular operator and dependent seed](../seventh/deformation.md) with $\partial=d/dx$, $D=x\partial$:
$$
 W_t=x+t\{W_t^2W_t'-2xW_t(W_tW_t')'\},\quad
 B_t=(W_t\partial)^3W_t,\quad
 P_t=D+2\partial(W_t^3\partial D),\quad
 L_m(t)=4^{m-1}[x^m]\prod_{i=1}^{m-1}(P_t-i)B_t.
$$
We use $W=W_1$, $W_t=W(tx)/t$, $b_j=[x^j]B_1$, $k_j=[x^{j+2}]W^3$. The seed row $j$ is $b_jt^{j-1}$. The matrix on $x,\ldots,x^m$ has diagonal $1,\ldots,m$, with entry $2(j+1)i^2 k_{j-i}t^{j-i-1}$ at $j>i$.

**Degree and signs.** We have
$$
 L_m(0)=8^{m-1}((m-1)!)^2(m+1)!/2,\qquad
 [t^{m-1}]L_m(t)=4^{m-1}(m-1)!b_m,
 \qquad (-1)^h[t^h]L_m(t)>0\quad(0\le h\le m-1).
$$
Indeed write $V=WW'$. For $n>1$,
$w_n=[x^n]W=\sum_{j=1}^{n-1}(1-2j)w_{n-j}[x^j]V$.
Inductively $w_n$ and $[x^n]V$ have sign $(-1)^{n-1}$ since all terms in each convolution have that sign. The same sign rule holds for $b_n,k_n$ by their definitions. In the successive triangular factors, after $P_t-i$ the series starts at degree at least $i+1$. All effective diagonal factors are nonnegative. Each term reaching degree $m$ has sign $(-1)^h$ for its power $t^h$. Every $h$ occurs by starting at degree $h+1$, taking $h$ diagonal steps and then unit steps. Only the path from 1 with all unit steps contributes at $h=0$. Only the all-diagonal path from $m$ contributes at the other end. This proves the formulas and shows $L_m(t)>0$ for all real $t\le0$.

Define coefficients
$$
 a_i=[x^i](x/W)^3,\qquad
 F_i=[x^i]\,x\big((W')^2/W+2W''\big),\qquad a_i=0\quad(i<0).
$$
For $1\le i,j<m$ set
$$
 d_j=\frac{m-j}{2(j+1)j^2},\qquad
 (C_m)_{ij}=d_j\big(a_{i+1-j}-\mathbf1_{j=1}F_i\big).
$$
**All-order theorem.** Let $\mathcal A_m=\mathbb Q[C_m]$ and $c_m=C_m$ as an element of this algebra. Then
$$
 \boxed{\quad
 \frac{L_m(t)}{L_m(0)}
 =\det(I-tC_m)=N_{\mathcal A_m/\mathbb Q}(1-tc_m),\qquad
 -n[t^n]\log\!\frac{L_m(t)}{L_m(0)}=\operatorname{tr}(C_m^n),\ n\ge1 .
 \quad} \tag{1}
$$
The algebra has dimension $m-1$, including if a characteristic polynomial were to have repeated roots. The norm is the determinant of multiplication.

**Proof.** Use $e_j=x^j$ modulo $x^{m+1}$ with zero constant term. The determinant of the matrix
$$
 J=[B_t,(P_t-m)e_1,\ldots,(P_t-m)e_{m-1}]
$$
is $L_m(t)/4^{m-1}$. Indeed for a vector $v$ in place of $B_t$, its determinant is a linear functional vanishing on the image of $P_t-m$. It takes value $(m-1)!$ at $e_m$ by the triangular minor and the column sign. The functional $[x^m]\prod_{i=1}^{m-1}(P_t-i)v$ does the same by triangularity and Cayley–Hamilton. The image has codimension one, giving equality.

Remove row factors $(j+1)/2$ and column factors $4i^2$ from column $i+1$. The product of the factors is $L_m(0)/4^{m-1}$. Conjugating by the diagonal $1,t,\ldots,t^{m-1}$ gives $U-tS$, with $S_{i,i+1}=d_i$ and zeros elsewhere, and
$$
 U_{j1}=\frac{2b_j}{j+1},\qquad
 U_{j,i+1}=\begin{cases} k_{j-i}&j>i,\\0&j\le i.\end{cases}
$$
The conjugation works first over $\mathbb Q(t)$ and then the determinant identity is polynomial. The matrix $U$ is unit lower triangular. Its columns except the first are those of multiplication by $(W/x)^3$ in the basis $1,x,\ldots,x^{m-1}$. Its first column represents
$$
 \frac{2W^2 V'-V^2}{x^2},\qquad V=WW',
$$
since $\partial(W^2V'-V^2/2)=B_1$. Multiplication by $(x/W)^3$ converts this column into $F=x((W')^2/W+2W'')$ with $F_0=1$ and all other columns into the standard ones. Therefore
$$
 (U^{-1})_{i+1,j}=a_{i+1-j}-\mathbf1_{j=1}F_i,\qquad i\ge1 .
$$
In $I-tU^{-1}S$ the first column is $e_1$. Deleting the first row and column leaves $I-tC_m$. The superdiagonal entries of $C_m$ are $d_2,\ldots,d_{m-1}$, all nonzero, and entries above those are zero. Hence the last basis vector and its first $m-2$ iterates form a basis. The map from $\mathcal A_m$ sending an element to its action on that vector is an isomorphism onto this space and intertwines multiplication by $c_m$ with $C_m$. This proves the norm assertion. The logarithmic derivative of the determinant gives the trace assertion.

For example
$$
 C_3=\begin{pmatrix}5&1/24\\-195/2&1/8\end{pmatrix},
 \qquad\operatorname{tr}C_3=41/8,\quad\det C_3=75/16.
$$
The characteristic roots are $(41\pm\sqrt{481})/16$. This recovers the earlier quadratic field and $192\operatorname{tr}C_3=984=[q]E_4^2/E_6$. More generally $\operatorname{tr}C_m=10d_1+3\sum_{j=2}^{m-1}d_j$, giving the [first variation](../fifteenth/pullback.md). Here $a_1=3$ and $F_1=-7$. The positivity of the coefficients after $t\mapsto-t$ does not rule out the eigenvalue 1 of $C_m$.

## 2. Prime steps for the entire polynomial

For every prime $p\ge5$, let $F_p$ denote $\mathbb F_p$ in this section. Use the convention $m=r+pn$ with $1\le r\le p$ and $n\ge0$. Put $f(z)=2z^2(z+1)$, $z_0=1$ and
$$
 c_j=\sum_{i=0}^{j-1}z_i k_{j-i}t^{j-i-1},\qquad
 z_j=f(r-j)c_j/j\quad(1\le j<p),\qquad M_{p,r}=-4f(r)c_p .
$$
Then there is an identity in $F_p[t]$
$$
 \boxed{L_{r+pn}(t)=L_r(t)M_{p,r}(t)^n.} \tag{2}
$$
For $r=p-1,p$ set $M_{p,r}=0$, using exponent zero as the empty product.

Here are details ensuring this holds for polynomials and not just for scalar specializations. By the [prime-step proof](../seventh/deformation.md) the operator $P_t^p-P_t$ raises degree by at least $p$, since each successive block of length $p$ has characteristic polynomial $X^p-X$. At a starting degree $m$ solve $(P_t-m)v=0$ from $x^m$ through $x^{m+p-1}$ with first coefficient 1, using only unit denominators $1,\ldots,p-1$. At degree $m+p$ its obstruction is the sum over compositions of $p$. Each step of length $h$ brings $k_ht^{h-1}$, the two endpoints give $f(m)$ together, and each proper partial sum $s$ contributes $-f(m+s)/s$. Reversing the composition converts the latter to $f(r-j)/j$ with $j=p-s$, giving $f(r)c_p$. Since $(P_t-m)^p$ applied to $v$ vanishes through $m+p$, the first entry of $P_t^p-P_t$ from degree $m$ is $-f(r)c_p$. The next $p$ factors in the triangular product equal $P_t^p-P_t$ and $4^p=4$. This proves (2) over the polynomial ring.

If $1\le r\le p-2$, every nonzero composition must skip the two consecutive proper partial sums $r,r+1$. The unique path skipping only these two replaces three unit steps with a single step of length 3, bringing $k_3=33$. The remaining product of vertex weights is $1/(4r)$ by the [composition calculation](../fifteenth/pencils.md). Thus
$$
 M_{p,r}(t)=-66r(r+1)t^2+O(t^3).
$$
In particular $M_{p,r}\ne0$ for $p>11$. This is a statement about a polynomial. Its value at 1 may vanish.

## 3. Complete norm classification for all extension degrees at 41

Write $\bar L_m$ for the reduction of the integral polynomial $L_m(t)$ itself. Dividing by $L_m(0)$ before reduction could be undefined. Norms here are products of coefficientwise conjugates in $\mathbb F_{41^d}[t]$.

**Theorem.** Fix $d\ge2$. Write $m=r+41n$ with $1\le r\le41$. Then $\bar L_m\ne0$ and $\bar L_m$ is a polynomial norm from $\mathbb F_{41^d}$ **if and only if** one of the following holds:
$$
 \boxed{\begin{array}{lll}
 r=1 &\text{and}& d\mid n,\\
 r\in\{3,9,27,39\}&\text{and}&d=2,\quad 2\mid n,\\
 r\in\{4,19\}&\text{and}&d=3,\quad 3\mid n .
 \end{array}} \tag{3}
$$
For all these orders $41\nmid L_m(1)$. The identically zero polynomials occur exactly at $r=40$ or at $r=41$ with $n\ge1$.

For the quadratic subfield in the [CM orbit](../fifteenth/orbit41.md), the nonzero norms occur exactly in the five classes $1,3,9,27,39\bmod82$. Four of the residues, $1,3,9,27$, are precisely the odd representatives in $1,\ldots,40$ of the subgroup generated by $\Omega^2=3$, since $3^4=-1\bmod41$. The fifth is $-2\bmod41$. This description records a finite pattern. The proof of completeness uses the factors of all 41 base polynomials. For the full field of the orbit, $d=242$, the only nonzero norms occur for $m\equiv1\bmod9922$. The degree-three row yields the explicit family
$$
 \bar L_{3+82a}(t)=N_{\mathbb F_{41^2}/\mathbb F_{41}}
 \big(\Omega(1+t\Omega) M_{41,3}(t)^a\big),\qquad a\ge0 ,
$$
since $3072\equiv -3\equiv N(\Omega)\bmod41$ by the [previous identity](../fifteenth/norm41.md).

**Proof and certificate.** For a nonzero polynomial $F$ let
$$
 I(F)=\gcd_{\pi\mid F}\big(\deg\pi\cdot\nu_\pi(F)\big),
$$
over monic irreducibles, with $I(F)=0$ for constants. An irreducible of degree $e$ over $\mathbb F_{41}$ splits into $\gcd(e,d)$ distinct factors over $\mathbb F_{41^d}$ by taking orbits of the $d$th power of Frobenius. The norm of any one monic factor is $\pi^{d/\gcd(e,d)}$. The norm on constants is onto by cyclicity. Thus $F$ is a norm exactly when $d\mid I(F)$.

For $1\le r\le39$, the [finite certificate](norms.txt) gives the following values. Each pair $(\bar L_r,M_{41,r})$ is coprime. All $\bar L_r(1)$ are units, and $M_{41,r}(1)$ vanishes only at $22,38$.
$$
 \begin{aligned}
 I(\bar L_r)&=
 \begin{cases}
 0&r=1,\\
 2&r\in\{3,9,27,39\},\\
 3&r\in\{4,19\},\\
 1&\text{otherwise},
 \end{cases}\\
 I(M_{41,r})&=\begin{cases}
 2&r\in\{7,10,37\},\\
 1&\text{otherwise}.
 \end{cases}
 \end{aligned}
$$
It also verifies $\bar L_{40}=0$ and $I(\bar L_{41})=1$, $\bar L_{41}(1)=7$. Formula (2) and coprimality now give $I(\bar L_m)=\gcd(I(\bar L_r),nI(M_{41,r}))$ for $1\le r\le39$. This proves every case of (3), including $n=0$.

The verifier calculates $I(F)$ without relying on a polynomial factorization package. Strip distinct factors of degree $e$ in increasing order via gcd with $t^{41^e}-t$. This splits off one copy of each surviving irreducible of degree dividing $e$. All lower degrees have already been removed. Repeatedly divide and take gcd with the remaining group to count exact multiplicities. Each drop in group degree after the $h$th division contributes $eh$ to the gcd. Independently the direct triangular calculation verifies (2) in every row through $m=82$.

## 4. Excluding a fixed quadratic number field

Let $E$ be quadratic with discriminant $\Delta$, and write $\sigma$ for conjugation. We ask for
$$
 L_m(t)=c\,g(t)g^\sigma(t),\qquad c\in\mathbb Q^\times,\quad g\in E[t].
 \tag{4}
$$
By dividing $g$ by $g(0)$ this is equivalent to $L_m(t)/L_m(0)=g(t)g^\sigma(t)$ with $g(0)=1$. Permitting rational functions does not change existence. Indeed each rational irreducible factor, scaled to constant 1, either stays irreducible over $E$ or splits into two conjugate irreducibles, also scaled to constant 1. In the first case its exponent in a rational function norm is even. For a polynomial target, use half this exponent in $g$ in the first case and put the full exponent on one conjugate in the second case. Normalization determines the constant.

**Theorem.** For any fixed quadratic field only finitely many orders satisfy (4). For every $|\Delta|\le5000$ the complete list is
$$
 \boxed{m=1\ \text{for every such field},\qquad
 m=3\ \text{only for }E=\mathbb Q(\sqrt{481}).} \tag{5}
$$
In particular the two quadratic number fields with radicands $481$ and $193$ from the earlier calculations both fail at every $m\ge4$. This is compatible with (3). Reduction modulo a prime need not preserve the obstruction to (4).

**An inert prime obstruction.** Suppose there is a prime $p>11$ inert in $E$ with
$$
 \frac{m+1}{2}< p <m .
 \tag{6}
$$
Then $m=p+r$, $1\le r\le p-2$. The constant coefficient of $L_r$ is a $p$-unit. By (2) the reduction of $L_m$ is nonzero, since $-66r(r+1)$ is a $p$-unit. In particular the minimum coefficient valuation of $L_m$ is zero. But $v_p(L_m(0))=3$ by the factorial formula in §1. Consequently
$$
 \min_i v_p([t^i]\, L_m(t)/L_m(0))=-3.
$$
The minimum valuation is additive under polynomial multiplication. To see this, rescale each polynomial to integral coefficients with nonzero reduction, then multiply in the residue polynomial ring, which has no zero divisors. At an inert prime the unique valuation of $E$ above $p$ is integral with $v(p)=1$ and is preserved by $\sigma$. Thus the minimum valuation of a norm is even. This contradicts (4).

**Large orders.** Put $q=|\Delta|$. The quadratic character $\chi_\Delta$ is nonprincipal modulo $q$. Choose a fixed unit class $a$ with $\chi_\Delta(a)=-1$. Each prime in that class is inert. Write $\theta(x;q,a)=\sum_{\ell\le x,\ \ell\equiv a\bmod q}\log\ell$ over primes. We use Bennett, Martin, O'Bryant and Rechnitzer, [*Explicit bounds for primes in arithmetic progressions*, Theorem 1.2 and (1.10)–(1.11)](https://personal.math.ubc.ca/~bennett/BeMaObRe-IJM-2018.pdf#page=5). For every fixed $q$ they give
$$
 |\theta(x;q,a)-x/\varphi(q)|<c_0(q)x/\log x
 \qquad (x\ge x_0(q)).
$$
With $X=m-1$, $Y=(m+1)/2$, the main term in the difference is $(X-Y)/\varphi(q)$ and the error is at most $c_0(q)(X+Y)/\log Y$. Hence (6) holds for all sufficiently large $m$ at any fixed $q$.

For $3\le q\le5000$ take $c_0=1/840$, $x_0=8\cdot10^9$. If $m\ge16\,000\,000\,001$ then $Y\ge x_0$, $\log Y>21$ and $(X+Y)/(X-Y)<7/2$. Since $5000\cdot7/2=17500<840\cdot21$, the main term strictly exceeds the error. This single bound covers all fields in (5).

**Finite interval certificate.** Even $m$ are excluded because $\deg L_m=m-1$ is odd. For odd $m$ from 105 up to the analytic bound, [the interval table](norms.txt) uses only 32 steps. Enumerate the 3040 discriminants in range by the fundamental discriminant criterion. These are squarefree integers congruent to 1 modulo 4 other than 1, and four times squarefree integers congruent to 2 or 3 modulo 4. Start at the odd lower bound $u=105$. Take primes in decreasing order from $u-2$, requiring $p>11$ and $p>(u+1)/2$. Each prime covers all remaining discriminants with $\Delta^{(p-1)/2}\equiv-1\bmod p$ by Euler's criterion. When all have been covered, let $p_0$ be the last prime used. Every odd $m$ in
$$
 u\le m\le 2p_0-3
$$
then has a witness (6) for each field. The next lower bound is $2p_0-1$. Trial division checks primality and the last next lower bound is $16\,269\,788\,265$.

**Small orders.** For each odd $m$ from 5 through 103 the [50 certificate rows](odd_factors.txt) give $m$, a prime $p>m+1$, and the ascending coefficients of a monic irreducible factor of $L_m\bmod p$ of odd degree $d>(m-1)/2$. For example at $m=5$, $p=17$ one may use $t^3+5t^2+t+16$. These certificates exclude **all** quadratic fields, with no discriminant bound. Indeed, suppose $g(0)=1$ in the normalized identity. At a prime of $E$ over $p$, the normalized target has minimum coefficient valuation zero because $L_m(0)$ is a unit. The minima for $g$ and $g^\sigma$ are both at most zero by their constant terms. Additivity forces both to be zero. Reduce at this prime. Its residue field has degree 1 or 2 over $\mathbb F_p$, even allowing ramification. An irreducible of odd degree stays irreducible there. It cannot divide either factor of degree at most $(m-1)/2$, a contradiction.

The verifier checks divisibility and irreducibility exactly. A degree $d$ candidate must divide $t^{p^d}-t$ and be coprime to $t^{p^{d/\ell}}-t$ for each prime $\ell\mid d$. The first condition forces distinct irreducible factors of degrees dividing $d$, and the others exclude every proper divisor of $d$.

Finally $L_1=1$. The quadratic $L_3/L_3(0)$ from (1) factors as
$$
 \left(1-t\,\frac{41+\sqrt{481}}{16}\right)
 \left(1-t\,\frac{41-\sqrt{481}}{16}\right).
$$
Since $481=13\cdot37$ is squarefree, this requires exactly the field stated in (5). This completes the proof.

## 5. Reproduction

Run [norms.py](norms.py) from this directory with Python 3.10 or later, standard library only.

```sh
python3 -B norms.py > /tmp/norms.out
diff -u norms.txt /tmp/norms.out
```

The verifier computes every $L_m(t)$ through $m=103$ by the original triangular operator in integer arithmetic. As an independent check of (1), it clears denominators in $C_m$, computes traces of powers and uses Newton's identities to recover every coefficient through $m=32$. The modular tests, irreducibility certificates and interval cover use exact arithmetic. No estimates of real roots or assumptions on the statistics of primes enter the finite checks.
