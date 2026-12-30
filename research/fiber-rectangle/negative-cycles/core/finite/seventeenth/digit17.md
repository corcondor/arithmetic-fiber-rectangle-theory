# Recovering the vanished 11-adic sections at heights three and four

Original idea by Yuta Shibahara (corcondor). Joint work of Yuta Shibahara and AI. 31 December 2026. Unrefereed.

Fix the original bracket and its **undeformed** integer evaluation $L_m=L_m(1)$, $p=11$. A zero here is an ordinary positive integer $m$ with $L_m=0$.

**Theorem.** The following bounds have no cutoff on $m$.

| Condition | Number of integer zeros, at most |
|---|---:|
| $p\nmid m(m+1)$ | 1 |
| $\nu_p(m+1)=1$ | 1 |
| $2\le\nu_p(m+1)\le4$ | 0 |
| $\nu_p(m)=1$ | 8 |
| $\nu_p(m)=2$ | 116 |
| $\nu_p(m)=3$ | 1168 |
| $\nu_p(m)=4$ | 11982 |

The first four rows follow from [Part XVI](../sixteenth/structural.md) and [the minus-side table](../twelfth/minus.md). The combined upper bounds for $\nu_p(m(m+1))\le2,3,4$ are respectively **126, 1294, 13276**. At heights 3 and 4 there are respectively 63 and 444 digit sections identically zero modulo $p$. The present proof handles all of them by going to the second or third digit. It does not assert that any integer zeros exist or that three digits suffice at all heights.

## 1. What must be lifted

Write $D=x\partial_x$, $K=W^3/x^2$, $f(i)=2i^2(i+1)$ and use the fixed integral series
$$
 W=x+W^2 W'-2xW(WW')',\qquad
 C+2(W^3 C')'=(W\partial_x)^3W,\qquad H=K-2K D(D+1)H .
$$
Write $C[n]=[x^n]C$ and similarly for $H$. Take $h=\nu_p(m)\in\{2,3,4\}$ and
$$
 d=p^{2h},\quad P=pd,\quad m=r+Pq,\quad r=bp^h+cd,
 \quad 1\le b<p^h,\ p\nmid b,\quad 0\le c<p .
$$
Use $w=2b^2$ as an integer and $n_i=bp^h+id$. Define transformed arrays for $0\le i\le65$ by selecting the first applicable case.

1. If some $C[n_i]$ is nonzero modulo $p$, set $u=0$ and $g_i=C[n_i]\bmod p$.
2. Otherwise form
$$
 B_i=C[n_i]+pw\!\sum_{a\ge1,\ p\nmid a}\!H[ad/p]\,C[n_i-ad/p]/a\pmod{p^2},
 \tag{1}
$$
using zero for negative indices. If some $B_i$ is nonzero modulo $p^2$, set $u=1$ and $g_i=B_i/p\bmod p$.
3. In all remaining cases the verifier checks $C[n_i]\equiv0\bmod p^2$ and $C[n_i-ad/p]\equiv0\bmod p$ for every $i$ and $a\ge0$. Here $h\ge3$. Put $u=2$ and, modulo $p$,
$$
 g_i=\frac{C[n_i]}{p^2}
 +w\!\sum_{a\ge1,\ p\nmid a}\!\left(
 \frac{H[ad/p]}{a}\frac{C[n_i-ad/p]}{p}
 +\frac{H[ad/p^2]}{a}C[n_i-ad/p^2]\right).
 \tag{2}
$$
The array is chosen for a whole $b$, before choosing $c$. Selection by the first 66 terms suffices. There is no requirement that nonvanishing of a series can always be detected that early.

**The transfer.** Use [Part XVI, Section 2](../sixteenth/structural.md) with $H_j=H[jd]\bmod p$ and with $g_i$ replacing its $C_i$. Explicitly, work modulo $(p,Z^6)$ and take
$$
 V_0=1,\quad V_j=\frac{w}{j+Z}\sum_{v<j}H_{j-v}V_v\ (p\nmid j),
 \quad V_j=0\ (p\mid j,\ j>0).
$$
$$
 A_l=w\sum_{v<lp}H_{lp-v}V_v,\qquad
 R=\sum_{l=1}^6(Z/R)^{l-1}A_l,
 \quad
 D_l=\sum_{v=0}^{c+lp}g_{c+lp-v}V_v,\quad
 F_*=\sum_{l=0}^5(Z/R)^l D_l .
$$
Here $R(0)=w(H_p-H_1)\ne0$ by [the layer certificate](../eleventh/all11.md). If the first nonzero coefficient of $F_*$ occurs at degree $j$ with $j+u\le5$, there are at most $j$ zeros on the entire progression. All progressions satisfy this test.

**Proof.** In the ratio interpolation of [Part XII, Section 2](../twelfth/minus.md) and [its plus-side version](../sixteenth/structural.md), the actual interpolating function is
$$
 F(q)=\sum_{l\ge0}\frac{p^l q_{\underline l}D_l^{\rm exact}(q)}
 {\prod_{i=0}^{l-1}R^{\rm exact}(q-i,q)}
 =\frac{L_m}{4^{m-1}(m-1)!(m+1)z_{qP}}
 \qquad (q\in\mathbb Z_{\ge0}).
$$
Here $z_j$ are the reversed coefficients. Each tail $D_l^{\rm exact}$ starts at $(q-l)P$, may jump across but cannot visit a new multiple of $P$, and uses the final weight $\beta_{r+lP-v}$ at partial distance $v$. Here $\beta_n=[x^n](W\partial_x)^3W/(n+1)$. The preceding references prove that the denominator is nonzero, that the factors are integral series in $Z=pq$, and that the denominator factors reduce to the unit $R$ in this variable. We need only lift the tails for $l\le5$.

At an ordinary interior vertex let $a'=(q-l)P+v$, $i'=m-a'=r+lP-v$. Relative to the base weight $-2i'(i'+1)$ the exact increment is
$$
 \frac{f(i')}{a'}+2i'(i'+1)=\frac{2m i'(i'+1)}{a'}.
$$
Modulo $p^h$ this equals $wd/a'$ whenever $P\nmid v$: after subtracting $2m^2/a'$ the terms are multiples of $p^h$ since $v_p(a')\le2h$, and $m^2\equiv b^2d\bmod p^{3h}$. These divisibilities also hold coefficientwise with $Z$ indeterminate. At a forbidden vertex $P\mid v$ the true weight is zero and the base weight is already zero modulo $p^h$.

Expand by the vertices where increments are chosen. Up to the precision required they all have distance divisible by $d/p^u$. Between two such vertices the uncorrected path sum at length $n$ is $H[n]$, since the final index at that segment is zero modulo $p^h$ and the base weight depends polynomially on the index. The uncorrected terminal path sum at length $n$ is $C[n]/(n+1)$ by the identity $C^*=\beta-2KD(D+1)C^*$, $(D+1)C^*=C$. These lengths are multiples of $p^h$, so $C[n]$ suffices. Initial uncorrected segments obey the same rule.

Call an increment full if $d\mid v$. After the last full increment, or from the start if none was chosen, the remaining length is $n_i$ for some $0\le i\le65$. Every full increment has leading factor $w/(j+Z)$ for $v=jd$ with $p\nmid j$. For $u=0$ only these matter. For $u=1$ the terminal contribution without further increments is divisible by $p$. One increment at $ad/p$ with $p\nmid a$ after the last full one costs $pw/a\bmod p^2$. This gives (1). For $u=2$ the empty terminal correction is divisible by $p^2$. A single increment at $ad/p$ has terminal factor divisible by $p$, so again only $pw/a$ is needed. Two such increments after the last full one have terminal factor divisible by $p$ as well and disappear. A single increment at $ad/p^2$ costs $p^2w/a$ modulo $p^3$, proving (2). An increment of positive valuation **before** the last full increment is always negligible, since the terminal part is already divisible by $p^u$. This proves $D_l^{\rm exact}/p^u\equiv D_l\bmod p$ in $Z$ for $l\le5$.

After division by $p^u$ of just those six summands, $p^l q_{\underline l}$ reduces to $Z^l$. Therefore the coefficient of $q^j$ of the exact function has valuation $u+j$ and all higher coefficients have strictly larger valuation, since the summands $l\ge6$ are divisible by $p^6$ as series in $q$. The bound by $j$ follows by division by integral linear factors. No division of the untruncated series in $Z$ by $p^u$ is needed.

**Further elimination.** For $u=0$ and $j\ge2$, the coefficient of $q$ is divisible by $p^2$, so $F(0)\not\equiv0\bmod p^2$ rules out every zero. To compute $F(0)$, form $B_i$ by (1) and use the same $V_j$ recurrence at $Z=0$ for $j\le10$ with $H[jd]$ and $w$ now modulo $p^2$. Then
$$
 F(0)\equiv\sum_{j=0}^{c}V_j B_{c-j}\pmod{p^2}.
$$
Indeed a single increment of cost $p$ between two consecutive full increments, or from the start to the first full one, would change the intervening step sum by
$$
 pw\sum_{1\le a<jp,\ p\nmid a} H[ad/p]H[(jp-a)d/p]/a,
$$
zero modulo $p^2$ by pairing $a$ with $jp-a$. Only the terminal correction remains.

## 2. Certifying two algebraic equations at higher precision

For $J=C,H$ let $Y_J(X)=\sum_{n\ge0}J[11n]X^n$. The following are polynomial identities of **entire series**, not fits on the selected sections. The polynomials are stored as small arrays in [twolift.py](twolift.py) and [third17.py](third17.py). Array indices start at zero and give the exponents of $X,y$ respectively.

| Series | Modulus | Polynomial | Bidegree bound |
|---|---:|---|---|
| $Y_C$ |121| polynomial2() |$(9,12)$|
| $Y_C$ |1331| polynomial3() |$(15,12)$|
| $Y_H$ |121| step_poly()[0] |$(12,12)$|

For each base polynomial $P$ we use its integer lift with coefficients $0,\ldots,10$. The first two polynomials have the forms $D_1 P+11R_1$ and $D_2(D_1P+11R_1)+121R_2$, with $D_i=D_i(X)$ units at zero. The second identity implies the first. For $Y_H$ the form is $XD_3P+11R_3$, $D_3(0)\ne0$.

### Input certificates over the residue field

For $C$ use [the certificate of Part VII](../seventh/eleven.md), for $H$ use $P$ in [Part XI](../eleventh/all11.md) at $t=0$ and [the new certificate](step17.cert) for its components. The latter uses the same format as Part VII. In either case with $X=x^{11}$ the formal solution at the residue field is
$$
 W_0=R(x,X,y)/Q(X,y),\qquad J_0=S(x,X,y)/Q(X,y),\qquad P(X,y)=0,\quad y(0)=0 .
$$
Here $R=\sum_{i=0}^{10}x^iR_i(X,y)$ and similarly for $S$. The certificate calls $S_i$ the rows H0 through H10, and $S_0=yQ$. The verifier checks this identity, the initial conditions and divisibility by $P(x^{11},y)$ of the differential equations with denominators cleared. For $H$ the second equation after clearing is
$$
 x^2 Q^3 S-R^3\big(Q-2x(S+x S')'\big)=0.
$$
The old and new base polynomials are each primitive over $\mathbb F_{11}[X]$ as polynomials in $y$. The specialization at $X=6$ remains of degree 12 and is irreducible, by the Frobenius tests at exponents $11^{12}$ and $11^4,11^6$. Thus the base polynomials are irreducible. This will allow repeated reduction of a numerator through successive precisions. The respective bidegrees of $P$ are $(5,12)$ and $(7,12)$, and those of $Q,R_i,S_i$ are bounded by $(4,11)$ and $(6,11)$.

### The first two corrections to the solution

Let $y=\widehat y(X)$ now be the root over $\mathbb Z_{11}$ of the **base** polynomial $P$, still with zero constant term. It exists uniquely since $P_y(0,0)$ is a unit. Evaluate the integer lifts of the displayed quotients there. We work in the ring of Laurent series in $X$ modulo $11^j$ for $j\le3$, with $x^{11}=X$. A denominator nonzero on the residue field branch is invertible in this ring, by first inverting modulo 11 and then using the finite geometric series. On the basis $1,x,\ldots,x^{10}$, differentiation on a component is
$$
 \frac d{dx}(x^i a(X,y))=i x^{i-1}a+
 11 x^{i+10}\left(\partial_X-\frac{P_X}{P_y}\partial_y\right)a .
$$
We call use of the second term a chain differentiation. This identity continues to hold modulo the stated precision for a Laurent series quotient.

Let $E$ consist of the equations for $W,J$ moved to the left, multiplying the $H$ equation by $x^2$, and multiplying the $W$ row by $Q^2$ and the $J$ row by $Q^3$. These row factors are fixed. Let $A$ be the $22\times22$ matrix of the linearization at $(W_0,J_0)$ using **no** chain differentiations, and let $F=E(W_0,J_0)$ with the full differentiation. Then $F$ is divisible by 11. The matrix $A$ is invertible modulo 11 over the Laurent series field. Indeed the linearized equations are triangular in the two unknown series. The first has leading operator the identity plus terms raising the $x$-order by at least one, as every derivative is accompanied by sufficient factors of $W_0$ or $x$. So is the second diagonal operator after removing its scalar factors and, for $H$, $x^2$. This proves injectivity even on Laurent series.

Write $L_1$ for the part of the first derivative of $E$ involving one chain differentiation, including its factor 11, and $Q_2$ for the quadratic term of its expansion about the base quotients involving no chain differentiation. Then
$$
 U_1=-A^{-1}F,\qquad U_2=-A^{-1}\big(L_1 U_1+Q_2(U_1)\big).
$$
The true pair is the base pair plus $U_1$ modulo 121, and plus $U_1+U_2$ modulo 1331. Indeed $U_i$ is divisible by $11^i$. Terms with more chain differentiations or more powers of the correction than retained have valuation at least three. Substitution proves the claim by invertibility of $A$ at each digit. The correction to $Y_J$ is the component with exponent $x^0$ in the second series, since $S_0=yQ$.

Here are explicit bounds for clearing denominators; all bidegrees below count $X,y$ after $x^{11}=X$. For $C$:

* The rows of $A$ have bidegrees at most $(10,22)$ and $(15,33)$ respectively, since the linear coefficients have at most two or three factors from the input quotients with denominators cleared. At most $2$ or $3$ additional $X$ powers arise from reducing the $x$ exponents, including that of the input basis column. Thus $\det A$ and its minors have bidegrees bounded by $(275,605)$.
* In $F$ discard terms with three chain differentiations. A common denominator is $B=Q^3P_y^3$. For a product with $k$ input factors the common numerator before row multiplication and denominator cancellation has at most $k+2$ factors of the sizes of $R_i,S_i,Q$ and three of the sizes of $P$ or its derivatives. Indeed each quotient derivative increases its denominator exponent by at most one, and two chain differentiations require at most $P_y^3$ by the quotient rule. The cleared row with $k\le4$ thus has bidegree at most $(45,99)$, allowing six extra $X$ powers for $x$ exponents (at most $4\cdot10+2\cdot10+2$). Therefore $U_1$ has common denominator $D_*=B\det A$ of bidegree at most $(302,671)$ and numerators of bidegree at most $(320,704)$.
* For $L_1U_1+Q_2(U_1)$ use the common denominator $D_*^2 Q P_y$. One derivative of the quotient $U_1$ uses at most two factors of size $(320,704)$ and one factor of size $(5,11)$. The other factors after row multiplication and clearing use at most four of size $(4,11)$, including a possible derivative on a base quotient. The same bound covers the quadratic term. Allowing six for the extra $X$ powers gives $(667,1463)$. After the adjugate multiplication, a common bound for numerator and denominator of $U_2$ is $(942,2068)$.

Taylor expand the candidate polynomial $P_3$ from polynomial3() at $y$, through
$$
 P_3+(P_3)_y(U_1+U_2)_0+\tfrac12(P_3)_{yy}(U_1)_0^2,
$$
where subscript 0 selects the component described above. The common denominator $D_*^2 QP_y\det A$ gives a numerator of bidegree at most $(960,2080)$. For $H$ only $U_1$ is needed. Replacing 4 by 6 and 5 by 7 in the degree counts gives row bounds $(14,22),(21,33)$, determinant bound $(385,605)$ and cleared $F$ bound $(63,99)$. The numerator for the candidate after substituting the first correction has bidegree at most $(460,716)$.

### A finite check proving the entire identities

If a polynomial of bidegree $(a,b)$ over $\mathbb F_{11}$ is not a multiple of $P$, its resultant in $y$ with $P$ is nonzero and has $X$-degree at most $12a+(\deg_X P)b$. By the Sylvester adjugate this resultant is in the ideal generated by the two polynomials. Hence the order after substituting the root of $P$ cannot exceed this bound. For the two numerators above the bounds are $21920$ and $10532$, respectively.

The verifier uses the original integer series to check the identities through $X^{23500}$ modulo their full claimed moduli. The cleared numerators also vanish through this degree since the multiplying denominators have no negative powers on the branch. Thus modulo 11 each numerator is a multiple of $P$. Subtract the integer lift of this polynomial multiple of $P$ and divide the resulting coefficients by 11. This preserves the bidegree bound and decreases the precision by one. Repeat to exhaust the digits. Inverting the denominators in the Laurent ring proves the claimed identities to all orders.

## 3. Exact coefficient access and reproduction

For a polynomial $P_*$ with unit derivative in $y$ at the origin and zero constant term, put $B=P_*(uy,y)/y$. Its root series is the diagonal of $y(P_*)_y(uy,y)/B$ by [the diagonal identity](../seventh/eleven.md), also valid over the residue rings here by factoring out $y-Y(X)$. This applies directly to both lifted $C$ equations. For $H$ at the second digit use the base root $y=\widehat y(X)$ and
$$
 Y_H(X)\equiv \widehat y(X)-\frac{11}{X}\frac{R_3(X,\widehat y)}{D_3(X)P_y(X,\widehat y)}\pmod{121}.
$$
The fraction multiplying $11/X$ is read modulo 11 from the diagonal of $y R_3(uy,y)/(D_3(uy)P(uy,y))$. Indeed $P(X,y)=(y-\widehat y(X))V(X,y)$ with $V$ a unit, and the geometric series expansion of $y/(y-\widehat y)$ evaluates $R_3/(D_3 V)$ on the branch under the diagonal. The shift by one coefficient is implemented by first selecting digit 1, then the remaining zero digits.

For digit extraction, $\Lambda_a$ keeps monomials whose two exponents equal $a$ modulo 11 and removes that digit from each. Set $E=B^{10}$ and $J=(B^{11}-B(u^{11},y^{11}))/11$. On a representation $A_1/B+11A_2/B^2+121A_3/B^3$, the new numerators are
$$
 \Lambda_a(E A_1),\qquad
 \Lambda_a(E^2A_2-JEA_1),\qquad
 \Lambda_a(E^3A_3-2JE^2A_2+J^2EA_1)
$$
modulo 1331, 121, 11 respectively. This follows by expanding the reciprocal of $B^{11}$ around $B(u^{11},y^{11})$. For the second digit omit the last numerator and lower the precision by one throughout. For matrices, represent $u^i y^{i+j}$ by $(i,j)$. If $\deg_X P_*=d_0$ and $\deg_y P_*=12$, the numerators at level $k$ fit in $0\le i\le k d_0$, $-k\le j\le 11k+2$. The initial numerator fits for $k=1$. In each update from level $v$ to $k$, the multiplier has bounds $(11k-v)d_0$ in $i$ and $[-(11k-v),11(11k-v)]$ in $j$, so the stated ranges are preserved after extraction.

The [driver](digit17.py) compiles [direct17.cpp](direct17.cpp) and verifies the input identities, the initial 23501 coefficients, the digit access on small examples, and the bounds. The direct calculation sets $A=W/x$, $Q=A^2$, $J=(D+2)Q/2$, $F=-(2D+1)J$. It solves $A=1+xAF$ and the triangular equations for $C/x,H/x$, with $K=xA^3$. At a split of $[l,r)$ with midpoint $m$, only product terms whose greater input index is in $[l,m)$ and whose sum is in $[m,r)$ need propagation. The zero-index terms are added separately. When $l=1$ both positive indices are in the first half. Otherwise $l>r-l$ and the two possible orders are disjoint. Each 64-bit slot in the packed products is bounded by $2\cdot262144\cdot1330^2<2^{40}$. The same bound covers accumulated products at any one degree. Products by the differential weights in the solver use 64-bit integers after reduction.

Run from this directory with Python 3.10+, NumPy, a C++17 compiler and GMP with C++ headers. The driver uses the previous notes in the same checkout.

~~~sh
python3 -B digit17.py > /tmp/digit17.out
diff -u digit17.txt /tmp/digit17.out
~~~

[twolift.py](twolift.py) constructs the second digit, applies (1) and imports the transfer from [structural.py](../sixteenth/structural.py). [third17.py](third17.py) implements (2) for the remaining rows. Products of matrices and vectors there are exact integer calculations. At the third digit the largest dot product terms before reduction have bounds $224\cdot1330^2+11\cdot775\cdot120^2+121\cdot1702\cdot10^2<2^{30}$. The dense products for forming powers of the denominator have at most $16\cdot13$ summands of size $1330^2$. The large bivariate products use 64-bit Kronecker slots with a checked carry bound. The remaining small-convolution bounds use at most $66\cdot121$ summands of size $10^2$ for the reduced suffix terms.

The [output](digit17.txt) gives the following final counts by upper bound per progression, after the constant test.

| $h$ | $j=0$ | 1 | 2 | 3 | 4 | total upper bound |
|---:|---:|---:|---:|---:|---:|---:|
|2|1095|114|1|0|0|116|
|3|12157|1141|10|1|1|1168|
|4|134545|11760|93|12|0|11982|

The third digit was necessary at $h=3,b=1178$ and $h=4,b=10478,14449,14570$. All eleven $c$ at the first of these are excluded. At $h=4$ the three rows leave only $c=4$ at $b=10478,14570$, at most one zero each. These bounds use no cutoff in $q$.
