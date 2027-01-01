# The two first variations and the exact ternary content of the marked polynomial

Yuta Shibahara proposed the Hamming-distance approach and the question about the diagonal. ChatGPT developed this proof and the exact checks. Unrefereed. Use the normalization of [the marked moment paper, §§8–12](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/momenttransfer/Positive_moments.pdf#page=9). The mark on one label is $c=1+t$ throughout this note, so its polynomial is denoted $V_m(c)$.

## The theorem

Put $e_m=\lfloor(m-1)/3\rfloor$ and $U_m(c)=3^{-e_m}V_m(c)$. For **every** $m\ge2$ the polynomial $U_m$ is integral and its reduction $\bar U_m$ modulo 3 is nonzero. In particular the minimum 3-adic valuation of the coefficients of $V_m$ is exactly $e_m$.

The following three initial values and one recursion give the entire reduction.

$$
 \bar U_2=-(c+1)(c-1)^3,\qquad
 \bar U_3=-(c+1)^2(c-1)^3,\qquad
 \bar U_4=(c+1)^3(c-1)^3(c^2-c-1).
$$

$$
 \boxed{\bar U_{m+3}(c)=M_{m\bmod9}(c)\bar U_m(c) \qquad(m\ge2).} \tag{1}
$$

| $r$ | $M_r$ in $\mathbb F_3[c]$ |
|---|---|
| 0 | $-c(c-1)(c^4+c^3+c^2+c+1)$ |
| 1 | $(c-1)^2(c^4-c^3+c^2-c+1)$ |
| 2 | $(c-1)^6$ |
| 3 | $(c+1)(c^5-c^4-c-1)$ |
| 4 | $-c^3$ |
| 5 | $-c^2(c+1)^2$ |
| 6 | $c^4+c^2+c+1$ |
| 7 | $-(c+1)^2(c^4+c^3+c^2+c+1)$ |
| 8 | $-(c^3+c^2+c-1)(c^3-c^2-c-1)$ |

For $m=s+3q$ with $s\in\{2,3,4\}$ and $q\ge0$ this gives the exact multiplicity

$$
 h_m=\operatorname{ord}_{c=1}\bar U_m
 =3+\sum_{j=0}^{q-1}w_{(s+3j)\bmod9},
 \qquad (w_0,\ldots,w_8)=(1,2,6,0,0,0,0,0,0).
$$

Equivalently exactly $h_m$ roots in the algebraic closure of $\mathbb Q_3$, counted with multiplicity, have $\nu_3(c-1)>0$. Indeed, write the shifted polynomial as a scalar times linear factors in a splitting field. Normalize each factor to have maximum coefficient absolute value one. By multiplication of nonzero polynomials over the residue field the product is still primitive. Only factors with root of positive valuation contribute a zero at 0 to its reduction. This argument counts roots at 0 as well. Thus the theorem allows an exact double root at $c=1$. In particular testing squarefreeness at 1 after removing all common factors of 3 still fails at every depth.

## 1. The two parameters of the marked tangent

Set $a_m=L_m/4^{m-1}$ and let $g_m(c,b)$ be the first variation at a single unit frequency, with new frequency $c$ and exponent $4(c-1)+2b$ on the factor $v$ of the shift calculation. The normalization removes $4^{m-1}$ from the original grid. Equivalently, in the notation of the [tower](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/kernel/tower/README.md), insert

$$
 u=s^{-2}y+\eta s^{-2+2b} y^c,\qquad \eta^2=0,
$$

and take the coefficient of $\eta y^{m+t}$ at $s=1$. All frequency and exponent operations extend polynomially. The earlier [frequency variation](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/kernel/frequency/README.md) has $b=0$. For the actual marked polynomial the exponent $4(c-1)+2b$ is zero. Consequently, by the marked paper,

$$
 \boxed{(-1)^{m+1}c(c+m)V_m(c)=c\,a_m+g_m(c,-2t).} \tag{2}
$$

For example $g_2(5,0)=-65790$ while $g_2(5,-8)=8130$. The two variations come from the same expression with different exponents. A nonvanishing statement about a variation at one exponent needs a justification before being applied at the other.

Write $T=y\partial_y$, with $T y^c=c y^c$, and use primes for $T$. Choose $X=y+O(y^2)$ and $Y=y^c(1+O(y))$ as the unique series solving

$$
 (T-1)X=X'X''-2XX''',\quad
 (T-c)Y=(b-2)YX'''-2XY'''-(b-1)X'Y''+X''Y'.
$$

The coefficient of $y^n$ or $y^{n+t}$ is obtained at step $n\ge2$ with denominator $n-1$. Substitute $s^{-2}X+\eta s^{-2+2b}Y$ in the tower and write the value of $G_m$ as $s^2 q_m+\eta s^{2+2b}v_m$. These polynomials are homogeneous in the inputs, so $q_m$ starts in degree $m$, with coefficient $a_m$, and $v_m$ starts in degree $m+t$, with coefficient $g_m(c,b)$.

For clarity, the tower bracket on two $s$-homogeneous inputs of exponents $i,j$ has coefficient $((j-2)f'g-(i-2)fg')/2$. The substitution above makes the bracket of $A=\sigma_3$ with the input in the ordinary Lie algebra equal to $(T-1-t\eta\partial_\eta)u$. Inside the Ihara bracket the resulting directional derivative on $G_m$ is $T-m-t\eta\partial_\eta$ by homogeneity. The other terms are $-s^2T^2 J(G_m,u)+J(G_m,A)$, where $J$ is that ordinary bracket on symbols. Expanding gives $q_1=X''''$, $v_1=Y''''$, and

$$
 q_{m+1}=(P_0-m)q_m,\quad
 v_{m+1}=(P_{b/2}-t-m)v_m+
 ((2-b)YT^3+(4-2b)Y'T^2+Y''T)q_m ,
$$

$$
 P_{b/2}=T+2XT^3+(4+b)X'T^2+(1+2b)X''T .
$$

These recurrences justify the integer interpolation algorithm used in the certificate.

## 2. Integral triangular operator

Now specialize $b=-2t$. Work in $x=X$, so $T=W\partial_x$, $W=X'$, and $D=x\partial_x$. Write $J=X''=TW$. The equation $x=W(1-J)+2xTJ$ determines $W=x+O(x^2)$ integrally by degree. By expansion,

$$
 P_\alpha=D+2\partial_x W^3\partial_x(D+\alpha).
$$

Although $Y$ may have denominators, $\omega=Y'/Y$ lies in $\mathbb Z[t][[x]]$. Indeed

$$
 \omega=c+(b-2)TJ-2x(T^2\omega+3\omega T\omega+\omega^3)
          -(b-1)W(T\omega+\omega^2)+J\omega .
$$

Every term after $c$ on the right raises degree. Put $h=Y/x$ and $w_m=h^{-1}v_m$. The pair $F_m=(q_m,w_m)^t$ starts in degree $m$ with leading column $(a_m,g_m(c,b))^t$. It satisfies

$$
 F_{m+1}=(\mathcal P-m)F_m,\qquad
 \mathcal P=
 \begin{pmatrix}
 P_0&0\\
 x((2-b)T^3+(4-2b)\omega T^2+(T\omega+\omega^2)T)&h^{-1}(P_{-t}-t)h
 \end{pmatrix}.
$$

Conjugation by $h$ replaces $T$ by $T+\omega-W/x$, so this operator is integral, with scalar diagonal $n$ at degree $n$. Also $w_1=x(T+\omega)^4 1$ is integral.

## 3. A finite check in characteristic three

We prove

$$
 \boxed{\mathcal P^3-\mathcal P=0\pmod3.} \tag{3}
$$

Take $x=z(1+z)^3$ in characteristic three. Direct substitution gives $W=z(1+z)^2$, $J=z$, $D=z\partial_z$, and $T=(1+z)^{-1}D$. Define

$$
 B=1-(t^2-t)z^3+(t^2-t+1)(z^2-z).
$$

To reproduce the logarithmic derivative $\omega$ modulo three one may use $Y_0=x^c B$. Indeed $B$ solves

$$
 (1+z)\left(DB+z(t-1)(D+2t+1)DB\right)
 + z\left((t-1)(D+t)B+B\right)=0 .
$$

This is the displayed equation for $Y$ after removing $x^c$ and multiplying by $1+z$. Hence $TY_0/Y_0$ solves the integral recurrence for $\omega$ and is its unique reduction. No reduction of the possibly nonintegral $Y$ is taken here.

Conjugate the reduced operator by $\operatorname{diag}(1,B)$ on the left and its inverse on the right. The two diagonal entries become

$$
 P=D-zD^2(D-1),\qquad R=D-zD(D+t)(D+t-1).
$$

Indeed $W^3/x^2=z$ and $D(W^3)=0$ in this characteristic. The off-diagonal entry is

$$
 H=x\left((2-t)BT^3+(4-2t)(T_c B)T^2+(T_c^2 B)T\right),
 \qquad T_c=(1+z)^{-1}(D+c).
$$

All entries are linear over $\mathbb F_3[t][[z^3]]$. Thus (3) requires only the six columns on $1,z,z^2$ in the two components. The supplied [certificate](weighted3.py) verifies $P^3=P$, $R^3=R$, $HP^2+RHP+R^2H=H$ as polynomial identities. It multiplies the whole block by $d^3$ with $d=1+z^3$ to clear denominators, and tests $\tilde{\mathcal P}^3=d^6\tilde{\mathcal P}$ for the cleared matrix. This multiplier commutes with differentiation.

## 4. Three-step reduction and the nine cases

Set

$$
 A_m=\frac{(\mathcal P-m)(\mathcal P-m-1)(\mathcal P-m-2)}3.
$$

This is integral on every coefficient by (3). On columns starting at $x^m$ it raises the minimum degree to $m+3$, by the three successive scalar diagonal factors.

Thus by induction $F_m/3^{e_m}$ is integral. Its leading coefficient gives the same divisibility for $a_m$ and $g_m(c,-2t)$, hence for $V_m(c)$ by (2) and monic division.

A three-step operator by itself can use higher input coefficients at its first output degree. To avoid this, group **nine** steps. All the operators below commute because they are polynomials in $\mathcal P$ over the rationals and preserve integral columns. Modulo 3,

$$
 A_{m+3}=A_m+1,\qquad
 A_{m+1}-A_m=-(\mathcal P-m-1)(\mathcal P-m-2).
$$

The first identity follows by expanding the cubic and dividing its difference by 3. The second is exact. Hence

$$
 B_m=A_{m+6}A_{m+3}A_m\equiv A_m^3-A_m\pmod3 .
$$

The second displayed difference is a polynomial over $\mathbb F_3$ in $\mathcal P$, so its cube equals itself modulo 3 by (3). Consequently $B_{m+1}=B_m$ modulo 3. Denote this common reduction by $B_*$. For any $n\ge1$ it maps columns of order at least $n$ into columns of order at least $n+9$, by taking the representative $B_n$. In particular the coefficient of degree $m+9$ after $B_*$ depends only on the coefficient at degree $m$ of a column starting there.

Multiplication by $x^9$ commutes with $\mathcal P$ modulo 9, since $T(x^9)=9(W/x)x^9$ and the operator uses only integral coefficients and $T$. It therefore commutes with every $A_m$ modulo 3 and with $B_*$. The induced two-by-two matrix from degree $m$ to degree $m+9$ is lower triangular and depends only on $m\bmod9$.

For $2\le m\le10$ the first component $a_m/3^{e_m}$ vanishes modulo 3 by direct computation. This persists for all $m\ge2$ by the lower triangular recurrence and $e_{m+9}=e_m+3$. Thus the second component of the normalized leading column is multiplied by a scalar depending only on $m\bmod 9$. In (2), $c(c+m)$ is unchanged modulo 3 by $m\mapsto m+9$ and is a nonzero polynomial. We deduce

$$
 \bar U_{m+9}=N_{m\bmod9}\bar U_m
$$

for some multipliers $N_r\in\mathbb F_3[c]$, absorbing the change of sign. The initial polynomials $\bar U_m$ for $2\le m\le10$ are all nonzero, so these nine multipliers are uniquely determined by the polynomial data through $m=19$.

For these finite data [weighted3.py](weighted3.py) verifies the initial factors and (1) through 19 by computing the two-parameter tower, with the coefficient of index $n$ scaled by $(n-1)!$. It uses $2m+1$ integer evaluations to recover $V_m$, whose degree is $2m$ by the marked moment paper. Thus $N_r=M_r M_{r+3} M_{r+6}$ with subscripts modulo 9. Conversely the infinite sequence defined by (1) satisfies this same nine-step recurrence and has the same initial block. This proves (1) at every depth. The displayed factors are all nonzero, so the content and multiplicity assertions follow.

Run Python 3.10+ without optimization in this folder.

~~~sh
python3 -B weighted3.py | diff -u weighted3.txt -
~~~

The checks of the six columns concern exact polynomial identities in characteristic three. The computations at depths through 19 determine the recurrence and its initial conditions. They do not assume nonvanishing of the original integer at larger depths.
