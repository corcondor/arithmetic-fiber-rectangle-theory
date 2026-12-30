# Depth three as the second variation of the elliptic invariant

Original idea by Yuta Shibahara (corcondor). Joint research with AI. 31 December 2026. Unrefereed.

Yuta Shibahara noticed the value $L_3=1728$ and proposed investigating its relation to the elliptic $j$-invariant and complex multiplication. The derivation and verification under a fixed normalization are joint work by Yuta Shibahara and AI.

We use the original repeated word $G_3=\operatorname{ad}_{\sigma_3}^{2}\sigma_5$ in the [interval convention](../fourth/intervals.md). The calculation starts with the polynomial before extracting its coefficient. No value for $L_3$ will be assumed. We use the classical invariant $j$, with $j(i)=1728$.

## 1. Two adjacent elliptic curves

Write $Q_{ab}=(v_a-v_b)^2$. Start with $\Phi_1(v_0,v_1)=Q_{01}^2$. Use the original [cyclic deletion](../ninth/grid.md) on ordered lists, with indices taken cyclically,

$$
 \Phi_r(v)=\sum_{i=0}^r(Q_{i-1,i}-Q_{i,i+1})\,
        \Phi_{r-1}(v\setminus v_i).
$$

For $v=(A_0,A_1,A_2,A_3)$ given by $A_i+xA_i(4-A_i)=i,\ A_i(0)=i$, we have $F_3(x)=\Phi_3(v)$ and $L_3=[x^2]F_3(x)$. The functions $\Phi_2,\Phi_3$ are translation invariant of degrees six and eight. Let $E_L,E_R$ be the smooth completions of

$$
 Y^2=\prod_{i\in I}(X-v_i),\qquad I=(0,1,2),\ (1,2,3)
$$

respectively, with the point at infinity. Use $J_L,J_R$ for their invariants and $J_*$ for the common invariant at equal gaps. These triples occur as terms of the deletion. The base variable $x$ changes their coefficients. The elliptic variable is $X$.

For a consecutive triple with gaps $a,b$ put $V=ab(a+b),\ D=a^2+ab+b^2,\ d=(b-a)/(b+a)$. Directly, as shown in [the marked triple calculation](marks.md),

$$
 \phi(a,b):=\Phi_2(0,a,a+b)=V(a-b)(2a+b)(a+2b),
 \qquad c_6=-32\phi/V.
$$

Use $c_4=16D$, $\Delta=16V^2$ in the [standard invariant formulas](https://johncremona.github.io/book/fulltext/chapter3.pdf#page=1). This gives the identity on **all** triples of distinct points

$$
 J-J_*=\left(\frac{8\phi}{V^2}\right)^2,\qquad
 J=64\frac{(3+d^2)^3}{(1-d^2)^2},\qquad
 J_*=64\cdot3^3.
 \tag{1}
$$

Here $d$ is used when $a+b\ne0$, as holds for distinct points. Equal gaps give the elliptic curve $Y^2=X^3-X$ after centering and scaling over $\mathbb C$. Its map $(X,Y)\mapsto(-X,iY)$ exhibits square-lattice complex multiplication. A triple with $d$ and one with $-d$ have the same $J$ and opposite signed $\phi/V^2$.

## 2. An identity with an explicit obstruction

Let $f(z)=z+\alpha z^2+\beta z^3+O(z^4)$, let $g=f^{-1}$, and let $v_i=f(ih)/h$ for $i=0,1,2,3$. These formulas also make sense for formal series in characteristic zero. Write $\ell_3=[h^2]\Phi_3(v)$ and $\ell_2=[h]\Phi_2(v_0,v_1,v_2)$. For either adjacent triple write $J(h)$ for its invariant.

**Theorem.**

$$
 \boxed{\ell_3-\tfrac13[h^2]J(h)
     =\ell_3-\tfrac43\ell_2^2
     =-576[z^3]g(z).}
 \tag{2}
$$

In particular the second-order identity is equivalent to the absence of the cubic term of the inverse. Square CM at $h=0$ holds for every $f$ in this theorem. It does not by itself imply (2) with zero right side.

**Proof.** Divide the three gaps by the middle gap $B$. The resulting gaps can be written

$$
 a=1+e-w,\quad 1,\quad c=1+e+w.
$$

Let $U(a,c)=\Phi_3(0,a,a+1,a+1+c)$, $T=a+1+c$. The deletion formula reads

$$
 U=(T^2-a^2)\phi(1,c)+(a^2-1)\phi(a+1,c)
  +(1-c^2)\phi(a,1+c)+(c^2-T^2)\phi(a,1).
 \tag{3}
$$

Reversal makes $U$ even in $w$. Substituting the factored triangular polynomial gives

$$
 U=192e+144w^2+O(e^2,ew^2,w^4).
 \tag{4}
$$

For a short check, at $w=0$ the exact expression is $4s^2(s-1)(s+1)^2(2s+1)(3s+1)$ with $s=1+e$. At $e=0$ the two outer deletions together give $-792w^2+O(w^4)$ and the two inner ones $936w^2+O(w^4)$.

The three gaps before division are $1+\alpha h+\beta h^2$, $1+3\alpha h+7\beta h^2$, $1+5\alpha h+19\beta h^2$ through degree two. Hence $e=3\beta h^2+O(h^3)$, $w=2\alpha h+O(h^2)$, $B=1+O(h)$. Multiplication by $B^8$ gives

$$
 \ell_3=576(\alpha^2+\beta).
$$

Each triple has $d=\alpha h+O(h^2)$ and $\ell_2=-36\alpha$. By (1), since $V(0)=2$, we have $[h^2]J=4\ell_2^2$. Subtracting gives (2) because $g(z)=z-\alpha z^2+(2\alpha^2-\beta)z^3+O(z^4)$. This proof applies unchanged after translating all four roots or multiplying them by a common series with constant term one. It also permits $h\mapsto h+O(h^2)$, since the coefficient of $h$ in both $\Phi_3$ and $J$ vanishes.

### The original grid

Use $g(z)=z-z^2$ and its inverse $f$ at zero. The original grid is exactly

$$
 h=\frac{x}{(1+4x)^2},\qquad A_i=\frac{1}{1+4x}\frac{f(ih)}h .
$$

Thus the obstruction in (2) vanishes without inserting a numerical value for the bracket. Also $\alpha=1$, so the signed gap parameter has speed $d'(0)=1$ with respect to $x$. The expansion $J=J_*(1+3d^2+O(d^4))$ from (1) now proves

$$
 \boxed{L_3=\frac{J_L''(0)}6=\frac{J_R''(0)}6=J_*=j(i)=1728.}
 \tag{5}
$$

For the [frozen Hamiltonian](../ninth/trajectory.md) the change of roots in [marks.md](marks.md) gives $Z^3-3Z-2A$ with $A=d(9-d^2)/(3+d^2)^{3/2}$. Therefore the same square-lattice value occurs at the actual middle level $A=0$. Over $\mathbb C$ the two central cubics are isomorphic by scaling $Z=\sqrt3 X$ and scaling the ordinate by $3^{3/4}$. The varying triple parameter and the auxiliary time are distinct.

### Converse at every center

Let $f$ now be a real $C^3$ function with $f'\ne0$ on an open interval. At $z$ take the four normalized values $v_i=(f(z+ih)-f(z))/(hf'(z))$. Use the second Peano coefficient for $[h^2]$. The local coefficients are $\alpha=f''/(2f')$, $\beta=f'''/(6f')$, where derivatives are at $z$. Thus

$$
 \ell_3(z)-\tfrac13[h^2]J(h;z)
 =96\frac{f'f'''-3(f'')^2}{(f')^2}
 =-96(f')^3(f^{-1})'''(f(z)).
 \tag{6}
$$

The identity holds at every center **if and only if the inverse is a polynomial of degree at most two on the image interval**. In that case $\ell_3(z)=J_*(f''/(2f'))^2$. For a non-affine inverse quadratic with critical value $c$ this is $J_*/(16(z-c)^2)$. The original inverse has $c=1/4$, so the original center $z=0$ gives exactly $J_*$. An affine inverse gives zero, including at a CM triple. For example $f(z)=z+z^2$ at zero has the same first-order shape change as the original but gives $\ell_3=576$.

**Scope.** The equality is local in a specified coordinate. With $x$ in the original grid one obtains

$$
 F_3=1728x^2-20736x^3+O(x^4),\qquad
 J_L=1728+5184x^2-41472x^3+O(x^4).
$$

Consequently $F_3-(J_L-J_*)/3=-6912x^3+O(x^4)$. Even a meromorphic expression $F_3=H(J_L)$ near this point is impossible. Such an $H$ could have no pole and would have derivative $1/3$, forcing equality through degree three. This also explains why the formula is compatible with the absence of a CM elliptic quotient of the [depth-three fixed curve](../ninth/grid.md). A moving family over the $x$-line and a quotient of that fixed curve are different constructions.

## 3. A finite inequality with equality only at the square lattice

There is a comparison away from the equal-gap limit. The scale for this comparison is chosen using the two signed gap asymmetries from (1). We state the choice explicitly since other normalizations of the deletion need not have this extremal property.

Write the original gaps as $Ba,B,Bc$ with $B>0$. Put

$$
 p=\frac{1-a}{1+a},\qquad q=\frac{c-1}{c+1},\qquad
 s=(a+c)/2,\qquad w=(c-a)/2.
$$

Here $p,q$ are the two marked parameters $d$ in (1). On the original grid, subtraction between consecutive equations gives the reciprocal gaps $1/(A_{i+1}-A_i)=1+4x-x(A_i+A_{i+1})$. Subtracting the reciprocals gives

$$
 p=xB^2a,\qquad q=xB^2c,\qquad cp=aq.
 \tag{7}
$$

We work more generally with positive $a,c$ satisfying $cp=aq$ and $s\le2$. These conditions hold on the real branch of the original grid for $-1/4\le x<\infty$. Indeed put $r_i=\sqrt{(1+4x)^2-4ix}$ for $i=0,1,2,3$, so the gaps are $2/(r_i+r_{i+1})$. For $x\ge0$ one has $a\le1,\ c=(r_1+r_2)/(r_2+r_3)\le1+\sqrt2$ since $r_1^2=2r_2^2-r_3^2$. For $-1/4\le x\le0$ the reversed argument gives $c\le1,\ a\le1+\sqrt2$. In particular this branch has $s<2$.

Define, by continuation at $s=1$,

$$
 \mathcal N=\frac{\Phi_3(v)}{B^8 p q}=\frac{U(a,c)}{p q}.
$$

**Finite comparison.** With the assumptions above,

$$
 \boxed{\mathcal N\ge\max(J_L,J_R)\ge J_*.}
 \tag{8}
$$

Each inequality is strict except at equal gaps, where the continued value is $J_*$. At $x=0$ the denominator $B^8pq$ starts with $x^2$ and its coefficient there is one. Hence this continued value is exactly the original $L_3$.

**Proof.** Solving $cp=aq$ with $a+c=2s$ gives

$$
 ac=\frac{s(2s+1)}{s+2},\quad
 w^2=\frac{s(s^2-1)}{s+2},\quad
 pq=\frac{s-1}{(s+1)(2s+1)} .
$$

Thus $s\ge1$ with equality precisely for $a=c=1$. Substitute $a=s-w,\ c=s+w$ in (3), then replace $w^2$ by its displayed value. The even polynomial becomes

$$
 \begin{aligned}
 H(s)&=-4s^5-10s^4+12s^3+46s^2+32s+5,\\
 U(a,c)&=\frac{16s(s-1)(s+1)(2s+1)}{(s+2)^3}H(s),\\
 \mathcal N(s)&=\frac{16s(s+1)^2(2s+1)^2}{(s+2)^3}H(s).
 \end{aligned}
 \tag{9}
$$

For $z=s-1\in[0,1]$ the exact chord identity is

$$
 2(s+2)^3(\mathcal N(s)-J_*-\tfrac{10269}{2}z)=z(1-z)D(z),
$$

where $D$ has the following positive coefficients in ascending order:

$$
 (55665,517506,1038365,1048128,641280,249792,60800,8448,512).
$$

It remains to bound the invariants. Interchange $a,c$ if needed to make $w\ge0$. Now $0\le p\le q$ and $q^2=pq\,c/a$. With $m=(s+1)(2s+1)$ the inequality $3c\le ma$ follows from $s(m-3)\ge w(m+3)$, since both sides are nonnegative and

$$
 s(s+2)(m-3)^2-(s^2-1)(m+3)^2
 =(2s+1)(4s^4-11s^2+16)>0.
$$

Hence $p^2,q^2\le z/3\le1/3$. From (1), for either $d=p$ or $q$,

$$
 0\le J(d)-J_*=64d^2\frac{(9-d^2)^2}{(1-d^2)^2}
 \le 3888z .
$$

As $10269/2>3888$, this proves (8). No claim is made for all other sheets. For instance $s=3$ gives a negative value in (9).

The exact finite factorization of the two signed deviations follows from the same substitutions. Write $C(d)=-8d(9-d^2)/(1-d^2)$, so $C(d)=8\phi/V^2$ and $C(d)^2=J(d)-J_*$. Then

$$
 \frac{\Phi_3(v)}{B^8}
 =\frac{s^2(s+1)^2(2s+1)^3 H(s)}
 {4(s+2)^2(6s^2+13s+8)(12s^2+13s+2)}
 \ C(p)C(q).
 \tag{10}
$$

Indeed $(9-p^2)/(1-p^2)=(2a+1)(a+2)/a$, and likewise for $q,c$. Their product is $(6s^2+13s+8)(12s^2+13s+2)/(s(s+2)(2s+1))$ by the sum and product of $a,c$. Substitute in (9). At equal gaps the rational coefficient of $C(p)C(q)$ in (10) is $1/3$. Thus the local identity in (5) also comes from a product on two adjacent elliptic curves at finite spacing.

## 4. A second extremum and reproducibility

For odd $b\ge5$ put $d_b=(b-1)/2,\ H_b=(4^{d_b}-3d_b-1)/9$. These are the additional factors in the triangular deletion at equal gaps. The [odd-seed theorem](seed.md) gives the other half of the comparison

$$
 \boxed{0<L_{3,b}/H_b^2\ \le\ J_*=L_{3,5}
          \ \le\ \max(J_L,J_R)\ \le\ \mathcal N.}
$$

The first weak inequality is an equality only for $b=5$. The last two are equalities only at equal gaps. This compares two separately defined families with specified normalizations. It makes no optimization claim over all Lie elements.

[bridge.py](bridge.py) checks (2), (4), (5), (9), (10), the polynomial positivity certificate and the cubic-order discrepancy. The reduction in (9) can be checked without a symbolic algebra package. The numerator after substituting for $w^2$ and multiplying by $(s+2)^4$ has degree at most 12. Interpolate in $w$ through degree 8 and check 13 distinct integer values of $s$. The two positivity identities have degrees at most 10 and can likewise be verified at 11 distinct values. [Recorded checks](bridge.txt).
