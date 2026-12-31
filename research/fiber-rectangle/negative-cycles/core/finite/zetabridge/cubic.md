# A cubic law for the zeta coefficients of the first variation

Research problem and direction by Yuta Shibahara (corcondor). Derivation and checks developed by ChatGPT. Unrefereed. We work with formal series at zero in the deformation variable $t$ throughout. All formulas below hold for **every** positive integer $m$.

## 1. The reconstruction theorem

Use [Part XVI](../sixteenth/norms.md), [Part XVII](../seventeenth/spectrum.md) and [the normalized variation](../oscillation/zeros.md). Put
$$
 R_m(t)=\frac{L_m(t)}{L_m(0)}=\det(I-tC_m),\qquad
 \mathcal R(s,t)=\mathcal D(s,t)/T(s,t),\qquad
 \mathcal R(m,t)=R_m(t).
$$
Here $L_m(0)=8^{m-1}((m-1)!)^2(m+1)!/2$. Only the integer specialization of $\mathcal R$ is a polynomial of degree $m-1$ in this statement. Define
$$
 V_l(t)=-[\zeta(l+1)]\ \partial_s\mathcal R(m,t)\quad(l\ge1).
$$
The projection selects the rational multiplier in the paired partial fractions, separately in each $t$-degree. In particular it is not an operation on a numerical real value. No independence of zeta values is assumed.

**Theorem.** There are $a,b\in t\mathbb Q[[t]]$ with
$$
 a=(3m/2)t+O(t^2),\qquad b=-\tfrac{33}{4}m(m+1)t^2+O(t^3)
$$
such that, if $\xi_i$ are the three roots with multiplicity of
$$
 \xi^3-a\xi-b=0,
$$
then
$$
 V_l=R_m P_l,\qquad P_l=\sum_{i=1}^3\xi_i^l\quad(l\ge1).
 \tag{1}
$$
Equivalently, $P_0=3$, $P_1=0$, $P_2=2a$ and $P_l=aP_{l-2}+bP_{l-3}$ for $l\ge3$. In particular $P_3=3b$ and $P_4=P_2^2/2$. Consequently
$$
 \boxed{\displaystyle 2V_4 R_m=V_2^2,\qquad
 R_m(t)=\frac{(V_2/t)^2}{2V_4/t^2}.} \tag{2}
$$
The denominator on the right has nonzero constant coefficient $9m^2$. Thus the $\zeta(3)$ column through degree $m$ and the $\zeta(5)$ column through degree $m+1$ suffice to reconstruct the exact determinant polynomial. The leading coefficients $a,b$ also give the top coefficient in the [alternative high-weight formula](diagonal.md).

## 2. Why only three roots occur

Write $B_{n,l}(s)=\sum_d c_{d,l}(s)$ with the notation of Part XVII, defining it as zero for $l>2n$. The paired formula gives
$$
 P_l(t)=\frac{V_l(t)}{R_m(t)}
       =l\sum_{n\ge1}\frac{B_{n,l}(m)}{n}t^n .
 \tag{3}
$$
Indeed the $s$ derivative of the difference of the two shifted sums at exponent $l$ contributes $l\zeta(l+1)$ plus a rational term. The derivative of the polynomial multiplier acts on the undifferentiated finite harmonic sum at $m$, hence only contributes rational terms. The first-column correction is rational as well. Differentiating the exponential supplies the common factor $R_m(t)$. This proof uses the formal expression for each degree and requires no convergence at $t=1$. Decay of the rational summands at infinity gives $B_{n,1}=0$.

Set $A_j=[x^j](x/W)^3$ with $A_j=0$ for $j<0$. On the sites $-N,\ldots,N$ use the matrix
$$
 M_N(z)_{ij}=A_{i+1-j}\frac{m-j-z}{2(j+z)^2(j+z+1)} .
$$
All closed walks of length $n$ have width at most $n-1$ since steps down are at most one. For $n\le N$ every such walk meeting $-1$ or 0 lies inside the box. Grouping by the minimum and translating each pole to zero gives
$$
 [z^{-l}]\operatorname{tr}(M_N(z)^n)=B_{n,l}(m)\qquad (l\ge1).
$$
Each rooted shape at minimum zero contributes to this coefficient once for each pole of its rational weight. The shift by the pole location accounts for exactly those translations which contribute at zero. No cyclic multiplicity is lost when the walk is periodic.

The determinant $H_N(z,t)=\det(I-tM_N(z))$ has at most a **third-order** pole at $z=0$ in every coefficient, because only column 0 has a double pole and only column $-1$ a simple one. Thus $z^3H_N$ belongs to $\mathbb Q[[z,t]]$ and equals $z^3$ at $t=0$. It has a unique decomposition
$$
 z^3H_N=U(z,t)\big(z^3+c_1(t)z^2+c_2(t)z+c_3(t)\big),\quad
 U(z,0)=1,\quad c_i(0)=0 .
$$
For a direct proof at degree $t^j$, subtract all previously determined products. Split the remainder into its terms of degree below three in $z$ and a multiple of $z^3$. These are precisely the new polynomial coefficients and $z^3[t^j]U$, giving the induction.

In $\log H_N$ the regular factor contributes no negative powers of $z$. The other factor divided by $z^3$ gives the expansion $\sum_i\log(1-\xi_i/z)$, with $\xi_i$ the roots of this cubic. This identity may equivalently be read through the formal Newton sums, so no choice of a splitting field or convergent series is necessary. By $\log H_N=-\sum_{n\ge1}t^n\operatorname{tr}(M_N^n)/n$, the first $N$ degrees of the power sums agree with (3). The first three sums determine the cubic in characteristic zero, so the cubic coefficients stabilize in each degree as $N$ increases. The first power sum is zero. The other two give $a=P_2/2$, $b=P_3/3$. This proves (1) and (2).

The initial coefficients use $A_0=1,A_1=3,A_2=-24$. At length one $B_{1,2}=3m/2$. At length two the stationary walks give $-9m(m+1)/2$ in $B_{2,3}$, and the two orientations of the pair of adjacent sites contribute $-12m(m+1)$. Thus $B_{2,3}=-33m(m+1)/2$ as asserted. See [exact verification](cubic.py) and [output](cubic.txt).

## 3. The elliptic invariant at the origin

The cubic defines an elliptic curve $v^2=\xi^3-a\xi-b$ over $\mathbb Q((t))$, since $4a^3-27b^2$ has order three. Its invariant has a regular expansion
$$
 j_m(t)=1728\,\frac{4a^3}{4a^3-27b^2}
 =1728+235224\,\frac{(m+1)^2}{m}t+O(t^2).
$$
In fact $[t^4]b^2/[t^3]a^3=121(m+1)^2/(6m)$. The value 1728 is the limit of the invariant. The displayed model at $t=0$ itself is singular. After $t=u^4$, $\xi=u^2 X$, $v=u^3 Y$, the new special fiber is $Y^2=X^3-(3m/2)X$. Over $\mathbb C$ it is isomorphic to the curve of [the local error term](../oscillation/local_error.md). This does not identify the two different deformation problems or their periods over $\mathbb Q$.

Since $235224$ is prime to 7,
$$
 \boxed{\nu_7(j'_m(0))=2\nu_7(m+1)-\nu_7(m).}
$$
In particular the two exceptional series give respectively a negative value and an even value at least 4. The two isolated candidate classes $13,29\bmod49$ give 2 and 0 respectively. The last two values do not characterize those classes among all integers.

## 4. Exact projection to the 7-adic root problem

Let $D(t)=2V_4(t)/t^2$, $N(t)=(V_2(t)/t)^2$ and let $[\,\cdot\,]_{<m}$ retain $t$-degrees $0$ through $m-1$. Define a polynomial entirely by the two columns,
$$
 \mathcal Z_m(t)=L_m(0)
 \left[\frac{N(t)}{9m^2}
 \sum_{i=0}^{m-1}\left(1-\frac{D(t)}{9m^2}\right)^i\right]_{<m}.
 \tag{4}
$$
By (2) this is $L_m(t)$, coefficientwise, over $\mathbb Q$. In particular its coefficients are integers by the triangular operator formula. The divisions in (4) take place **before reduction**, especially when $7\mid m$. No separately projected infinite series is evaluated at the unit $t=1$.

For $r=13,29$, $m=r+49k$, $k\ge0$, set $q=\lfloor(m-1)/7\rfloor$, $w=\nu_7(m+1)$, $e_{13}=1,e_{29}=2$. By the [two-variable theorem](../kernel/roots/README.md), $u_r$ is a 7-adic analytic isometry of $\mathbb Z_7$ onto itself, $\kappa_r=u_r^{-1}(0)$, and
$$
 \begin{aligned}
 \nu_7(\mathcal Z_m(1+7^{e_r}z))&=q+w+1+\nu_7(z-u_r(k)),\\
 \nu_7(\mathcal Z_m(1))&=q+w+1+\nu_7(k-\kappa_r),\\
 \nu_7(\mathcal Z'_m(1))&=q+w+1-e_r .
 \end{aligned} \tag{5}
$$
Here a prime on $\mathcal Z_m$ denotes the $t$ derivative, whereas $V_l$ uses the $s$ derivative. In either structural family $7\mid m$ or $49\mid m+1$ the [integral normalization](../kernel/layers/README.md) gives
$$
 \nu_7(\mathcal Z_m(1))=\nu_7((m-1)!)+w+\nu_7(T_m),\qquad
 T_m=\frac{\mathcal Z_m(1)}{4^{m-1}(m-1)!(m+1)}\in\mathbb Z_7 .
$$
The [second-digit argument](seven.md) and [fixed-depth proof](fixed.md) compute further cases of the last valuation. A nonzero derivative in (5) is consistent with a simple root at 1. Reconstruction alone does not exclude it.

A second use of the cubic connects its power sums to the [ordinary curvature test](frobenius.md). The low-weight projection, high-weight projection and curvature calculation all use rational coefficients prior to any real or 7-adic specialization.
