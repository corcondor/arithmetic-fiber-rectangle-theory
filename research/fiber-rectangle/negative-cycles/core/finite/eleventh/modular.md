# Two adjacent elliptic curves, a cubic discrepancy and higher brackets

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Yuta Shibahara proposed explaining the discrepancy $-6912$ at degree three and using both adjacent elliptic curves to obtain modular expressions for $L_4,L_5$ and general $L_r$. The formulas, proofs and checks were developed jointly with AI.

We prove three different statements. The two **marked** elliptic germs at depth three recover the leading bracket at every depth. On the original grid this gives normalized Taylor coefficients of holomorphic forms of level two constructed without knowing the target integers. The ordinary generating series of the integers cannot itself be the Fourier expansion of one holomorphic modular form. Here "jet through degree $k$" means the Taylor polynomial including degree $k$.

## 1. The missing cubic term

We use the original word $G_r=\operatorname{ad}_{\sigma_3}^{r-1}\sigma_5$ and the integer normalization of [intervals](../fourth/intervals.md). For a list $v$ of $r+1$ ordered points define
$$
 \Phi_1(v_0,v_1)=(v_1-v_0)^4,\qquad
 \Phi_r(v)=\sum_{i=0}^r
 ((v_i-v_{i-1})^2-(v_{i+1}-v_i)^2)\Phi_{r-1}(v\setminus v_i)
$$
with cyclic indices. This is the [cyclic form](../ninth/grid.md) of the interval recurrence. It is translation invariant, homogeneous of degree $2r+2$, and reversal contributes $(-1)^{r-1}$ by induction. Let
$$
 A_j+x A_j(r+1-A_j)=j,\qquad A_j(0)=j,\qquad
 F_r(x)=\Phi_r(A_0,\ldots,A_r),\quad L_r=[x^{r-1}]F_r.
$$

At depth three use the curves $Y^2=\prod_{j\in I}(X-A_j)$ for $I=012,123$, called left and right. For any such marked triple with successive gaps $u,v$ set
$$
 \lambda=\frac{u}{u+v},\qquad d=1-2\lambda=\frac{v-u}{v+u},\qquad
 J=j(\tau)=64\frac{(3+d^2)^3}{(1-d^2)^2}
   =1728+5184d^2+9216d^4+O(d^6).
$$
Here $J$ always denotes the classical $j$, which is 1728 times the normalized absolute invariant used in some references. At equal gaps the curve is isomorphic over $\mathbb C$ to $Y^2=X^3-X$. The automorphism $(X,Y)\mapsto(-X,\mathrm i Y)$ exhibits square complex multiplication. See the [depth-three identity and converse](../tenth/bridge.md) for the role of the inverse quadratic.

Put $B=A_2-A_1$, $\bar J=(J_L+J_R)/2$ and
$$
 f(y)=(1-\sqrt{1-4y})/2,\qquad
 \rho^2=1+2x+16x^2,\quad \rho(0)=1,\qquad t=x/\rho^2.
$$
By subtracting the grid equation at the midpoint,
$$
 A_j-A_{3/2}=\rho^{-1} f((j-3/2)t)/t .
$$
Reversal makes the centered deletion even in $t$. Its leading coefficient is 1728 by the cited identity or Section 2. Hence
$$
 F_3=\rho^{-8}(1728t^2+O(t^4))=1728x^2-20736x^3+O(x^4).
$$
The marked gaps give $d_R=t+2t^2+7t^3+O(t^4)$ and $d_L=t-2t^2+7t^3+O(t^4)$. The shift $t=x-2x^2+O(x^3)$ and $B=1-x+O(x^2)$ give
$$
 \frac{J_L-1728}{3}=1728(x^2-8x^3)+O(x^4),\qquad
 \frac{J_R-1728}{3}=1728x^2+O(x^4).
$$

**Proposition.** In the original coordinate
$$
 \boxed{[x^3]\left(F_3-\frac{J_L-1728}{3}\right)
 =\underbrace{6912}_{\text{averaging}}-\underbrace{13824}_{\text{restoring scale}}=-6912.}
$$
Indeed replacing $J_L$ by $\bar J$ adds $4\cdot1728$ to the cubic coefficient. Multiplication by $B^8$ adds $-8\cdot1728$. This accounts for the whole difference. The exponent eight is the homogeneous degree. The middle gap is a reversal-invariant choice of scale. Other scale choices that agree to first order give the same cubic answer.

**The agreement stops there.** Through degree four the following table follows by substituting $A_{j,0}=j$ and $A_{j,n+1}=\sum_{k=0}^n A_{j,k}A_{j,n-k}-4A_{j,n}$ for the coefficients of $A_j$ into the finite polynomials and the displayed invariant. This is also an exact finite proof by rational arithmetic.

| Series | $[x^2]$ | $[x^3]$ | $[x^4]$ |
|---|---:|---:|---:|
| $F_3$ | 1728 | −20736 | 40448 |
| $J_L$ | 5184 | −41472 | 123264 |
| $J_R$ | 5184 | 0 | −125568 |
| $B^8(\bar J-1728)/3$ | 1728 | −20736 | 20352 |

The residual is $20096x^4+O(x^5)$. An exact finite-spacing product with a nonconstant factor is available in [Section 3 of the previous proof](../tenth/bridge.md).

## 2. A universal polynomial for each leading coefficient

For now allow any analytic $f$ with $f'(z)\ne0$, and use $v_j=(f(z+jh)-f(z))/(hf'(z))$. Set $Q=f''/f'$ and use primes for differentiation at the moving center $z$. We will prove
$$
 \Phi_r(v)=h^{r-1}\mathcal P_r(Q,Q',\ldots)+O(h^r).
 \tag{1}
$$
Common shifts of the sample indices by a fixed constant have the same leading coefficient, since these move $z$ by $O(h)$ and multiply the normalized list up to translation by $1+O(h)$. In particular the original $L_r$ is (1) for $f(y)=(1-\sqrt{1-4y})/2$ at zero. Indeed $A_j=(1+(r+1)x)^{-1} f(jh)/h$, $h=x/(1+(r+1)x)^2$.

Use $G_m,H_{n,m}$ locally for **leading interval polynomials**, with the second index now denoting total length. These interval symbols are separate from the Lie word. With $l=m-i$, we have
$$
 \begin{aligned}
 G_1&=1,\\
 G_m&=\sum_{i=1}^{m-1}\binom{m-2}{i-1}i^2
 (iG_iG_l'-lG_i'G_l-2iQG_iG_l),\\
 H_{1,m}&=m^4G_m,\qquad \mathcal P_r=H_{r,r},\\
 H_{n,m}&=H_{n-1,m}+\sum_{i=n-1}^{m-1}\binom{m-n}{i-n+1}
 \left\{(l^2-m^2)(iH_{n-1,i}G_l'-lH_{n-1,i}'G_l)
       +2Q(m^3-l^3)H_{n-1,i}G_l\right\}.
 \end{aligned}
 \tag{2}
$$

**Proof.** Work before normalization with the coordinates $f(z+jh)/h$ and $g=(f')^2$. Use the exact [interval recurrence, Sections 1 and 2](../fourth/intervals.md). On matrix bands of lengths $i,l$ multiplication of entries is $a(z)b(z+ih)$. The commutator has first term $h(iab'-la'b)$, including when $a,b$ themselves depend regularly on $h$, since the zero-order products cancel. Each squared-gap multiplier on length $i$ begins with $i^2 g$.

Induct on total length and then $n$. The raw intervals start at order $m-1$ with coefficients $g^{m-1}G_m$ and $g^{m+1}H_{n,m}$. Indeed a deletion in a closed interval sums over the position $i$ of the last interior vertex, with $\binom{m-2}{i-1}$ interleavings. Its two squared-gap terms, reindexing the second by $i\leftrightarrow l$, form the commutator of the squared-gap multiple of the first closed band with the second. This gives the first recursion using $g'/g=2Q$. For $H_{1,m}$ multiply by the fourth power of the full gap. In the induction for $H_{n,m}$ the two commutators are the previous $H$ against the squared-gap multiple of $G$, minus the full squared gap times the commutator of the previous $H$ and $G$. The powers in the first pair are $g^{i+1},g^l$, in the second $g^{i+1},g^{l-1}$. Their derivative terms in $g$ give $-l^3+m^3$. The interleaving count is that in (2). The extra power of $h$ from each commutator proves the vanishing below order $m-1$, even when the proposed leading coefficient vanishes. Finally division by $(f')^{2r+2}$ gives (1).

Assign $Q^{(j)}$ weight $j+1$. All terms of $\mathcal P_r$ have weight $r-1$. Directly from (2),
$$
 \begin{aligned}
 \mathcal P_2&=-18Q,\qquad \mathcal P_3=48(5Q^2+2Q'),\\
 \mathcal P_4&=18000Q^3,\\
 \mathcal P_5&=10368(174Q^4+42Q^2Q'-22QQ''+33(Q')^2).
 \end{aligned}
$$
In particular the independence of $\mathcal P_4$ from higher derivatives holds for all profiles. For the quadratic inverse $Q=2/(1-4z)$, so $Q^{(j)}(0)=2\cdot4^j j!$.

## 3. Reading the leading coefficient from two marked curves

Use four samples at $z+h(-3,-1,1,3)/2$, and use their overlapping triples in left-to-right order. In the depth-three grid these are exactly the previous two curves after $x\mapsto t$, translation and scaling. For general $r$ these same two moving germs suffice for the leading coefficient. Define
$$
 e_m=[h^m]\frac{d_R+(-1)^{m-1}d_L}{2},\qquad (a,b,c)=(e_1,e_2,e_3).
$$
Reflection gives $d_L(h)=-d_R(-h)$. Hence these are the successive coefficients of $d_R$. Using both curves separates the odd and even parts. One complete marked germ already contains both.

Write $f_j=f^{(j)}(z)/(j! f'(z))$ for $j\ge1$, so $f_1=1$. The numerator of $d_R$ is a second difference, the denominator a first difference. Put
$$
 A_j^*=\frac{3^j-2+(-1)^j}{2^j},\qquad B_j^*=\frac{3^j-(-1)^j}{2^j}.
$$
Cross-multiplication gives a triangular inverse
$$
 A_{m+1}^* f_{m+1}=2e_m+\sum_{j=2}^m B_j^* f_j e_{m+1-j}.
 \tag{3}
$$
All the diagonal entries are positive. Formal division of $f''$ by $f'$ now recovers every required derivative of $Q$. In particular
$$
 a=Q/2,\quad b=Q'/4,\quad c=(5Q''+2QQ'-2Q^3)/48 .
$$
Thus the leading coefficients for arbitrary profiles are
$$
 \boxed{\ell_4=144000a^3,\qquad
 \ell_5=\frac{165888}{5}(826a^4+254a^2 b-132ac+165b^2).}
 \tag{4}
$$
For the original profile $(a,b,c)=(1,2,7)$ and $(L_4,L_5)=(144000,35500032)$.

For the unmarked invariants along the **centered** arc, one obtains
$$
 U=[h^2]\bar J/5184=a^2,\quad
 V=[h^3]\big(J_R-J_L\big)/(4\cdot5184)=ab,\quad
 W=[h^4]\bar J/5184=b^2+2ac+16a^4/9.
$$
The values are $(1,2,178/9)$ in the original centered parameter. Given $a\ne0$ with orientation fixed, use $b=V/a$, $2ac=W-b^2-16U^2/9$. Without orientation, negating all $e_j$ leaves both $j$ germs unchanged but reverses $\ell_4$ and changes the $a^2 b$ term of $\ell_5$ in general. These are valid alternative formal profiles by (3), and finite jets can always be realized by polynomials. For example $(1,2,7)$ and $(-1,-2,-7)$ give distinct fifth coefficients despite identical $j$ data through degree four. For the quadratic inverse with the given coordinate the orientation is known a priori.

The [sharp derivative theorem](order.md) proves that the marked jet through degree $r-2$ is sufficient for every $r\ge5$ and in general no shorter jet suffices. This counts derivatives in the arc parameter, not powers of a nome.

## 4. Holomorphic modular forms

Write $\theta_j=\theta_j(0,\exp(\pi\mathrm i\tau))$ and
$$
 U(\tau)=\theta_2^4,\quad V(\tau)=\theta_4^4,\quad C(\tau)=\theta_3^4=U+V,
 \qquad d(\tau)=(V-U)/C=1-2\lambda(\tau).
$$
The symbols $U,V$ hereafter denote forms, independent of the preceding scalar coefficients. These fourth powers are holomorphic of weight two on $\Gamma(2)$. The quotients $d,\lambda$ have weight zero. See [DLMF 23.15.6](https://dlmf.nist.gov/23.15#E6), [DLMF 20.9](https://dlmf.nist.gov/20.9) and [Beem and Rastelli, Appendix A, (A.23)](https://people.maths.ox.ac.uk/beem/papers/VOA_Higgs.pdf#page=49). Near $\lambda=1/2$ take the local inverse
$$
 \tau=\mathrm i\,\mathbf K(1-\lambda)/\mathbf K(\lambda),\qquad
 \mathbf K(m)=\int_0^{\pi/2}(1-m\sin^2 u)^{-1/2}\,du .
$$
This uses the parameter $m$, the square of the modulus. At $d=0$ one has $\tau=\mathrm i$ and $d'(\mathrm i)\ne0$ by the inverse formula, since $\mathbf K'(1/2)>0$.

### Exact form on a product

For $r\ge2$ use $r-1$ independent marked triples. Write $U_i=U(\tau_i)$ and similarly for $V_i$. Define the polynomial on gaps
$$
 \Psi_r(w_1,\ldots,w_r)=\Phi_r(0,w_1,w_1+w_2,\ldots,\sum_j w_j).
$$
Set
$$
 \gamma_j=\prod_{i<j} V_i\prod_{i\ge j}U_i,\qquad
 \mathcal M_r=\Psi_r(\gamma_1,\ldots,\gamma_r).
$$
Here products use $1\le i\le r-1$. This is a holomorphic form of weight $4r+4$ **in each variable**. For actual consecutive triples of the list $Y_j=f(jh)/h$, $\gamma_{j+1}/\gamma_j=V_j/U_j$ equals the ratio of the corresponding actual gaps. The common scale factor at zero for normalized $f$ is $U(\mathrm i)^{r-1}$. Therefore for the original inverse quadratic
$$
 \boxed{L_r=\frac{[h^{r-1}]\mathcal M_r(\tau_1(h),\ldots,\tau_{r-1}(h))}
 {U(\mathrm i)^{(r-1)(2r+2)}}.}
 \tag{5}
$$
This follows from (1) and homogeneity, including when the coefficient is zero. The proportionality of the gaps is exact at finite spacing. At $r=3$ this construction uses precisely the two curves.

### A holomorphic form using exactly the left and right variables

There is a way to stay on $\Gamma(2)^2$ even for large $r$. We only need equality through the prescribed order. For the quadratic inverse set
$$
 T(s)=s(1-s^2)/(1+s^2)^2,\qquad
 P_b(s)=T^{-1}\left(\frac{T(s)}{1-4bT(s)}\right)\bmod s^r ,
 \tag{6}
$$
where $P_b$ is the unique polynomial of degree below $r$ and $T^{-1}(0)=0$. Its coefficients are integers for integral $b$ since $T'(0)=1$ and $T$ has integral coefficients. No $L_r$ is used here.

For the asymmetry $d_i$ of the triple around label $i$ one has
$$
 T(d_i)=h/(1-4ih).
$$
Indeed, after shifting the center to $i$ and scaling, the two gaps satisfy $u(1+tu)=v(1-tv)=1$ with $t=h/(1-4ih)$. Writing $u=w(1-d_i)$ and $v=w(1+d_i)$ gives $w=(1+d_i^2)/(1-d_i^2)$ and $t=T(d_i)$. Thus $P_b(d_i)=d_{i+b}+O(h^r)$.

Let $s=d(\tau_L)$ and $t=d(\tau_R)$ be independent. For $r\ge3$ put
$$
 D_1=s,\quad D_2=t,\quad
 D_i=\tfrac12(P_{i-1}(s)+P_{i-2}(t))\quad(3\le i\le r-1).
$$
Define
$$
 w_j=\prod_{i<j}(1+D_i)\prod_{i\ge j}(1-D_i),\quad
 N=(2r+2)(1+(r-3)(r-1))=(2r+2)(r-2)^2 ,
$$
$$
 \mathcal B_r(\tau_L,\tau_R)=
 \big(C(\tau_L) C(\tau_R)\big)^N \Psi_r(w_1,\ldots,w_r).
$$
Each $w_j$ has degree at most $1+(r-3)(r-1)$ in each variable. Consequently the powers of $C$ clear every denominator, producing a holomorphic form of biweight $(2N,2N)$. Along the left and right arc at labels 1 and 2, all $D_i=d_i+O(h^r)$ and all $w_j(0)=1$. As in (5),
$$
 \boxed{ L_r=C(\mathrm i)^{-2N}[h^{r-1}]\mathcal B_r(\tau_L(h),\tau_R(h)). }
 \tag{7}
$$
The original depth-three $x$ parameter works in (7) as well, since $h=x/(1+4x)^2=x+O(x^2)$. The two weights are 80 each at $r=4$ and 216 each at $r=5$. No minimality of weights is asserted.

### One variable and the limits of the representation

Alternatively take $D_i=P_i(s)$ for all $i$, $s=d(\tau)$, and $N'=(2r+2)(r-1)^2$. The same construction gives $\mathcal A_r=C(\tau)^{N'}\Psi_r(w)$ of weight $2N'$. The initial center is label zero with $h=T(s)=s+O(s^3)$. Hence
$$
 L_r=\frac{[(\tau-\mathrm i)^{r-1}]\mathcal A_r(\tau)}
 {C(\mathrm i)^{N'}d'(\mathrm i)^{r-1}}.
$$
In particular $L_r\ne0$ is equivalent to order of vanishing **exactly** $r-1$ at the square CM point of this specified form. Formula (5) uses all marked triples exactly. Formulas (6) and (7) and this last construction use finite Taylor substitution. The forms depend on $r$.

**Obstruction for a fixed Fourier series.** In the [integer interval recurrence](../fourth/intervals.py), the closed coefficient on $m$ steps is divisible by $2^{m-1}$. Induct using the factor $-2m$ and the two lengths summing to $m$. The same divisibility for each open coefficient follows first at $n=1$ and then by induction on $n$ because each product of shorter intervals has an extra factor $4i$. Thus $2^{r-1}\mid L_r$. All $r\equiv1\bmod 5$ have $L_r\ne0$ by [the unit argument](layers.md). The series $\sum_{r\ge1} L_r q^r$ has radius of convergence at most $1/2$. A holomorphic modular form at a cusp has Fourier series converging for $|q|<1$ in the standard local nome, since periodicity gives a holomorphic function on the punctured disk. This excludes a single such expansion with exactly these coefficients. It does not exclude other normalizations or period constructions.

## 5. Checks

[Exact checks](jets.py) and [results](jets.txt) compare (2) against integer intervals through depth 18, (3) against direct cyclic deletion on two distinct profiles through depth 10, and the normalized modular polynomials modulo the required power for one variable (depths 2–10) and for the pair of original depth-three curves (depths 3–10). [Complex calculation](theta.py) and [output](theta.txt) evaluate (5) separately with elliptic integrals and theta series on 96 points of a circle of radius $1/(16r)$ at 95 decimal digits. The average of the form divided by $h^{r-1}$ estimates the coefficient. The observed errors include higher powers picked up by discrete sampling. They are numerical differences from the exact integers, without interval enclosures. No physical measurement is involved.
