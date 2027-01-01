# Exact first reduction and separation of the even depths

**Yuta Shibahara (corcondor) × AI.** Unrefereed, 1 January 2027.
This note computes a complete leading reduction for the principal
branch as a **power series**, using the actual generation over all
depths. Its constant in the ordinary quadratic grid is a different
question.

## 1. Statement

Use $\mathcal A, t=m-1$ and $f_m$ of [the even subalgebra](even.md).
Work in the ring
$$
  \overline{\mathcal A}=\mathcal A/2\mathcal A
  =\mathbb F_2[[X]][y]/(y^2),\qquad X=2R^2,\quad y=2R.
$$
The isomorphism means that an even coefficient of degree $2l$
is divided by $2^l$, and an odd one of degree $2l+1$ by $2^{l+1}$,
before reduction. Put $\eta=X+X^2+X^4+\cdots$, so $\eta+\eta^2=X$.

**Theorem.** For $r\ge1$,
$$
\boxed{
 \begin{aligned}
   2^{-(6r-2)} f_{4r}&=
    \begin{cases}
      \eta^2(\eta+y)/(1+\eta)^3,&r=1,\\
      (1+y)(\eta+y)\eta^{8r-7}/(1+\eta)^{2r+1},&r\ge2,
    \end{cases}\\
   2^{-(6r+1)} f_{4r+2}&=0
 \end{aligned}
 \qquad\text{in }\overline{\mathcal A}.}                          \tag{1}
$$
The denominators in (1) are units. Both exponents on the left
are $t+\lfloor t/2\rfloor$. This proves sharpness on the whole
series in every depth divisible by four. For $r\ge2$ the first
nonzero **odd** and **even** coefficients after reduction are
in degrees $4m-13,4m-12$ respectively. That delay gives another
improvement at the precision needed for the conjecture.

Specifically, for even $m\ge6$,
$$
           d_m\le2m-3-2\nu_2(m),\qquad
           j_*\le5m-2\nu_2(m).                                 \tag{2}
$$
In fact the degree cap before the improvement, at the precision
of the alternating endpoint, is $3m-2-2\nu_2(m)$ by (1) of
[the preceding note](even.md). For $4\mid m,\ m\ge8$ this is
strictly less than $4m-13$. All coefficients up to the cap thus
have the extra factor of two in both cases of (1). The degree
cap drops by two, giving (2) by the same endpoint argument.
No extra factor at $m=4$ is required or claimed.

## 2. Two steps at zero even input

All formulas from here to §5 are modulo 2 in the rescaled
expressions of [the preceding note, §§3–6](even.md). Keep the
scale $b$ through the calculation. Write $H=H_1$ on even symbols,
$[\, ,\, ]$ for $[\, ,\, ]_0$ **only in this note**.
We continue to use $\alpha,\beta,\delta,W,x,D$ from there.
Set $x=0$ only **after** taking the indicated derivatives.
The operation $S=D^2$ descends to the restriction $x=0$ by
the argument in §6 of that note. Put
$$
  a=\delta\alpha,\qquad F=W a,\qquad h=\alpha\delta F
                  =W\alpha\delta^2\alpha .
$$
We have $\delta W=0$, directly from conjugation by $Z$.
The identities below follow by two steps of (7) there, with
$j=0,\ D j=h$ on the restriction:
$$
 \begin{aligned}
    S W&=(h+\delta h)W,\qquad [S,\delta]_{\rm op}=[h,\,\cdot\,],\\
    S B_l&=(Hh)B_{l-1}\quad(l\ge1),\\
    \alpha_i&=\sum_{l\ge0} c_{1,l+i}B_l,\quad
    S\alpha_i=(Hh)\alpha_{i+1},\quad
    \alpha_0=\alpha,\quad \alpha_1=\beta .
 \end{aligned}                                                    \tag{3}
$$
Here $S$ commutes with $H$ and acts by the derivation rule on
products and brackets. We also need
$$
 \delta^2+\delta=[W,\,\cdot\,]/W,\qquad
 \delta[A,B]=[\delta A,B]+[A,\delta B].
                                                                  \tag{4}
$$
For the first, before reduction, $(1+2\delta)^2$ is conjugation by
$Z^2=W$. For the second, $1+2\delta$ preserves the bracket.
Division by $W$ in (4) is permitted in the Laurent ring.

Let $e_n$ be the first component in (9) of that note. Squaring
(10) there and restricting to $x=0$ gives at all even depths
$$
     e_2=\alpha^2 F,\qquad
     e_{n+2}= (S+\Psi)e_n,\qquad
     \Psi Y=W\delta\big(\alpha(\beta H\delta Y+[Y,\alpha])\big).
                                                                  \tag{5}
$$
There is no unknown odd component in (5). Both $S$ and $\Psi$
add two to the displacement at the initial shift.

## 3. Keeping all even derivatives at once

Write $\operatorname{ev}$ for $x=0,Z=p$. Introduce divided
powers $s^{[i]}$ with $s^{[i]}s^{[j]}=\binom{i+j}{i}s^{[i+j]}$
and derivative $\partial_s s^{[i]}=s^{[i-1]}$ for $i>0$. Use
$$
       \rho Y=\sum_{k\ge0}\operatorname{ev}(S^{2k}Y)s^{[k]} .
$$
Since $S^2$ in characteristic two is again a derivation, $\rho$
preserves products, brackets and $H$, and $\rho S^2=\partial_s\rho$.
Everything can be truncated in displacement before computing.

Set $u=p^2$. At the initial shift $H=u\partial_u$ and
$d=(T-1)/2\bmod2$ acts only on coefficients. On reduced even
symbols the bracket at this shift has the formula
$$
     [P,Q]= (HP)(d+d^2)Q+(d+d^2)P\,(HQ).                          \tag{6}
$$
Indeed $(T^2-1)/4$ reduces to $d+d^2$. For the conjugation operator
at all even derivatives,
$$
       \rho(\delta Y)=d\rho Y+[K,\rho Y],\qquad
       K=\sum_{j\ge1}\operatorname{ev}(S^{2j-1}h)s^{[j]}.           \tag{7}
$$
To see this, use $[S^2,\delta]_{\rm op}=[S h,\cdot]$ repeatedly
and the product rule for the bracket. The coefficient of
$[\operatorname{ev}(S^{2j-1}h),\operatorname{ev}(S^{2k-2j}Y)]$
is $\binom{k}{j}$, which also gives (7) at degree $k$.

We call parity in the next calculation parity of the exponent of
$u$, not of $p$. Each expression used has an initial displacement
degree in $u$ (its assigned degree even if the value vanishes).
Give $W$ degree 1, $B_l,\alpha_i$ degree 0, $H,\delta$ degree 0
as operations. The bracket adds degrees and $S$ increases degree
by one, by (3). Therefore $\rho$ applied to a homogeneous expression
retains its parity. In particular $K$ has only even powers of $u$.
It follows from (6)–(7) that after $\rho$, $H$ commutes with
$\delta$, this $\delta$ preserves parity, and on the even part it
is $d$. Two even elements have zero bracket. On the image of
$\rho$, $\Psi$ maps odd to even and kills even, as follows
directly from (5). All subsequent identities with a vertical bar
mean evaluation by $\rho$, **not just its constant term**.

For later use set $C=\rho\alpha$, $A=\rho a$, $B=\rho\beta$.
In §5 we verify the coefficient identities
$d c_{1,2l}=c_{1,2l+1}$ for every $l\ge0$.
In fact $\rho B_{2l+1}=0$ and $d\rho B_{2l}=0$. To see this,
$S^2 B_l=(H S h)B_{l-1}+(Hh)^2 B_{l-2}$ for $l\ge1$,
omitting a negative subscript. The first term is zero under
$\rho$ by parity; the square becomes $(\rho h)^2$ there.
Use the initial values $B_0=1,\operatorname{ev}B_l=0$ for $l>0$
and integrate coefficientwise in divided powers, noting that $d$
kills the square. This proves the assertions and gives
$$
        B=A=d C,\qquad
        \partial_s\rho\alpha_i=(\rho h)^2\rho\alpha_{i+2}.           \tag{8}
$$

## 4. Four steps and the second even class

For any homogeneous $Y$ of even $u$-degree we claim
$$
 \rho (S+\Psi)^2 Y=\partial_s\rho Y,\qquad
 \rho S(S+\Psi)^2Y=0\quad\text{if }\rho S Y=0.                    \tag{9}
$$
Indeed $\rho\Psi Y=0$. In $\rho [S,\Psi]_{\rm op}Y$ the terms
which can remain combine inside the parentheses of (5) as
$$
     \beta H[h,Y]+[Y,\beta H h].
$$
They cancel: $Hh=h$, $H[h,Y]=[h,Y]$ and $[Y,\beta]=0$ after
$\rho$. This proves the first line. For the second commute $S$
to the right of $(S+\Psi)^2$. Its commutator is
$$
  [S^2,\Psi]_{\rm op}+[S,\Psi]_{\rm op}\Psi+\Psi[S,\Psi]_{\rm op}.
$$
The first term vanishes on $Y$ under $\rho$ by the first-order
rule $\rho S^2=\partial_s\rho$ and parity, and the other two by
the cancellations just shown. Also $\rho(S+\Psi)^2(SY)=0$ if
$\rho S Y=0$ since the operator $[S,\Psi]_{\rm op}$ differentiates
only the displayed coefficients and operations, hence descends
under $\rho$. This proves (9).

It remains to start the induction. With $a_2=\delta a$,
$a_3=\delta a_2$, the following identity holds **before** $\rho$:
$$
    e_4=\alpha^2 W^2\left(a^3+a[a,\alpha]
                              +\delta(\beta (H\alpha)a_2)\right).
                                                                  \tag{10}
$$
For a check, apply (5) to $\alpha^2 F$. The square can be taken
outside since it is killed by $S,H,\delta$ and the bracket.
In $S F+\Psi F$ use $h=\alpha\delta F$. The two terms containing
$\alpha\beta H\delta F$ cancel, leaving
$$
    (h+\delta h)F+W[h,\alpha]+W\delta(\beta(H\alpha)\delta F)
                                  +W\delta(\alpha[F,\alpha]).
$$
The identity $[h,\alpha]+\delta(\alpha[F,\alpha])
=a[F,\alpha]+\alpha[F,a]$ follows from (4).
Now use $[W,\alpha]=W(a+a_2)$ and $[W,a]=W(a_2+a_3)$.
This gives (10).

We get
$$
       \rho e_4=C^2(\rho W)^2 A^3,\qquad \rho S e_4=0.              \tag{11}
$$
For the second equality we spell out the derivative since dropping
the last two terms of (10) too early gives a different answer.
In the following equalities apply $\rho$ after taking the indicated
derivative and suppress $\rho$ on the right. By (3), (4), (8)
and parity,
$$
 \begin{aligned}
     S\alpha&=a h,\qquad
     f=S a=h(a+a_2)+\delta(a h)=a(h+\delta h),\\
     S[a,\alpha]&=f(a+a_2)+a h(a_2+a_3),\\
     S\big(\delta(\beta(H\alpha)a_2)\big)
          &=a^2\big((\delta h)a_2+h a_3\big).
 \end{aligned}
$$
Here $H\alpha=0$, $Hh=h$, $[h,\alpha]=h(a+a_2)$ since $h$
is odd and $\alpha$ even, by (4), (6) and $H W=W$ after
$\rho$. Thus the derivative of the parenthesis in (10) reduces to
$$
  a^2 f+a\big(f(a+a_2)+a h(a_2+a_3)\big)
               +a^2\big((\delta h)a_2+h a_3\big)=0.
$$
This proves (11). Iterating (9) now gives
$\rho e_{4r}=\partial_s^{r-1}\rho e_4$ and $\rho e_{4r+2}=0$
for $r\ge1$.

Taking constant terms, using (8) and differentiating the one
nonsquared factor in (11), yields the simple expression
$$
   \operatorname{ev} e_{4r}
      =b^2 u^2 (d b)^2\, (d c_{1,2r-2})\,(u b d^2 b)^{2r-2}.
                                                                  \tag{12}
$$
Indeed $\rho h$ specializes at zero to $u b d^2 b$, and both
$d$ and $\partial_s$ annihilate the square of $\rho h$.

## 5. Coefficients of the quadratic grid

Let $\xi=\eta+y$ and $T_0=2R(1-R)=X+y$ in the reduction.
Thus $\xi+\xi^2=T_0$. Equations (3)–(4) of [even.md](even.md)
give, for $l\ge1$,
$$
       c_{1,l}=\frac bX
             \big((1+y)\xi^l+\mathbf1_{l=1}T_0\big).
                                                                  \tag{13}
$$
Indeed in the multinomial proof only compositions into powers of
two survive, because their digit sums must all be 1. The odd
parts of the Catalan and multinomial factors then reduce to 1.
This gives $(\sum_{i\ge0}T_0^{2^i})^l=\xi^l$, since the square
of $1-2R$ reduces to 1. The expression in parentheses is divisible
by $X$, including $l=1$.

From $T b=b\gamma_1^2$ with $\gamma_1=Y_2/R-1$ one gets
$$
   d b/b=(\xi^2+y\xi)/X=(\eta+y)/(1+\eta)=c_{1,1}/b.
$$
Set $\sigma_i=1-2Y_i$ before reducing. The shift gives
$T(b\sigma_1/X)=b\sigma_1\sigma_2/X$ exactly, by
$T X=X\gamma_1^2/\sigma_1^2$ and $T\sigma_1=\sigma_2/\sigma_1$.
One may temporarily invert $X$ here, as its shift is a unit times
$X$. Thus $d(b\sigma_1/X)=b(1+y)\xi/X$. This proves the remaining
identities $d c_{1,2l}=c_{1,2l+1}$ for $l\ge1$ by (13).

Finally $dT_0=T_0^2$ by the shift of $R(1-R)$, and
$dX=X((d b)/b+T_0)$. Hence $d\xi=X^2$,
$d\eta=dX=\eta^4+y\eta^2$ and
$$
           d^2 b/b=(1+y)\eta^3/(1+\eta).
$$
Substitution into (12) gives (1) after removing the monomial
$b^{4r+1}u^{2r}$ as required by (8)–(9) of [even.md](even.md).
In particular the result describes a specific nonzero coefficient
of the principal series for every $4r$, without the alternating
branch. For $r\ge2$,
$$
               v([R^{4m-12}]f_m)=7m/2-8,\qquad m=4r .
$$
These degrees are well above $m-1$ and should not be read as
nonvanishing of $L_m$.
