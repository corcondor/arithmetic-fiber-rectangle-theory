# The first omitted ratio has negative sign

**Yuta Shibahara (corcondor) × AI**, 2 January 2027 (JST). Unrefereed
proof proposal. The research question and the generalization in the two
weights are Shibahara's. The adjoint, the treatment of overlapping terms,
the estimates and implementation here are AI contributions.

## 1. Statement

Use the [adjoint notation](adjoint.md). The first omitted ratio means
$$
 b=2a+1,\quad T=s=d+2,\quad k=1,\quad m\ge d+3 .
$$
In that range the ordinary beta comparison gives a *positive* term
that is too small to control the sign. We prove the opposite sign for
the actual equal-weight integer throughout a sublinear range.

**Theorem.** Let $m\ge512$, $v=\log m$ and
$$
 d\ \ge\ D_1(m)=\max\left\{\frac{v^2+20v+30}{\log 2},
                       \frac{2m}{v-\log 5}\right\}.
$$
If $d=a-1$ is even and $d+3\le m$, put $C=C_m$ and
$Z=L_m^{(a,2a+1)}/((2s)^{m-1}(m-1)!(m!)^d B_m)$. Then
$$
 \boxed{\displaystyle
 \left|\frac ZC-1+(m-1)\frac{4(1-\alpha)(1-2\alpha)}{(2-\alpha)^2}\right|
 \le\frac{1600}{d-2},\qquad L_m^{(a,2a+1)}<0 .}                 \tag{1}
$$
Here $\alpha=2/(d+2)$, $u=1-\alpha$ and $B_m=(1+u)_{m-1}/(m-1)!$.
In particular $Z=2-m+4(m-1)/s+O(m/d^2)$ uniformly in this range.
The condition on $d$ is weaker than $d\ge D(m)$ in
[the bound away from the multiples](../weightflow/localized.md).

The factor $m-1$ in (1) comes from the *single index* $j=2$. It
survives because the two end terms in the recurrence for $\gamma_3$
are the very same summand. Extending their common rational expression
to that location without removing one copy gives the wrong answer.

## 2. Bounds used for summing errors

Throughout, $d\ge279$, $0<\alpha<0.008$, $s<m$,
$2\alpha(1+v)<1/2$ and $2^{-d}\le\exp(-v^2-20v-30)$.
For $\omega_j=\min(2/3,3/j)$ we use
$$
 \sum_{j=1}^m\binom{m-1}{j-1}\omega_j^d <m^{-13}.                 \tag{2}
$$
Here are details to keep the losses from binomial summation explicit.
Split at $4,8,\sqrt m$. The first two blocks cost at most
$4m^3(2/3)^d$ and $4m^7(3/5)^d$, each less than $m^{-13}/4$
by the first lower bound on $d$. For $9\le j\le\sqrt m$ use
$\binom m j\le (\exp(1)m/j)^j$. The sum is at most
$m\exp(\sqrt m(1+v/2)-d\log 3)<m^{-13}/4$, since
$(1+v/2)(v-\log5)/\sqrt m<\log3$ and $d\log3/2>14v+\log4$.
Both tests are weakest at $512$ by differentiation. The remaining
block costs at most
$$
 2^m(3/\sqrt m)^d
 \le \exp\{m(\log2-(v-2\log3)/(v-\log5))\}
 < \exp(-0.17m)<m^{-13}/4 .
$$
We also use
$$
 \sum_{l=3}^m\binom{m-1}{l-1}(3/l)^d\le m^2                       \tag{3}
$$
by separating $l=3,4$ and using (2) on the rest.

From (3) of [the adjoint calculation](adjoint.md),
$0<\gamma_j\le1$, $b_j\ge1-\alpha(1+v)>3/4$ and
$$
 |C_j-C|\le 2m^2\max(2,j)^{-d},\qquad 1/2<C<2.                  \tag{4}
$$
Indeed the sign of $g_j$ follows by symmetrizing its recurrence as in
[the original argument](../rectangleperiods/specialization/region.md).
In going from $n$ to $n+1$ the $l=1$ multiplier is $1-\alpha/n$.
Under the induction bound the sum of the other absolute contributions
is at most $m n^{-d}$ for $n\ge2$, less than $\alpha/n$. Dividing
by $b_{n+1}$ and summing backwards proves (4), also using $C_1=C_2=1$.

## 3. Two first-order expansions with the endpoints retained

Define the rational functions and the constant
$$
\begin{aligned}
 H(z)&=\frac{u z^2}{z-\alpha},\qquad w=\frac{1-2\alpha}{2-\alpha},\\
 R(z)&=\frac{u(z-1-2\alpha)(z-1)}{(z-\alpha)(z-1-\alpha)}
       +\frac{1-\alpha z}{z-\alpha},\\
 U(z)&=\frac{\alpha z+u}{z+u}
      +\frac{u(m-z-1)(z+2u)}{(z+u)(z+1+u)} .
\end{aligned}
$$
We claim the following pointwise formula, with empty sums zero:
$$
\begin{aligned}
 \frac{C_j}{C}t_j={}&1-\sum_{n=j}^{m-1} n^{-d} R(n)
                  -\sum_{n=j+1}^{m} n^{-d} U(n-1)\\
        &+\mathbf1_{j=1}+2^{-d}w\mathbf1_{j\le2}+\epsilon_j,\qquad
 j^d|\epsilon_j|\le100m^4\omega_j^d .                            \tag{5}
\end{aligned}
$$

**Forward factor.** Write $c_j=C_j/C$. For $n\ge3$ the $l=2,n$
summands in $c_{n+1}-c_n$ give precisely $n^{-d}$ times the first
and second terms of $R(n)$ multiplied respectively by $c_{n-1}$ and
$c_n$. Each rational term has absolute value at most two for these
integers. Replacing the two multipliers by 1 costs at most
$16m^2(n(n-1))^{-d}$ by (4). For $n\ge4$ the interior terms together
cost at most $4m\binom n2^{-d}$ since $\binom n{l-1}\ge\binom n2$
for $3\le l\le n-1$. At $n=1$ the increment vanishes but $R(1)=1$.
At $n=2$ it equals $2^{-d}w/C$, while $R(2)=2w$. Thus we remove a
copy $2^{-d}w$ and allow an error at most $4m^2 2^{-2d}$.
Telescoping from $c_m=1$ gives the first sum and the two corrections
in (5). For $j\le n$ use $j/(n(n-1))\le\omega_j$ for $n\ge3$,
and $j/\binom n2\le\omega_j$ for $n\ge4$. After multiplication
by $j^d$ the total error is at most $20m^3\omega_j^d$.

**Backward factor.** In (4) of [the adjoint calculation](adjoint.md)
write $t_i=\sum_l A_{i,l}t_{i+l}$. At $k=1$ the first two coefficients
are
$$
\begin{aligned}
 A_{i,1}&=1-\frac{\alpha i+u}{i+u}(i+1)^{-d},\\
 A_{i,2}&=-\frac{u(m-i-1)}{(i+u)(i+1+u)}(i+1)^{-d}
       \left(i+2u-(\alpha i+2u)(2/(i+2))^d\right).
\end{aligned}
$$
The second coefficient is taken to be zero for $i=m-1$.
The absolute value of the bracket in the general coefficient is at
most $i+l$ and $\binom{i+l-1}{l-1}\ge l$. For $l\ge3$ we have
$\binom{i+l-1}{l-1}\ge (i+1)(i+2)l/6$ by taking ratios from $l=3$.
Consequently (3) gives
$$
 \sum_{l\ge3}|A_{i,l}|\le2m^2\left(\frac{2}{(i+1)(i+2)}\right)^d.
$$
Also $|A_{i,1}-1|+|A_{i,2}|\le(1+2m)(i+1)^{-d}$. Together these
bounds are at most $4m(i+1)^{-d}$. Multiplying the resulting row
bounds gives $\sup|t_i|\le\exp(4m^2 2^{-d})<2$ and telescoping gives
$|t_i-1|\le8m^2(i+1)^{-d}$.

In $t_i-t_{i+1}$ replace $t_{i+1},t_{i+2}$ by 1 and drop the term
with $(2/(i+2))^d$ and the terms $l\ge3$. The resulting expression is
$-(i+1)^{-d}U(i)$. The error for this step is at most
$$
 (4m^2+2m+32m^3)\left(\frac2{(i+1)(i+2)}\right)^d .
$$
For $j\le i$, $2j/((i+1)(i+2))\le\omega_j$. Telescoping proves
the second sum in (5) with weighted error at most $40m^4\omega_j^d$.
Finally $j^d |(c_j-1)(t_j-1)|\le32m^4\omega_j^d$ by (4). This
proves (5).

## 4. Which contribution is left after addition?

Put
$$
 \mathcal D f=\sum_{j=1}^m(-1)^{j-1}\binom r{j-1} f(j),\quad
 P=\mathcal D(z^d H(z))=\frac{u\alpha^{d+2}r!}{\prod_{j=1}^m(j-\alpha)} .
$$
Indeed $d+1<r$ kills the polynomial quotient, and the rest follows by
partial fractions. In particular $0<P\le2\alpha^{d+2}/m$.
Define
$$
 \Phi(z)=H(z)\left[
 R(z)+\sum_{l\ge1}\left(\frac z{z+l}\right)^d
             \{R(z+l)+U(z+l-1)\}\right].
$$
Extending the two finite sums in (5) to infinity contributes the same
scalar at each starting point before multiplication by $j^d H(j)$.
Precisely, with
$$
 A=1+\sum_{n\ge m}n^{-d}R(n)+\sum_{n\ge m+1}n^{-d}U(n-1),
$$
(2) of [the adjoint calculation](adjoint.md) becomes
$$
 \frac ZC=AP+1+2^{-d}w-(m-1)H(2)w-\mathcal D\Phi+E,\qquad
 |E|\le100m^5 m^{-13}.                                         \tag{6}
$$
This follows from $H(1)=1,\ H(j)\le j$ and (2), (5). Here $|A|<2$
by $|R(n)|+|U(n-1)|\le10$ for $n\ge m$ and the integral bound for
$\sum n^{-d}$. The minus sign on $H(2)w$ is the sign at the second
node in $\mathcal D$.

## 5. Contour estimate

For context the argument is a Nörlund–Rice integral as in
[Flajolet and Sedgewick, *Mellin transforms and asymptotics: finite
differences and Rice's integrals* (1995)](https://doi.org/10.1016/0304-3975(94)00281-M).
We give the details because both the function and the contour depend
on the parameters. Let
$$
 K_m(z)=\frac{r!}{\prod_{j=1}^m(j-z)},\qquad x=2\alpha.
$$
In $\Re z\ge x$ the series in $\Phi$ converges locally uniformly and
is analytic except for the displayed rational poles. Only $1+\alpha$
lies to the right of $x$. It is a pole of $R$ with residue $-u\alpha^2$.
The other poles of $K_m\Phi$ are at most simple at $1,\ldots,m$,
with residues $-(-1)^{j-1}\binom r{j-1}\Phi(j)$. For $\Re z\ge x$
and $l\ge1$,
$$
 |R(z+l)|\le4,\qquad |U(z+l-1)|\le1+2(1+m).
$$
For the first bound write $y=z+l$. Use
$|y-1-2\alpha|\le2|y-1-\alpha|$, $|y-1|\le|y-\alpha|$ and
$|1-\alpha y|\le2|y-\alpha|$. For the second use
$|\alpha(y-1)+u|\le|y-\alpha|$, $|y-1+2u|\le2|y-\alpha|$ and
$|m-y|\le(m+1)|y+u|$.
As $|z+l|^2\ge |z|^2+l^2$,
$$
 \sum_{l\ge1}|z/(z+l)|^d
 \le\frac{2|z|^2}{d-2}\sum_{l\ge1}\frac1{1+l^2/|z|^2}
 \le\frac{\pi|z|^3}{d-2}.
$$
Here we used $(1+t)^{d/2-1}\ge(d/2-1)t$ and a decreasing integral.
Thus the integral on a large right semicircle tends to zero, since
$\Phi$ grows at most as a fourth power there for fixed $m,d$.
The residue at $1+\alpha$ in the product is bounded by $2\alpha$,
using $|K_m(1+\alpha)|=1/(\alpha b_m)$. We obtain
$$
 |\mathcal D\Phi|\le2\alpha+
  \frac1\pi\int_0^\infty |K_m(x+iy)\Phi(x+iy)|\,dy .             \tag{7}
$$
On the vertical line, $|H(z)|\le2|z|$ and
$|H(z)R(z)|\le9(1+|z|)$, by $|z|/|z-\alpha|\le2$ and
$|z-1-2\alpha|/|z-1-\alpha|\le1/(1-\alpha)$.
The series part of $\Phi$ costs at most $6\pi m|z|^4/(d-2)$.
Moreover
$$
 |K_m(x+iy)|\le\frac2m\prod_{j=1}^{m}(1+y^2/j^2)^{-1/2}.
$$
This uses $\prod_{j=1}^m(1-x/j)\ge1-x(1+v)>1/2$. The product is
bounded by $(1+y^2/9)^{-3}$ using its first six factors, or by
$(1+y^2/16)^{-4}$ using eight. Indeed the geometric mean of
$1+y^2/j^2$ for $1\le j\le k$ is at least $1+y^2/(k!)^{2/k}$
by convexity of $\log(1+\exp t)$.
The two integrals needed are
$$
 \int_0^\infty\frac{1+y^2}{(1+y^2/9)^3}\,dy=\frac{9\pi}{4}<8,\qquad
 \int_0^\infty\frac{(1+y^2)^2}{(1+y^2/16)^4}\,dy
                 =\frac{293\pi}{8}<116 .
$$
They follow by $y=3\tan t$ or $4\tan t$. Since $1+|z|\le2(1+y^2)$,
(7) gives
$$
 |\mathcal D\Phi|\le2\alpha+\frac{288}{m\pi}+\frac{1392}{d-2}.
$$
Substitute in (6). The remaining terms $|AP|+2^{-d}w+|E|$ are
less than $1/m$, proving (1). In fact $H(2)w>0.96$ and
$1600/(d-2)<6$, so the sign is strict with room to spare.
Finally $C=1+O(m^2 2^{-d})$ by (4), and
$H(2)w=1-2\alpha+O(\alpha^2)$, giving the stated expansion.

The proof applies to $b=2a+1$ in the indicated range. Neither sign
nor nonvanishing at the fixed pair $(3,5)$ follows by a limit in
the weights.
