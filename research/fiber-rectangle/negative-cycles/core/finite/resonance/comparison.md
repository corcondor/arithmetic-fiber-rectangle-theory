# Comparing the error integral to the principal finite difference

Use the standing assumptions of [logarithmic.md](logarithmic.md).
In particular $512\log m\le d<m,\ T<12m$. Write
$$
 G(z)=\frac{\Gamma(z-\alpha)\Gamma(1+\beta)}
               {\Gamma(z+\beta)\Gamma(1-\alpha)},\quad
 f(z)=z^T G(z),\quad
 K_m(z)=\frac{(m-1)!}{\prod_{j=1}^m(j-z)},\quad
 P=\mathcal D_m f.
$$
Consider the first three cases of (1) there. We prove the stated
sign of $P$ and the following two estimates:
$$
 |f(j)|\le m^{20j}|P|\quad(1\le j\le m),\qquad
 \int_{\mathcal C_q}|K_m(z) f(z)|\,|dz|
                \le m^{160q}|P|\quad(1\le12q<m),                 \tag{1}
$$
where $q$ is a positive integer. The estimates need not hold in
the fourth case.

## 1. The contour

Put $h=8q$, $x=h+1/2$. Use the vertical segment at $x$ from
$-ih$ to $ih$ relative to $x$ and the two rays to the left from
its endpoints. Close to the right along $|z|=R_*>m$ through the
positive axis. This encloses the integer nodes $j>h$ and leaves
all real points $\le h$ outside. In the first and third cases
take the limit as $R_*\to\infty$, so only the segment and the rays
remain in (1). In the second use the finite circle specified in
[three.md](three.md). Because $12q<m$, the segment lies strictly inside the circle:
$x^2+h^2<144q^2<m^2$. Thus the rays run left to their intersections
with the circle, and the contour is simple.

On the segment and rays set $R=|z|$ and use
$$
 |K_m(z)|\le m^{105q} K_m(-R).                                  \tag{2}
$$
For $\Re z\le0$ the ratio of the $j$-th factors is at most
$1+h/j$. For $0\le\Re z\le x$ we have $R\le2x$. For
$j\le2x$ bound $(j+R)/|j-z|$ by $8x\le m^2$ using the distance
$1/2$; for $j>2x$ it is at most $1+6x/j$. The product is at most
$m^{4x}\exp(6x(1+\log m))\le m^{105q}$. The total length
projecting to any interval of radii of width one is at most
$10m$ (the positive part is bounded, and the negative half of
each ray has coordinate $-\sqrt{R^2-h^2}$).

## 2. Negative terminal difference

Write $Q=-T\ge2$, $c=-\beta=(Q+2)/s<1$. For real $z\ge1$,
$G(z)/(z-c)$ is a positive multiple of
$\mathrm B(z-\alpha,1-Q/s)$ with mass $1/(1-c)$ at $z=1$.
The binomial expansion of the beta integral also extends this ratio
as a sum of positive multiples of $1/(z-\alpha+l)$, $l\ge0$.
Thus on the contour
$$
 |G(z)|\le m^3(1+R)^2 .
$$
Indeed the ratios of the denominators at $1$ and at $z$ are at
most $2+R$, using $|z-\alpha+l|\ge1$ along the segment and rays,
and on the closing arc of sufficiently large radius. Also
$1/(1-c)=s/e\le m$.
For $t\in[0,1]$ let $A_j(t)$ be the expectation of
$(1-tU_1\cdots U_j)^r$ under independent uniforms on $[0,1]$.
Then $P$ is the integral of $A_{Q-1}-cA_Q$ against the positive
beta density just specified, since $j^{-l}$ is the $(j-1)$st
moment of the product of $l$ uniforms. Each $A_j$ for $j\ge1$ is
at least $1/m$.

If $Q\ge1+\log_2(4m^2)$, then
$A_{Q-1}\ge1-r2^{1-Q}\ge1-1/s$, so the integrand is at least $1/s$.
Otherwise use
$$
 \frac{A_{j+1}}{A_j}\le \frac{2(j+\log m)+3}j,\qquad j\ge1.
$$
Indeed the ratio is the mean of $y$ divided by $j$ under density
proportional to $e^{-y}y^{j-1}(1-te^{-y})^r$ on $[0,\infty)$.
For $y\ge 2(j+\log m)$ its logarithmic derivative is at most
$-1+(j-1)/y+r/(e^y-1)<-1/3$. The conditional mean excess
above that point is therefore at most three by integrating the
survival function. This proves the bound. Since $Q<4\log m$,
$cA_Q/A_{Q-1}<1/2$ by $d\ge512\log m$. We conclude
$P\ge1/(2m)$ in both cases. The integer estimate uses
$G(j)\le s j$ (bound the factors $l/(l-c)$ for $l\ge2$ by
$l/(l-1)$). The integral bound follows from (2),
$K_m(-R)\le2/(1+R)^2$ and $T\le-2$. These estimates also make
the integral on the closing arc tend to zero using $K_m(z)=O_m(R^{-m})$.

## 3. Positive terminal difference

Take $D=K-1$, $\theta=\delta-D\in(0,1]$, $c_i=i-\alpha$.
The beta integral gives the continuation
$$
 G(z)=\frac{A}{\prod_{i<D}(z+c_i)}
             \sum_{l\ge0}\frac{u_l}{z+c_D+l},\quad
 A=\frac{(\theta)_D}{\mathrm B(1-\alpha,\delta)},\quad
 u_l=\frac{(1-\theta)_l}{l!},                                   \tag{3}
$$
where products indexed by $i$ start at zero. The $l=0$ term
is $Ag_0(z)$ with $g_0(z)=1/\prod_{i=0}^D(z+c_i)$.
Use $1/s\le\theta\le1$, $\mathrm B(1-\alpha,\delta)\le4s$
by splitting the integral at $1/2$, and hence $A\ge m^{-3}$.
We have $u_l\le(l+1)^{-\theta}$ by multiplying $1-\theta/i$.
At points on the contour with $R\le 2m^2$,
$$
 |G(z)|\le m^{10} A |g_0(z)|.                                  \tag{4}
$$
Indeed the denominators in (3) are at least one in modulus, and
for $l\ge 6m^2$ at least $l/2$. Bound the first block by its length
and the rest by $2(1+1/\theta)$, then multiply by $|z+c_D|$.
On an unbounded closing arc the same denominator bound follows
since $|\Im z|\ge h$ on its left half and the right half has
$\Re z\ge0$ and $R$ large.

### 3a. $T\ge r+K$

Every summand $z^T/\prod_{i=0}^{K-1}(z+c'_i)$ in (3), with the
last shift increased by $l$, has strictly positive $r$-th derivative
on $[1,m]$. Here is the calculation. At $y\in[1,m]$ the derivative
after a positive scaling is
$$
 [t^r](1+t)^{T-K}\prod_i(1-p_i t/(1+t))^{-1},
 \qquad p_i=c'_i/(y+c'_i).
$$
At most one $p_i$ is negative, with modulus at most $1/3$.
For fixed degree $j\le r$ in the nonnegative factors the coefficient
of its power $l'$ is $\binom{T-K-j-l'}{r-j-l'}$, nonincreasing
in $l'$. At least half of the term of degree zero in that factor
therefore remains. Integrating the derivative on the unit $r$-cube
at $y=1+\sum t_i$ proves the sign. In particular, keeping $l=0$
and applying [the three-variable lemma](three.md) gives
$$
 (-1)^rP\ge A r!h_n/2\ge A e^{-m}m^{T-K}/2,\qquad n=T-r-K.
$$
At integers $G(j)\le1$. For $j\le m/4$ use
$2m^{K+3}\exp(m)4^{-T}<1$. For $j>m/4$ the same estimate without
$4^{-T}$ is below $m^{20j}$. This proves the first estimate of (1).

On the circle $R=R_*$ of [three.md](three.md), use (4) and
$|K_m(z)z^T g_0(z)|\le r!R_*^{n-1}H(1/R_*)$. By the coefficient
estimate (2) there, the integral on the arc costs at most $m^{14}|P|$.
On the rays and segment $R\le R_*$ use
$$
 \prod_{j=1}^m\frac R{j+R}\prod_{i=0}^D\frac R{|z+c_i|}\le1.       \tag{5}
$$
For $R\ge2K$, pair each $c_i$ with a distinct $j\ge m/2$.
For $c_i>0$ use $(1+j/R)(1-c_i/R)\ge1$; for $c_0<0$
use $|z+c_0|\ge R-\alpha$ and the same estimate with $\alpha$.
If $R<2K$ the second product is at most $(2K)^K$ and at least
$\lfloor m/2\rfloor$ first factors are at most $1/2$. This suffices
because $K\log m\le m/32$. Thus (2), (4), (5) bound the integrand
by $m^{105q+10}A r!R^{n-1}$. If $n=0$ use $R\ge1$; if $n>0$
use $R^{n-1}\le R_*^{n-1}$ and $R_*^n\le\exp(1) h_n$ from
the decreasing quotients of $h_l$. The total length is below $20m^2$.
This gives (1) in this case.

### 3b. $0<T<r+K$ and $\delta$ is nonintegral

Here $0<\theta<1$. As in
[the previous proof, §3](../weightflow/localized.md), put
$$
 a_k=\frac{1}{\mathrm B(1-\alpha,\delta)}
                \prod_{i=1}^k\frac{|i-\delta|}{i},\qquad
 t_k=a_k|k-\alpha|^T K_m(\alpha-k).
$$
Partial fractions give
$$
 P=\sum_{k=0}^{D-1}(-1)^k t_k+(-1)^D\sum_{k\ge D} t_k .           \tag{6}
$$
For clarity, first expand $(1-t)^{\delta-1}$ in the beta integral,
which gives coefficients $(1-\delta)_k/k!$. Divide $z^T$ by
$z+k-\alpha$. The alternating sum of the polynomial quotient
has degree at most $T-1-r\le D-1$ in $k$. Its contribution vanishes
because the moments through that degree are zero: apply powers of
$t\,d/dt$ to $(1-t)^{\delta-1}$ and let $t\uparrow1$.
These moments converge absolutely since the unsigned coefficients are
$O_\delta(k^{-\delta})$ by the product formula. A negative degree
here means the quotient sum was already zero. The remainder gives
(6), since $T$ is even and $T-m-\delta\le-1-\theta$.

The initial segment costs at most $t_{2K}/2$ if $D\ge1$. Indeed
$\mathrm B(1-\alpha,\delta)a_k\le2^K$ there, while for $k\ge K$
$$
 a_k=A\,\frac{u_{k-D}}{k(k-1)\cdots(k-D+1)}
       \ \ge\ m^{-5}k^{-K}.                                     \tag{7}
$$
Use $u_l\ge(1-\theta)/l\ge1/(sl)$ for $l\ge1$.
Also $1/\mathrm B(1-\alpha,\delta)\le 2m$ by integration over
$0<t<1/m$ (here $\delta\le m/(32\log m)$), and
$K_m(\alpha-k)\ge m^{-1}\binom{m+k}k^{-1}$ at nonnegative
integers $k$. Now $|k-\alpha|/(2K-\alpha)\le1/2$ on the initial
segment, so the ratio of its sum to $t_{2K}$ is at most
$m^{10K+10}2^{-T}<1/2$: here $K\ge2$ and $T\ge (K-1)s$.
It follows that $\operatorname{sgn}P=(-1)^D$ and
$\sum_{k\ge D}t_k\le2|P|$.

For $j\ge D$ use $k=j+1$ in (7). Then $k-\alpha\ge j$,
$k\le m+1$, and $\binom{m+k}k\le m^{2k}$. Thus
$j^T\le2m^{6+4k}|P|\le m^{20j}|P|$.
For $j<D$ use $k=2K$ and $j/(2K-\alpha)<1/2$ as above.
These bounds prove the integer estimate since $G(j)\le1$.

To estimate the integral we need a bound **uniform in the length of
the tail**. On the segment and rays with $R\ge D$ let
$k=\lceil R+\alpha\rceil$, $b=k-D\ge1$. Then
$$
 |G(z)|\le m^6 (1+\log(k+1))\,a_k .                              \tag{8}
$$
In fact, compare (3) with (7). The product of the $D$ ratios
$(k-i)/|z+c_i|$ is at most $2k/b\le2(D+1)$.
For $i\ge1$ use $|z+c_i|\ge k-i-1$. At $i=0$ use
$R-\alpha\ge k-1-2\alpha\ge (k-1)/2$, since $k\ge9$.
The resulting product telescopes.
For the remaining series, $|z+c_D+l|\ge1$ and
$|z+c_D+l|\ge|l-b|-2$ by the reverse triangle inequality.
Thus its reciprocal is at most $4/(1+|l-b|)$.
The term $l=0$ divided by $u_b$ costs at most $4s$, and for
$1\le l\le b$ use $u_l/u_b\le b/l$. The sum of
$b/(l(1+b-l))$ is at most $2(1+\log b)$.
For $b<l\le2b$ use $u_l/u_b\le1$.
Above $2b$ use $u_l/u_b\le((b+1)/(l+1))^\theta$,
which costs at most $32/\theta$ after summing. This proves (8).
Because $R\le k-\alpha<R+1$, the ratio
$K_m(-R)/K_m(\alpha-k)$ is at most $m+1$. By (2) and the
length estimate, the portion $R\ge D$ costs at most
$$
 m^{105q+11}\sum_{k\ge K}(1+\log(k+1))t_k .
$$
To control the logarithm put $B=m^3$. For $k\ge B$ one has
$$
 \log(t_{k+1}/t_k)
 \le-\frac{\delta}{k+1}+\frac T{k-\alpha}-\frac m{k+m+1-\alpha}
 \le-\frac{1+\theta}k+\frac{3m^2}{k^2}.
$$
The first inequality follows directly from consecutive factors.
Consequently $t_k\le2t_B(B/k)^{1+\theta}$ for $k\ge B$.
Integrating $(B/x)^{1+\theta}(1+\log(2x))$ from $B$ gives
$B((1+\log(2B))/\theta+1/\theta^2)$. Since
$\theta\ge1/s$ and $\sum_{k\ge D}t_k\le2|P|$, the full logarithmic
sum is at most $m^8 |P|$.

If $R<D$, (4) bounds $|G(z)|$ by $m^{10}A$ since all the
denominators have modulus at least one. Compare directly with the
$2K$ term using $A/a_{2K}\le s(2K)^{D+1}$ from (7) and
$R/(2K-\alpha)<1/2$. Even including (2) and a length of $10m$
the cost is at most $m^{105q+10K+20}2^{-T}|P|<m^{105q}|P|$
when this part occurs.

Finally the integral on a closing arc tends to zero. Indeed (8)
also holds on such arcs of sufficiently large radius: the same
denominator lower bounds apply. As $R\to\infty$ for fixed $m,d,T$,
$a_k=O(k^{-\delta})$, giving a bound
$O(R^{1+T-m-\delta}\log R)$ for the integral, which tends to zero.
This completes (1).
