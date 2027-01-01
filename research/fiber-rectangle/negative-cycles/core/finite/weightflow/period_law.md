# The return time gives a positive measure, with a sharp threshold

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed proof. This concerns the **mean-field return time** on the
original Catalan lattice in [moving.md](moving.md), with a variable
protocol scale. It is independent of the arithmetic assumptions
on numerical periods. The measure below is different from the positive
measure in the variable-column tunnelling model.

## 1. Statement

Take $y(t)(1-y(t))=t$, $y(0)=0$, $F(t)=y(t)/t$. For any real $c>0$ let
$$
 \lambda=\frac{y(ct^2)}{y(t)},\qquad
 \sum_{n\ge0}p_n(c)t^n=
 \frac{(2/\pi)K_{\rm par}(\lambda)-1}{ct/4}.
$$
Use the analytic germ at zero. In particular $p_n(16)=P_n$
of the integral period theorem.

**Theorem.**

* The sequence is the moment sequence of a positive measure on
  the real line **if and only if** $c\ge4$. When it exists the
  measure is unique, has mass one and support exactly
  $[-2\sqrt c,c]$. In particular it is never supported on a half-line
  of nonnegative numbers.
* For $c\ge16$, all $p_n$ are strictly positive and strictly
  log-convex. The ratios increase strictly from $9c/16-1$ to $c$.
  At $c=16$ this implies $p_n\ge8^n$, with equality only at $n=0,1$.
* For fixed $c>4$ the endpoint law gives
  $$
   p_n(c)=\frac{4c^n}{\pi(n+1)}
          \left(1-\frac{1+(1-4/c)^{-1/2}}{8(n+2)}
                    +O_c(n^{-2})\right).                       \tag{1}
  $$
  In particular $4\cdot16^n/((n+1)P_n)\to\pi$.

The last limit does not assert a good irrationality measure.
Even positivity of these period coefficients cannot determine the
sign of their **difference** with the earlier terms in the bracket
polynomial.

## 2. Two arcsine variables and a Cauchy transform

Let $S=cB_1B_2$ with independent arcsine variables on $(0,1)$ of
density $1/(\pi\sqrt{u(1-u)})$. Let $\sigma$ be the law of $S$
weighted by $4S/c$. It has mass one since $\mathbb E B_i=1/2$.
The elementary beta integral gives $\mathbb E B_i^k=\binom{2k}k/4^k$.
The elliptic expansion thus reads
$(2/\pi)K_{\rm par}(\lambda)=\mathbb E(1-\lambda S/c)^{-1}$.
Setting $t=1/z$ and using $F(t)^{-1}=1-y(t)$ gives
$$
 \begin{aligned}
 H(z)&=\sum_{n\ge0}\frac{p_n(c)}{z^{n+1}}
        =\int_0^c\frac{d\sigma(s)}{U(z)-s},\\
 U(z)&=\frac c{\lambda(1/z)}
      =\frac{z-\sqrt{z(z-4)}}2\cdot
        \frac{z+\sqrt{z^2-4c}}2.                              \tag{2}
 \end{aligned}
$$
Each square root is asymptotic to $z$ at infinity.

Suppose $c\ge4$ and write $a=2\sqrt c$. The cut $[0,4]$ of the
first factor lies in the cut $[-a,a]$ of the second. Off the former
interval, but inside the latter, the first factor has positive real
value and the second positive upper boundary imaginary part. For
$0<x<4$ we have
$$
 \operatorname{Im}U(x+i0)=
 \frac x4\big(\sqrt{4c-x^2}-\sqrt{x(4-x)}\big)>0.
$$
Hence, by a contour around the slit and $U(z)=z+1+O(1/z)$,
$$
 U(z)=z+1-\int_{-a}^a\frac{d\rho(x)}{z-x},\qquad
 d\rho(x)=\pi^{-1}\operatorname{Im}U(x+i0)\,dx.                 \tag{3}
$$
The boundary branches are bounded, so the small arcs contribute
nothing at the branch points. In particular $U$ maps the upper
half-plane to itself.

For each $s\in[0,c]$ the reciprocal $1/(U(z)-s)$ has a concrete
spectral realization. On $\mathbb C\oplus L^2(\rho)$ take the
bounded self-adjoint operator
$$
 A_s=\begin{pmatrix}
            s-1&\langle1,\cdot\rangle\\
            1&M_x
       \end{pmatrix}.
$$
The Schur complement in $z-A_s$ at the first coordinate gives
exactly this reciprocal. The spectral theorem and averaging
give a probability measure $\mu$ for $H$. In both real exterior
intervals $U'(x)>0$ by (3). To the left $U(x)<0$, and
$U(c)=c$ because $y(c/c^2)=y(1/c)$, with the endpoint read by
continuity when $c=4$. Thus there is no spectrum contributing
outside $[-a,c]$. Inside $(-a,a)$ away from the finitely many
branch points, (2) has strictly negative upper imaginary part.
This gives positive measure on every open subinterval there.
For $a<x<c$, an exterior eigenvalue for $s=U(x)$ has mass
$1/U'(x)$ at the first coordinate. Change of variable in the
average therefore gives the density $g_c(U(x))$, where $g_c$
is the strictly positive density of $\sigma$ on $(0,c)$.
This proves the full support assertion. Compact support also
implies uniqueness: the even moments force any representing
measure into $[-c,c]$, where polynomials are dense.

For $0<c<4$ a hypothetical positive measure would have compact
support by the exponential bound on the analytic coefficients
and the even moment argument. Its Cauchy transform must have
negative imaginary part throughout the upper half-plane. For real
$x\ge4$, $U(x)\ge(x+\sqrt{x^2-4c})/2$; in fact $U(x)>c$.
To see the latter write $U(x)=xF(1/x)/F(c/x^2)$ and use
$c/x^2<1/x$. Continue (2) from infinity along this ray and then
just above 4. For $2\sqrt c<x<4$ close to 4 the first factor
has negative imaginary part, the second is real positive and
$U(4)=4+2\sqrt{4-c}>c$. Hence the continued transform has
**positive** imaginary part just above that interval, a contradiction.
This proves necessity.

## 3. Endpoint and signs

The product-density rule and the change from $s/c$ to 1 on a
linear interval give, with $v=s/c$,
$$
 g_c(s)=\frac4{c\pi^2}\int_0^1
          \frac{\sqrt v}{\sqrt{v+(1-v)u}}\frac{du}{\sqrt{u(1-u)}} .
$$
In particular $g_c(c)=4/(c\pi)$ and $g_c'(c)=g_c(c)/(4c)$.
For $c>4$ the right endpoint is strictly farther from zero than
the left one. There is no atom at $c$, since the only possible
$s=c$ has zero mass. Differentiating (2) at $c$ gives
$U'(c)=(1+(1-4/c)^{-1/2})/2$. Integrate the first-order Taylor
expansion of $g_c(U(x))$ near $c$ against $x^n$. The integrals
of $1$ and $c-x$ on $[0,c]$ are $c^{n+1}/(n+1)$ and
$c^{n+2}/((n+1)(n+2))$, respectively, after weighting by $x^n$.
The second-order remainder is $O_c(c^n/n^3)$, and the rest of
the support contributes exponentially less. This gives (1).

Rescale the measure by $x\mapsto16x/c$ and set $z=4/\sqrt c$ for
the rest of the proof. Its moments $b_n=(16/c)^np_n(c)$ have
support $[-8z,16]$, with $0<z\le1$ if $c\ge16$. Since
$b_1=9-z^2\ge8$, for $k\ge1$ the pointwise inequality
$$
           (x-8)(x^{2k}-8^{2k})\ge0
$$
on this interval gives $b_{2k+1}>8 b_{2k}$. Here strictness uses
full support. The even moments are positive. Strict Cauchy–Schwarz
gives $b_{n+1}^2<b_n b_{n+2}$ whenever $n$ is even.

## 4. Strict log-convexity also at the other parity

For $n=1,3,5,7,9,11$ the following is a **finite polynomial
certificate** on the full real interval $0\le z\le1$. Take
$$
 B_n(z)=\big(b_n-\mathbf1_{n=11}(8z)^{11}\big)b_{n+2}-b_{n+1}^2.
$$
All its Bernstein coefficients are positive. The table gives the
degree and smallest coefficient.

|$n$|degree|minimum|
|---:|---:|---:|
|1|8|79|
|3|16|4654069|
|5|24|130598647382|
|7|32|3745783555921037|
|9|40|118213243327921304645|
|11|48|652604987145533928004000|

Here is a finite-sum specification of the certificate. If
$u_{k,j}=[t^j](1-y)^k$, then $u_{k,0}=1$,
$u_{k,j}=u_{k-1,j}-u_{k-2,j-1}$ for $k\ge2,j\ge1$, and
$u_{1,j}=-\mathrm{Cat}_{j-1}$ for $j>0$. Expand
$$
 b_n=\sum_{k=1}^{n+1}q_k
      \sum_{2i\le n+1-k}
       16^i\frac{k}{k+2i}\binom{k+2i}i\,
       u_{k,n+1-k-2i}\, z^{2(n+1-k-i)}.
$$
This follows from (1) of [moving.md](moving.md) after rescaling
and Lagrange inversion for $F^k$. For a polynomial $B$ of degree
$d$, form $\sum_{i=0}^j [z^i]B\,\binom ji/\binom di$ for each
$0\le j\le d$. These are its coefficients in the nonnegative
basis $\binom dj z^j(1-z)^{d-j}$ summing to one.
[period_law.py](period_law.py) uses rational arithmetic throughout.

Now take odd $n\ge11$ and put $b=b_{n+1}/b_n>8$ by the even-$n$
inequality and the lower bound for odd moments just proved. For
$x$ outside $(0,8z)$ in the support, one has
$x^n\ge(8z)^{n-11}x^{11}$. On $(0,8z)$,
$x^{11}(x-b)^2\le(8z)^{11}b^2$. Hence, writing $\tilde\mu$ for the
rescaled measure,
$$
 \int x^n(x-b)^2d\tilde\mu
 \ge (8z)^{n-11}
       \left((b_{11}-(8z)^{11})b^2-2b_{12}b+b_{13}\right)>0.
$$
The last quadratic is positive definite by the last certificate.
This proves $b_n b_{n+2}-b_{n+1}^2>0$ and completes the proof.
The first ratio and the limit follow from $b_1$ and (1).

All unshifted Hankel matrices are strictly positive definite by
full support. One must not assert the same for all shifts. At
$c=16$ the determinant of $(p_{1+i+j})_{0\le i,j\le2}$ is
$-10587359$. Thus even strictly increasing ratios do not imply
a measure supported on $[0,16]$.

[Exact output](period_law.txt) · [binary equality and parity](period_bits.md).
