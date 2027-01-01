# Pairing each negative variable with two positive ones

This is a lemma for the [logarithmic bound](logarithmic.md).
It concerns ordinary real sequences. We give a proof to make
the coefficient estimate independent of any period assumption.

## A three-variable lemma

For $x,y>0$, $c\ge0$ and $c/x+c/y\le1$ the coefficients of
$$
 \frac1{(1-xw)(1-yw)(1+cw)}
$$
are positive and log-concave. Positivity follows by first pairing
$c$ with $x$ and expanding a finite geometric progression.
Writing $h_n$ for the complete homogeneous polynomial, $h_{-1}=0$,
one has
$$
 h_n(x,y,z)^2-h_{n-1}(x,y,z)h_{n+1}(x,y,z)
                         =h_n(xy,xz,yz).                         \tag{1}
$$
This is the two-row Jacobi–Trudi identity in three variables.
For a direct verification, assume distinct nonzero variables
and insert $h_n=\sum_{\rm cyc}x^{n+2}/((x-y)(x-z))$.
The cross term for $x,y$ is $(xy)^{n+1}/((x-z)(y-z))$,
exactly the partial fraction term of $h_n(xy,xz,yz)$.
Polynomial continuation removes the restriction.
At $z=-c$ the right hand side divided by $(xy)^n$ becomes
$\sum_{j=0}^n(-1)^j h_j(c/x,c/y)$. Its unsigned summands are
nonincreasing since $h_{j+1}(p,q)\le(p+q)h_j(p,q)$ for $p,q\ge0$.
This proves the assertion.

Convolution preserves log-concavity of positive sequences on
the nonnegative integers. Indeed their lower triangular Toeplitz
matrices have nonnegative minors of order two by decreasing
successive quotients (and zeros above the diagonal). Apply
Cauchy–Binet to each finite section of the product.

## Matching an integral to one coefficient

Under the hypotheses of [the theorem](logarithmic.md), suppose
$T>0$ and $T\ge r+K$. Let $c_i=i-\alpha$ for $0\le i<K$,
$n=T-r-K\ge0$, and define
$$
 H(w)=\frac1{\prod_{j=1}^m(1-jw)\prod_{i=0}^{K-1}(1+c_iw)}
            =\sum_{l\ge0}h_l w^l,\qquad
 g_0(z)=\frac1{\prod_{i=0}^{K-1}(z+c_i)}.
$$
We have $K\le m/(32\log m)$. Pair each of the $K-1$ positive
$c_i$ with two distinct integers in $[m/2,m-1]$, without reuse.
The three-variable criterion applies. All unused factors including
$(1-\alpha w)^{-1}$ have positive log-concave coefficients.
The product therefore has the same property. The unused factor
$(1-mw)^{-1}$ gives $h_l\ge m^l$ and $h_{l+1}\ge m h_l$.
Also $h_1\le m^2$.

Choose
$$
 R_*=\left(1+\frac1{n+1}\right)\frac{h_{n+1}}{h_n}.
$$
Then $m<R_*\le2m^2$, and
$$
 H(1/R_*)\le \exp(1)(n+2)\, h_n R_*^{-n}.                         \tag{2}
$$
Indeed the terms $h_l(h_n/h_{n+1})^l$ attain their maximum at
$n$, by the ratio test. Multiply them by $((n+1)/(n+2))^l$
and sum the resulting geometric majorant. The rescaling cost at
index $n$ is at most $\exp(1)$.

Write $K_m(z)=r!/\prod_{j=1}^m(j-z)$. On $|z|=R_*$ the absolute
value of $K_m(z)z^Tg_0(z)$ is at most
$r!R_*^{n-1}H(1/R_*)$ by nonnegativity. We also claim
$$
 (-1)^r\mathcal D_m(z^T g_0(z))\ge r!h_n/2 .                     \tag{3}
$$
The coefficient of $z^{-1}$ in the expansion of the product at
infinity is $(-1)^m r!h_n$. The sum of the residues at the positive
integers is $-\mathcal D_m(z^T g_0(z))$.
At each of the other $K$ poles $-c_i$ the residue has absolute
value at most $2K^T/m$, since $|K_m(-c_i)|\le2/m$ and
the other differences have product $i!(K-1-i)!$ in modulus.
The resulting ratio to $r!h_n$ is at most
$$
 \frac{2K^{T+1}}{m\,r!\,m^n}
 \le 2 K^{K+1}\exp(m)(K/m)^{m-1+n} < 1/2 .
$$
For the last inequality use $K\log m\le m/32$ and $K/m<1/32$.
This proves (3).

## Bibliographical note

For the terminology of (1) see the
[Jacobi–Trudi identity](https://mathworld.wolfram.com/Jacobi-TrudiIdentity.html).
The two-by-two minor computation above also specifies exactly which
kind of positivity is needed. The application in this proof concerns
a finite rational function with negative as well as positive variables.
