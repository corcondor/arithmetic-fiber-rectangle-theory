# A local limit and equidistribution for the integer Lie coefficient

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed proof.
Shibahara proposed measuring how much information survives the
integer addition. The proof here uses Fourier analysis **twice**.
Low-frequency comparison of moments gives the central limit.
To resolve one specified integer, we also average the Fourier
transform of the high digits over the derivative at the low digits.

## 1. Statement

Use $m$ uniform up to $X$ in **any fixed arithmetic progression**,
$L=\lceil\log_2 X\rceil$, and the [notation of the joint limit](gaussian.md):
$$
 D=\nu_2(L_m)-3(m-1),\qquad
 E=\nu_2(c_m)-\nu_2(B_m),\qquad r=m-1,\quad s=m-\Lambda(m).
$$
The event $L_m=0$ counts as a separate symbol for $D$. Give $E$
a separate symbol if either term is infinite. For any of
$$
                   Z=D,\quad D+\nu_2(m),\quad D-E
$$
the following hold. In the last variable assign a separate symbol
at undefined values.

**Local limit.** Uniformly in the integer $a$,
$$
 \boxed{\quad
  \sqrt{\pi L}\Pr(Z=a)=e^{-a^2/L}+o(1).\quad}                    \tag{1}
$$
More precisely, insert $E\in H$ on the left and multiply the
main term on the right by $p_H$, the limiting frequency of that
event in this progression, for **any fixed set** $H$ of error values.
In particular
$$
 \#\{m\le X:\nu_2(L_m)=3(m-1)\}\sim
 \#\{m\le X:\nu_2(L_m)=3(m-1)-\nu_2(m)\}
       \sim \frac{X}{\sqrt{\pi\log_2 X}}.                         \tag{2}
$$
The two events overlap. Neither counts integer zeros of $L_m$.

**Residue classes.** For any fixed $q>1$ there is $\delta_q>0$ such
that uniformly in $a$ and $H$,
$$
 \Pr(Z\equiv a\bmod q,\ E\in H)
       =q^{-1}\Pr(E\in H)+O_{q,d}(X^{-\delta_q}),               \tag{3}
$$
where $d$ is the progression modulus. In particular the *actual*
$\nu_2(L_m)$ is equidistributed modulo every fixed $q$ (first
restrict to classes of $m$ modulo $q$). The statement uses the
finite-$X$ probability on the right, with no rate assumption on
the convergence to $p_H$.

## 2. Reduction to two high digit sums

Write $e(u)=e^{2\pi i u}$ and $[v]_j=v\bmod 2^j$ in $[0,2^j)$.
Two facts follow from [the precision proof](precision.md).

* With $t=\lfloor L/4\rfloor$ there exists a function of $[m]_t$
  alone equal to $E$ except on a set of probability $O(2^{-cL})$,
  for an absolute $c>0$ (implicit constants may depend on $d$).
  Indeed take $K_0=\lfloor L/10\rfloor$ in (1) and §2 there.
  The discarded fraction is $O(L^2 2^{-t})$ plus the tail for
  $U\ge K_0$. On a retained disk, the valuation of the truncated
  quotient is constant and is unchanged at each argument with
  $U<K_0$. The undefined events have the same exponential bound.
  Also $\nu_2(m)$ is determined there by the low digits except at
  $[m]_t=0$, of probability $O_d(2^{-t})$.
* For $1\le K\le L/10$ and $U<K$, the carry out of position
  $L+K$ is zero. The finite digit identity for a sum, with
  $r<2^L$, gives
  $$
           D=E+s_2([s]_{L+K})-s_2([s+r]_{L+K}).                \tag{4}
  $$
  The discarded probability here is $O_d(2^{-K}+2^{-cL})$.
  In (4) we also discard the undefined events.

We will prove, uniformly for $|\theta|\le1/2$ and **arbitrary**
complex weights $|w|\le1$ depending on $[m]_{\lceil 2L/3\rceil}$
and $E$,
$$
          |\mathbb E\, w\,e(\theta Z)|\ll_d 2^{-c_1 L\theta^2} . \tag{5}
$$
Take the exponential to be zero on undefined arguments. None of
the bounds depend on the choice of weights. This uniformity also
allows any integer displacement determined by the same low digits.

## 3. Digit Fourier estimates

On $\mathbb Z/2^n$ put $g(v)=e(\theta s_2([v]_n))$ and
$\widehat g(t)=2^{-n}\sum_v g(v)e(-tv/2^n)$. Write
$$
 F_n(t)=|\widehat g(t)|=\prod_{j=1}^n
                       |\cos\pi(\theta-t/2^j)|.
$$
The following elementary bounds will be used for both $\theta$
and $-\theta$. For $0\le l\le n$,
$$
 \sum_{t\equiv a\bmod 2^l} F_n(t)^2=F_l(a)^2,\qquad
 \sup_a F_l(a)\ll 2^{-c_2 l\theta^2},\qquad
 \sum_t F_n(t)\ll 2^{(1/2-\kappa)n}                              \tag{6}
$$
with absolute $c_2,\kappa>0$. The first identity follows by
splitting a node into its cosine and sine children. For the second,
pair consecutive factors. The two arguments modulo 1 are
$\theta-z$ and $\theta-2z$. Twice the first minus the second is
$\theta$, so the sum of their squared distances to integers is
at least $\theta^2/5$. Use $|\cos\pi x|\le\exp(-2\|x\|^2)$.
For the third, the two-step sum of the four absolute child
multipliers is **uniformly below 2**. Indeed their squares sum to
one. Equality would require both first children to have equal
weight, and both subsequent splits to be equal. The two arguments
of the subsequent splits differ by $1/4$, whereas the equal-split
arguments form $1/4+\frac12\mathbb Z$. Compactness gives a strict
gap. Iterate in blocks of two, with a factor at most $\sqrt2$ for a
remaining bit.

### Averaging over a varying odd slope

Let $k=\lceil 2L/3\rceil$, $n=L+K-k$ so that $n\le k$, and
take $u$ uniform in $0,\ldots,2^k-1$. The slope
$$
              A=s'(u)=1-8f'(u)
$$
uses the restricted series of [§2](gaussian.md).
We first show that for **each fixed** frequency $b$ modulo $2^n$
the following average, uniform in the two offsets, is small:
$$
 \mathbb E_u\sup_{v,w}
 \left|2^{-n}\sum_{x\bmod2^n}
      g(Ax+v)\overline{g((A+1)x+w)}\,e(-bx/2^n)\right|
                                      \ll 2^{-c_3 n\theta^2}.   \tag{7}
$$
Here $v,w$ in the supremum are offsets, unrelated to the weight
in (5). Fourier expansion bounds the inner expression by
$$
        \sum_{At+(A+1)z=b} F_n(t)\,F_n(-z).                    \tag{8}
$$
All congruences in (8) are modulo $2^n$. Take
$\alpha=\min(\kappa/4,1/64)$, $l=\lfloor\alpha n\rfloor$.
If $2^l\mid t+z$, then $z\equiv b$ and $t\equiv-b\bmod2^l$.
Each $z$ determines one $t$, and each $t$ has at most two $z$
since $\nu(A+1)=1$. Cauchy–Schwarz and (6) bound this part by
$\sqrt2 F_l(-b)^2$. This portion requires no averaging.

For the rest, the map $u\mapsto f''(u)/2$ is an isometry:
coefficientwise it is $1+3u$ plus twice a restricted integral
series, by $f\equiv x^3+x^2\bmod2$. Discard
$\nu(f''(u)/2)\ge l$, at cost $2^{-l}$ using the original
normalized sum, bounded by one. For fixed $t,z$ in the remaining
part, the congruence fixes $A$ modulo $2^j$, $j=n-\nu(t+z)>n-l$,
if solvable. This fixes $f'(u)$ modulo $2^{j-3}$. Within each
class modulo $2^{l+1}$ that meets the retained set, the divided
difference of $f'$ has valuation $\nu(f''(u))\le l$ by Taylor
expansion. Hence solutions in that class agree modulo
$2^{j-3-l}$. For large $n$ their total probability is at most
$2^{4+2l-j}$, since $k\ge n$. Multiply by the two sums of
absolute Fourier coefficients in (6). The contribution is
$O(2^{3l-2\kappa n})$. Combining both parts proves (7), enlarging
the constant for bounded $n$. We have not placed a supremum
over $b$ *inside* the expectation.

## 4. Completion without losing a logarithm

Take $K=1+\lfloor \epsilon L\theta^2\rfloor$ with a sufficiently
small fixed $\epsilon>0$, so $K\le L/10$ for large $L$. Write
$m=u+2^k x$, $0\le u<2^k$. Since $2k\ge L+K$, the high $n$ bits
of $s$ and $s+r$ modulo $2^{L+K}$ have exactly the two affine
forms in (7), with offsets depending on $u$. This uses integrality
of the Taylor coefficients of the restricted series. All lower
bits are fixed at $u$. By (4) the lower phases, the substitutions
for $E,\nu_2(m)$, and the weight contribute at most a scalar of
modulus one for each $u$. All substitutions above cost in total
$O_d(2^{-K}+2^{-cL})$.

Put $M=2^n$, $Y=2^{L-k}$, $J=\lfloor X/2^k\rfloor$.
Replacing the interval by $0\le x<J$ for every $u$ costs $O_d(1/Y)$.
The fixed progression condition is a sum of $d$ ordinary additive
characters $e(a(2^k x+u-m_0)/d)$ divided by $d$. For each $a$ the
frequency on $x$ is independent of $u$. To avoid a factor $n$
from sharp completion, smooth the interval in the ordinary integers
by convolving its indicator with the probability on
$0,\ldots,V-1$, $V=Y2^{-K}$. Its support lies in $[0,M)$ and
the change in the normalized average is $O_d(V/Y)$.

Multiply this smoothed indicator by any of the fixed characters
on $x$. Its normalized Fourier coefficients on $\mathbb Z/M$ have
sum of absolute values at most $\sqrt{J/V}\le 2^{K/2}$.
Indeed the two unnormalized interval transforms evaluated at the
same translated frequencies have squared sums $MJ,MV$ by Parseval,
even for a nonintegral shift in grid units. Divide the product by
$MV$ and use Cauchy–Schwarz. The coefficients do not depend on $u$.
We can now apply (7) separately at each frequency. Renormalizing
from the complete $x$-sum costs $O_d(M/Y)=O_d(2^K)$. Thus
$$
 |\mathbb E\,w\,e(\theta Z)|\ll_d
             2^{-K}+2^{-cL}+2^{3K/2-c_3 n\theta^2}.
$$
Since $n\ge L/3-1$, choosing $\epsilon$ sufficiently small proves
(5). The smoothing scale changes with the tested frequency. A fixed
logarithmic loss here would not give this integrable majorant.

## 5. Inversion

For fixed $v\in\mathbb R$ put $\theta=v/\sqrt L$. By the
[joint limit and independence](gaussian.md), the characteristic
function with weight $\mathbf1_{E\in H}$ tends to
$p_H e^{-\pi^2 v^2}$. This includes all three choices of $Z$
since $\nu_2(m),E$ are tight. For infinite $H$ truncate first,
using total limiting mass one. On $|v|\le\sqrt L/2$, (5)
gives an integrable majorant $O_d(2^{-c_1 v^2})$ after extension
by zero. Dominated convergence in $L^1$ followed by Fourier
inversion gives (1), uniformly even when $a$ varies with $X$,
since $|e(-av/\sqrt L)|=1$. The transform of $e^{-\pi^2 v^2}$
is $\pi^{-1/2} e^{-y^2}$. Taking $a=0$ proves (2).

Finite Fourier inversion at $j/q$ in (5) proves (3). In fact
the error after the exponentially small undefined events is
$$
           \ll_d \frac1q \sum_{j=1}^{q-1}2^{-c_1 L\|j/q\|^2}.
$$
This is $o(1/q)$ whenever $q=o(\sqrt L)$ for the stated $Z$.
For $\nu_2(L_m)$ we claimed only fixed moduli.

**Related literature.** [The binary digits of
$n+t$](https://arxiv.org/abs/2005.07167) studies digit differences
with a fixed translation and another asymptotic parameter. Here the
translation $r=m-1$ and base point $s=m-\Lambda(m)$ vary together.
For digit methods along nonlinear sequences see
[Drmota, Mauduit and Rivat on squares](https://www.dmg.tuwien.ac.at/drmota/alongsquares.pdf).
The estimates (6)–(8) and their application to this restricted
series were derived above. This is not a claim of priority for
binary Fourier estimates or for local limit theorems in general.

[Entropy and what the error can predict](entropy.md) ·
[finite checks](blocks.py) · [original central limit](gaussian.md).
