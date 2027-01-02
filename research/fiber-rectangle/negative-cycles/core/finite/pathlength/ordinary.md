# Ordinary endpoints at exactly the original weight

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed research note. Shibahara's direction was to combine the
boundary and order information in the rectangle project with the
period problems in the OpenAI collection. AI derived the moving-pole
and partition argument here and wrote the checks. Neither the OpenAI
orbit theorem nor any conjecture on periods is used in this file.

## 1. The construction

Write $H_\gamma(p_1,\ldots,p_w)$ for the iterated integral of
$dt/(t-p_i)$, **latest letter first**, on the two ordinary segments
$$
              \gamma: 0\longrightarrow(1+i)/2\longrightarrow 1 .
$$
All the $p_i$ below are real rationals different from 0 and 1.
Their heights are the larger of the absolute numerator and denominator
in lowest terms. Use an empty word of value 1.

**Theorem.** Every (convergent or shuffle-regularized) ordinary multiple
zeta value of weight $w$ and depth $d$ is a finite rational linear
combination of $H_\gamma$ of length **exactly** $w$. It suffices to use
$$
                 \operatorname{ht}(p_i)\le(d+1)(d+3).
\tag{1}
$$
More particularly the alphabet below depends on depth only. There
are no logarithmic constants to be supplied. One can instead use one
straight real path on $[0,1]$ and regular rational one-forms over
$\mathbb Q$ with no real poles. The same assertion holds for rational
sums of products with total weight $w$ and total depth $\le d$.

For other tangential integrals on the punctured line we give a
version with **integer** coefficients, allowing algebraic poles and
several paths, in [integral descent](integral.md).
For necessity of length $w$ one must specify which numbers are being
recovered and which operations are allowed. See
[the conditional lower bound](theorem.md). A product can have a
different minimum length under field operations.

## 2. Endpoint conventions and the derivative

For $a=(a_1,\ldots,a_w)$ use $I(a)$ on $[0,1]$ with unit tangents at
both ends. The letters are 0, 1, or points outside $[0,1]$. Equivalently
take the constant term of the integral from $\epsilon$ to
$1-\delta$ in the two independent logarithms $\log\epsilon,\log\delta$.
Write $I(\varnothing)=1$. Pure nonempty zero and pure nonempty one
words both give zero. For a convergent MZV in decreasing index order,
$$
 \zeta(s_1,\ldots,s_d)=(-1)^d I(0^{s_1-1}1\cdots 0^{s_d-1}1).
$$
In formal noncommuting series the tangential normalization means
that the cutoff transport is
$\exp(e_1\log\delta)\,I\,\exp(-e_0\log\epsilon)$ up to vanishing
endpoint errors, each at its own end. One can first split the
transport at $1/2$ and take the two constant terms separately.
At either end these expansions follow recursively by integrating
powers of the logarithm against the one singular form and analytic
forms. The remainders at length $\le w$ on each half are
$O_w(u(1+|\log u|)^w)$ for cutoff $u$, locally uniformly as the
other poles vary off the interval. The same holds for parameter
derivatives by holomorphy on a slightly larger neighborhood and
Cauchy's estimate.

Fix the positions of 0 and 1. Move the other poles, with equal ones
moving together, distinct ones staying distinct and off $[0,1]$.
Write $a_0=1,a_{w+1}=0$ and
$\lambda_j=d\log(a_j-a_{j+1})$, defined to be zero on an identically
equal pair. Then
$$
 dI(a)=\sum_{j=1}^w(\lambda_{j-1}-\lambda_j) I(a\setminus j).
\tag{2}
$$
Here deleting a position keeps the others in their old order.
This is the familiar total differential of iterated integrals.
For a direct proof, at positive cutoffs differentiate
$dz/(z-a)$ to get $-da\,d_z(1/(z-a))$. Integration by parts gives
the two neighbors. At an outer letter $u$ followed by an inner
letter $v$ their shared face gives
$$
  \frac{(du-dv)\,dz}{(z-u)(z-v)}
    =d\log(u-v)\left(\frac{dz}{z-u}-\frac{dz}{z-v}\right).
$$
For identically equal letters the left side is already zero.
At the outer and inner cutoffs the factors are
$-da_1/(1-\delta-a_1)$ and $da_w/(\epsilon-a_w)$.
They vanish for fixed letters. Otherwise their limits give precisely
the outer positive and inner negative terms in (2). Errors tending to
zero with a cutoff times powers of its logarithm have zero constant
term. This proves the formula including adjacent equal letters,
arbitrary repeated endpoints and fixed differences.

If the old poles are $A_i$ and the new ones $B_i$, both real and with
the same equality pattern **including endpoints**, put
$a_i(t)=(1-t)A_i+t B_i$ on $\gamma$. Every moving point is nonreal
on the open path. Collisions of distinct affine motions could only
be at real parameters and do not occur. Every nonzero $\lambda_j$
is $dt/(t-p)$ with
$$
          p=\frac{A_j-A_{j+1}}{A_j-A_{j+1}-(B_j-B_{j+1})}.
\tag{3}
$$
In particular $p\ne0,1$. There is no choice of a logarithm of a
difference in this computation.

**Consequence.** The difference $I(B)-I(A)$ is an integer sum of terms
$H_\gamma(p_1,\ldots,p_s) I(A')$ where $s\ge1$ and $A'$ is a subword
of length $w-s$. Iterate (2) with initial value at $t=0$, including
both signs at each deletion. The process terminates because each
differentiation deletes a letter. By induction on $w$ these terms
are known before solving for weight $w$. No specialization through a
collision and no limiting path through a pole is involved.

## 3. The square and the marked partition

Place a marker at the fixed value 1. Partition the $d$ nonzero
positions **and the marker** by equality. This allows the use of the
same notation even when no position has value 1. Put
$$
 z=w-d,\qquad k=\#\{\text{blocks not containing the marker}\}.
$$
Call the $k$ blocks free. The canonical word $A$ for this pattern
uses $0,1$ unchanged, and $2^2,3^2,\ldots,(k+1)^2$ on the free blocks
in order of first occurrence. Write $[B]$ for canonicalization.
It changes no zero or one. In particular the original MZV word is
canonical, with $k=0$.

Substitute $x=u^2$ in the original interval. At a zero letter the
pullback is $2\,du/u$. At a nonzero letter $j^2$ the two terms are
$du/(u-j)$ and $du/(u+j)$. Choose the signs independently at every
nonzero **occurrence** to obtain words $B$. If $l$ is the initial
run of ones in $A$, the exact formula is
$$
  I(A)+\underbrace{\sum_{r=1}^l
     \frac{(\log 2)^r}{r!} I(A_{r+1},\ldots,A_w)}_{b(A)}
       =2^z\sum_B I(B).
\tag{4}
$$
Indeed the lower cutoff becomes $\epsilon^2$, giving no constant
shift. At 1 the distance becomes $\delta(2-\delta)$,
giving $\log 2$ **on the left** of the regularized series. In (4)
$\log^r(2)/r!=H_\gamma((-1)^r)$, where the argument denotes
$r$ copies of the letter $-1$. Even if the initial convergent word
has $b(A)=0$, some of its subwords need this correction.

Squaring a letter recovers its parent, so a lifted partition can
only refine the old one. The marker stays at 1. Exactly $2^k$ sign
choices return the old partition. Every occurrence of 1 must stay
at 1 and each free block gets one common sign. Every other choice
strictly increases $k$, including the case when the entire set of
occurrences of 1 changes to $-1$. The marker is indispensable here.

Subtract $I([B])$ from each lifted value by (2). The diagonal equation is
$$
 \boxed{
 (2^{z+k}-1)I(A)
  =b(A)-2^z\sum_B\big(I(B)-I([B])\big)
       -2^z\sum_{[B]\ne A} I([B]).
 }
\tag{5}
$$
The last sum counts sign choices with multiplicity. At a fixed
length solve from $k=d$ down to $k=0$. The only zero diagonal has
$z=k=0$, a pure one word, or the separately supplied empty word.
This proves recovery by induction, with no bound on $w$ or $d$.
In particular equations (2) and (4) have distinct jobs. The first
removes the dependence on the actual labels, modulo known terms.
The second recovers the part which the first cannot see.

## 4. A fixed alphabet and a real interval

The following detail ensures that (1) also holds **inside** the
recursion. Fix $D=d+1$ at its initial value. Allow every intermediate
starting word of at most $d$ nonzero letters from
$\{0,1,2^2,\ldots,D^2\}$. After a deletion the remaining positive
squares need not be in order of first occurrence. Include these
noncanonical words in the induction. To compare two such assignments
with the same pattern, move each to the common small assignment with
free labels $2,3,\ldots,k+1$, and subtract the two changes. Both
changes use only shorter initial words. Moving directly between the
two square assignments would give a weaker height bound, which is
also adequate for the numerical evaluation.

Thus every motion needed in (3) has initial entries from
$\{0,1,2^2,\ldots,D^2\}$ and final entries in $[-D,D]\cap\mathbb Z$.
Hence a sufficient alphabet consists of
$$
  -1,\qquad \frac{m}{m-n},\quad
   0< m\le D^2,\quad 0<|n|\le2D,\quad m\ne n,
\tag{6}
$$
where we can reverse both differences to have $m>0$. This proves
(1) and gives at most $1+4D^3$ poles. Products at the same path
become linear combinations by shuffle. Each deletion accounts for
one ordinary letter. Equation (4) preserves total length. Thus the
result is homogeneous of length exactly $w$ even before any analytic
relations between different lengths are considered.

The arc $t=s+i u$, $u=s(1-s)$, is homotopic to $\gamma$ with fixed
endpoints in the upper half-plane with its two ordinary endpoints.
On it
$$
 \frac{dt}{t-p}=\frac{(s-p)+uu'}{(s-p)^2+u^2}\,ds
 +i\frac{(s-p)u'-u}{(s-p)^2+u^2}\,ds.
\tag{7}
$$
The denominator never vanishes for **any** real $s$. The two
numerators and the denominator have rational coefficients. Taking
the real part of the expansion by multilinearity proves the
straight-interval assertion. In particular all the forms are regular
over $\mathbb Q$ on one affine line with a finite divisor removed.

For the ordered product
$$
 [X^{m-1}Y]\log\prod_{j=\infty,\ldots,1}
             \exp(X/j^a+Y/j^b)
$$
with $a,b\ge2$, the total weight is $(m-1)a+b$ and the total depth
in each term before shuffling is at most $m$. Expand compositions
of the word into equal-index runs, and use the finite word expansion
of the logarithm. Thus **one** alphabet for $d=m$ and one ordinary
path work simultaneously for **all** $a,b$. This includes both
orientations, and does not depend on the sign of the result. For
a single ordinary MZV one may also use duality first and take the
smaller of depth and weight minus depth.

## 5. Small examples and scope

For $w=2$ begin at $01$ so $I(01)=-\zeta(2)$. Equation (4) gives
$I(01)=-2 I(0,-1)$. To remove the remaining endpoint put $J=I(0,4)$
and $\delta_r=I(0,r)-J$ for $r=-1,2,-2$. Then
$$
              3J=-2(\delta_2+\delta_{-2}),\qquad
              \zeta(2)=2(J+\delta_{-1}).
$$
All three differences are ordinary by (2) once the length-one
values are known. For example $I(4)=\log(3/4)$ is an ordinary integral,
also obtained by (5). With $w=8$, $d=2$ and word $00001001$, the
three possible same-length diagonal factors are $63,127,255$. The
split of the two occurrences of 1 and their joint change to $-1$
must both be included. The [ball calculation](numerical.md)
uses no multiple zetas as input.

The [marked partition calculation](projectors.md) diagonalizes the
whole collection of equations. It also describes what happens when
only one prime-adic precision is available. Our earlier
[finite equality-pattern proof](open.md) takes a different route
through the two shuffle laws for one tangential endpoint. It provided
the first depth tests and remains a separate check. No finite list
of patterns enters the proof above.

For background on the differential of multiple polylogarithms see
[Goncharov](https://arxiv.org/abs/math/0103059) and on moving letters
and regularization in Feynman integration see
[Panzer](https://arxiv.org/abs/1403.3385). The combination with the
partition inversion is the argument of this note. We make no claim
of bibliographic priority.
