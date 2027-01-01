# Three poles and the exceptional 5-adic graph

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
Original question and research program by Shibahara. The only new deep
arithmetic input is identified in [the counting proposition](count.md).
The implications here have not been peer reviewed or formalized.

## 1. Reduction and result

Use the normalization $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$,
$L_1=1,\ L_2=-36,\ L_3=1728$ of the [5-adic paper](../ternary/ternary.pdf).
Let $Z(X)=\#\{1\le m\le X:L_m=0\}$.

**Scope.** The later [interval theorem](../cusp/README.md) already gives
a substantially stronger estimate for the actual zero set, even in
translated intervals, without NF. The point here is to close the separate
5-adic approximation argument for **all** integer pairs in (1). Those
pairs need not be zeros. This is not an improved estimate for $Z(X)$.

**Theorem.** Given the reduction below and the field-counting theorem NF
in [count.md, §1](count.md), for every $\varepsilon>0$,
$$
              Z(X)\ll_\varepsilon X^\varepsilon .
$$
In particular $\log(1+Z(X))/\log X\to0$. This neither proves finiteness
nor supplies an effective upper limit for the first possible zero.

Here is the precise prior input from
[pp. 20, 25 and 30–34](../ternary/ternary.tex). We take $X$ sufficiently
large, $H_0=(\log X)^2\log(2\log X)$, $A=\lceil(\log X)^2\rceil$,
$J=\lceil C_0 H_0\rceil$ with the constant there. Outside $m\equiv -1$
modulo 5 the number of zeros is $O(H_0)$. The same bound holds for the
separated zeros on the last disc. Every remaining zero yields
$n=m+1\in5\mathbb Z$ and $y=r/5\in\mathbb Z$ with
$$
      0<n\le X+1,\qquad |y|\le 2X,\qquad
      \nu_5(y-d(n))\ge A-1.                                      \tag{1}
$$
Here $5d(n)=D(-1+n)$ and $d\in n\mathbb Z_5[[n]]$. In the **formal series
ring before substituting** $n=5z$, its reduction is described by
$$
 \bar n=R(v)=\frac{v(v^2-2)}{4-3v^2},\qquad
 \bar d=2(\bar n+2)\frac{\bar n+v}{v}-2,\qquad
 v=3\bar n+O(\bar n^2).                                          \tag{2}
$$
We write $\bar n$ for the independent variable in characteristic 5.
Reduction of the evaluated values on $5\mathbb Z_5$ would lose this
information. The reduction concerns a necessary condition only.
In particular (1) must never be used to *infer* a zero.

We prove a more general assertion for (1): any series in
$\mathbb Z_5[[n]]$ satisfying (2) has $O_{d,\varepsilon}(X^\varepsilon)$
such pairs whenever $(A-1)/\log X\to\infty$. We recall the determinant
part of [pp. 35–37 and 42](../ternary/ternary.pdf#page=35) to isolate
the new uniformity issue. The key additional step is to apply the
three-pole argument to **each moving rational approximation**, even
when its reduced equation has other components or repeated factors.

## 2. A determinant and a small-value lemma

Set $T=A-1$. There is at most one $y$ per $n$ once $5^T>4X$. Take any fixed
finite family of monomials $M_i$ such that $M_i(n,d(n))$ are linearly
independent over $\mathbb Q_5$. For every vector $\lambda$ integral at 5
with a unit entry, the series
$$
                 g(z)=\sum_i\lambda_i M_i(5z,d(5z))
$$
has Gauss valuation bounded above by a constant $B_0$ independent of
$\lambda$: take the valuation of any nonsingular square coefficient minor,
using the adjugate. The coefficient of $z^j$ has valuation at least $j$.
Thus the last index $t$ of minimum valuation satisfies $t\le B_0$.

For any $t+1$ distinct integers $z=n/5$ as in (1) the divided difference
of order $t$ has that same minimum valuation. The difference of the
monomial of degree $t$ is 1, lower degrees give zero and higher degrees
give integral complete homogeneous polynomials with higher coefficient
valuations. The series converges. Lagrange's formula costs at most
$t\log_5(2X)$ in the denominators. Thus at most $B_0$ pairs can satisfy
one fixed relation $\sum\lambda_i M_i(n,y)=0$ for $X$ sufficiently large,
since their $g(n/5)$ would have valuation at least $T$. The coefficients
of the relation may depend on $X$.

If $d$ is transcendental over $\mathbb Q_5(n)$ use every monomial of
total degree at most $k$, where $k$ is fixed and large. Write
$s=\binom{k+2}{2}$, $E=k(k+1)(k+2)/3$ for the sum of degrees, and
$B=\binom{s}{2}$. Group the pairs by $n$ modulo $5^a$, with
$a=\lceil(E/B+\varepsilon/2)\log_5 X\rceil$. Any $s$-row determinant
of the monomials on a class has valuation at least $\min(T,aB)$.
Indeed on replacing $y$ by $d(n)$ the congruence is preserved modulo
$5^T$ and the determinant is divisible by the Vandermonde, first on
polynomial truncations and then in the limit. The determinant is integral
of ordinary absolute value at most $s!(2X)^E<5^{aB}$ for large $X$.
It vanishes. Each class therefore has a relation, including classes with
fewer than $s$ points. Apply the preceding bound and use
$E/B=8/(3(k+3))<\varepsilon/2$. This case uses neither NF nor (2).

## 3. An algebraic series and a moving equation

Otherwise let $P\in\mathbb Z_5[n,y]$ be a primitive irreducible equation
over $\mathbb Q_5$ for $d$, of total degree $D$. It is absolutely
irreducible. Over a finite Galois splitting field some irreducible factor
must vanish after substitution in the domain of formal series. Its
conjugates also vanish, since $d$ is defined over $\mathbb Q_5$. Two
distinct factors cannot both vanish: they would have a common branch
with transcendental $n$, contradicting coprimality (or the resultant).
Characteristic zero excludes multiplicity.

Normalize one unit coefficient to 1 and call its column the pivot. Of
the $s=\binom{D+2}{2}$ monomials of degree at most $D$, the other $s-1$
are independent on the series. Indeed every relation is divisible by
$P$ by Gauss's lemma, hence in this degree range is a scalar multiple.
The pivot need not be the leading monomial.

If there are more than the constant $B_0$ in §2 for this family, the
matrix of the nonpivot monomials at the pairs has full column rank.
Every $s$-row minor of the *full* matrix vanishes, since replacing the
pivot column by the $P$-values gives valuation at least $T$, while the
ordinary bound is $s!(2X)^{sD}$. Thus for all such large scales there is
a primitive integral polynomial $Q_X$, unique up to sign, vanishing at
all the pairs. Taking signed minors of $s-1$ independent rows and dividing
by their common divisor gives
$$
          \|Q_X\|_\infty\le X^{O_D(1)}.                         \tag{3}
$$
Choose the rows so the nonpivot minor $U$ is nonsingular. Normalize
$Q_X$ at the pivot over $\mathbb Q_5$. The difference from $P$ has zero
pivot and its other coefficients solve a system with matrix $U$ and
right side divisible by $5^T$. Therefore
$$
       \nu_5(Q_X/Q_{X,\mathrm{piv}}-P)
       \ \ge\ T-\nu_5(\det U)\ \ge\ T-O_D(\log X) .             \tag{4}
$$
Here the valuation on a vector is the minimum. This also shows that
the pivot of the primitive $Q_X$ is a 5-adic unit for large $X$.
Consequently $\bar Q_X$ is a nonzero scalar times $\bar P$.

The degree is $D$ for large $X$ by (4). Absolute irreducibility also
persists. In the projective space of degree-$D$ homogeneous ternary forms
the geometrically reducible locus is closed, being the finite union of
images of multiplication maps between projective varieties. The
homogenization of $P$ lies outside it. We conclude by 5-adic convergence
on the pivot chart. This proves geometric irreducibility over $\mathbb Q$
for every large $Q_X$. The function $n$ on its curve is nonconstant:
$P$ depends on $y$ and this property persists as well.

## 4. Three poles survive the approximation

We prove a reduction lemma. Let $Q$ be any primitive integral,
geometrically irreducible equation with nonconstant coordinate $n$ and
$\bar Q(\bar n,\bar d)=0$ in the field of series of (2). If its projective
normalization has genus zero, the coordinate $n$ has at least three
distinct geometric poles.

Take $K=\overline{\mathbb Q}_5$, its valuation ring $\mathcal O$ and
residue field $k=\overline{\mathbb F}_5$. The ring
$\mathcal O[n,y]/(Q)$ is a domain: it injects into the quotient over $K$
by multiplicativity of the polynomial Gauss norm and primitivity.
Reduce and map $n,y$ to $\bar n,\bar d$ in $k((\bar n))$.
The kernel is a prime, even if $\bar Q$ has several components or
multiplicities. Localize there and take a valuation ring of the function
field dominating this local domain
([Stacks, Lemma 10.50.2](https://stacks.math.columbia.edu/tag/00IA)).
The valuation $\nu$ restricts to the original valuation ring on $K$
since its center on $\mathcal O$ is the maximal ideal. Its residue field
contains the fraction field of the reduced image, with $\bar n$
transcendental and relation (2). This step replaces evaluation on the
original formal branch in characteristic zero: $Q(n,d(n))$ need not be zero.

Suppose the genus is zero. Write the function field as $K(s)$ and
$n=N(s)=c\prod_i(s-a_i)^{e_i}$, with the $a_i$ distinct finite zeros
or poles and nonzero signed exponents. Choose $a$ among them maximizing
$\lambda=\nu(s-a)$. Then
$$
       \nu(s-a_i)=\min(\lambda,\nu(a-a_i)).
$$
For equal valuations this follows by maximality. The valuation group on
$K$ is divisible, but the whole valuation need not have rank one.
If $\lambda$ is outside the subgroup $\nu(K^\times)$, write
$I=\{i:\nu(a-a_i)>\lambda\}$. Since $\nu(N)=0$,
$\lambda\sum_{i\in I} e_i$ is in that subgroup. Divisibility of the
subgroup and torsion-freeness force the sum to vanish. For $i\in I$,
$(s-a_i)/(s-a)$ reduces to 1, and for all other $i$,
$(s-a_i)/(a-a_i)$ reduces to 1. Thus $N$ would have constant residue,
a contradiction.

Take $b\in K$ of valuation $\lambda$ and $u=(s-a)/b$. Each $s-a_i$,
after dividing by a scalar of its value, reduces to a nonzero constant
or a linear polynomial with nonzero value at $\bar u$. Thus
$\bar n\in k(\bar u)$ and $\bar u$ must be transcendental. In particular
reduction in this coordinate is the Gauss valuation, so $\bar y$ too
lies in $k(\bar u)$. If $N$ had at most two distinct poles, its reduction
would also have at most two. To see this including infinity, homogenize
the numerator and denominator to the same degree, factor each into
linear forms, and scale each linear form to be primitive. The two scalar
factors have the same valuation since $\nu(N)=0$. Reducing the denominator
can merge distinct linear factors, and cancelling common factors can
remove poles. Neither can increase their number.

On the other hand the second relation of (2) gives
$$
                 v=\frac{2\bar n(\bar n+2)}{\bar y-2\bar n-2}
                     \ \in k(\bar u).
$$
This is nonconstant, because $\bar n=R(v)$ is transcendental.
$R$ has two simple finite poles (the denominator has distinct roots
and is coprime to the numerator) and one simple pole at infinity.
The map $v:\mathbb P^1_{\bar u}\to\mathbb P^1_v$ is surjective even if
inseparable. The three disjoint nonempty fibers over these poles give
at least three poles for $\bar n$, a contradiction. This proves the lemma.

## 5. Conclusion and limitations

For the $Q_X$ of §3, (4) and $\bar P(\bar n,\bar d)=0$ give precisely the
hypotheses of §4. Each pole of $n$ is over the line at infinity. If
$g=0$ there are at least three such points. If $g\ge1$ there is at least
one, since $n$ is nonconstant. Hence in either case $2g-2+s_\infty>0$.
Apply [the counting proposition](count.md) with (3), choosing its
exponent small enough relative to the fixed height exponent. This gives
$O_{d,\varepsilon}(X^\varepsilon)$ pairs at all rich scales. The other
scales have at most $B_0$ pairs. Together with §2 and the stated
$O(H_0)$ reduction, this proves the theorem. $\square$

The old argument used one fixed curve for a rational equation and gaps
between good approximations for a nonrational equation. Uniformity over
$Q_X$ is what removes the gaps here. The rank test through degree 30
is unnecessary for this implication. If NF is not invoked, the earlier
[fixed-exponent bound and liminf](../ternary/README.md) remain separate
results. A subpower bound by itself permits infinitely many indices, for
example a set growing as sparsely as the powers of two.
