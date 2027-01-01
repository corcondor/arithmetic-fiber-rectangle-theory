# The exact 2-adic radius and the first nonconstant layer

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
The residue below belongs to the unchanged scalar
$L_m=L_{\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5}$. It is not
the cubic polynomial with roots $1,3,4$.

## 1. Result

Use $W,V$ from [the inverse calculation](inverse.md). Put
$D=x\,d/dx,\ K=W^3/x^2,\ f(m)=2m^2(m+1)$. Start at $G=1$ and
iterate
$$
 U=KG,\qquad M=f(m)U,\qquad
 G_{\rm new}=1-2(3m^2+2m)U+2(3m+1)(D+M)U-2(D+M)^2U.
                                                               \tag{1}
$$
For the limit use $x=z(1-z)$, $y=1-z$, $w=W/z$ and write
$$
 \begin{aligned}
 R(m)&=[y^0](1-2y)w^3G/y^2
      =\operatorname{Res}_y U\,d\log x=\sum_{j\ge0} r_j m^j,\\
 \Lambda(m)&=f(m)R(m).
 \end{aligned}
$$
Here $\operatorname{Res}_y$ is the coefficient of $dy/y$ in the
Laurent expansion specified in [the moving-exponent proof](../hamming/dyadic.md).
In particular the residue is taken after expansion in binary digits.
It is **not** the Taylor residue at $x=0$. The earlier coefficient
estimate is $v_2(r_j)\ge\lceil(3j+2)/5\rceil$ in
[the determinant note](../momenttransfer/dyadic_window/README.md).

**Theorem.** One has $v_2(r_0)=2$. For every $j>0$,
$$
 \boxed{8v_2(r_j)\ge 7j+18.}                                  \tag{2}
$$
There is equality if and only if $j=16q+2$ with $q\ge1$ and no
adjacent ones in the binary expansion of $q$. Hence the exact
2-adic radius of both $R$ and $\Lambda$ is $2^{7/8}$.
Neither series converges at any point of that absolute value.
On the whole open disk, including points in complete extensions,
$$
 v_2(R(m))=2,\qquad
 v_2(\Lambda(m))=3+2v_2(m)+v_2(m+1).                           \tag{3}
$$
These valuations alone do not determine the distance from
$\Lambda(m)$ to each integer between $m$ and $2m$.

## 2. Computation on the outer annulus

Continue the notation of [the inverse calculation](inverse.md),
in particular $u=W$, $V=u v$, $c=x/u^2$, $t=x^2/u^3=K^{-1}$,
$b=v/c$, $Y=\pi^6 t$ with $\pi^8=2$. A useful quantity is
$B=D\log W=xV/W^2=t b$. With $\delta=Y\partial_Y$,
$$
 D=(2-3tb)\delta,\qquad
 2 D B=3B-4B^2+t-c,\qquad
 b=1+2tb^2-c/t-(4-6tb)\delta b.                               \tag{4}
$$
The middle equation follows from $2DV=V+x/W-1$ and $Dc=(1-2B)c$.
Thus, writing $e=\pi^2$, we obtain in $\mathcal S_Y$ modulo $\pi^7$,
$$
 \begin{aligned}
 C&=\frac1{1+Y^4},\\
 b&=1+eY+e^2Y^2+e^3 C/Y,\\
 b^{-1}&=1+eY+e^3(Y^3+C/Y).
 \end{aligned}                                               \tag{5}
$$
Indeed the quotient has characteristic two. The equation
$b=1+eY(b^2+b\delta b)+e^3 C/Y$ uses (7) of the previous note
and determines successive coefficients, with the pure $e^3Y^3$
terms canceling.

Set $\mu=\pi^7 m$, $Z=G/Y$, so $U=\pi^6 Z$. Equation (1) in the
scaled variable becomes
$$
 \begin{split}
 Y Z&=1-(3\mu^2+2\pi^7\mu)Z+(3\mu+\pi^7)\Delta Z-\Delta^2 Z,\\
 \Delta&=\pi(-3Y b+2\pi^6)\delta+(\mu^3+\pi^7\mu^2) Z.         \tag{6}
 \end{split}
$$
The final term in $\Delta$ is multiplication. All quantities
are integral in $\mathcal S_Y[[\mu]]$, by iteration since every
dependence on the preceding series on the right of the first
line gains at least one power of $\pi$ or $\mu$.
The residue becomes
$$
 \pi^{-12} R(\mu/\pi^7)=
         [Y^0]\frac{Z}{2\pi^6-3Y b}
             \equiv [Y^1] Z/b\pmod{\pi^7}.                   \tag{7}
$$

### Why this is the original residue

First take any finite iterate in (1) with unscaled $m$. On a circle
$v_2(y)=-\epsilon$, $0<\epsilon<1/5$ rational, the bound
$\deg w\le5r$ modulo $2^{r+1}$ from
[the static proof](../sixth/unit.md) gives $w=1+$ smaller terms.
Consequently $u=(1-y)w$ has leading monomial $-y$ on that circle.
The substitution of the inverse of $W$ is valid there. Indeed its
series for $x$ and $V$ converge after substitution throughout the
corresponding closed disk by (2) of the inverse note and agree as
power series at $z=0$. On the circle $a$ has leading term $-1$,
so $c=u^{-1}-a$ has leading term 1 and $t$ has leading term $u$.
All reciprocal expansions in $c$ use this outer determination.

The coefficient of the logarithmic differential is unchanged under
a substitution with leading monomial of exponent one. For a nonzero
power $i$, $s^i\,d\log s=d(s^i)/i$ has zero residue. For power zero
write $s$ as that monomial times $1+$ smaller terms and take the
logarithm of the latter. The Laurent series converge here, so this
applies term by term. The original digit expansion in $y$ computes
the same coefficients on this circle: the reciprocals of $1-2y$
use nonnegative powers of $y$, and (1) uses only finitely many
operations in a finite iterate.

Equivalently one can now express the iterate in $u$ using (1) of
the inverse note and $D=(1-u a)v\,u\partial_u$. In forming a
coefficient, the series in $u$ for the factors $a,v$ have the
bounds (2) there. Expanding $c^{-1}$ at $u=\infty$ means using
$(-a)^{-1}(1-u^{-1}/a)^{-1}$ with $a^{-1}$ expanded at zero.
After $X=\pi^6 u$ this same geometric expansion converges in
$\mathcal S_X$ since $u^{-1}=\pi^6/X$. Thus its constant
coefficients agree with the circle calculation, even though
no point on the boundary of the disk of convergence was substituted.
For example, in any fixed degree the sum with a given number
of inverse powers of $u$ uses only finitely many nonnegative
powers, and the tails with more inverse powers tend to zero in
both calculations.

The substitution $Y=Xc^2$ preserves residues also in the completed
Laurent rings. The same exact-differential proof works in characteristic
zero. For power zero factor out $X$, then split the remaining unit
into a power series unit and a factor congruent to 1 modulo $\pi$.
The first contributes no logarithmic residue and the logarithm
of the second converges. Termwise substitution follows by reduction
at each finite precision. This proves (7) for finite iterates with
the respective $Z$. Passing coefficientwise to the limit is legitimate
on the original side by the integral iteration and on the scaled
side by the contraction after (6).

## 3. The leading nonconstant layer

Work modulo $\pi^7$ in (5)–(7). Put $P=Y b\delta$.
Since the ring has characteristic two, (6) simplifies to
$$
 Y Z=(1+\mu^2 Z)^3+\pi(\mu+\mu^3 Z)P Z+\pi^2 P^2 Z.           \tag{8}
$$
In particular $P(Z^2)=0$. First omit the $e^3 C/Y$ terms of
(5), keeping the pure $e^3Y^3$ in $1/b$. Assign degrees
$-1,1,2$ to $\pi,\mu,Y$ respectively. All the remaining terms
in $b$ have degree zero. Iteration in (8) gives $Z$ homogeneous
of degree $-2$. In $[Y^1]Z/b$ a term $\pi^i\mu^j$ then has
$i=j+4$. Only $j=0,1,2$ need direct calculation.

For clarity let $Z_d=[\mu^d]Z$ in this computation. The first
three outputs are
$$
 \begin{aligned}
 Z_0&=Y^{-1}+e^2Y+e^3Y^2,\\
 Z_1&=\pi(Y^{-1}+e+e^2Y),\\
 Z_2&=Y^{-2}+eY^{-1}.
 \end{aligned}
$$
Indeed $E=eY^{-1}P^2$ sends $Y^n$ to
$n(e^2Y^{n+2}+e^3Y^{n+3})$ modulo $\pi^7$ and $E^2=0$.
Apply $1+E$ to $Y^{-1},\ \pi b\delta Z_0,\
Y^{-1}Z_0+\pi b\delta Z_1$, respectively. Multiplication by
$1+eY+e^3Y^3$ and extraction of $Y^1$ gives
$e^2+e^3\mu^2$ in all.

Now restore $C$. Its contribution to $b$ inside (8) has a further
factor $\pi$ and therefore vanishes. In (7) its contribution is
$$
 e^3[Y^2]C\,\bar Z,\qquad Y\bar Z=(1+\mu^2\bar Z)^3.
$$
Let $H(s)=s(1+H(s))^3$ have zero constant term. Then
$\bar Z=H(\mu^2/Y)/\mu^2$. The coefficient $[s^l]H$ is
$\binom{3l}{l}/(2l+1)$ modulo two, by series reversion.
It is one precisely when $l$ and $2l$ have disjoint one bits.
Since $C=\sum_{i\ge0}Y^{4i}$ the required index has $l=4i-2$.
Writing $l=2+8q$ accounts for every such positive index with
disjoint bits. The condition on $q$ is again no adjacent ones.
The contribution of $q=0$ cancels $e^3\mu^2$.

Combining these calculations gives the coefficientwise identity
$$
 \boxed{\displaystyle
 R(\mu/\pi^7)\equiv
 \pi^{16}+\pi^{18}\mu^2
   \sum_{\substack{q\ge1\\q\,\&\,2q=0}}\mu^{16q}
                  \pmod{\pi^{19}} .}                         \tag{9}
$$
The ampersand denotes bitwise intersection. This proves (2).
For instance equality occurs at $j=18,34,66,82$ with valuations
$18,32,60,74$. Taking $q$ a power of two proves sharpness
arbitrarily far out. For $\Lambda$ the same radius follows directly. Along
$j=16q+2$ the coefficient at $j+3$ in $\Lambda$ is
$2(r_j+r_{j+1})$, of valuation $1+v_2(r_j)$ by (2).
Neither series has terms tending to zero on the boundary.
Inside the open disk the constant of $R$ strictly dominates,
giving (3).

## 4. A cubic, and what it rules out

Put $F(T)=\sum_{q\ge0,\ q\,\&\,2q=0}T^q$ over $\mathbb F_2$.
A permitted index is either $2d$ or $4d+1$ for a permitted $d$.
Consequently $F=F^2+TF^4$ and
$$
                  T F^3+F+1=0.
$$
This cubic is irreducible over $\mathbb F_2(T)$: a rational
solution would be nonconstant and give a rational right inverse
of the degree-three map $s\mapsto(s+1)/s^3$. Nonconstant rational
map degrees multiply, precluding such an inverse. The cubic
is separable since a common root with its derivative would give
$0=1$. It stays of degree three after the purely inseparable
substitution $T=\mu^{16}$, also seen by raising any putative
rational root to its sixteenth power and using separability.

Thus the reduction of
$\pi^{-18}(R(\mu/\pi^7)-r_0)$ has degree exactly three over
$\mathbb F_2(\mu)$. In particular there is **no** nonzero
relation of degree at most two in $R$ over $\mathbb Q_2(m)$.
Otherwise change variables, clear denominators and remove a
common power of $\pi$ from the polynomial coefficients. At
least one coefficient survives reduction, giving a forbidden
relation. This does not show that $R$ is algebraic or
transcendental over $\mathbb Q_2(m)$. The cubic describes a
reduction, not the original characteristic-zero function.
