# Two powers suffice in the first variation

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST. Unrefereed.
Shibahara posed the problem of recovering information lost at equal
weights and proposed combining several observables with arithmetic
differences. AI derived the coefficient argument and supplied the checks.

## 1. An outer letter of depth one for every pair

Use the [grid and bracket convention](../onebracket/variation.md).
For even $D=a-1,E=b-1\ge2$, $D\ne E$, put
$$
 F=F_r=\operatorname{ad}_{\sigma_a}^{r-1}\sigma_b,\qquad
 k=r-1,\quad T=E-D,\quad K=kD+E,\quad M=K+2r-2.
$$
Use $p=e^\xi,v=e^z$ and $\mathcal S_F$ for the leading symbol in
that reference. It has $\mathcal S_F(p)=f_F v^M p^r$,
$f_F=2^{1-r}L_F$. Define the polynomial $J$ by the first variation
$$
 d\mathcal S_F(p)[v^q p^n]=J_r(n,q)v^{M+q}p^{n+r-1}.
$$
The second argument $q$ is the **absolute** exponent. All results
through §5 are rational, without period conjectures or a spin limit.

**Theorem 1.** For every such pair and $r\ge2$,
$$
 \boxed{\quad r-2\ \le\ \deg_q J_r(2,q)\ \le\ r-1.\quad}       \tag{1}
$$
In particular two consecutive coefficients cannot both vanish. The
bound is sharp on an infinite family. If $D\mid E$ then the degree
is $r-1$ for $k\le T$ and $r-2$ for $k>T$. In §5 we even compute
a valuation when the degree drops. No classification assumption
about the degree for $D\nmid E$ is needed.

To see the implication for the grid let $W(j)=L_{\{\sigma_{3+2j},F\}}$,
with the grid evaluated in depth $r+1$. The variation identity gives
$$
 W(j)=2M(r+1)^{2j+2} L_F+
 2^r\big((r(2j+2)-M)f_F-(2j+2)J_r(2,4+2j)\big).                \tag{2}
$$
The formal value $W(-1)$ is zero. If $L_F=0$, (1) makes the
polynomial after division by $j+1$ nonzero, so there are at most
$r-1$ zero tests $j\ge0$, at most $r-2$ in the degree-drop case.
If $L_F\ne0$, differentiating $r+1$ times in the real variable $j$
leaves a nonzero exponential. By Rolle's theorem there are at most
$r+1$ real zeros, one already at $-1$. The bound improves by one
in the degree-drop case. For $r=1$ one has $L_F=1$ and the same
exponential argument works.

| Given $F_r$ | Any list of this many **distinct** added odd weights $\ge3$ suffices |
|---|---:|
| without testing $L_F$ first | $r+1$ |
| if $L_F=0$ | $r$ |
| if the degree drops | $r$ |
| if both happen | $r-1$ |

Each successful test is a **single** bracket with a depth-one letter.
The list size bounds a worst-case search. It is not asserted optimal.
For $D=2$ keep the [stronger zero bound](../onebracket/zeros.md).
For $(a,b)=(3,5)$, Shibahara's original conjecture would require the
particular $W(0)$ for every $r$.

For the specified motivic lift of the spin expansion the
[transfer identity](../pathlength/transfer.md) implements the tests
$j=0,\ldots,r$ on **one** coefficient $S_{K+4r+4,r+1}$.
Indeed the minimal row count of each bracket is $K+2r+4+2j$.
Use even surplus $2(r-j)$, whose Tate factor is nonzero. These
are different derivations, not separate evaluations recoverable from
a single measured real number.

## 2. The first two coefficients before evaluation

We give details to isolate the part of the [earlier two-power
calculation](../onebracket/vertical.md) which needs $D=2$ there.
For $x\ge2$ write
$$
 \begin{gathered}
 A(x)=x^D-1,\quad P_r(x)=\prod_{j=0}^{r-1}A(x+j),\qquad
 R(x)=\frac{x^E-1}{A(x)},\\
 \nabla g(x)=g(x)-g(x+1),\quad X=2^D,\quad Y=2^E,\quad \ell=E/D.
 \end{gathered}
$$
Set $R(\pm1)=\ell$. Use $V_F(U)=[\mathcal S_F(U),U]_0$ and define
$C_r,B_r$ by
$$
 \frac{-dV_F(p)[v^q p^x]}{v^{M+q+2}p^{x+r}P_r(x)}
   = C_r(x)q^r+B_r(x)q^{r-1}+\cdots.
$$
The degree bound follows by the order in $\partial_z$ of the two
composed operators and the two Hessians in the variation proof.
Multiplying the last display by $P_r(x)$ gives exactly
$(q+M)J_r(x,q)-(rq-Mx)f_F$. Hence
$$
 [q^k]J_r=P_r C_r\ (r\ge2),\qquad
 [q^{k-1}]J_r=P_r B_r\ (r\ge3,\ C_r=0).                        \tag{3}
$$
The second assertion holds at any particular $x$ where $C_r(x)=0$.

At the top order the two operators are shifts by one with coefficients
$A(x), A(x)R(x)$. Dividing their commutators by $P_r$ gives
$C_r=\nabla^{r-1}R$ by induction. Mark the input at $v^{D+2}p^2$.
The changes of the two shifts, now shifts by two, divided by $P_2$ are
$$
 h(x)=\frac{2(x^D-X)}{A(x)A(x+1)},\qquad
 \widehat h(x)=\frac{2(x^E-Y)}{A(x)A(x+1)}.
$$
This follows by differentiating
$U_\xi\partial_\xi^D-\partial_\xi^{D+1}U$ and its $E$ analogue,
where the last term acts by multiplication. Choose $u$ on the
integers $\ge2$ by $\nabla u=h$, with arbitrary initial value.
A rational-function primitive is unnecessary. Put
$$
 S=\widehat h-hR+u\nabla R,\quad
 H_0(x)=D(x^D+x)/A(x),\quad H=H_0+D u.
$$
The shift with coefficient $A(x)u(x)$ gives the first change by a
commutator. For the second change the commutator leaves the additional
shift $P_2S$. By Jacobi the variation of the leading iterated
commutator, divided afterwards by $P_{r+1}$, is
$$
 \dot C_r(x)=u(x)C_r(x+1)-u(x+r)C_r(x)+\nabla^{r-1}S(x).
$$
The next coefficient starts at $B_1(x)=E(x^E+x)/A(x)$ and satisfies
$$
 \begin{aligned}
 B_{r+1}(x)={}&\nabla B_r(x)
    +((D+2)r+T+H_0(x+r))C_r(x)\\
  &-((D+2)r+H_0(x))C_r(x+1)-D\dot C_r(x)
       +\mathbf1_{r=1}E h(x).                                  \tag{4}
 \end{aligned}
$$
Indeed composition on the two sides uses shifted arguments
$(x+r,q+(D+2)r+T)$ and $(x+1,q+D+2)$. The first Hessian inserts
$-Dv^{D+2}p^2$, the second has order one and contributes at this
level only when $r=1$. Thus no higher mixed variation is needed.

With $H_r^*(x)=\sum_{i=0}^{r-1}H(x+i)$, substitution gives for $r\ge2$
$$
 B_r=\left(H_r^*+(D+2)\binom r2\right)C_r+
 \nabla^k(B_1-HR)+k\nabla^{k-1}(TR-DS)+E\nabla^{k-1}h.          \tag{5}
$$
Indeed adding $H(x+r)C_r(x)-H(x)C_r(x+1)$ to
$\nabla(H_r^* C_r)$ yields $H_{r+1}^* C_{r+1}$.
The $T$ and $S$ terms occur $k$ times, and the $E h$ term just once.

## 3. Assume a loss of the leading power

From now on $C_r(2)=0$. For $k=1$ this is impossible because
$R(x)$ is strictly monotone on $x>1$ for distinct exponents. It is
the secant slope of $y^\ell$ from 1 to $x^D$. Take $k\ge2$.
A polynomial $R_*$ of degree at most $k-1$ now agrees with $R$ on
**all** $k+1$ integers $2,\ldots,k+2$. This follows from Newton
interpolation and the one assumed zero.

Act on polynomials of degree less than $k$ by
$$
 \mathscr L f(x)=(x-2)(f(x)-f(x-1)),\quad
 V=(1-\mathscr L/k)^{-1}(1+\mathscr L)R_*,\quad U=k\nabla R_*+V.
$$
The eigenvalue on $(x-2)_{\underline i}$, the falling factorial,
is $i$, so the inverse is defined over the rationals. At $x=2$,
$$
 \nabla^k(uR)+k\nabla^{k-1}(u\nabla R)=\nabla^{k-1}(hU).
                                                                    \tag{6}
$$
For a proof, $(1-\mathscr L/k)U=R_*+(k-x+2)\nabla R_*$ by
substitution. In (6) divide the coefficients of $u(2+i)$
by $(-1)^i\binom ki$. On the right this gives
$(1-i/k)U(2+i)+(i/k)U(1+i)$, exactly the left by the preceding
polynomial identity, also at $i=0,k$. Thus the primitive disappears.

Using (6) in (5) gives, with all differences evaluated at 2,
$$
 \begin{aligned}
 B_r(2)&=\nabla^k Z+kT\nabla^{k-1}R+\nabla^{k-1}H_*,\\
 Z&=B_1-H_0 R=T R+(x+1)(E-D R)/A,\\
 H_*&=\frac{2\big((x^D-X)(E-DV)+Dk((x^D-X)R(x+1)-(x^E-Y))\big)}
             {A(x)A(x+1)}.                                     \tag{7}
 \end{aligned}
$$
This formula depends only on the interpolant and the original
rational function. In particular it works if $D$ does not divide $E$.

## 4. Four real nodes and a small remainder in the 2-adic norm

Write $C_D(x)=(x^D-1)/(x^2-1)$ and analogously $C_E$,
and put
$$
 \mathcal U(x)=(x-1)x(x+1)(x+2)H_*(x).
$$
Thus the denominator in (7) is replaced by $C_D(x)C_D(x+1)$
in $\mathcal U$, retaining the $R(x+1)$ in the numerator.
There are no singularities of $\mathcal U$ on the real line.
For divided differences use $[x_0,\ldots,x_j]g$. Define
$$
 \begin{gathered}
 \mathcal B=kD(Y-1)-((k+1)E-D)(X-1),\quad
 b_*=\frac{-2\mathcal B}{D(k+1)(k+2)},\quad
 \epsilon_i=R_*(i)-R(i),\\
 L=\lfloor\log_2 k\rfloor,\qquad e=\nu_2 D-1,\qquad
 \beta=\nu_2((k-1)!)-L-2e-\lfloor k/2\rfloor.
 \end{gathered}
$$

**Proposition.** Whenever $C_r(2)=0$ and $k\ge2$,
$$
 \boxed{B_r(2)=b_*+\mathcal E,\qquad \nu_2(\mathcal E)\ge\beta.}   \tag{8}
$$
Here and throughout $\nu_2(0)=+\infty$. This is an assertion about
the **secondary coefficient of the variation**, not $L_F$.

### The real poles

Interpolate $\mathcal U$ at $1,0,-1,-2$ by a cubic. Dividing this
cubic by $(x-1)x(x+1)(x+2)$ gives four simple fractions with
residues in that order
$$
 \begin{array}{ll}
 b_1=2(V(1)-\ell),&
 b_0=-2\{X(V(0)-\ell)+k(Y-X\ell)\},\\
 b_{-1}=2\{(X-1)(V(-1)-\ell)+k(Y-X)\},&
 b_{-2}=0.
 \end{array}
$$
These follow by evaluation in (7), using $R(2)=(Y-1)/(X-1)$
and $R(-1)=\ell$. The difference $\nabla^{k-1}$ at 2 on these
fractions gives $b_1/k+b_0/(k(k+1))+2b_{-1}/(k(k+1)(k+2))$.
By the defining equation of $V$,
$$
 \begin{aligned}
 (k+1)V(1)-V(0)&=k R_*(0),\\
 (k+2)V(0)-2V(-1)&=k(-R_*(0)+2R_*(-1)).
 \end{aligned}
$$
Substitution eliminates $V$ entirely. The sum is $b_*+\eta$ with
$$
 \eta=\frac{2\big((k+2)\epsilon_0+(X-1)(\epsilon_0-2\epsilon_{-1})\big)}
                {(k+1)(k+2)}.
$$
Apply the Newton interpolation remainder to what is left after
subtracting the simple fractions. Further divided differences
just append nodes. Consequently
$$
 \mathcal E=\nabla^k Z(2)+kT\nabla^{k-1}R(2)+\eta+
 (-1)^{k-1}(k-1)!\,[-2,-1,0,1,2,\ldots,k+1]\mathcal U.          \tag{9}
$$
The cancellation of $V$ would be missed by taking valuations
before this rational addition.

### Divided differences with integral nodes

A polynomial in $\mathbb Z[x]$ has integral divided differences
on any distinct integer nodes. For its reciprocal the order-$j$
divided difference has denominator dividing the product of its
values on the $j+1$ nodes. Indeed multiplying by that product
turns the alternating determinant formula into an integral alternant
divided by a Vandermonde. The numerator is divisible in the integral
polynomial ring by each pairwise difference, hence by their product.
We use repeatedly the product rule
$$
 [x_0,\ldots,x_j](fg)
  =\sum_{i=0}^j [x_0,\ldots,x_i]f\,[x_i,\ldots,x_j]g .
$$
In particular, bounds of the form $-c-j/2$ on the valuation on
consecutive nodes compose by adding the constants $c$.

If $D=2^{e+1}d$ with $d$ odd, then
$$
 C_D(x)=(1+x^{2^{e+1}}+\cdots+x^{(d-1)2^{e+1}})
                    \prod_{i=1}^{e}(1+x^{2^i}).
$$
The first factor is odd at every integer. Each remaining factor
has valuation exactly one at odd integers and zero at even integers.
There are at most $1+j/2$ odd entries on $j+1$ consecutive nodes.
Thus both $1/C_D$ and $R=C_E/C_D$ have bound $-e-j/2$.
For $Z$ it is $-2e-j/2$, since $E C_D-D C_E$ is divisible by
$x^2-1$ in $\mathbb Z[x]$.

The falling-factorial coefficients of $R_*$ are divided differences
on $2,3,\ldots$. Those of $V$ are multiplied in degree $i$ by
$k(1+i)/(k-i)$, costing at most $L$ bits. On $j+1$ consecutive
integers starting at $t$ the divided difference of the $i$-th
basis element is $\binom ij(t-2)_{\underline{i-j}}$ for $i\ge j$
and zero otherwise. The falling factorial is divisible by $(i-j)!$
of valuation at least $(i-j-1)/2$. Thus $V$ has bound
$-e-L-j/2-1/2$.

Apply these bounds to $\mathcal U$ at order $k+3$.
The $V$ term has the two additional factors $1/C_D(x)$ and
$1/C_D(x+1)$ and the scalar $2D$ of valuation $e+2$.
Its bound is
$$
 -(e+L+\tfrac12)-2e-(k+3)/2+(e+2)=-L-2e-k/2.
$$
The terms with $2Dk$ lose at most one additional $e$ from
$R(x+1)$ on top of the two denominators. The term with $2E$ has
only those two denominators and gains at least two bits. These
terms meet the same bound. Round up to the next integer and multiply
by $(k-1)!$. The result is at least $\beta$, as are the first
two terms in (9) by the bounds on $Z$ and $R$.

Finally $\epsilon_i$ for $i=0,-1$ is minus a divided difference
of order $k$ on $i,2,\ldots,k+1$ times
$\prod_{j=2}^{k+1}(i-j)$. On every sublist there are at most
$2+j/2$ odd integers at order $j$. The product of distances is
a multiple of $k!$. Hence
$\nu_2(\epsilon_i)\ge\nu_2(k!)-2e-\lfloor k/2\rfloor$.
Only one of $k+1,k+2$ is even, and $k+2\le2^{L+1}+1$.
Consequently $2/((k+1)(k+2))$ costs at most $L$ bits. This
proves (8).

## 5. The threshold is effective and there is one exception

**Theorem 2.** If $k\ge1$ and the top coefficient in (3) vanishes
at 2, then $k\ge2$, $\mathcal B\ne0$, and
$$
 \boxed{
 \nu_2\big([q^{k-1}]J_r(2,q)\big)=
 \nu_2(P_r(2))+1+\nu_2(\mathcal B)
 -\nu_2 D-\nu_2((k+1)(k+2))
 +2\mathbf1_{(k,D,E)=(3,2,4)} .}                               \tag{10}
$$
Thus Theorem 1 follows. The proof has an elementary finite part.
If $D\mid E$, $R$ is a polynomial with nonnegative integral
coefficients of degree $T$, so the hypothesis is exactly $k>T$.

### Reduction to a finite triangle at each $k$

If the leading coefficient is zero, necessarily
$$
            D<6k,\qquad D-3k<E<D+k .                           \tag{11}
$$
Here are the estimates.

* If $T\ge k$, write $E=cD+s$, $0\le s<D$. The polynomial part
  $\sum_{i=1}^c x^{E-iD}$ has $k$-th forward difference at 2 at
  least $k!$, by the positive monomial expansion or by integration
  of its $k$-th derivative over the unit cube. The remaining
  $(x^s-1)/(x^D-1)$ has absolute value less than $1/4$ at integers
  $\ge2$, since $D-s\ge2$. Its difference has magnitude less than
  $2^k/4\le k!$.
* If $q_0=D-E\ge3k$, then for $n\ge3$,
  $R(n)/R(2)\le(4/3)(2/n)^{q_0}$. Even the sum of the absolute
  binomial weights of these ratios is below one, since
  $(4/3)(16/27)^k<1$. For $0<T<k$ and $D\ge6k$, subtract $x^T$.
  The same argument applies to $(x^T-1)/(x^D-1)$ with exponent
  $D-T\ge3k$.
* If $0<q_0=D-E<3k$ and $D\ge6k$, write
  $R(x)=x^{-q_0}-(1-x^{-q_0})/(x^D-1)$. The error after taking
  differences is at most $(4/3)2^{k-D}$. For a gamma variable
  $Z_0$ of shape $q_0$ and rate 2, the difference of the first term
  is $2^{-q_0}\mathbb E(1-e^{-Z_0})^k$, by the gamma integral.
  Jensen's inequality bounds it below by
  $2^{-q_0}(1-(2/3)^{q_0})^k\ge2^{-q_0}3^{-k}$.
  This exceeds the error for $k\ge2$.

### The tail $k\ge256$

For $E>D$, $R(2)>2^{E-D}\ge2E/D$. In particular $\mathcal B>0$.
For $E<D$, $R(2)<2^{-(D-E)}\le E/(2D)$.
If $\mathcal B=0$, the positive integer
$kE-(D-E)=kD R(2)$ would imply $D-E>kE/2\ge k$.
But $kD\,2^{-(D-E)}<6k^2 2^{-k}<1$.

Put $u=\min(D,E)$, $v=\max(D,E)$, $H=2L+6$.
In $\mathcal B=c_0+c_1 2^u+c_2 2^v$, the constant is
$(k+1)(E-D)$ and the other coefficients are $kD,-((k+1)E-D)$
in the appropriate order. All have absolute value below $2^H$ by
(11). The constant and the sum of the two lowest terms are nonzero.
For the latter use $E>D$ to get
$(k+1)T-((k+1)T+kD)2^D<0$.
For $E<D$ use $kD2^E-(k+1)(D-E)>0$.
If $u\ge H$, $\nu_2(\mathcal B)<H$. Otherwise the two lowest terms
have sum of magnitude below $2^{2H+1}$. If $v\ge2H+1$ its
valuation decides. In the remaining case the whole nonzero integer
has absolute value below $2^{3H+2}$. Therefore
$$
 \nu_2(b_*)\le 6L+20,\qquad
 \beta\ge k/2-4L-6>6L+20\qquad(k\ge256).
$$
Use $e\le L+2$ and $\nu_2((k-1)!)\ge k-L-2$ for the middle
inequality. The strict one holds at $k=256$ and at the left end
of each later dyadic interval. Equation (8) proves (10) on the tail.

### A reproducible finite certificate

For $2\le k<256$ enumerate (11) with even exponents $\ge2$,
omitting $D=E$. The [integer certificate](finite.py) tests strict
separation by the single condition
$$
 \mathcal B\not\equiv0\pmod{2^z},\qquad
 z=\beta-1+\nu_2 D+\nu_2((k+1)(k+2))>0.
$$
If this fails (including $z\le0$), first try $\nabla^k R(2)$
modulo $1000000007$. Unit inverses are checked by modular inversion.
A nonzero residue rules out the assumption. All remaining triples
are polynomial-ratio cases and are recomputed by (4) modulo that
integer. For the stronger valuation conclusion the
[rational certificate](rational.py) independently enumerates all
$D\mid E,\ k>T$ missed by strict separation. This implies $D<k$
and $2D\le E<D+k$. It evaluates (5) and (7)–(9) over $\mathbb Q$
and checks the exact valuation against the principal part.
The counts match, and a single triple has different valuations.

| Test | Triples |
|---|---:|
| entire triangle | 26,904,061 |
| strict separation | 26,891,387 |
| leading coefficient certified nonzero modulo the auxiliary integer | 12,509 |
| second coefficient certified modulo it and over the rationals | 165 |

In the exceptional triple $(k,D,E)=(3,2,4)$ one has
$b_*=-12/5$ and $B_4(2)=48/5$ by (5). The valuations are 2 and 4.
All finite $b_*$ used when the top coefficient vanishes are nonzero.
This finishes the proof.

[Modular output](finite.txt) · [Rational output](rational.txt) ·
[Separate full symbol calculation](symbolic.py) · [Output](symbolic.txt)

The auxiliary finite modulus is used only for certifying rational
inequalities. There is no modular extrapolation in $k$. The
[degree classification for two more outer letters](quadratic.md)
and [fixed-pair argument](tail.md) are independent of this
certificate.
