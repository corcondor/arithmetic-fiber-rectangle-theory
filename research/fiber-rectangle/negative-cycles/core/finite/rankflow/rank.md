# From ranks to a rational differential equation

Yuta Shibahara (corcondor) × AI. Research note, 1 January 2027. The question
is Shibahara's. The construction and checks here are AI-assisted. This
proof uses the centred internal coordinates of the
[mixed-moment paper](../momenttransfer/Positive_moments.pdf). No
assumption on the independence of real zeta values enters.

## 1. A finite matrix product

Take $b$ fixed labels among $N>b$ particles. Put $\epsilon=1/N$ and
$$
 X_{\pi(i)}=\sum_{t=i}^{N-1}U_t/t-\sum_{t=1}^{i-1}U_t/(N-t),
 \qquad M_N=\mathbb E\exp(z\sum_{i=1}^b c_iX_i).
$$
Here $\pi$ is a uniform ordering and the $U_t$ are independent
mean-one exponentials, independent of the ordering. The sign of all
$X_i$ is immaterial by reversal. Truncate in $z$ at any fixed degree.
All products of positive-degree operators are then nilpotent in
sufficient length.

Use **commuting** variables $x_i$ with $x_i^2=0$. Write $x_I=\prod_{i\in I}x_i$,
$D=\sum x_i\partial_{x_i}$, $D_c=\sum c_i x_i\partial_{x_i}$,
$G=\sum c_i x_i$, $S=\sum c_i$ and use multiplication for scalar
polynomials. Let
$$
 A=z(D_c-\epsilon G D),\qquad C=z(G-S),\qquad B=A+C,\qquad
 \ell x_I=\frac{N^{|I|}}{(N)_{\underline{|I|}}}.
$$
An underline denotes a falling factorial. In particular $A1=0$ and
$\ell B=0$. For the second identity put $c_I=\sum_{i\in I}c_i$ and
use $(1-|I|\epsilon)\ell x_{I+i}=\ell x_I$ for $i\notin I$.

**Finite identity.** Starting at $f_0=1$ compute in increasing $t$
$$
 f_t=(1-A/t-B/(N-t))^{-1} f_{t-1}\quad (1\le t<N).
 \qquad M_N=\ell f_{N-1}.                                      \tag{1}
$$

To prove (1), let $S_t$ be the set of labels in the first $t$ places.
At time $t$ interpret $x_I$ as the **basis function**
$N^{|I|}{\bf1}_{I\subseteq S_t}/(t)_{\underline{|I|}}$ for $|I|\le t$.
This interpretation is linear, not multiplicative. Conditional on $S_t$,
the previous set is uniform among its $(t-1)$-subsets. Thus conditioning
from time $t-1$ to time $t$ keeps every old basis coefficient.
The multiplier of $U_t$ in the exponent is
$$
 z\left(\frac{N c_{S_t\cap[b]}}{t(N-t)}-\frac{S}{N-t}\right).
$$
Multiplying the function for $I$ by this quantity gives diagonal
coefficient $z(Nc_I/[t(N-t)]-S/(N-t))$ and raising coefficient
$zc_i(t-|I|)/[t(N-t)]$ for $i\notin I$. These are exactly the entries
of $A/t+B/(N-t)$. Raising vanishes at $|I|=t$, so the missing functions
never enter. Integration over $U_t$ gives the geometric series in (1).
Finally the unconditional mean of the basis function is $\ell x_I$.

## 2. A formal solution with a genuine asymptotic expansion

Let $u=\epsilon t$ and
$$
 H(u)=A/u+B/(1-u)=A/[u(1-u)]+C/(1-u).
$$
For fixed $z$-degree, work formally in $\epsilon$ and seek column $f$
and row $g$ satisfying
$$
 f(u-\epsilon)=(1-\epsilon H(u))f(u),\quad f(0)=1,\qquad
 g(u+\epsilon)=g(u)(1-\epsilon H(u)),\quad g(1)=\ell.             \tag{2}
$$
Only the column is required regular at zero and only the row at one.
After Taylor expansion and division by $\epsilon$ the first equation
reads
$$
 f'=Hf+\sum_{r\ge2}\frac{(-1)^r\epsilon^{r-1}}{r!} f^{(r)}.
$$
In increasing $\epsilon$-degree, and then increasing $z$-degree, a
single integration now gives each coefficient. $A f(0)=0$ removes
the apparent pole at zero. The row works from the other side using
$g(1)B=0$. All endpoint Taylor coefficients belong to $\mathbb Q[c]$,
up to the rational scalar coefficients in $\ell$. These solutions
exist coefficientwise on $0<u<1$, with their indicated regular endpoints.
The formal series
$$
                       g(u+\epsilon)f(u)                        \tag{3}
$$
is independent of $u$. Its backward difference vanishes by (2).
The first nonconstant coefficient would have zero derivative.

Here are error details that avoid a formal matching assumption. On
$[0,2/3]$ for the column and $[1/3,1]$ for the row truncate (2)
through degree $R$ in $\epsilon$. On their respective half meshes
away from the singular endpoint, the one-step residuals are
$O(\epsilon^{R+2}(1+1/u))$ and $O(\epsilon^{R+2}(1+1/(1-u)))$.
This follows by Taylor's theorem with bounded derivatives on the
closed half intervals. At a mesh step we only need $t\ge1$ and
$t\le N-1$. The extra reciprocal allows even the truncation of the
rational row boundary. The endpoint errors are at most
$O(\epsilon^{R+1})$. At $z$-degree through $J$, any consecutive
product of the geometric inverses in (1) is bounded coefficientwise
by $O_J((1+\log N)^J)$ for fixed marks. Indeed take a majorant for
each degree-one operator bounded by $K(1/t+1/(N-t))$ and expand.
The exact backward row recurrence is $g_t=g_{t+1}(1-\epsilon H(t/N))^{-1}$
with $g_N=\ell$. Summing the residuals, and taking the exact overlap
$g_{t+1}f_t$ at $t=\lfloor N/2\rfloor$, proves that (3) gives (1)
through order $R$ with an $O(\epsilon^{R+1}(1+\log N)^{2J+2})$
error. Doing the calculation one order farther gives
$O(\epsilon^{R+1})$ at order $R$. This argument is coefficientwise.
No limit with a growing Taylor degree is used.

## 3. Normal form with three singularities

There is a rational matrix series $K$ such that $f'=K f$ and
$h'= -hK$ for $h(u)=g(u+\epsilon)$. Determine it universally by
$$
 K=H+\sum_{r\ge2}\frac{(-1)^r\epsilon^{r-1}}{r!}K_r,\qquad
 K_1=K,\qquad K_{r+1}=K_r'+K_r K.                               \tag{4}
$$
The recursion is triangular in $\epsilon$. Every fundamental
solution of this differential system satisfies the column difference
equation. Multiplication by such an invertible fundamental matrix
on an interior interval reduces any solution of (2) to a formally
periodic column, hence to a constant. The row assertion follows by
pairing with the same fundamental matrix. Coefficients of $K$ have
poles only at 0 and 1, are $O(1/u)$ at infinity, and $K-H=O(1/u^2)$
there, by induction.

Choose $U=1+O(\epsilon)$ rational coefficientwise with $U(\infty)=1$,
and a constant operator $\bar A=A+O(\epsilon)$ such that
$$
 K U=U'+U\left(\frac{\bar A}u+\frac{\bar A+C}{1-u}\right).
                                                                    \tag{5}
$$
For completeness the construction is unique with these conditions.
At order $n>0$ in $\epsilon$, then degree $j$ in $z$, all terms
involving the unknown $U_{n,j}$ apart from its derivative have
strictly higher degree in $z$. The remaining known difference $R$
has at most the two poles and is $O(1/u^2)$ at infinity. Assign the
coefficient $\operatorname{res}_0R$ to the correction of $\bar A$
and integrate
$R-(\operatorname{res}_0 R)/[u(1-u)]$ with constant fixed at infinity.
This is rational since both residues are zero. Products use only
rational coefficients. Everything is the identity or zero as appropriate
at $z=0$.

The column $U^{-1}f$ has a Laurent expansion at zero and the row $hU$
one at one, with rational Taylor data in the marks. They are actually
regular there. For the column a negative lowest exponent $n$ would
require $n-\bar A$ to have kernel. This is invertible since $\bar A$
has positive $z$-degree. One can argue at each finite truncation in
both variables. The row uses the analogous residue at one. Let their
limiting column and row be $r$ and $l$. Thus $\bar A r=0$ and
$l(\bar A+C)=0$. At $z=0$ they are $1,\ell$.

Consequently (3) equals
$$
                  l\,\Phi(\bar A,\bar A+C)\,r.                  \tag{6}
$$
Here $\Phi(P,Q)$ is transport for $P\,du/u+Q\,du/(1-u)$ from zero to
one, acting on columns with the latest letter on the left. Tangential
regularization is harmless after pairing with these boundary data.
For instance each word surviving both end factors starts on the
right with the regular form at zero and ends on the left with the
regular form at one. Define the **rank lift** by using the motivic
iterated integrals for this transport. Equation (3) proves the
period statement to every order. Comparison with another lift needs
a separate proof. See [the extraction](cut.md) and
[the collision identity](powers.md).

## 4. The principal symbol

In the free rational matrix construction retain $A$ as a formal
letter until substitution. Compute differential orders on the
ordinary polynomial ring **before** descending to the squarefree
quotient. All actual operators preserve the ideal $(x_i^2)_i$.
There are two useful bounds.

* A term of mark degree $j$ has order at most $j$, and its part of
order $j$ uses no $C$. The order-$j$ symbol of $\bar A$ is
$$
   \operatorname{top}\bar A=
       \frac{1-\sqrt{1-4\epsilon p}}{2\epsilon},\qquad
           p=\operatorname{symb} A .                          \tag{7}
$$
Here the degree-$j$ part of the right side gives the corresponding
symbol, keeping the $\epsilon$ already inside $A$.
* At $\epsilon$-degree $n$, $\bar A$ has order at most $n+1$.

For (7), products in top order commute. Equation (5) changes the
commutative connection only by a logarithmic derivative of a formal
rational series starting with 1. Its residue vanishes coefficientwise.
For commutative $K$ the logarithm of (2) for a fundamental solution
gives
$$
 \epsilon^{-1}\int_{u-\epsilon}^u K(s)\,ds
         =-\epsilon^{-1}\log(1-\epsilon H(u)).
$$
Terms beyond the first on the left are derivatives, with zero
residue. Now $H$ in the top symbol is $p/[u(1-u)]$, whose $j$th
power has residue $\binom{2j-2}{j-1}p^j$. Division by $j$ gives (7).
In particular the quadratic inverse comes from the two endpoints
of the rank recurrence.

To check the second bound **one must control conjugation**. In (4)
every monomial at $\epsilon$-degree $n$ is a word of length at most
$n+1$ in the two letters, before restoring the $\epsilon$ in $A$.
This follows by counting the $r-1$ powers paid by $K_r$ and its at
most $r$ factors. Gauge reduction can instead be performed by
successive exponentials $\exp(\epsilon^n V_n(u))$ for $n=1,2,\ldots$,
each constructed by the same residue and integration rule. At order
$n$ the only new non-derivative term is a commutator with the
order-zero connection. Commuting with an operator of order one
or less cannot increase order. All higher terms in an exponential
gauge are nested commutators, including those with its derivative.
Orders at most $i+1$ and $j+1$ give order at most $i+j+1$ after a
commutator. Induction proves the bound for the reduced connection.
In this argument an order-zero-in-$\epsilon$ connection includes
all of $A$ if treated as a formal letter. Restoring its actual
$\epsilon$-dependence only increases the bookkeeping degree.
