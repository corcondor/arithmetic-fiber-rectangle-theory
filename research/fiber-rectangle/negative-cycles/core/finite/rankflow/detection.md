# Detection at every depth by a positive empirical moment

Yuta Shibahara (corcondor) × AI. Unrefereed proof, 1 January 2027.

This is a result at **fixed** Lie element $G_m$. It applies whether
or not the first coefficient is zero. The degree of the positive
observation may have to increase. At the original degree there is
still a conjecture.

## 1. The first degree and the full generating function

Let $k=m+1,\ w=3m+2,\ h=4m+2$, $\epsilon=1/N$ and
$B_{j,k}=[z^j]\mathbb E U(z)^k$ as in [powers.md](powers.md).
All these numbers are strictly positive for even $j\ge 2k$, $N>1$.
Use the **same** weight-$w$ Lie functional $\mathcal G_m$ for every
$j$. Put
$$
 A_i+xA_i(k-A_i)=i,\qquad A_i(0)=i,\quad 0\le i\le k ,
 \qquad \delta_i=A_i-A_{i-1}.
$$
Write
$$
 \Phi_m(x)=F_m(\delta_1,\ldots,\delta_m),\qquad
 d_m=\operatorname{ord}_{x=0}\Phi_m,\qquad
 D=[x^{d_m}]\Phi_m .
$$
Here $F_m$ is (1) of [cut.md](cut.md). In particular $D$ is
**not** defined to be $L_m$. The [grid theorem](../eighteenth/moment.md)
gives $d_m<\infty$, $d_m\ge m-1$ and $d_m\equiv m-1\bmod 2$.
At $m=1$ the same holds by inspection.

**Theorem.** The smallest $j$ for which $\mathcal G_m B_{j,k}$ is
not the zero formal series is even and equals
$$
 \boxed{j_* = w+1+d_m=h+(d_m-m+1).}
$$
Exactly one inverse-size order survives there, with
$$
 \boxed{\mathcal G_m B_{j_*,k} =
       (-1)^{m+1}4m!\,(m+1+d_m)\,D\,\epsilon^{d_m+1}\ne0.}       \tag{1}
$$
In particular the single-bracket nonvanishing conjecture is equivalent
to $j_*=h$ at every depth. This is about the Taylor degree of a
positive sample moment. It does not turn the unknown diagonal value at
the original spin order into a known nonzero number.

**Proof.** By the comparison [on at most $k$ labels](overlap.md),
the only surviving contribution to $\mathcal G_m\,\mathbb E U(z)^k$
is the all-distinct one with factor $(N)_{\underline k}/N^k$.
Missing or coincident labels use fewer than $k$ factors and vanish
at **all** Taylor degrees. The order sum has $k!$ equal terms.
Reflection of the grid gives $A_i(-x)=k-A_{k-i}(x)$ and reflection
of $F_m$ contributes $(-1)^{m-1}$. The denominator of $K_m$ is $k$
because $A_k=k$. Thus, with $R_N(Z)=(1-\epsilon^2 Z^2)g_N(Z)$
and $g_N$ as in [overlap.md](overlap.md),
$$
 \boxed{\mathcal G_m\,\mathbb E U(z)^k
  = (-1)^m m!\, z^w R_N(kz)\,
       \big(\Phi_m(x)-(-1)^{m-1}\Phi_m(-x)\big),\quad x=\epsilon z.} \tag{2}
$$
In particular the lift comparison in that note applies throughout
this proof. The leading power $x^{d_m}$ cancels. To control the next
one without assuming $L_m\ne0$, put
$$
 u=\frac{(1+kx)^2}{4x},\qquad
 J_m(u)=F_m\big((\sqrt{u-i+1}-\sqrt{u-i})_{i=1}^m\big).
$$
Use principal series at infinity throughout this calculation. By
homogeneity the parenthesis in (2) equals
$$
 x^{-m-1}\big(J_m(u)-J_m(u-1)\big).                            \tag{3}
$$
Indeed one grid uses slots $0,\ldots,m$ and the other $1,\ldots,k$,
with common scaling $x^{-1/2}$ in the gaps. Since
$x^{-m-1}J_m(u)=\Phi_m(x)$ and $x\sim1/(4u)$,
$$
  J_m(u)=D(4u)^{-n}+O(u^{-n-1}),\qquad n=m+1+d_m.
$$
The difference in (3) has leading term $-4nD\,x^{d_m+1}$ after
scaling. Higher terms of $J_m$ lose at least one order upon
differencing, so none can cancel it. Since $R_N(0)=1$, this proves
(1). At $d_m=m-1$ the result is
$(-1)^{m+1}8m\,m!\,L_m\,\epsilon^m$, providing a normalization check.

## 2. The entire quadratic extension remains visible

After dividing away the known prefactors in (2), the series
$$
    W_m(x)=\Phi_m(x)-(-1)^{m-1}\Phi_m(-x)
$$
generates the **same full field** as $\Phi_m$ over $\mathbb Q(x)$:
$$
 \boxed{\mathbb Q(x,W_m)=\mathbb Q(x,\sqrt{\Delta_1},\ldots,
         \sqrt{\Delta_m}),\qquad
       \Delta_i=(1+kx)^2-4ix .}                                 \tag{4}
$$
In particular taking the difference needed by the positive
observable does not collapse the multi-quadratic degree $2^m$.
This concerns the algebraic factor after removing $R_N$.
It places the elliptic quotients from the
[earlier grid study](../ninth/grid.md) in the field of this
normalized response. It gives no statement about $L_m$ from complex
multiplication alone.

**Proof.** The radicals have independent square classes by disjoint
simple branch points. A branch at $x=0$ is specified by a subset of
the $m$ interior signs, with slots $0,k$ fixed positive. On each
list of $m+1$ slots the coefficient of the pole $x^{-2m-1}$ is a
common nonzero multiple of the first variation in
[the degree proof](../eighteenth/degree.md).
For the shifted list one may add 2 to the seed coefficient $i+j$,
which adds a multiple of the vanishing linear seed. For $m\ge3$
the support for the left list is the set of singleton flips
$1,\ldots,m-1$ and for the right list it is $2,\ldots,m$.
The unused sign in each is the **fixed** outer endpoint, and
each list contains the opposite fixed endpoint. Thus in (3) the
values on the combined support, up to one common factor, are
$$
          (-1)^i(m+1)\binom{m-1}{i-1}\quad (1\le i\le m).
$$
All are nonzero by Pascal's identity. For $m=2$ the left and right
variation tables at the patterns $\emptyset,1,2,12$ are
$(0,-2,1,1)$ and $(0,1,-2,1)$, with difference $(0,-3,3,0)$.
Translation of the sign group fixing these data must be trivial:
for $m\ge3$ it would have to send a singleton to a different one,
and then sends a third singleton to a set of size three. For
$m=2$ the two nonzero values differ. At $m=1$ changing the sign of
the sole radical introduces a pole in $A_1^4-(2-A_1)^4$.
The stabilizer is trivial, proving (4).

## 3. A bound using changes of sign around the cycle

The following estimate improves the previous norm bound for $m\ge5$.
For $m\ge3$, with $k=m+1$,
$$
 \boxed{ k+d_m\le k(2^m-1)- k 2^{m-2}
                   -\left(\binom{k}2-(m-1)\right). }           \tag{5}
$$
Take the norm of $J_m(u)$ in the sign extension modulo global
reversal as in [the grid proof](../eighteenth/moment.md).
It is a nonzero polynomial in $u$ by integrality. The principal
branch vanishes at infinity to order $k+d_m$, so the sum of the
pole bounds for the other branches is an upper bound for this order.

For a sign pattern $s$ count changes $c$ around the **closed**
list including the last-to-first edge. Scale each squared gap by
$4u$ and write
$$
   q_{ij}=\frac{(s_i\sqrt{u-i}-s_j\sqrt{u-j})^2}{4u}.
$$
Its constant term is the indicator of opposite signs. In the cyclic
deletion recurrence every coefficient is the difference of the two
incident $q$'s. Any deletion either preserves $c$ or drops it by
two. In the latter case the incident signs both change, giving an
extra factor $u^{-1}$. For $m\ge2$ the two-slot seed can be replaced
by $q_{ij}^2-q_{ij}$, since a seed $q_{ij}$ gives zero on every
triple. This new seed has order at least one if the final two signs
differ and at least two otherwise. Thus the scaled expression
vanishes to order at least $c/2$ and the pole order is at most
$k-c/2$. The $2^m$ sign patterns modulo global reversal are the
even subsets of the $k$ edges, giving total $c/2$ equal to
$k2^{m-2}$. Among the $\binom{k}2$ patterns with $c=2$, only $m-1$
can have pole order $k-1$ by the first-variation support theorem.
Subtracting one for each of the others proves (5).

The resulting bound still grows exponentially. Keeping only four
periodic patterns and accounting for the approximation 3-adically gives
a [linear bound](linear.md). Neither estimate proves $d_m=m-1$.
