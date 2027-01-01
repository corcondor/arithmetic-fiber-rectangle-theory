# The two constructions agree on the full test at the threshold

Yuta Shibahara (corcondor) × AI. Unrefereed proof, 1 January 2027.

Here we compare the rank construction with the chamber expansion
on $b\le k=m+1$ fixed labels. We keep all Taylor degrees in the
marks and all inverse powers of $N$, but only the specified bracket
of weight $w=3m+2$. The comparison uses a matching polynomial
expression. It does not require injectivity of the period map.

Write $S=\sum c_i$, $Z=zS$, $\epsilon=1/N$. Use the grid (2) and
gap polynomial $K_m$ of [cut.md](cut.md) with marks $c_i$ and
$x=\epsilon z$. Set
$$
 g_N(Z)=\sum_{r\ge0}
  \frac{(-1)^r Z^{\overline r}Z_{\underline r}}
       {r!\,(N+1)^{\overline r}}.
$$
The mixed-moment paper gives this rational formal coefficient
in the chamber contraction. For $b=k$, both evaluations give
$$
 \boxed{\mathcal G_m M_N=
 (-1)^m (1-\epsilon^2 Z^2)g_N(Z)
       \frac{N^k}{(N)_{\underline k}}\,
       z^w\left(\prod_i c_i\right)
       \sum_{\pi\in S_k}K_m(\delta_1,\ldots,\delta_k).}         \tag{1}
$$
For $b<k$ both vanish. One useful consequence at $b=k$ is that
the tested series vanishes to **all** orders for any missing mark.

## 1. The rank side

In the $y$ coordinates of [cut.md, §3](cut.md) the letter $A$ is
diagonal and $C=-Z+zG$ is a scalar plus strictly raising terms.
The entire gauge construction uses products of such operators.
The endpoint column arises by applying these operators to $1$.
The endpoint row arises by applying $\ell$ on their left. Thus no
label once acquired can be lost. The $k$ copies of $C$ required in
the free Lie identity (7) must use the raising part, since the
constant part is central. When $b=k$, each of these steps uses
exactly one label. The endpoint transformations and all occurrences
of $\bar A$ must be diagonal. Higher terms of (7) vanish. This
argument also proves the zero assertion for $b<k$.

On an intermediate diagonal with $A=a$ the letter $C$ is $-Z$.
The singularity at zero of the scalar modified equation has residue
$$
 -\epsilon^{-1}\operatorname{res}_0
  \log\left(1-\epsilon\,\frac{a-uZ}{u(1-u)}\right)=T,
 \qquad T+\epsilon T(Z-T)=a.                                   \tag{2}
$$
This follows either by the residue argument of
[rank.md, §4](rank.md) or by factoring the numerator using its two
roots. The root near zero is $\epsilon T$, and only
$\log(1-\epsilon T/u)$ contributes. The diagonal gauge does not
change the residue. Putting $a=z\sum_{j\le i}c_{\pi(j)}$ recovers
$T=zY_i$ **exactly**. Thus the signs and word order are those
already checked in [cut.md, §3](cut.md), at every Taylor degree.

It remains to determine the two scalar endpoint factors. It suffices
to take $Z$ a nonnegative integer. At each order in $\epsilon$
the normalized scalar corrections are polynomial in $Z$. This
follows from (4)–(5) of [rank.md](rank.md) in the commutative
diagonal case, where no commutators enter, and from the products
below after taking their logarithms and summing powers. The leading
solutions $(1-u)^Z,u^{-Z}$ are factored out before interpolation.

The left column in the empty sector is evaluated at $u=t/N$.
The right row in the full sector is evaluated at the **next** mesh
point, divided by $\ell y_{[k]}$. For $t$ near the middle and
large $N$ their exact scalar products are
$$
\begin{split}
 \prod_{s=1}^t(1+Z/(N-s))^{-1}
  &=(1-u)^Z\prod_{j=0}^{Z-1}
                  \frac{1+\epsilon j/(1-u)}{1+\epsilon j},\\
 \prod_{s=t+1}^{N-1}(1-Z/s)^{-1}
  &=u^{-Z}\prod_{j=1}^Z
                  \frac{1-\epsilon j}{1+\epsilon(1-j)/u}.
\end{split}
$$
The $u$-dependent rational factors after the leading powers
are the respective gauge and inverse gauge since they tend to one
at infinity. This identification also follows from the scalar
difference equations, with the endpoint normalizations in (2)
of the rank proof. Their constant factors therefore multiply to
$$
 \frac{\prod_{j=1}^Z(1-\epsilon j)}
      {\prod_{j=0}^{Z-1}(1+\epsilon j)}
  =(1-\epsilon^2 Z^2)
       \frac{(N)_{\underline Z}}{(N+1)^{\overline Z}}
  =(1-\epsilon^2 Z^2)g_N(Z).
$$
The last equality is the terminating binomial identity in the
[mixed-moment paper, pp. 4–5](../momenttransfer/Positive_moments.pdf#page=4).
Polynomial interpolation at each inverse-size order proves (1)
after multiplying by $\ell y_{[k]}=N^k/(N)_{\underline k}$.

## 2. The chamber side

At most $k-1$ independent indices remain after translation in the
[ordered chambers](../third/depth.md). To pair with this bracket on
$k=m+1$ labels, the only possible depth-$m$ terms are the strict
endpoint chains on all labels. Contact faces and equality of
adjacent ranks lose an index. Interior pivots give products of
two chains. The leading depth of the functional here is exactly
the one used on the gaps in the mixed-moment paper. The endpoint
calculation on [p. 7](../momenttransfer/Positive_moments.pdf#page=7)
gives $(-1)^m z^{w-m-1} K_m(\delta)$ for each order, before the
common contraction factor (5) there. This weight extraction keeps
the full grid, prior to taking its first nonzero Taylor degree.
The contraction is
$(1-\epsilon^2 Z^2)g_N(Z)N^k\prod_i (zc_i)/(N)_{\underline k}$.
Multiplication gives (1) because $k=m+1$. Together these computations
compare the **specified test**, not every motivic component. For
more labels, the leading $\epsilon^m$ term at degree $h$ also agrees
by the connected rule. Higher orders on more labels in this note
use the rank lift unless otherwise indicated.

## 3. The next Taylor degree and a parity check

The whole tested series (1) is even in $z$. In (2) of the grid,
reversing a permutation and replacing $x$ by $-x$ complements its
successive partial sums and reverses the gaps. Reversing the $k$
gap letters contributes $(-1)^m$. Since $w+m$ is even, multiplication
by $z^w$ gives the asserted parity. The endpoint factor is also even
by its defining rising and falling products. Thus at fixed marks,
writing $P_j=(-1)^m\prod c_i\,[x^j]\sum_\pi K_m(\delta)$, we get
$$
  \mathcal G_m [z^{h+2}] M_N
   =\frac{N^k}{(N)_{\underline k}}\left(
       \epsilon^{m+2}P_{m+2}
       -\epsilon^m H_m(c)\,S^2
          \left(\epsilon^2+\sum_{s\ge1}
              \frac{(s-1)!}{s(N+1)^{\overline s}}\right)\right).
$$
Indeed the coefficient of $Z^2$ in the $s$th summand of $g_N(Z)$
is $-(s-1)!/(s(N+1)^{\overline s})$ for $s\ge1$.
The parenthesis is understood as a formal expansion at infinity.
Its order is one. If the equal mark were a zero, **the entire
endpoint term** in this next degree would disappear. This is a
conditional statement and does not prove such a zero exists.
