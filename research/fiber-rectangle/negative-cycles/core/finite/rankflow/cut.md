# The first Taylor degree of a depth test

Yuta Shibahara (corcondor) × AI. Unrefereed proof, 1 January 2027.

Take $m\ge1$, $k=m+1$, $w=3m+2$, $h=w+m=4m+2$.
Write $\mathcal G_m$ for the weight-$w$ primitive test obtained by
iterating the motivic weight-three generator $m-1$ times on the
weight-five generator. We pair coefficientwise with the
[rank lift](rank.md), retaining **all** powers of $\epsilon=1/N$.
At depths above $m$ we specify the full Lie element. Testing just
a depth-graded class on arbitrary higher-depth lifts would be ambiguous.

Let $G_m$ be its leading depth in the convention of
[Positive moments, pp. 7–9](../momenttransfer/Positive_moments.pdf#page=7).
Write $F_m$ for its gap polynomial. Explicitly $F_1(a)=a^4$ and
$$
\begin{split}
 F_{n+1}(a)&=\sum_{i=1}^n(a_i^2-a_{i+1}^2)F_n(a^{(i)})\\
 &\quad+(a_{n+1}^2-s^2)F_n(a_1,\ldots,a_n)
          +(s^2-a_1^2)F_n(a_2,\ldots,a_{n+1}),
\end{split}                                                       \tag{1}
$$
where $a^{(i)}$ merges positions $i,i+1$ by addition and $s=\sum a_i$.
Define
$$
 K_m(a)=\frac{F_m(a_1,\ldots,a_m)-F_m(a_2,\ldots,a_k)}{\sum a_i}.
$$
The division is exact. With $\partial R=[R,T]$, the numerator represents
$[G_m,U]$ and the quotient represents a Lie element $K_m$ with
$\partial K_m=[G_m,U]$. A factor $\partial^j U$ in a word stands for
the $j$th power of the corresponding gap. For the generators the
quotients are $[\partial U,U]$ and
$[\partial^3 U,U]-[\partial^2 U,\partial U]$. If $D_R U=[R,U]$,
$D_R T=0$, the quotient for $D_R S-D_S R+[S,R]$ is
$D_R K_S-D_S K_R$ by Jacobi. In particular $K_m$ is a Lie word
combination of length $k$ in the gap letters, of total gap degree $2m+1$.

For $k$ marks $a_1,\ldots,a_k$ and an ordering $\pi$, put $Y_0=0$ and
$$
 Y_i+xY_i(s-Y_i)=\sum_{j=1}^i a_{\pi(j)},\qquad
 \delta_i=Y_i-Y_{i-1}.                                            \tag{2}
$$
Use the branch regular at $x=0$. Define
$$
 H_m(a)=(-1)^m\left(\prod_i a_i\right)
           [x^m]\sum_{\pi\in S_k} K_m(\delta_1,\ldots,\delta_k).
                                                                    \tag{3}
$$
This is $Q_m$ of the mixed-moment paper, with **all** constants
included. In particular
$$
 H_m(\mathbf1)=(-1)^{m+1}8m\,m!L_m,\qquad
       \prod_i a_i^2\mid H_m(a).
                                                                    \tag{4}
$$
One derivation of (4) is formula (8) of that paper and
[the symbol calculation](../squareprobe/kernel.md). Only vanishing
when one argument is zero, immediate in (3), is needed for the
collision identity.

## 1. A Lie identity and the sign convention

We spell out the test so the argument is independent of conventions
for time ordering. For a free Lie polynomial $P$ write $d_P X=0$,
$d_P Y=[Y,P]$. Use
$$
 \{P,Q\}_+=[P,Q]+d_P Q-d_Q P.
$$
Let $J=[X,Y]$, and set
$$
\begin{split}
 p_3&=[X+Y,J],\\
 U(X,Y)&=\operatorname{ad}_X^4Y+
       2\operatorname{ad}_X^2[Y,J]-\tfrac32[J,[X,J]],\\
 p_5&=U(X,Y)-U(Y,X),\qquad
 \psi_m=\operatorname{ad}_{p_3,+}^{m-1}p_5.
\end{split}
$$
Here $\operatorname{ad}_X Y=[X,Y]$. On the column transport
of [rank.md, (6)](rank.md) the primitive test inserts
$$
                    (-1)^m\psi_m(\bar A,-\bar A-C).             \tag{5}
$$
Boundary factors are rational and stay outside this operation.

Here is a normalization check. In the convention of
[Brown, §§2–3 and Example 8.5](https://arxiv.org/pdf/1301.3053),
the earliest letter is on the left, the forms are $du/u$ and
$du/(1-u)$, and the Lie bracket of the action is $-\{\, ,\,\}_+$.
The canonical coefficient of $\zeta(b)$, modulo products, is
$-p_b(X,-Y)$ for $b=3,5$. This can also be seen by reversing
the admissible words and reading the usual decreasing-index zetas.
At weight five the coefficients of
$\zeta(5),\zeta(4,1),\zeta(3,2),\zeta(2,3)$ modulo products are
$1,2,-11/2,9/2$ times $\zeta(5)$. Indeed use the sum formula, the
harmonic product of weights two and three, and the shuffle product
with coefficients $6,3,1$ on the last three. Duality gives the
remaining admissible words. Regularized shuffle fixes the other
coefficients. Substituting $Y\mapsto-Y$ intertwines the two actions
with the same bracket sign, so the $m$ generator signs and $m-1$
bracket signs give $-\psi_m(X,-Y)$. Reversing the order of letters
on a Lie element of weight $w$ multiplies it by $(-1)^{w-1}$, giving
(5). This gives a direct algebraic specification as well as its
motivic interpretation. See [lie.py](lie.py).

Put $Z=-X-Y$. Both displayed generators satisfy
$$
                 [Y,p(X,Y)]+[Z,p(X,Z)]=0.                      \tag{6}
$$
This is checked by expanding the two small polynomials.
Condition (6) says that $d_p$ commutes with swapping $Y,Z$.
It is preserved by the bracket because
$[d_P,d_Q]=d_{\{P,Q\}_+}$. The number of $Y$'s in $\psi_m$ is at
least $m$, and its $m$-letter part in $Y$ is $(-1)^{m-1}G_m$.
Indeed the two generators start with the even iterates of
$\partial$ and the recursion in (1) uses the negative of the plus
bracket.

Now let $P(X,C)=\psi_m(X,-X-C)$. By (6),
$$
                  [X+C,P]=[C,\psi_m(X,C)].
$$
The right side starts in $C$-degree $m+1$. Degree by degree, any
earlier term of $P$ must commute with $X$. In the free associative
algebra a polynomial commuting with $X$ contains only powers of $X$
(compare the words beginning in the other letter, then strip the
initial $X$). In our weight there is no such Lie term. The same
argument and $\partial K_m=[G_m,U]$ give
$$
 \boxed{(-1)^m P(X,C)=-K_m(X,C)+O(C^{m+2}).}                    \tag{7}
$$
In particular the change of puncture forces **one additional**
multiplication letter. This constraint uses the actual generators.

## 2. Two separate degree bounds

Use the ordinary polynomial lift of [rank.md, §4](rank.md) before
taking the quotient. An iterated commutator of $w$ differential
operators of orders $d_i$ has order at most $\sum d_i-(w-1)$.
Negative order means zero. For a monomial of (5) with $q\ge k$
copies of $C$ at total mark degree $j$ and $\epsilon$-degree $n$,
the two bounds of that section give, separately,
$$
      \operatorname{ord}\le j-q-(w-1),\qquad
      \operatorname{ord}\le n+1-q.
$$
Each $C$ has order zero and mark degree one. Thus (5) begins at
least in $z^h\epsilon^m$. Rational boundary factors have no negative
degrees and do not change this statement. At **exactly** degree $h$
we must have $q=k$, and only the top differential orders of the
$\bar A$ letters can contribute. The resulting operator is
multiplication. Replacing any one of those letters by a smaller
order makes it zero. One can consequently compute it with
$$
                  T=f_\epsilon(A)=
                    \frac{1-\sqrt{1-4\epsilon A}}{2\epsilon}    \tag{8}
$$
in place of $\bar A$, retaining every power of $\epsilon$. The
boundary factors at this degree are exactly $\ell$ and $1$.
The scalar $-zS$ in $C$ vanishes in a Lie word. In (8) one may also
use the root of $T+\epsilon T(zS-T)=A$ since this has the same top
symbols. Indeed every new occurrence of $zS$ drops the order by one.
This explains both the square root and the linear term of (2).

## 3. Diagonalization and all collisions

Change coordinates to $y_i=x_i/(1-\epsilon\sum x_j)$. The inverse
is $x_i=y_i/(1+\epsilon\sum y_j)$. Both maps preserve the square
ideal. Direct differentiation gives $A y_I=z c_I y_I$. After dropping
the central constant, the other letter acts by multiplication by
$$
 zG=z\sum_{T\ne\varnothing}(-\epsilon)^{|T|-1}(|T|-1)!\,c_T y_T,
              \qquad c_T=\sum_{i\in T} c_i.                    \tag{9}
$$
The terminal row satisfies, for $t=|T|$,
$$
  \ell y_T=\frac{N^t}{(N-b+t)_{\underline t}}
          =\frac{N^t(N-b)!}{(N-b+t)!}.                         \tag{10}
$$
For example expand the inverse power in $y_T$ and sum
$\sum_{j=0}^{b-t}\binom{b-t}j t^{\overline j}\epsilon^j
N^{t+j}/(N)_{\underline{t+j}}$, where the overline denotes a rising
factorial. After clearing denominators, use the rising-factorial convolution
$\sum_j\binom{b-t}j t^{\overline j}(N-b+1)^{\overline{b-t-j}}
 =(N-b+1+t)^{\overline{b-t}}$.

A nonzero chain of $k$ multiplications (9) uses disjoint nonempty
blocks of some set $T$. Its diagonal differences in (8), reading
the action from the right, are precisely $z\delta_i$ of (2), with
marks $a_i=c_{B_i}$ and $x=\epsilon z$. Here one uses the scalar
adjustment with $s=\sum a_i$ separately on this chain. To justify
this when $T$ is a proper subset, first fix the $k$ multiplication
monomials by polarization, replacing $G$ by a linear combination
of them. The order bound still applies for any scalar adjustment.
Extract their multilinear coefficient and then sum. Alternatively
use the pure square root first and note the leading coefficient
is unchanged by normalizing the grid.

The operator is $-K_m$ by (7). Each letter $\partial^a U=[\ldots
[U,T],\ldots,T]$ contributes **input minus output** to the power
$a$, giving $(-1)^{2m+1}$. Reading the gap letters right to left
contributes $(-1)^{k-1}$ since $K_m$ is Lie in those letters. With
the outer minus the total is $(-1)^m$, as in (3). The $k$ multipliers
and $2m+1$ gap powers use $z^w$. Thus $[z^h]$ takes exactly the term
$x^m$, contributing $\epsilon^m$. Every order of the $k$ blocks is
included, even when their sums coincide. Multiplication by (10)
yields the promised finite formula, with $(N)_{\underline 0}=1$:
$$
 \boxed{\displaystyle
 (N)_{\underline b}\,\mathcal G_m [z^h]M_N=
 N\sum_{T\subseteq[b]}(N)_{\underline{b-|T|}}
  \sum_{\substack{\pi\vdash T\\|\pi|=k}}
    \prod_{B\in\pi}(-1)^{|B|-1}(|B|-1)!\,
                  H_m((c_B)_{B\in\pi}).}                        \tag{11}
$$
Here $\pi\vdash T$ means an unordered set partition and the product
multiplies a **single** $H_m$. Both sides are expansions at infinity.
In particular they vanish for $b<k$ and for $b=k$ the cut is
$N H_m(c)/(N)_{\underline k}$. For every fixed $b$ the
$\epsilon^m$ coefficient is $\sum_{|T|=k}H_m(c_T^{\rm list})$,
where the superscript denotes the list of individual marks.
This is precisely the leading labelled, connected extraction of the
earlier papers. The comparison [at exactly $k$ labels](overlap.md)
works even beyond degree $h$.

Identity (11) concerns the cut of an **asymptotic series**. In
particular it does not assign a nonrational component to a finite
rational path sum. See [powers.md](powers.md) for its diagonal form.
