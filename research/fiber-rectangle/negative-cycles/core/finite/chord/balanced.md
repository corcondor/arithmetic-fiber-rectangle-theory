# A binary rule for balanced MZV words, including after summation

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara proposed considering the first surviving
binary digits after integer addition, the Hamming weights and the
order of the measurements. This proof and check are by AI.
We use the [Galois projection](optimal.md) for ordinary MZVs.

## 1. What the bit tests

Write $X=dz/z,\ Y=dz/(z-1)$, with the latest letter on the left.
Let $I(W)$ be the motivic iterated integral from the unit tangent at
0 to the unit tangent at 1. A word beginning with $X$ and ending
with $Y$ is admissible. With $d$ occurrences of $Y$ it differs
from the usual convergent MZV by the sign $(-1)^d$.

At length $2d$ consider the coefficient
$$
     b(W)=2^{2d}(2d)!\,[W]H\pmod2,                             \tag{1}
$$
where $H$ is the Betti path series for **any** $g$ of cyclotomic
character 5 over $\mathbb Q$ as in [§3](optimal.md). It is an
integer at two by (4) there and vanishes unless $W$ is balanced:
it must have exactly $d$ occurrences of each letter. This is
about a specialization into $\mathbb Q_2$ of the motivic problem.

**Theorem.** The bit is independent of the choice of $g$. Put
$B_a=\sum W$ over all balanced words of length $2a$, and
$F_d=\sum_{|W|=2d} b(W)W$ in $\mathbb F_2\langle X,Y\rangle$,
with $F_0=1$. For a polynomial $P$, use the derivation
$D_P X=PX-XP,\ D_P Y=0$ and the linear map
$$
              U_P(Q)=D_P Q+QP .
$$
Then
$$
       F_d=U_{XY+YX}^{\,d}(1),\qquad
       U_{XY+YX}^{\,2^j}=U_{B_{2^j}}\quad(j\ge0).              \tag{2}
$$
This is a rule on finite words in two letters. In particular:

1. For every $d\ge1$, $b(X^dY^d)=1$.
2. $F_d=B_d$ if and only if $d$ is a power of two. The same
   equivalence holds when testing only admissible words.
   If $d$ is not a power of two, set $a=2^{\nu_2(d)}$.
   An explicit missing admissible word is
   $X^{d-a}Y^{d-a}X^aY^a$.
3. Stretching every letter to $2^j$ identical consecutive copies
   preserves (1) at the corresponding new half-length.
4. For a motivic identity $\sum_W c_W I(W)=c\tau^{2d}$ of
   length $2d$, with integer $c_W$ and rational $c$,
   $$
       \boxed{2^{2d}(2d)!\,c\equiv\sum_W c_W\,b(W)\pmod2 .}    \tag{3}
   $$
   A nonzero bit forces the **maximum** dyadic denominator of
   the pure Tate lattice. Even without the hypothesis of being
   pure Tate, a nonzero bit rules out a motivic zero. At powers
   of two this bit reduces to the parity of the total coefficient
   of all balanced words, a single Hamming-weight layer.

For example, at weight 6 the coefficients of $X^3Y^3$ and
$X^2Y^2XY$ in (1) are 1 and 0, respectively. At weight 8 all
20 admissible words of depth four give 1. A zero bit need not be
a zero period. No implication for the fixed bracket after taking
a different Lie projection is assumed.

## 2. Extracting the leading bit of the stable equation

Use (3) of [optimal.md](optimal.md) at $u=5$,
$$
          H(5X,5Y)=H f(e^X-1,H^{-1}(e^Y-1)H).
$$
Here $f-1$ has both letters in every word. The coefficients of
$XY$ and $YX$ in its two loop-difference variables are odd.
Indeed the degree two part on the left after subtracting $H$
is $24[H]_2$ and $[XY]H=1/24$ by
$I(XY)=-\zeta^{\mathfrak m}(2)=\tau^2/24$; the other coefficient
has the opposite sign by shuffle.

Work with the normalization $2^m m!$ at all lengths $m$, including
odd ones. Normalize $H^{-1}$ the same way. The two letter-count
bounds (4) of that note apply to both, so odd lengths and unbalanced
words give zero after reduction. When the total length is $m>0$,
let $b_1,\ldots,b_l>0$ be the lengths of the exponential blocks,
$L=\sum b_i$. Dividing the degree equation by $5^m-1$ costs
$2+\nu_2(m)$, and the available valuation before division is at
least
$$
       \nu_2(m)+\sum_i s_2(b_i)+
                    \nu_2((m-1)(m-2)\cdots(m-L+1)).
$$
This follows as at the end of [optimal.md](optimal.md). We need
only even $m$. There are at least two blocks. For $L\ge3$ the
last product includes the positive even number $m-2$.
Hence only the two linear blocks, one $X$ and one $Y$, survive.
Their scalar factor relative to the normalized remaining lengths is
$$
     \frac{4m(m-1)}{5^m-1}\equiv1\pmod2 ,
$$
using the valuation and unit, with $m$ even.

For the remaining lengths $2d_i$ summing to $2d-2$, the multinomial
coefficient reduces modulo 2 to $\binom{d-1}{d_1,d_2,\ldots}$.
Use the divided-power series $\mathcal F(t)=\sum F_d t^{[d]}$
with $t^{[a]}t^{[b]}=\binom{a+b}a t^{[a+b]}$ and derivative
$t^{[a]}\mapsto t^{[a-1]}$ for $a>0$, derivative of 1 zero.
Multiplication is exactly the reduction of the normalized even
coefficients. The two quadratic words of $f$ now give
$$
          \mathcal F'=[\mathcal F X\mathcal F^{-1},Y]\mathcal F,
          \qquad \mathcal F(0)=1.                              \tag{4}
$$
This equation determines every coefficient, without division by
the index. In particular it proves independence of $g$.

Put $P=[X,Y]=XY+YX$. Define
$\mathcal T(Q)=Q(\mathcal F X\mathcal F^{-1},Y)\mathcal F$.
Differentiating (4) gives
$$
          \mathcal T(Q)'=\mathcal T(D_PQ+QP).
$$
Thus $F_d=U_P^d(1)$. In characteristic two
$$
    U_P^2=U_{D_PP+P^2}.
$$
Indeed $D_P^2$ is a derivation, with value
$[D_PP+P^2,X]$ on $X$ and zero on $Y$, and the two mixed terms
cancel. We next compute this square on the whole layer $B_a$.

## 3. A sliding-window proof of the square

We claim
$$
                     D_{B_a}B_a+B_a^2=B_{2a}.                \tag{5}
$$
Fix a balanced word $W$ of length $4a$, let $N=2a$ and $x_i$ be
1 at a letter $X$ and 0 at $Y$, using positions $1,\ldots,2N$.
Set $x_0=x_{2N+1}=0$. Slide a window of length $N$ and put
$$
           h_j=\sum_{i=j+1}^{j+N}x_i-a,\qquad 0\le j\le N .
$$
A balanced window can be removed leaving a balanced word.
The two parts of $D_{B_a}X$ count the $X$ letters immediately
before and after the window. Hence the coefficient in $D_{B_a}B_a$
is
$$
   \sum_{j=0}^{N-1}
      \big({\bf1}_{h_{j+1}=0} x_{j+1}
         +{\bf1}_{h_j=0} x_{j+N+1}\big) \pmod2 .
$$
Since $h_{j+1}-h_j=x_{j+N+1}-x_{j+1}$, each summand is exactly
the change modulo 2 of $\mathbf1_{h_j>0}$. Indeed a stationary step
gives zero, and only a crossing between 0 and 1 contributes.
Now $h_N=-h_0$, so the sum is $\mathbf1_{h_0\ne0}$. The coefficient
in $B_a^2$ is $\mathbf1_{h_0=0}$. Both sides vanish off the balanced
layer. This proves (5), and repeated squaring proves (2).

## 4. Stretching and the converse

Let $a$ be a power of two. Let $s_a(W)$ denote the word with
each letter repeated $a$ times. We claim
$$
       [s_a(W)]U_{B_a}Q=[W]U_{B_1}(s_a^*Q),\qquad
               [V]s_a^*Q=[s_a(V)]Q.                           \tag{6}
$$
When a balanced window of length $2a$ starts at a block boundary,
removing it and counting neighboring letters gives exactly the
smaller-word calculation for $B_1$. The terminal product term
also agrees. If it starts $t$ letters into a block, $0<t<a$,
the numbers of letters taken from three blocks are $a-t,a,t$.
For exactly $a$ letters of each kind, the first and last blocks
must be identical and the middle one opposite. The two neighbors
of the window are equal, so the contribution cancels. This proves
(6). Iterating it with (2) proves stretching invariance.

The coefficient of $X^dY^d$ is 1 at $d=1$. For $d\ge2$ only
the central $XY$ window in $U_{B_1}$ contributes, reducing to
$d-1$. For $W_d=X^{d-1}Y^{d-1}XY$ the coefficient is 1 at
$d=2$ by (5). For $d\ge3$ the first transition contributes
$[W_{d-1}]F_{d-1}$, the next two transitions give zero in the
derivation, and the final product term gives
$[X^{d-1}Y^{d-1}]F_{d-1}=1$. Thus $[W_d]F_d=0$ for every
odd $d\ge3$. Stretch by the full power of two dividing the
desired index to get the missing word in §1. Finally (3)
follows from the top projection on the proposed relation.
$\square$

[Exact word checks, including an independent series calculation](balanced.py)
· [Output](balanced.txt) · [Exact Tate lattice](optimal.md)
