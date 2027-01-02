# A leading identity that reappears one level later

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Research example derived by AI for Shibahara's question about
preserving information under specialization. This file is about the
larger **ordinary** free Lie space. It makes no claim of a motivic
lift of the alternating word, and is not a counterexample to the
conjecture for $\operatorname{ad}_A^{r-1}B$.

## 1. The alternating calculation

Let $U_i=\partial^i U$ and use **ordinary** commutators for
$\operatorname{ad}$ inside the following word:
$$
 F_n=\sum_{\pi\in S_{\{0,\ldots,n-1\}}}\operatorname{sgn}(\pi)
 \operatorname{ad}_{U_{\pi(0)}}\cdots
 \operatorname{ad}_{U_{\pi(n-1)}}U_n .
$$
The depth is $n+1$ and the weight $(n+1)(n+2)/2$.
For $n\ge7$, $F_n\in\mathcal K_1$ in the terminology of
[the order theorem](orders.md). In particular every number of
leading Ihara probes still gives zero.

Indeed the leading commutators are two-dimensional Poisson brackets.
Test the alternating multilinear operation on $n+1$ exponentials of
independent frequency pairs. Each bracket multiplies by a determinant
of sums of frequencies, so the polynomial has total degree $2n$.
Each of the $n+1$ labels must appear with positive total degree,
because a constant in any slot kills the bracket. By alternation in
the first $n$ labels, their bivariate monomials must all be distinct.
At $n=7$ the minimum sum of degrees is $2+6+6=14$, before counting
the last label. Each further label costs at least three. Thus the
polynomial is identically zero. The jet argument in the order theorem
proves the identity on arbitrary functions, in particular after
substituting the related functions $\partial^i U$.

This leading identity has a stronger antecedent. Hamiltonian fields
on the plane are divergence-free, and Dzhumadil'daev proved the
alternating sixfold operator identity there
([*N-commutators on vector fields*, p. 40](https://arxiv.org/pdf/math/0203036#page=40)).
It also implies our leading vanishing by grouping terms. The direct
argument for seven suffices here. We are interested in which part
returns after deformation.

For odd $n=2m+1$, expansion of the ordinary brackets in **gap**
variables gives
$$
 F_n(g)=\sum_{j=0}^n c_j g_{j+1}^n
      \prod_{\substack{k<l\\k,l\ne j+1}}(g_l-g_k),
 \qquad
 c_j=(-1)^{(n-j)(n-j+1)/2}\binom m{\lfloor j/2\rfloor}.        \tag{1}
$$
To see this, place $j$ outer letters on the left and $n-j$ on the
right. Each on the right contributes a minus and their order is
reversed. Alternation of the exponents yields the Vandermonde factor.
The remaining signed sum over left/right shuffles pairs off opposite
choices by swapping the first mixed adjacent pair in the fixed
pairing $(1,2),(3,4),\ldots,(2m-1,2m)$. The unpaired last letter
is forced by parity and every survivor has positive shuffle sign.
This gives exactly the binomial coefficient in (1).

## 2. A whole family on the unchanged grid

Take $n\equiv3\pmod4$, $n\ge7$, so $m$ is odd. Write
$C=\binom n2$. On the quadratic grid with parameter $x$,
$g_i=1+(2i-1-(n+2))x+O(x^2)$. Each difference in (1) costs one
power. Deleting the $(j+1)$-st of $n+1$ consecutive integer points
changes the Vandermonde of the first $n$ by $\binom n j$.
Consequently all powers below $C$ vanish, and
$$
 [x^C]P_{F_n}=2^C\left(\prod_{i=1}^{n-1}i!\right) S_m,\qquad
 S_m=\sum_{j=0}^n c_j\binom n j .
$$
Since $\sum c_j z^j=(1-z)(1-z^2)^m$, the integer $S_m$ is the
central coefficient of $(1+z)^{3m+1}(1-z)^{m+1}$. Integrating
around the unit circle with $z=e^{2it}$ gives
$$
 S_m=(-1)^{(m+1)/2}\frac{2^{4m+2}}\pi
 \int_0^\pi\cos^{3m+1}t\sin^{m+1}t\,dt\ne0 .
$$
Both exponents are even. Thus the first unmarked readout in this
family occurs at relative level $n(n-3)/4$.
For $n=7$ one has $S_3=72$, and
$$
 [x^{21}]P_{F_7}=3757237390540800 .
$$
The contraction at leading order and the survival on one grid are
compatible.

## 3. What three probes do at depth eight

In fact $F_7\in\mathcal K_1\setminus\mathcal K_2$ and its order at
the unit input at level one is exactly **three**. There are two
independent calculations.

1. In (1) of [orders.md](orders.md), take $\mathbf n=(1,\ldots,8)$,
   $\mathbf c=(7,-3,1,11,10,3,-2,0)$. The first nonzero coefficient
   of $\Psi$ is at power $9$, with value
   $-463645849780204004789157888000$. This uses all $8!$
   permutations. [Program](words.py) · [result](words.txt).
2. In the quadratic mode representation consider at order 9 the
   coefficient of $z_1 z_2 z_3$ for
   $U=p+\sum_{i=1}^3 z_i b_{i+1,2}$.
   The raw coefficient (before dividing by $2^9$) is
   $115221547450368$. For zero, one or two perturbations, at least
   six entries are copies of $p$. In each term of (1) at least five
   remain in the Vandermonde. Each pair among them gives a factor
   of the shift parameter since both gaps have constant one.
   Thus these terms cost at least $\binom52=10$ powers.

For reproducibility the second integer is the following short finite
sum. Choose each of the $8\cdot7\cdot6$ arrangements of the three
distinct modes and five copies of $p$. For frequency and offset
$(h,q)$ following total frequency $k$, use
$$
 g=\sum_{l=0}^9\frac{\binom{2l}l}{l+1}
       ((k+h)^{l+1}-k^{l+1})\lambda^l,\qquad
 \text{amplitude }(1-4k\lambda)^{-(4h-4+q)/2}.
$$
Multiply (1) at those eight gaps by the product of all amplitudes.
Add and read $[\lambda^9]$.
[Program](marks.py) · [result](marks.txt). This also proves the
claim about the minimum number of probes, by the higher-order theorem.

For actual Ihara probes, take $G_i=\operatorname{ad}_A^{i-1}B$
for $i=1,2,3$ with the Ihara bracket.
The three leading scalar directions are $-4,144,-5184$ times the
chosen modes, by $L_{G_i}=1,-36,1728$. For
$H=\{G_3,\{G_2,\{G_1,F_7\}\}\}$ we obtain depth 14 and
$$
 [x^{15}]P_H=2^6(-4)(144)(-5184)(115221547450368)
            =22019180617090537095168 .
$$
The multiplier $2^6$ restores the additional six powers removed
in normalization. Any ordering of the three probes gives this value.
This is a test at **relative shift two** after increasing the depth.
It is neither a nonzero $L_H$ nor an observation at physical order
$N^{-9}$ or $N^{-15}$.
