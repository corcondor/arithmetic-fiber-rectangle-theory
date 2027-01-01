# The cubic coefficient of an SU(N) exchange model

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
Shibahara proposed comparing high-order signed-graph observations with
quantum perturbation theory and investigating SU(3), SU(N), Fourier
transforms and zeta values together. The following calculation uses
the trace of an exponential in finite dimensions. It does **not** use
a tunnelling limit, a scattering approximation, or a conjecture on
the integers $L_m$.

## 1. The observable and exact formula

Let $G=(V,E)$ be a finite cubic loopless multigraph, $h=|V|$ even,
$r=|E|=3h/2$. Edges are individually labeled. At each vertex put
the fundamental space $\mathbb C^N$ for $N\ge2$. On the tensor product
let $P_{uv}$ swap two sites, $K_e=P_{uv}-I/N$, and
$\tau(A)=N^{-h}\operatorname{Tr} A$. The coefficient we compute is
$$
 D_N(G)=[\prod_{e\in E} x_e]\,\tau\exp\left(\sum_e x_e K_e\right).
                                                               \tag{1}
$$
The exponential uses a plus sign, equivalently the Hamiltonian is
$-\sum_e J_eK_e$ for $x_e=\beta J_e$. For $x_e=\beta J_e w_u w_v$ the
displayed monomial carries the full character $\prod_v w_v$, since
every degree is three. It is the **multilinear part** of that
character at degree $r$. The whole coefficient in $\beta$ can also
include repeated edges, as detailed in [the selection note](exchange.md).
All statements about $D_N$ keep the separate edge variables.

Choose a reference order of incident edges at each vertex. Use
Hermitian generators $T^a$ with $\operatorname{tr}(T^a T^b)=\delta_{ab}/2$.
Write
$$
 \operatorname{tr}(T^a T^b T^c)=\tfrac14(d^{abc}+i f^{abc}).
$$
Here $d$ is completely symmetric and $f$ completely alternating. In
this convention $K=2\sum_a T^a\otimes T^a$ by completeness after
adding $I/\sqrt{2N}$ to the basis. See [Haber (2019), §§2–3](https://arxiv.org/pdf/1912.13302).
For each family $\mathcal C$ of vertex-disjoint **even** cycles,
including the empty family and parallel-edge digons, orient each
cycle in either direction. Form $T_N(\mathcal C)$ by putting

* $f^{abc}$ at a visited vertex, in the order **incoming, outgoing,
  remaining**,
* $d^{abc}$ at each other vertex.

Use one common adjoint index on the two ends of every edge and sum
over all edge indices from $1$ to $N^2-1$. Reversing any selected
cycle preserves the contraction, since the length is even. Define
$$
 b_\ell=\frac{2\zeta(\ell)}{\pi^\ell}
       =\frac{2^\ell|B_\ell|}{\ell!}
                   \quad(\ell=2,4,6,\ldots),                 \tag{2}
$$
where $B_\ell$ denotes a Bernoulli number. The first values are
$1/3,1/45,2/945,1/4725$.
The second equality is [DLMF 25.6.2](https://dlmf.nist.gov/25.6.E2).

**Theorem.** For every such graph and every $N\ge2$,
$$
 \boxed{2^{h/2}N^h D_N(G)=
  \sum_{\mathcal C} T_N(\mathcal C)\prod_{C\in\mathcal C} b_{|C|}.}  \tag{3}
$$
All quantities in (3) are rational, including the color contractions.
The even zeta values record an integration over orders. No assertion
about irreducible multiple zeta values follows from (3).

## 2. The order integral

The coefficient in (1) is the uniform mean of all $r!$ traces of
ordered words with each edge used once. Equivalently give each edge
an independent uniform time in $[0,1]$ and multiply in increasing
order. The $2^r$ from the exchange decomposition, $4^{-h}$ from
the cubic traces and $N^{-h}$ from normalization account for all
constants in (3).

At three incident edges with times $a,b,c$ in reference order, the
sign of their time permutation equals
$$
 V(a,b,c)=K(a,b)+K(b,c)+K(c,a),\qquad
 K(a,b)=\operatorname{sgn}(b-a)-2(b-a).                      \tag{4}
$$
The two uses of the letter $K$ in this note are distinguished by
arguments. The kernel with two time arguments is scalar. To verify (4),
the linear corrections telescope and the remaining sum is the sign
of the ordering for distinct times. Each integral of $K$ in one
argument is zero. The local trace becomes $(d+i f V)/4$ in the
reference order. In each summand from $V$, rotate the local order
cyclically to put the chosen pair first. Its direction can also be
reversed by reversing both $K$ and the first two entries of $f$.

Expand the product over vertices. A time variable chosen at only one
end integrates to zero. Each active vertex chooses exactly two edges,
so the surviving pair choices form disjoint cycles. For each cycle
use its orientation and take the kernel from incoming to outgoing.
The local color factor is now the one defining $T_N$. The time
integral around a cycle of length $\ell$ is the trace of the $\ell$th
power of the same integral operator.

For the Fourier basis $u_n(t)=e^{2\pi i n t}$ the eigenvalues are
$0$ at $n=0$ and $i/(\pi n)$ at $n\ne0$. This follows by integrating
$(1-2t)e^{2\pi i n t}$, since $K(a,b)=1-2\{b-a\}$ off the diagonal.
See also [DLMF 24.8.3](https://dlmf.nist.gov/24.8.E3).
One may truncate the Fourier series first. The operators converge
in Hilbert–Schmidt norm, hence traces of products of at least two
converge by the trace inequality. Alternatively the cycle integral
is continuous in the kernels by repeated Cauchy–Schwarz. There are
no loops of length one. The answer is zero for odd $\ell$, and
$(-1)^{\ell/2}b_\ell$ for even $\ell$. The factor $i^\ell$ from
the alternating tensors cancels the last sign. This proves (3).
A family of undirected cycles contributes once, with no orientation
multiplicity.

## 3. Rationality and a second way to compute

Expand each $d$ as twice the sum of two oppositely ordered traces of
three generators and each $f$ as $-2i$ times their difference.
In the two-index contraction on an edge use
$$
 \sum_a (T^a)_{ij}(T^a)_{kl}
 =\tfrac12(\delta_{il}\delta_{jk}-N^{-1}\delta_{ij}\delta_{kl}).
$$
Take the vertex rotations $R$ given by the chosen cyclic orders or
their reverses. Let $B$ be the set of edges using the second term.
Let $\tau_B$ swap the half-edges on edges outside $B$ and fix both
half-edges on each edge of $B$. Each cycle of $R\tau_B$ represents
one freely summed fundamental index. For $U$ the set of vertices
carrying $f$, the contraction equals
$$
 2^{h-r}(-1)^{|U|/2}
 \sum_R (-1)^{\#\{\text{reversed vertices in }U\}}
 \sum_B(-1)^{|B|}N^{\#\operatorname{cyc}(R\tau_B)-|B|}.       \tag{5}
$$
Terms with an edge of $B$ incident to $U$ sum to zero upon reversal
at that vertex, because inserting the identity makes the two
cyclic traces equal. Equation (5) shows rationality and integrality
at primes $p\nmid 2N$. The two algorithms in [cubic.py](cubic.py)
are (5) combined with (3), and an independent subset recurrence in
the permutation representation of the site swaps. The latter uses
$\operatorname{Tr} P_\sigma=N^{\#\operatorname{cyc}(\sigma)}$ and no
Fourier or Bernoulli formulas.

## 4. The special case of two colors at a site

For $N=2$, $d=0$, $f=\varepsilon$ in the Pauli basis. Thus **only**
spanning families of even cycles contribute. Each is the complement
of a perfect matching $M$. Put $s(M)=\pm1$ equal to the product of
the signs of the local permutations changing the reference orders
to incoming, outgoing, matching. Let
$$
 A=\sum_{\kappa}\prod_{v\in V}
   \varepsilon_{\kappa(e_{v1})\kappa(e_{v2})\kappa(e_{v3})}
$$
sum over proper edge colorings by three labeled colors. This is the
signed trivalent color contraction in the Penrose formalism. See
[Kauffman, *Spin Networks and the Bracket Polynomial*, §3](https://homepages.math.uic.edu/~kauffman/spinnet.pdf).
Every coloring with color 3 on $M$ has sign
$(-1)^{h/2}s(M)$, since colors 1 and 2 alternate around each cycle.
Writing $c(M)$ for the number of cycles in the complement gives
$$
 A=(-1)^{h/2}\sum_M s(M)2^{c(M)},\qquad
 2^rD_2(G)=A\sum_M s(M)\prod_{C\subseteq G-M} b_{|C|}.       \tag{6}
$$
Here and below these sums are restricted to complements made up
entirely of even cycles, and products are over cycle components.

For a plane embedding choose counterclockwise local orders and
orient each complementary cycle counterclockwise. Its unmatched
half-edges on the interior side occur an even number of times.
Indeed matching edges with both ends on the cycle and drawn inside
contribute twice. The number joining the cycle to strictly interior
vertices has the parity of the number of strictly interior vertices,
which is even as they are partitioned by other even cycles. No
matching edge can cross the curve. Comparing local orders now gives
$s(M)=1$ after taking the product, since each length is even.
This applies also to a digon and to nested components.

Let $P(G)$ be the number of labeled proper 3-edge-colorings.
For a planar cubic graph we obtain
$$
 \boxed{(-1)^{h/2}2^r D_2(G)=P(G)
             \sum_M \prod_{C\subseteq G-M} b_{|C|}.}        \tag{7}
$$
In particular $D_2(G)\ne0$ if and only if $P(G)>0$ in this class.
For $K_{3,3}$, $P=12$ but $A=0$. Interchanging two vertices on one
side changes the sign at the three opposite vertices, so the signed
sum cancels. Directly (1) gives $D_2=0$ and $D_3=20/19683$.
The $d$ tensors of SU(3) cannot simply be discarded. At $K_4$ the
two values are $1/160$ and $-16/1215$ respectively. The subscript of
$D$ denotes the local Hilbert space dimension, not a p-adic valuation.

## 5. A prime separates the spanning cycles

Assume $p=h+1$ is prime, $p\nmid N$. Let $A_N$ be the all-$f$ color
contraction with reference orders. For a Hamiltonian cycle $H$
write $s(H)$ for the same local sign as in §4. Then
$$
 p\,2^{h/2}N^h D_N(G)\equiv
   (-1)^{h/2+1} A_N\sum_H s(H)\pmod p.                     \tag{8}
$$
For even $\ell<h$, $b_\ell$ is integral at $p$, and
$p b_h\equiv(-1)^{h/2+1}\pmod p$. Indeed the recurrence
$\sum_{j=0}^{n}\binom{n+1}{j}B_j=0$ for $n\ge1$ gives
$pB_{p-1}\equiv-1$ and integrality at all smaller indices by
induction. Use $2^{p-1}\equiv1$ and $(p-1)!\equiv-1$.
Thus the only pole of (3) can come from a single spanning cycle.
Formula (5) makes this argument valid for the color factors too.

In particular for a **planar** graph at $N=2$,
$$
        p\,2^r D_2(G)\equiv-P(G)\,\#\mathrm{Ham}(G)\pmod p.  \tag{9}
$$
Cycles here are unoriented, unrooted and distinguished by their edge
sets. For $K_4$, $p=5$, $P=6$, the left side is 2, so the count is
3 modulo 5. There are at most three by the three complementary
matchings. This example determines the count exactly. A zero in
(9) is inconclusive when $p$ divides either factor. For an extraction
that does not divide by a coloring count or require planarity, see
[the two-copy construction](clocks.md).

## 6. Checks and interpretation

[Exact output](cubic.txt) includes five different values of $N$ on
each of four graphs for the two contraction algorithms, plus direct
coloring, matching and Hamiltonian enumeration through the hexagonal
prism. For comparison with high-temperature methods see
[Hehn et al. (2016)](https://arxiv.org/abs/1609.01878) and
[the arbitrary-graph expansion (2024)](https://arxiv.org/abs/2404.02271).
The Lie tensors in (3) also occur in particle physics, for example in
[color decompositions of gluon amplitudes](https://arxiv.org/abs/hep-ph/9910563).
The present expression is a finite-temperature spin trace. It has
no momentum dependence, on-shell condition or external scattering states.
