# Odd cuts give an exact factor of three in the exchange trace

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
The starting point is Shibahara's question about when low-order
signed-graph data first detect the full character, pursued through
T-joins. We ask the same question of two exchange operators in the
fundamental representation. We keep the edge variables separate.
A simultaneous exponential and an ordered product give different
answers even on a tree.

## 1. Statement and normalizations

Let $G=(V,E)$ be finite and loopless, $h=|V|$. Write $P_{uv}$ for
the swap on sites $u,v$ in $(\mathbb C^N)^{\otimes h}$, $N\ge2$,
$K_e=P_e-I/N$, and $\tau=N^{-h}\operatorname{Tr}$. For $T\subseteq V$,
$w\in\{\pm1\}^V$, $X_e=w_uw_v$, introduce the two responses
$$
 R_T^Q(x)=2^{-h}\sum_w \prod_{u\in T}w_u\,
                \tau\exp\left(\sum_e x_e X_e Q_e\right),
                   \qquad Q=P,\ K.                           \tag{1}
$$
One may set $x_e=J_e\beta^{d_e}$ with integer costs $d_e\ge1$.
Coefficients are polynomials in independent strengths $J_e$.
Let $t$ be the minimum cost of a $T$-join, an edge subset with
odd-degree set $T$. If any component contains an odd number of
vertices in $T$, the responses vanish identically. Take $t$ finite.
For $T=\varnothing$ both constant terms are one.

**Theorem.** The first degree of $R_T^P$ in $\beta$ is $t$, including
for all strictly positive strengths. For $R_T^K$ no degree below
$3t$ occurs. The first degree is exactly $3t$ as a polynomial in
the strengths for all but finitely many positive integers $N\ge2$.
For any fixed minimum join $F$ with $s=|F|$, it suffices for $N$ to
have a prime divisor greater than $3s$. In a forest, uniqueness of
the join makes this conclusion valid at **all** nonzero strengths
for these $N$.

In particular the minimum number of centered exchanges allowed by
the graph for unit costs is exactly three times the minimum number
of triangle queries in the uncentered, positive-moment problem.
At fixed $N$ the color algebra can suppress a coefficient which the
graph allows. We give both an exact criterion for $3h/2$ at $N=2$
and a [four-site example](star.md) with total cancellation.

## 2. A word criterion using a Tutte evaluation

For a monomial $x^n$ let $H$ consist of $n_e$ labeled copies of
edge $e$, and put $k=\sum n_e$. The Walsh average enforces
$\partial H=T$ by orthogonality. For such an $H$, its coefficient
in (1) equals the average normalized trace over all $k!$ orders
of the copies, divided by $\prod n_e!$. This counts each ordering
of indistinguishable copies with the correct exponential factorial.

For a **fixed** order let $\pi_A$ be the permutation from retaining
only copies in $A\subseteq E(H)$, and $c(\pi_A)$ its number of cycles
on all $h$ letters. Then
$$
 N^k\tau\left(\prod K_e\right)
   =\sum_A(-1)^{k-|A|}N^{|A|-h+c(\pi_A)}.                   \tag{2}
$$
This uses the Kronecker constraints on the tensor indices.
Each transposition either joins two cycles or splits one.
The exponent is twice the number of splits. It is zero if and
only if $A$ is a forest. Indeed until the first graph cycle is
closed, each connected component of the retained graph coincides
with one permutation cycle. The next edge closing a graph cycle
must split a permutation cycle.

The expression is a polynomial in $N^2$ with integral coefficients.
For every order its constant term is
$$
  \sum_{A\text{ forest}}(-1)^{k-|A|}
    =(-1)^{k+r(H)}\mathcal T_H(0,1),                         \tag{3}
$$
where $r(A)=h-\#\pi_0(V,A)$ and
$\mathcal T_H(x,y)=\sum_A (x-1)^{r(H)-r(A)}(y-1)^{|A|-r(A)}$.
This evaluation is positive before the displayed sign exactly for
bridgeless $H$. To see it directly, a bridge contributes a factor
$x$, and a loop a factor $y$. For other edges split subsets by
membership to get the sum of deletion and contraction. All
evaluations at $(0,1)$ are nonnegative by induction, starting
with 1. Contracting a nonloop of a bridgeless graph leaves a
bridgeless graph, since a cut of the contraction lifts to a cut
with the same size. This gives strict positivity even if deletion
creates a bridge.

If $H$ has a bridge its trace is zero for **every** $N$ and order.
Use cyclicity to put the bridge first. All other factors split into
operators on the two sides. Each commutes with simultaneous unitary
rotations on its side. Tracing all sites of a side except its
bridge endpoint gives a scalar matrix, since it commutes with
every unitary. Finally $\tau(K_e)=0$. Thus for generic dimension
the graph criterion is necessary and sufficient even for an ordered
word. The first assertion is uniform in the order, the polynomial
itself can depend on the order.

## 3. Why exactly three

For swaps, the odd-multiplicity support of any admissible word is
a $T$-join. At weight $t$ every minimizing multigraph is an ordinary
forest since a pair of copies or any cycle can be removed and costs
are positive. Every such word has normalized trace $N^{-|F|}$.
Hence
$$
   [\beta^t]R_T^P=\sum_{F\text{ minimizing}} N^{-|F|}
                                      \prod_{e\in F}J_e.      \tag{4}
$$

For centered swaps, a bridgeless $H$ with boundary $T$ crosses
every $T$-odd cut an odd number of times. It must do so at least
three times. Therefore $z_e=n_e/3$ satisfies
$$
 z_e\ge0,\qquad z(\delta U)\ge1\quad(|U\cap T|\text{ odd}).
$$
By [Edmonds–Johnson, T-join polyhedron, Theorem 2.19 here](https://www.dm.uni-bonn.de/tspbook/book.pdf#page=45),
the minimum of $d\cdot z$ subject to these inequalities is $t$.
Apply the result componentwise if needed. Thus $d\cdot n\ge3t$.
Tripling a minimum join $F$ attains the bound. Its alternating
forest sum (3) is
$$
       (-1)^{3s}(1-3)^s=2^s.
$$
In fact a forest uses at most one copy of each edge, independently.
The coefficient for this multiset is a nonzero rational function
of $N$. Multiplying it by $N^{3s}(3s)!(3!)^s$ gives an integer
polynomial in $N^2$ with constant $(3s)!\,2^s$. A prime above
$3s$ dividing $N$ cannot divide that constant for $s>0$.
If $G$ itself is a forest, each edge of $F$ is required with odd
multiplicity and cannot be single. At weight $3t$ there is only
that one monomial. This proves the theorem.

This proof also gives a necessary condition at equality. Since
the optimal face of the dominant is the convex hull of minimum
joins for strictly positive costs, $n/3$ is a convex combination
of minimum joins. In particular $n_e\le3$, an edge in every
minimum join is tripled, and an edge of no minimum join is absent.
With a **unique** minimum join the tripled monomial is the only
candidate, even in a graph with cycles.

## 4. Full character and the qubit case

Take $T=V$, $h$ even, all costs one. Then $t\ge h/2$, with
equality exactly when a perfect matching exists. At degree
$3h/2$ the only possible nonzero contributions are from spanning
cubic multigraphs. Each vertex has positive odd degree and
degree one creates a bridge. If $M$ is a perfect matching, the
monomial $\prod_{e\in M}J_e^3$ has coefficient
$$
        \left(\frac{1-N^2}{3N^3}\right)^{h/2}\ne0             \tag{5}
$$
for every $N\ge2$, by the normalized third moment of a single
centered swap and disjointness. **For all dimensions** the
coefficient polynomial at $3h/2$ is nonzero precisely when $G$
has a perfect matching.

When $G$ is planar and $N=2$, every other contributing multiset
has sign $(-1)^{h/2}$ by [the planar cubic formula (7)](cubic.md).
Repeated parallel copies just divide its coefficient by the
corresponding factorials. Therefore (5) remains a nonvanishing
criterion for arbitrary strictly positive strengths in that case.
A nonplanar mixed coefficient can vanish, even in the presence of
a perfect matching, as $K_{3,3}$ illustrates. A mixed coefficient
and the entire polynomial at a given degree are different objects.

## 5. Keeping the edge gates in a fixed order

Replace the exponential in (1) by an ordered product of the
individual exponentials $e^{x_e X_eK_e}$. On any forest one can
trace out a leaf and commute the resulting scalar past the others.
Here the matrix on one edge is invariant under joint rotations,
so the normalized partial trace on a leaf is $\tau e^{zK_e}$ times
the identity. The whole trace is the product of the scalar functions
$$
  f_N(z)=e^{-z/N}(\cosh z+N^{-1}\sinh z).
$$
The $T$-component selects the odd part on its unique join $F$,
and the even part elsewhere. As $[z]f_N=0$ and
$[z^3]f_N=(1-N^2)/(3N^3)$, the leading term for nonzero strengths
always equals
$$
       \beta^{3t}\left(\frac{1-N^2}{3N^3}\right)^{|F|}
                       \prod_{e\in F}J_e^3.                 \tag{6}
$$
The ordered product is a distinct mathematical observable. The
difference from the simultaneous exponential is measurable already
in [the star calculation](star.md). In general the ordered product
itself need not be Hermitian.

[Exact tests](joins.py) · [reproducible output](joins.txt).
