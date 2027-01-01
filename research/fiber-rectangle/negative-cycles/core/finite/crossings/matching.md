# Counting minimum detectors by averaging exchange strengths

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
We use OpenAI's results at the level of their statements. Neither
algorithm is implemented here. The trace identities and reductions
are independent of the two algorithmic inputs.

## 1. A mean-zero experiment

In [the exchange notation](exchange.md), use unit costs and i.i.d.
strengths $J_e=-1$ with probability $2/3$, $J_e=2$ with probability
$1/3$. Thus $\mathbb E J=0$ and $\mathbb E J^3=2$. Write $t$ for
the size of a minimum $T$-join, $a_t$ for the number of these
joins, and $c_N=(1-N^2)/(3N^3)$. We assume feasibility.
Use the ordered product of individual centered exponentials in
$R_T^{\rm ord}$ and the simultaneous centered exponential in $R_T^K$.

**Theorem.** For every $N\ge2$ and for any fixed order of the gates,
$$
 \begin{aligned}
 [\beta^k]\,\mathbb E_J R_T^{\rm ord}&=0\qquad(k<3t),\\
 [\beta^{3t}]\,\mathbb E_J R_T^{\rm ord}&=(2c_N)^t a_t .       \tag{1}
 \end{aligned}
$$
In fact the first line holds for the simultaneous model too. When
$T=V$, $h=|V|$ is even, then regardless of feasibility,
$$
 [\beta^{3h/2}]\,\mathbb E_J R_V^K
          =(2c_N)^{h/2}\,\#\{\text{perfect matchings of }G\}. \tag{2}
$$
There is no assumption of planarity, bipartiteness or random
matrix statistics. The expectation is a signed-coupling ensemble,
not a claim about one fixed all-positive sample.

**Proof.** The Walsh sum requires the odd-multiplicity support $F$
to be a $T$-join. By the vanishing first moment and independence,
each of its edges occurs at least three times in every surviving
term, so $k\ge3t$. At equality $F$ is minimum, all its edges occur
three times and no other edge occurs. Each such $F$ is a forest.
Tracing leaves in the ordered product gives the coefficient $c_N^t$
by [equation (6)](exchange.md). The strengths contribute $2^t$.
This proves (1). For (2), the obligatory $h/2$ odd edges at this
order have to form a perfect matching. These operators commute, so
the orders and factorials are the same in the two observations. The
argument includes graphs without perfect matchings, which contribute
nothing. More generally the right hand sides use
$(c_N\mathbb E J^3)^t$ for other centered distributions having
the required finite moments.

The three-edge star has $t=3$, $a_t=1$. At $N=2$ the ordered
coefficient (1) is $-1/64$, but (5) of [the star proof](star.md)
gives zero in the simultaneous case. Thus the matching hypothesis
cannot be omitted from the transfer to the simultaneous experiment.
For $K_4$ at $N=2$ the simultaneous answer is $3/16$ after averaging
and $7/64$ at strengths all one. The [code](joins.py) evaluates
all 729 assignments with multiplicity and, separately, the moments.

## 2. From a minimum join to perfect matchings in a simple graph

Let $h=|V|$, $m=|E|$ and
$A_T(x)=\sum_{\partial F=T}x^{|F|}$. For any integer $R\ge0$
construct a simple graph $B_R$ of maximum degree three with
$$
        \boxed{\#\mathrm{PM}(B_R)=2^{h+Rm} A_T(2^{-R}).}       \tag{3}
$$

Start with the [triangle decoration of the Fisher correspondence,
see Fig. 1 and the high-temperature expansion](https://arxiv.org/pdf/1612.09082#page=7).
At $v$ choose the least $d_v\ge\max(3,\deg v)$ with
$d_v\equiv\mathbf1_{v\in T}\bmod 2$. Form a ring of $d_v$
triangles, labeled left, right and port. Connect the right node to
the next left node around the ring. Assign one port per incidence,
leaving padded ports without an external edge. Connect the two
ports for each original edge, respecting edge labels.

For a given subset $F$ of external edges used, let $b_i$ be 1 if
a triangle uses its external edge and 0 otherwise. If $u_{i-1},u_i$
indicate the two neighboring ring links, a unique local completion
exists iff $b_i+u_{i-1}+u_i$ is odd. Hence one ring link determines
all others with exactly two choices on closing the ring iff
$\deg_F(v)\equiv d_v\bmod 2$. This gives $2^h$ completions for
each $T$-join and none otherwise.

Next replace each external edge by a chain of $R$ diamonds
($K_4$ minus the edge between the two terminals), consecutive
diamonds connected by a single edge and the outer terminals
connected to the former ports. At $R=0$ retain the edge. The
two links of any diamond are either both used, leaving one
completion, or both unused, leaving two. This propagates the
same bit through the chain and assigns $2^R$ to each unused
external edge. This proves (3) with $3\sum d_v+4Rm$ vertices.
Distinct ports ensure simplicity even if $G$ has parallel edges.

**Consequences of the OpenAI input.** Take the
[OpenAI (2026/09), FPRAS for perfect matchings, main theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/A-Fully-Polynomial-Randomized-Approximation-Scheme-for-Perfect-Matchings-in-General-Graphs-September-23-2026/build/main.tex)
as an input. For $0<\epsilon<1$ choose
$R=m+\lceil\log_2(4/\epsilon)\rceil$. Then
$$
 0\le 2^{-h-R(m-t)}\#\mathrm{PM}(B_R)-a_t\le2^{m-R}
                                                    \le\epsilon/4. \tag{4}
$$
At most $2^m$ subsets contribute to the tail. Compute $t$ exactly
by shortest paths and minimum-weight perfect matching on the
terminals in each component. In one direction a join decomposes
into trails pairing the terminals and cycles. In the other take
the symmetric difference of the shortest paths. If a component
has an odd number of terminals, return zero. See also
[Edmonds–Johnson and the join problem, §2.3](https://www.dm.uni-bonn.de/tspbook/book.pdf#page=45).
Apply the input approximation to $B_R$ at relative error $\epsilon/4$
and rescale. Since $a_t\ge1$ in the feasible case,
$(1+\epsilon/4)^2\le1+\epsilon$, giving a relative approximation
with the input success probability. All factors of two have
polynomial bit length. The graph size is
$O(h+m^2+m\log(1/\epsilon))$.

Thus the count, the absolute coefficient in (1), and the
uncentered response (4) of [the exchange note](exchange.md)
at unit strengths admit fully polynomial randomized approximation
under that input. Their signs are explicit. For (2) one can use
the original simple graph directly. Conversely counting minimum
joins contains counting perfect matchings by testing $T=V$ and
$t=h/2$. Nothing in this reduction gives an approximation to the
number of Hamiltonian cycles, or to individual Lie coordinates.
The two-color sign average has been taken exactly by algebra.
We have not bounded the sample complexity of measuring it.

## 3. Limiting the number of queries at each vertex

Minimum **cardinality**, inclusion-minimality and a cap on each
vertex are distinct tasks. Given $T$ and caps $u_v\ge0$, we can
find an inclusion-minimal $T$-join respecting the caps if one
exists. First assume the input graph is simple.
Let $a_v=\mathbf1_{v\in T}$, and take $f_v$ to be the largest
integer at most $\min(u_v,\deg v)$ congruent to $a_v\bmod 2$.
Reject if $f_v<0$. At $v$ attach $(f_v-a_v)/2$ disjoint pairs of
new vertices, making a triangle on each pair and $v$. Demand
degree one at each new vertex and degree $f_v$ at $v$.
Each pair uses its internal edge, or both spokes. It absorbs
exactly zero or two units of excess degree. Thus an $f$-factor
projects to a capped join and every such join can be extended.
This is an existence reduction, not a constant-multiplicity count.

In each component of the selected original edges choose a spanning
tree and compute its unique join bottom up. At a leaf keep the
parent edge iff the current parity demand is one, update the parent
and delete the leaf. The root demand is zero by component parity.
The answer is a subset of the projected edges, hence respects the
caps. The resulting forest is inclusion-minimal, since a nonempty
forest cannot have empty boundary. With $T=V$ and unit caps this
is simply a perfect matching.

The expanded graph has size $O(h+m)$ because
$\sum f_v\le2m$. The
[OpenAI (2026/09), prescribed-degree factors corollary](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Almost-Linear-Time-Maximum-Cardinality-Matching-in-Sparse-General-Graphs-September-24-2026/build/sections/10-f-factors.tex)
therefore gives a randomized $(h+m)^{1+o(1)}$ word-RAM construction,
conditional on that result and its machine model. A returned witness
can be checked in linear time. A single run succeeds with probability
at least $2/3$ on feasible inputs. A negative answer is one-sided
and can be wrong in that case. Independent repetition bounds this
probability by $3^{-j}$ after $j$ runs. For parallel edges one can
first discard duplicates because removing pairs of repeated edges
preserves parity and only reduces degrees.

[Verification](joins.py) · [log](joins.txt). The tests use direct
exhaustion in place of the two external randomized algorithms.
