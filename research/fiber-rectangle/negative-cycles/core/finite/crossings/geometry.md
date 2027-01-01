# Matching geometry and parity at the first exchange degree

**Yuta Shibahara (corcondor) × AI.** Research note, 1 January 2027.
We apply the sign experiment to two different tasks. One observes
the dependence of a trace on continuous strengths. The other is handed
a single column of edge signs. We spell out which external statements
are used. The reductions and the exact query formula are elementary.

## 1. The polytope of exponents

Use the notation of [exchange.md](exchange.md). For positive integral
costs let $\mathcal J$ be the convex hull of the incidence vectors of
minimum $T$-joins. Assume feasibility. Put $F=[\beta^t]R_T^P$ and
$G=[\beta^{3t}]R_T^K$ as polynomials in the strengths. A Newton
polytope is the convex hull of the exponent vectors of nonzero
coefficients.

**Theorem.**
* $\operatorname{Newt}(F)=\mathcal J$.
* The ordered centered experiment has Newton polytope $3\mathcal J$
  at degree $3t$ for every $N\ge2$.
* The same equality holds for the simultaneous centered experiment
  if $N$ has a prime divisor larger than three times the maximum
  number of edges in a minimum join. With $T=V$, unit costs and a
  perfect matching, it holds for **every** $N\ge2$.

**Proof.** In the first case each minimum join contributes an average
of positive normalized traces of permutations. The odd support already
costs $t$, so no additional copy occurs. For either centered product
each contributing word has the required parity and no bridge. Every
$T$-odd cut thus has at least three copies. The dominant argument in
[exchange.md, §3](exchange.md) gives $n/3\in\mathcal J$ for the
exponent vector $n$. Restricting the strengths to a single minimum
join restricts the graph to a forest. Its tripled monomial survives
in the ordered case by (6) of that note. For simultaneous products use
its constant-coefficient proof for the large prime condition and (5)
for disjoint edges. These monomials give all vertices. In particular
no claim of a universal equality at small $N$ for simultaneous
products on other hosts is made. The star already fails it.

**A specialization with no cancellation.** Let $u=(u_e)$ expose a
unique maximizing minimum join $F_*$ in $\mathcal J$. In any equality
case above substitute $J_e=c_e z^{u_e}$ with $c_e\ne0$ and $z>0$.
Divide the leading coefficient by $z^{\lambda\sum_{e\in F_*}u_e}$,
where $\lambda=1$ or $3$. As $z\to\infty$ it tends to the single
vertex coefficient times $\prod_{e\in F_*}c_e^\lambda\ne0$.
The equal-strength specialization exposes the entire minimum face
for unit costs, so this argument gives no such conclusion there.

## 2. One physical derivative measures the matching marginals

For unit costs, $T=V$, $|V|=2l$, and a perfect matching, take either
centered experiment. Give the edge strength the value
$J_e=\xi_e\exp(\theta_e/3)$ with the independent two-point variables
of [matching.md](matching.md). Put $c_N=(1-N^2)/(3N^3)$. The
following normalization removes the common sign:
$$
  Z(\theta)=(2c_N)^{-l} [\beta^{3l}]\,\mathbb E_\xi R_V
     =\sum_{M\ {\rm perfect}}\exp\big(\langle\theta,\mathbf1_M\rangle\big).
$$
Indeed the mean-zero factors eliminate single copies, and at degree
$3l$ only tripled disjoint edges remain. Thus
$$
    x=\nabla\log Z=\mathbb E_\theta\mathbf1_M,\qquad
    \nabla^2\log Z=\operatorname{Cov}_\theta(\mathbf1_M).
$$
Here expectation uses the positive matching weights in the displayed
sum. This is a response of a high-temperature Taylor coefficient.
There is no assertion about tempering a bulk Gibbs phase.

The range of the first derivative is exactly the relative interior of
the matching polytope. Each such gradient mixes all vertices with
positive masses. Conversely for $x$ in the relative interior, minimize
$\log Z-\theta\cdot x$ in the span of differences of matching vectors.
A relative ball of radius $r>0$ about $x$ lies in the polytope, so
the objective is bounded below by $r\|\theta\|$ on this span. The
minimizer has zero projected derivative, which is the full derivative
since the difference of two feasible marginals belongs to the span.
If the polytope is a singleton the formula is immediate. The null
directions of the Hessian are exactly the directions constant on
the matchings, by the variance formula.

The maximum entropy at the observed marginal is
$\log Z-\theta\cdot x$ by nonnegativity of relative entropy. Using
[OpenAI 113, matching entropy](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/113.md)
gives a way to bound this quantity using only one-edge derivatives:
$$
   -\sum_e x_e\log x_e+(2-2/l)\sum_e(1-x_e)\log(1-x_e)
    \ \le\ \log Z-\theta\cdot x\ \le\ -\sum_e x_e\log x_e.
$$
We use the convention $0\log0=0$. The same bounds on maximum entropy
hold at boundary marginals by the cited theorem.

## 3. The exact feasible set can be costly even on cubic hosts

Use the [selected affine-lift lower bound, OpenAI 126](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/ComparatorChallenges/MatchingAffineLift.lean),
as described in its [scope](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/126.md).
The input used here is **superpolynomial** growth for even complete
graphs. We do not need the paper's stronger quantitative claim.

**Consequence.** There is a family of connected simple cubic graphs
for which every exact semidefinite representation (an
affine image of a slice of a real positive semidefinite cone) of the
closure of the above gradient image requires superpolynomial matrix
size in the number of sites. So does the centered Newton polytope
even without averaging. This holds at every fixed $N\ge2$.

**Proof.** Start from $K_n$ for even $n\ge4$. At each vertex of degree
$d=n-1$ replace the vertex by a path with $2d-1$ sites. Attach its
$d$ incident edges to the odd positions, one per position. The $d-1$
even positions must be matched internally to distinct odd ones.
Exactly one odd position must be matched externally, and any such
choice leaves two even paths with unique perfect matchings. The
expanded graph therefore projects onto the original matching
polytope by retaining the external edges. Each site has degree two
or three. Take two disjoint copies and join each degree-two site
to its counterpart. This gives a connected simple cubic graph on
$2n(2n-3)$ sites. The nonempty face on which all new edges have
zero mass projects to the desired $K_n$ polytope using just the first
copy. Taking the inverse image of a face in the affine slice and
composing affine maps cannot increase the required matrix size.
Apply §§1–2 and the input above. A polynomial upper bound in the new
number of sites would be polynomial in $n$.

This lower bound concerns exact descriptions of a whole convex set.
It coexists with the randomized approximation of a scalar count in
[matching.md](matching.md).

## 4. One column, one output bit

Now use the classical edge signs $X_e=w_uw_v$ rather than a trace.
The desired output is $\chi_T(w)=\prod_{v\in T} w_v$. If any component
meets $T$ oddly, flipping its vertex signs leaves every query answer
fixed and changes the target. Suppose otherwise. Let $t$ be the
minimum **cardinality** of a $T$-join.

**Query formula.** Classically the exact cost is $t$. Quantumly,
with the ordinary coherent bit oracle for the edge labels, it is
$\lceil t/2\rceil$. Even an arbitrarily small positive average
advantage over uniform $w$ requires these respective query counts
in a worst-query budget.

**Proof.** Reading a minimum join and multiplying its signs works.
A quantum query obtains the parity of two answers by querying their
equal superposition with phase kickback and measuring in the
symmetric/antisymmetric basis. An odd last answer uses one query.
For the lower bound a depth-$q$ classical decision tree has a mean
output sign represented by a polynomial of degree at most $q$ in
the labels. For a quantum circuit the bound is $2q$, since each
bit-oracle matrix entry is affine in a queried sign, amplitudes have
degree at most $q$ and probabilities are quadratic in amplitudes.
See the [quantum polynomial method](https://arxiv.org/abs/quant-ph/9802049)
and the [parity lower bound](https://arxiv.org/abs/quant-ph/9802045).
On the promised labels reduce every monomial modulo $X_e^2=1$.
Its correlation with $\chi_T$ under uniform $w$ is zero unless its
odd edge subset has boundary $T$. The degree bound is therefore
necessary. The empty target requires no query. For $T=V$ on fourteen
vertices with a perfect matching the costs are seven and four.

**Constant-depth consequence.** Assume the measured-output statement
[QACParity](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/ComparatorChallenges/QACParity.lean)
from [OpenAI 274](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/274.md).
Suppose $k\to\infty$ target vertices have degree at most a fixed
constant, and the circuit, including the input edge register, uses
polynomially many qubits in $k$. With disjoint gates per layer,
arbitrary one-qubit unitaries, unbounded-control Toffolis, zero
ancillas and one measured output, any fixed-depth circuit has
absolute correlation $o(1)$ with $\chi_T$ under uniform vertex signs.
In particular the two uniform parity classes on vertex signs give
output probabilities differing by $o(1)$. This allows arbitrary
garbage. It also covers stars by using the leaves.

**Reduction.** If along a subsequence there is constant correlation,
flip the output if necessary and fix signs outside the selected $k$
vertices preserving at least this average advantage over the remaining
independent signs. Absorb the fixed parity into an output flip. Given
arbitrary parity input bits $x_1,\ldots,x_k$, prepare independent
uniform mask bits $r_1,\ldots,r_{k-1},b$ coherently by Hadamards.
Keep the mask registers untouched except as controls. With $r_0=r_k=0$,
make the selected vertex bits
$$
             y_i=x_i\oplus r_{i-1}\oplus r_i
                     \oplus {\bf1}_{i=1}b.
$$
The masks $r_{i-1}\oplus r_i$ give every even string exactly once,
so $y$ is uniform for each $x$ and its parity differs by $b$.
Produce the edge bits by XOR of endpoints. Fixed signs are compiled
as constants. Each variable vertex is used a bounded number of times,
each output uses at most two controls, and each mask bit has bounded
usage. These CNOTs can be scheduled in constantly many disjoint
layers, for instance by greedy coloring of the bounded-conflict
graph. Run the given circuit on the edge register and zero workspace
and correct by $b$. Distinct masks occupy orthogonal registers, so
measuring the output averages their success probabilities exactly.
This would give the forbidden positive **worst-case** advantage on
all $k$-bit parity inputs.

These restrictions are essential to the formulation. A coherent bit
oracle, a local quantum circuit given the entire edge register, and a
thermal trace with all strengths tunable are three different resources.

[Finite combinatorial checks](geometry.py) · [results](geometry.txt).
