# How much does it cost to read every signed response?

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
Shibahara's orthogonality and coordinate-extraction idea suggests a
computational distinction. A single character is one dot product.
A full table is a finite Fourier transform. Could a strong promise
on the inputs, coming from a fixed graph and a varying temperature,
make the second problem easier? We prove a span theorem to address
that question.

## 1. Four experiments

Use the [exchange notation](exchange.md), $Q_e=P_e$ or
$K_e=P_e-I/N$, $N\ge2$, $\tau=N^{-h}\operatorname{Tr}$.
Write $c$ for the number of components including isolated vertices,
$r=h-c$, $M=2^r$. We take $r\ge1$. Let
$$
 \mathcal X=\{x=(w_uw_v)_{uv\in E}: w\in\{\pm1\}^h\}
                   \cong(\mathbb Z/2)^r .
$$
Its characters are indexed by $T$ meeting each component in an
even number of sites, by $\chi_T(x)=\prod_{u\in T}w_u$. For any
$F$ with $\partial F=T$, one has $\chi_T(x)=\prod_{e\in F}x_e$.
Fix the positive strengths $J_e$. Consider either
$$
  f_x(\beta)=\tau\exp\!\left(\beta\sum_e x_eJ_e Q_e\right)
  \quad\text{or}\quad
  f_x(\beta)=\tau\prod_{e\text{ in fixed order}}\exp(\beta x_eJ_e Q_e).
$$
We normalize the trace, **not** the vector by a partition function.

**Span theorem.** For each of these four experiments, outside a proper
algebraic subset of the positive strengths, the vectors
$(f_x(\beta))_{x\in\mathcal X}$ as $\beta$ varies over **any real
open interval** span $\mathbb C^M$ over $\mathbb C$. The strengths
are fixed while $\beta$ varies. This includes $N=2$ and nonplanar
graphs. A single generic choice works for all four experiments at
a specified $N$.

All four functions are finite exponential polynomials in $\beta$.
Distinct real exponentials are independent on an interval, by
differentiating a putative relation and using Vandermonde.
Consequently it suffices to exhibit $M$ independent coefficient
vectors. Use the rates
$$
                  \lambda_y=\gamma\sum_e y_e J_e,\qquad
         y\in\mathcal X,\qquad
         \gamma=1\ (P),\quad\gamma=1-1/N\ (K).
$$
They are distinct off finitely many proper hyperplanes.

## 2. Simultaneous exponential

For each pair $x,y$ form the polynomial
$\det(\sum x_eJ_e Q_e-\lambda_y I)$. Exclude the zero sets of
the nonidentically zero polynomials. In an identity case we must
also determine the generic multiplicity.

For $K$ and $x\ne y$, set every strength to zero except one
where the signs disagree. The eigenvalues of $K_e$ are
$1-1/N,-1-1/N$. Neither is $-(1-1/N)$. Thus the polynomial is
not identically zero. When $x=y$, the common symmetric tensors
on each component give this rate. The multiplicity is generically
exactly the dimension of their product. Indeed setting $J_e=y_e$
makes the rate the sum of the largest single-edge eigenvalues.
The top eigenspace is their intersection (sum the nonnegative
deficits in a unit vector). The rank at this specialization is
witnessed by a nonzero minor, hence is attained generically.
Using signed strengths here is legitimate for a polynomial test on
an open positive orthant. This gives a nonzero diagonal coefficient
matrix, with the trace divided by $N^h$.

For $P$, specialize again to $J_e=y_e$. Equality at the top
requires $P_e v=x_e y_e v$ for every edge. Edge transpositions
generate the symmetric group on each connected component, and
all transpositions there are conjugate. Hence the prescribed signs
must be constant on its edges. The two possible common spaces
on a component of order $h_i\ge2$ have dimensions
$$
      A_i=\binom{N+h_i-1}{h_i},\qquad B_i=\binom{N}{h_i}.
$$
They are the symmetric and alternating tensors. The second is zero
if $h_i>N$. These common spaces persist at the prescribed rate for
all strengths. The same minor argument makes their multiplicities
exact outside a proper algebraic subset. Isolated vertices just
give a factor $N$. The all-negative edge choice can occur in
$\mathcal X$ on a nontrivial connected component exactly when it
is bipartite. On each such component let $S_i$ permute coordinates
by the all-negative pattern. Thus the coefficient matrix is, up
to the trace scalar and isolated factors, a tensor product with
factors $A_i I+B_i S_i$ on bipartite components and $A_i I$
on the others. Each is invertible since $A_i>B_i\ge0$.

## 3. Ordered product

Use the spectral projectors $(I\pm P_e)/2$ in each factor. For
$K$, matching the coefficient of every $J_e$ again forces $x=y$
and the positive eigenspace on every edge. Exclude accidental
equalities of distinct linear forms. The trace of the ordered
product of positive projectors is positive: expand the product,
whose terms are permutations with positive trace.

For $P$, the coefficient matrix has entries $a(xy)$ with
$$
             a(z)=2^{-|E|}\tau\prod_e(I+z_eP_e)
$$
in the chosen order. Its eigenvalue at character $T$ is
$$
  \sum_{z\in\mathcal X}\chi_T(z)a(z)=
    M\,2^{-|E|}\sum_{\partial F=T}\tau\prod_{e\in F}P_e>0 .
$$
This is exactly the T-join orthogonality identity. At least one
such $F$ exists, and each ordered permutation has positive trace.
This finishes the proof.

## 4. Transfer of a circuit bound, with the model specified

Suppose a **single fixed linear circuit** over $\mathbb C$ takes
the $M$ entries of the vector as its only inputs, and returns
$M^{-1}\sum_x\chi_T(x)f_x$ for every admissible $T$. The circuit
may depend on the graph, ordering, $N$ and strengths, and each
two-input gate may take an arbitrary linear combination. It must
be correct on the interval, with coefficients independent of
$\beta$. By the span theorem its linear map must be the whole
normalized Walsh–Hadamard matrix.

* [OpenAI, *The logarithmic exponent of finite Fourier transforms*,
  Theorem 1](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/intro.tex) states a lower bound $c M\sqrt r$ and upper bound
  $C_\epsilon M(1+r)^{1/2+\epsilon}$ in this model, including independent
  batches. Output scalings are free. For several promises with
  independently varying temperatures the **linear** span argument
  for a direct sum requires care: the affine hull of a curve can
  be smaller. Here generically no rate is zero as far as the
  selected $\lambda_y$ are concerned, so the same coefficient test
  works for differences from a fixed temperature. Thus each curve
  has full affine hull as well.
* [Josh Alman, *Optimal-Size Linear Circuits*, version 1](https://hexagonmath.org/2612.12732v1)
  reports the matching $O(M\sqrt r)$, with rational coefficients
  for the Walsh case. This is a **separate** source. Subject to
  those circuit results the cost on the stated promise is therefore
  $\Theta(M\sqrt r)$.
* The [uniform DFT result in OpenAI's earlier manuscript](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/An-explicit-power-saving-for-the-exact-discrete-Fourier-transform-September-25-2026/build/sections/introduction.tex)
  instead counts scalar preparation, schedule and index work in
  its exact arithmetic machine and specifies a root-of-unity input.
  Its $O(n(\log n)^{1-10^{-13}})$ corollary is for that model.
  A linear circuit upper bound alone supplies no such implementation,
  floating-point stability, or bit complexity.

These are imported manuscript results. This transfer does not
reverify their full proofs. It says nothing about evaluating the
trace itself, nonlinear schemes on a curve, a computation supplied
with $\beta$, a selected coefficient, or modular arithmetic in
characteristic two. In the checks we use the elementary **classical**
butterfly, costing $M r$ additions/subtractions, for transparency.

**A real exception.** On the three-leaf qubit star with equal
couplings, the all-edge character in the centered simultaneous
exponential vanishes identically by [the spin calculation](star.md).
In fact the constant-strength experiment in [the tests](fourier.py)
gives rank three through order 40. Here the generic span conclusion
cannot hold. With strengths $(1,3,11)$ the eight-dimensional span
is reached at degree 13, exactly the first possible appearance
of that last character in this example.

[Exact rational ranks and butterfly checks](fourier.py) ·
[output](fourier.txt) · [primitive odd cuts](exchange.md).
