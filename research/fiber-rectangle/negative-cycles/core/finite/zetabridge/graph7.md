# Counting second-digit successes on five classes

Yuta Shibahara's single-bracket project. AI-assisted proof draft, unrefereed. The starting point is the [second-digit theorem](seven.md), especially formula (3) there. This count measures how often the second digit alone proves nonvanishing, and how often that test remains inconclusive.

For $e\in\{29,37,38,39,43\}$ take $d\ge0$ and $h\ge\max(4,d+2)$. Write

$$
N_e(d,h)=\#\{0\le j<7^d:\ v_7(T_{7^h(e+49j)})=1\}.
$$

The digit length condition guarantees $e+49j<7^h$ throughout the range. Then there exist positive constants $c,C$ independent of $e,d,h$ such that

$$
c(6.39253)^d\le N_e(d,h)\le C(6.39254)^d.
$$

Thus there are exponentially many certified nonzero values in the digit length $d$. On each of these five grids, the **fraction divisible by 49** tends to one as $d\to\infty$, uniformly for the indicated $h$. This is a density statement for the normalized $T_m$ on these varying grids only. It says nothing about a density of exact zeros or about the limit with $h$ held fixed.

## Proof

Work over $\mathbb F_7$. By the previous theorem, the first digit vanishes and the second is

$$
[x^j]R(Z(x))=\operatorname{CT}_z H(z) X(z)^{-j},\qquad
H=J R,\qquad J=zX'/X,
$$

with $Z$ the compositional inverse of $X$. Both $R$ and $H$ are rational functions computed separately for each $e$. For any state $A$ use the seven transitions

$$
A\longmapsto \mathcal C(A X^{-i}),\qquad 0\le i\le6.
$$

Here $\mathcal C$ keeps only multiples of seven in the exponent and divides those exponents by seven. If $j=i+7l$, the constant term of $A X^{-j}$ equals the constant term of $\mathcal C(A X^{-i})X^{-l}$ because $X(z)^7=X(z^7)$. Thus we process the digits of $j$ starting with the least significant and include leading zero digits. Every nonzero state is taken up to multiplication by a nonzero field scalar, since we only test whether its constant term vanishes. A zero state stays zero and can be discarded.

The [certificate](graph7.py) starts at $H$ and closes the reachable states by exact rational arithmetic. It uses $\mathcal C(P/Q)=\mathcal C(PQ^6)/Q$, cancels common factors and normalizes both numerator and denominator to monic polynomials. Each reachable state is regular at zero. The numbers of nonzero states for the five $e$ in order are $43,42,42,42,42$. This finite calculation uses no samples of the original integer sequence.

Let $B_{uv}$ count the digits carrying nonzero state $u$ to nonzero state $v$. Let $w_u=1$ if $u$ has a nonzero constant term, and $w_u=0$ otherwise. The desired count is the entry of $B^d w$ at the initial state. For each of the five matrices the certificate checks the following componentwise inequalities in integer arithmetic:

$$
b=B^{20}w>0,\qquad 639253 b<100000 Bb<639254 b.
$$

Applying successive powers of the nonnegative matrix $B$ gives the bounds for $d\ge20$, with factors absorbed into fixed constants. The finitely many smaller $d$ also have a positive count because $j=0$ works in every class. This proves the claim.

Run **python3 -B graph7.py** in the same directory as **seven.py**, using python-flint 0.9.0 with assertions enabled. [Expected output](graph7.txt).

