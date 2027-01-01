# A logarithmic outer-weight bound for the equal specialization

**Yuta Shibahara (corcondor) × AI**, 2 January 2027 (JST). Unrefereed
proof proposal. Shibahara framed the single-bracket conjecture,
its generalization to two odd weights and the question of which
information survives equal specialization. The analysis below, including
the path decomposition and contour bounds, is an AI contribution.

## The result

Let $a,b\ge3$ be distinct odd integers. Use the original equal-weight
evaluation of $\operatorname{ad}_{\sigma_a}^{m-1}\sigma_b$ on the
quadratic lattice. Define
$$
 d=a-1,\quad e=b-1,\quad s=d+2,\quad T=b-a,\quad
 r=m-1,\quad \delta=T/s,\quad K=\lceil\delta\rceil\quad(T>0).
$$
**Theorem.** Suppose $m\ge1024$ and $d\ge512\log m$ (natural log).
The following signs hold:
$$
\begin{array}{c|c}
\text{condition}&\operatorname{sgn}L_m^{(a,b)}\\ \hline
 T<0 &+1\\
 T\ge r+K &(-1)^r\\
 0<T<r+K,\ \delta\notin\mathbb Z &(-1)^{\lfloor\delta\rfloor}\\
 T=s,\ s<m &-1 .
\end{array}                                                       \tag{1}
$$
In particular the only omitted ratios in this range are $T=ks$
with $k\ge2$ and $k(d+1)<m-1$. The theorem is about the **single
equal-weight** integer. It uses no period conjecture, no change of
the Lie element, and no extra spin observable.

For $d\ge m$ the [all-depth theorem](../rectangleperiods/specialization/all-depths.md)
applies. In that case $s>m$ so the signs agree with (1), using
$T\ge m\Rightarrow T\ge r+\lceil T/s\rceil$. For $T\ge12m$
use the [terminal theorem](../weightflow/terminal.md).
From now on assume
$$
 512\log m\le d<m,\quad T<12m,\quad
 \alpha=2/s,\quad \beta=(T-2)/s=\delta-\alpha.
$$
In particular $m>4096$, $s\le m+1$, $\beta>-1$, $1+\beta\ge2/s$,
and $K\le m/(32\log m)$ when $T>0$.

**Consequences.** For each depth the number of ordered weight pairs
which could still give zero is $O(m\log m)$. Below the logarithmic
bound there are at most $256\log m$ choices of $d$ and fewer than
$7m$ choices of $e$ for each. Above it use
$\sum_{d<m}m/(d+1)\le m(1+\log m)$ for the omitted multiples.
This improves the $O(m^2/\log m)$ estimate of
[the previous argument](../weightflow/localized.md). In particular,
for a fixed outer exponent $d$ we reach depths up to $\exp(d/512)$
outside the indicated multiples, when the depth is at least 1024.
The estimate does not settle the fixed pair $(3,5)$.

Combining (1) with the first multiple and
[the sublinear estimate](../weightflow/localized.md) also gives the
simpler unqualified half-range $2a\ge m-1$ at $m\ge1024$. Indeed
$D(m)<(m-3)/2$ there by substituting $1024$ and dividing the
inequalities by $m$ (the left sides decrease and the right increases).
Use [the first multiple](first.md) for $k=1$. For $k\ge2$ the
omission inequality is impossible when $d\ge(m-3)/2$.
See [the finite certificate](finite.md) for smaller depths.

## Proof map

Write
$$
 b_j=\prod_{l=1}^{j-1}(1-\alpha/l),\quad
 B_j=\prod_{l=1}^{j-1}(1+\beta/l),\quad
 G(j)=b_j/B_j,\quad f(z)=z^T G(z),\quad
 P=\mathcal D_m f,\quad
 \mathcal D_N h=\sum_{j=1}^N(-1)^{j-1}\binom{N-1}{j-1}h(j).
$$
Here $G$ has the meromorphic extension in [comparison.md](comparison.md).
Use $C_j,\gamma_j,Z$ and the triangular adjoint $t_j$ of
[adjoint.md](adjoint.md), replacing $k-\alpha$ by $\beta$ and
$H_k(j)j^{kd}$ by $f(j)$. The same factorial cancellation proves
$$
 Z=\frac{L_m^{(a,b)}}{(2s)^r r!(m!)^d B_m}
 =\sum_{j=1}^m(-1)^{j-1}\binom r{j-1}f(j) C_j t_j.                \tag{2}
$$

The [comparison lemma](comparison.md) controls $P$ in the first three
cases of (1). The [coefficient estimate](three.md) in its proof
matches a positive coefficient with the outer circle of integration.
The [path lemma](paths.md) expands the two correction factors in (2)
according to the total sizes of the steps. Crucially, a step spanning
more than the current index can have a coefficient as large as a
central binomial coefficient. We first cut at the **last such step**.
Estimating these coefficients one at a time would lose the result.

The [assembly](sum.md) proves, with two positive constants
$C_\infty,t^*_m$ defined in the path lemma,
$$
 \left|Z\,t^*_m/C_\infty-P\right|\le m^{-2}|P|
$$
in the first three cases. In the fourth case $P$ is too small for this
comparison. We obtain instead
$$
 \left| Z\,t^*_m/C_\infty-1+
       (m-1)\frac{4(1-\alpha)(1-2\alpha)}{(2-\alpha)^2}\right|
     \le\frac{1600}{d-2}.
$$
This proves (1). The second proof gives a logarithmic range for the
[first multiple](first.md), whose shorter direct proof is useful
where its explicit bound on $d$ is smaller.
