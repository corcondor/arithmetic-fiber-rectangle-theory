# An adjoint formula without denominators

**Yuta Shibahara (corcondor) × AI**, 2 January 2027 (JST). Research draft.
Shibahara proposed studying the equal specialization, the two weights and
which observations survive cancellation. The following calculations and
code are AI contributions. The letter $m$ is depth. In the standard
quadratic lattice take $d=a-1$, $e=b-1$, $s=d+2$, $T=e-d$, where the
weights $a,b\ge3$ are odd. No hypothesis concerning periods is needed.

## 1. A recurrence for a single cell

Keep the integers $g_j$ of the
[original recurrence](../rectangleperiods/specialization/region.md),
and define
$$
\begin{aligned}
 g_1&=1,\quad
 g_M=2\sum_{i+l=M}\binom{M-2}{i-1}i^d(2l-si)g_i g_l,\\
 W(i,l)&=2\{(si+(T-2)l)(i+l)^d-(2i+(T-2)l)l^d\}.
\end{aligned}
$$
Unqualified indices $i,l$ start at one. For fixed depth set $Y_m=1$ and
work backwards:
$$
 Y_i=\sum_{l=1}^{m-i}\binom{m-i-1}{l-1} W(i,l)\,g_l Y_{i+l}.
$$
Then
$$
 \boxed{\displaystyle L_m^{(a,b)}=
  \sum_{i=1}^m\binom{m-1}{i-1}i^e g_i Y_i.}                         \tag{1}
$$
This uses two triangular sums, hence $O(m^2)$ arithmetic operations
for one evaluation with powers and binomial coefficients supplied.
The sizes of the integers are not constant. The formula makes sense
over every residue ring, including when $(m-1)!$ is zero there.

**Proof.** Over the rationals let $A$ be lower triangular with diagonal
$1,\ldots,m$ and $A_{i+l,i}=W(i,l)g_l/(l-1)!$. Write
$h_{n,M}=H_{n,M-n}/(M-n)!$ for $M\ge n$ and zero otherwise. The
forward recurrence gives $h_{n+1}=(A-nI)h_n$, with
$h_{1,i}=i^e g_i/(i-1)!$. Let $\xi$ be the left eigenvector at $m$,
normalized by $\xi_m=1$. Its equation reads
$(m-i)\xi_i=\sum_l A_{i+l,i}\xi_{i+l}$. Thus
$Y_i=(m-i)!\xi_i$. As only the final coordinate of $h_m$ can be
nonzero,
$$
 L_m=\xi h_m=(m-1)!\xi h_1.
$$
Clearing the factorials gives (1), an identity of integers. This last
step precedes reduction modulo any prime. The construction also explains
why two recurrences of rather different shapes can check each other.

## 2. Normalization at a positive integral ratio

Put $r=m-1$, $\alpha=2/s$, $u=1-\alpha$. For the following formulas
assume $T=ks$ with $k\ge1$ an integer. Use rising factorials $(v)_j$.
Set
$$
 \gamma_j=\frac{(-1)^{j-1}g_j}{(2s)^{j-1}((j-1)!)^{d+1}},\qquad
 b_j=\frac{(u)_{j-1}}{(j-1)!},\qquad
 B_j=\frac{(k+u)_{j-1}}{(j-1)!},\qquad C_j=\gamma_j/b_j .
$$
Thus $b_j/B_j=(u)_k/(j-\alpha)_k$. Put
$$
 D_j=(2s)^{j-1}(j!)^d B_j,\quad
 t_i=\frac{D_i Y_i}{D_m(m-i)!\binom r{i-1}},\quad
 H_k(z)=\frac{(u)_k z^{2k}}{(z-\alpha)_k},\quad
 Z=\frac{L_m^{(a,b)}}{r!D_m}.
$$
Formula (1) gives the exact alternating sum
$$
 Z=\sum_{j=1}^m(-1)^{j-1}\binom r{j-1}j^{kd}H_k(j)C_j t_j.           \tag{2}
$$
For later use, $\gamma_1=t_m=1$ and
$$
 \gamma_{n+1}=\sum_{i+l=n+1}
 \frac{i-\alpha l}n\binom n{l-1}^{-d}\gamma_i\gamma_l,             \tag{3}
$$
$$
 t_i=\sum_{l=1}^{m-i}
 \frac{(-1)^{l-1}\binom{m-i-1}{l-1}\gamma_l}{i\binom{i+l-1}{l-1}^{d+1}}
 \frac{B_i}{B_{i+l}}
 \left(i+(k-\alpha)l-(\alpha i+(k-\alpha)l)
       \left(\frac{l}{i+l}\right)^d\right)t_{i+l}.                 \tag{4}
$$
These follow by cancellation of factorials. In particular the leading
part of the $l=1$ coefficient of (4) equals one.

The omitted integer ratios of the [location bound](../weightflow/localized.md)
have $k(d+1)<m-1$. For them the polynomial part of $H_k(z)z^{kd}$
has degree $k(d+1)<r$. Consequently the alternating sum without
$C_j t_j$ sees only the proper rational part. This explains why a
small relative error in *each* $C_j t_j$ is insufficient. See the
[first omitted ratio](first.md) for a signed estimate after summation.
