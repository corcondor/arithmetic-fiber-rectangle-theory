# Numerical certificates for the lowest pair and for large path sums

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

## 1. Two independently testable observables

The parity family at $\eta=1$ has $\Omega^\pm=(E_1^\pm-E_0^\pm)/J=\gamma^\pm g^N+O_N(g^{N+1})$. For the [even case](even.md) the remainder improves to $O_N(g^{N+2})$. Each parity table uses one batch of columns and constant padding as in [the counting note](counts.md). Put $F_\pm=\mathbb E_\pi\prod_{t=1}^{N-1}t(N-t)/(t(N-t)+S_t)$ and $A_N=N/(2^{N-1}(N-1)!)$. For even $h$, the multiset of charges in a balanced row state does not depend on the choice of the state. A charge $h-2j$ occurs $\binom hj$ times in the batch exactly when $(-1)^{j+h/2}$ agrees with the indicated parity, and all padding has charge zero. The leading coefficient is
$$
 \gamma^\pm=\begin{cases}A_N F_\pm&N\text{ odd},\\
                           2 A_N F_\pm&N\text{ even}.\end{cases}
$$
In either case the percentage in the path tables is $100(F_+/F_--1)$. It concerns the ratio at a fixed size in the weak-field limit. It does not give the gap in energy units or its sign at every field. The separate direct calculations use a finite nonzero field.

For completeness the extra two-row cases in [the table](paths.txt) work for every $N\ge4$. At $N=4$ neither table is the excluded boundary pattern. The positive table has all zero charges, the other has one pair of opposite charges $\pm2$ and zeros. For the second, averaging a path with its reverse gives at least the geometric mean $\prod_t(1-S_t^2/[t^2(N-t)^2])^{-1/2}>1$. Thus $\gamma^+<\gamma^-$ for every $N\ge4$, while $\Delta b_3=2$. Unlike the $h\ge4$ comparison, the negative rectangle counts need not agree in two rows.

## 2. Dynamic programming with rigorous rounding

Let $m_i$ count the labels of each distinct charge $q_i$ in a subset. With $t=\sum_i m_i$ and $z=\sum_i m_iq_i$, define $F(0)=1$. Conditioning on the last label gives
$$
 F(m)=\begin{cases}
 \displaystyle\frac{N-t}{t(N-t)+z}\sum_{i:m_i>0}m_iF(m-e_i)&0<t<N,\\
 \displaystyle\frac1N\sum_{i:m_i>0}m_iF(m-e_i)&t=N .
 \end{cases}
$$
It averages all orders with their exact label multiplicities, including repeated charges. All weights are nonnegative. The number of states is $\prod_i(n_i+1)$ for total counts $n_i$. Keeping only the slab transverse to the largest count is sufficient because each predecessor is in the current slab at a smaller index or in the immediately previous slab at the same index.

[Python](paths.py) rounds down and up at each step on a grid of spacing $10^{-72}$. The interval endpoints must round to the identical displayed decimal. The column R is $N^h (F_+-F_-)/(\bar F\Delta b_{3h/2})$ and X is the crossing limit in [the preceding note](../eighteenth/cross.md) for odd $N$. In particular $X$ has no entry in the even rows.

For the ten-row test, [C++](large.cpp) uses unsigned 128-bit arithmetic with a single downward rounding on a grid of spacing $1/S$, $S=10^{31}$. Here is a bound independent of the actual rounded values. Sort the charges increasingly and write $z_t$ for the sum of the first $t$. For any subset of size $t$ its charge sum is at least $z_t$, with $z_t\le0$. Put
$$
 B_t=\frac{t(N-t)}{t(N-t)+z_t},\qquad
 B=\left\lceil\prod_{t=1}^{N-1}B_t\right\rceil .
$$
The norm of each update on a layer is at most $B_t\ge1$, with last norm one. All dimensionless entries are at most $B$. At a step $t<N$ the numerator before division is at most $SBt(N-t)$ and at the final step at most $SBN$. Every partial sum is nonnegative. The [rational checker](certify.py) proves $SB\max(N,\lfloor N^2/4\rfloor)<2^{128}$ for every input, and checks that each denominator is positive. The small signed indices are bounded by $N^2+hN$ and the counts and strides are below $10^9$ for these cases. Each local flooring loses less than one unit in scaled coordinates, hence the final integer $v$ encloses the desired value in $[v,v+NB]/S$. The same script recomputes all displayed interval comparisons using rational arithmetic.

For $h=10,N=513$ there are 449,976,494 and 753,651,488 states in the two passes. In both $B=203$, and the final integers differ by $6147400967964$ in absolute value. The lower one plus $513\cdot203$ is strictly below the other. This certifies the reversed ordering even though the fractional difference is about $6\cdot10^{-19}$. This is a leading-coefficient calculation, not diagonalization of a $2^{523}$-dimensional matrix.

## 3. Finite-field-strength diagonalization for even block size

Use $h=4$, even $8\le N\le24$, $n=N+4$, $m=1/g=2048$. Let $D$ be the diagonal of nonnegative classical costs above the minimum and $A$ the hypercube adjacency. The scaled matrix is $B=mD-A$. [The solver](evenlevels.py) uses the row permutation orbits in [larger.py](larger.py), retains both inversion partners, and counts repeated constant columns by binomial multiplicities. Thus states with zero block magnetization also enter. The sum of cell sizes is checked to be $2^n$, and the neighbor counts give an invariant space by permutation symmetry. Its squared residual is the full sum weighted by cell sizes. Each test uses a trial vector normalized to amplitude 1 on one ground cell and parity $\pm1$ on the other. The equations on excited cells are iterated with a scalar trial energy, which is then updated by the ground equation. No convergence assumption is required: each final residual divided by vector norm is checked by integer arithmetic to be below $10^{-6N-20}$ in units of $Jg$.

**Index of the enclosed eigenvalue.** Work within a fixed inversion parity and let $P$ be the projection onto classical minima there, $Q=I-P$. Then $PAP=0$, $D_Q\ge2$, and $PAQAP=nI+2A_J$ with $A_J$ the adjacency of $J(4,2)$. This identity counts paths of length two. An exchange has two orders and a return has $n$ choices. Thus $\|PAQ\|^2=n+8$. Put $V=\sum_j1/(2(N-1+q_j))$, independent of the balanced state. At $z=-(4+V)/m$ the Schur complement on $P$ before subtracting $z$ is within
$$
 \frac{(n+8)(n+1)}{2m(2m-n-1)}<\frac2m
$$
of $-( (2+V)I+A_J )/m$, by the resolvent identity, $|z|<1$, and $\|A\|\le n$. The inequality is checked at each size. The largest two eigenvalues of $A_J$ are 4 and 0. The complement on $Q$ is positive after subtracting $z$. Hence there is exactly one eigenvalue below $z$ in that parity by inertia. The residual interval lies below $z$. The ground state is even by positivity and connectedness, and the odd minimum is the first excited level. Taking interval differences and dividing by the independently enclosed $\gamma^\pm g^N$ certifies the two ratio columns in [the output](evenlevels.txt). The final column is the percentage at the stated nonzero field.

