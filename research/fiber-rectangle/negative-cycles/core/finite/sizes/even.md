# Even blocks with zero row sums

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

In the [odd-block model](../eighteenth/cross.md) the row sum is $-1$. For an even block we choose row sum zero. This changes which row states minimize the classical energy at equal coupling. We prove the leading centre shift and gap for general even row number, then the strict gap ordering for four rows down to **12 spins**. All energies use units of $J$. All limits take $g\downarrow0$ at fixed size. The results concern a mathematical Hamiltonian.

## 1. The classical wells

Let $h=2a\ge2$, let $N\ge 2h$ be even and let $T$ be an $h\times N$ sign matrix with zero row sums. Write $T_j$ for a column. Use Pauli matrices and fix $0<\eta\le1$ in

$$
 H/J=\sum_{i<l\le h}Z_iZ_l-\sum_{1\le j<k\le N}Z_{h+j}Z_{h+k}
       -\eta\sum_{i,j} T_{ij}Z_iZ_{h+j}-g\sum_{v=1}^{h+N}X_v .
$$

In the boundary case $N=2h,\eta=1$ exclude tables consisting of $h$ copies each of $w,-w$ for a balanced vector $w$ (its coordinates sum to zero). The classical minima are precisely the two orientations of the aligned block combined with any balanced row state $s$. Indeed let $t\le N/2$ block spins, indexed by $I$, oppose a majority sign $\sigma$ (choose either sign for a tie), and put $q_j(s)=s\cdot T_j$. The excess over $e_*=-h/2-N(N-1)/2$ is

$$
 2t(N-t)+\tfrac12(\textstyle\sum_i s_i)^2+2\eta\sigma\sum_{j\in I}q_j(s)
 \ \ge\ 2t(N-t-\eta h)+\tfrac12(\textstyle\sum_i s_i)^2.
$$

Equality at energy $e_*$ for $t>0$ requires the boundary case, $t=h$, balanced $s$ and all $h$ minority columns equal to $-\sigma s$. The row sums force the remaining columns to equal $\sigma s$. Conversely the excluded tables do have extra minima. This can occur for $h=2,N=4$.

## 2. The first two levels

On the balanced states let $A$ join rows of signs differing by the exchange of an opposite pair (the Johnson graph $J(h,a)$). Put

$$
 V_T(s)=\frac12\sum_{j=1}^N\frac1{N-1+\eta q_j(s)},\qquad
 K_T=\tfrac h2 I+A+\operatorname{diag} V_T .
$$

Let $\rho_T$ be its largest eigenvalue and $u$ the positive unit eigenvector. By connectivity and Perron–Frobenius, the eigenvalue is simple and the positive unit vector is unique. For $B_t=t(N-t)$ and $S_t=\sum_{j=1}^t q_{\pi(j)}$ define

$$
 F(q;\eta)=\mathbb E_{\pi}\prod_{t=1}^{N-1}\frac{B_t}{B_t+\eta S_t},
 \qquad A_N=\frac{N}{2^{N-1}(N-1)!},
$$

where the permutation is uniform. Strict positivity of the costs follows from Section 1. Reversing the permutation gives $F(-q;\eta)=F(q;\eta)$.

**Theorem.** The two lowest eigenvalues $e_0,e_1$ of $H/J$ satisfy

$$
 e_i=e_*-\rho_Tg^2+O(g^4)\quad(i=0,1),\qquad
 e_1-e_0=\gamma_T g^N+O(g^{N+2}),
$$

$$
 \boxed{\gamma_T=2A_N\sum_{s:\,\sum_i s_i=0}u_s u_{-s} F(q(s);\eta)>0.}
$$

**Proof.** Write $P$ for the classical ground projection, $Q=1-P$, and $H'=H/J$. Near $e_*$ the exact matrix on $P$ is

$$
 PH'P+PH'Q(e-QH'Q)^{-1}QH'P,
$$

with the inverse on $Q$. It is analytic there for small $g$, and its $e$ derivative is $O(g^2)$. There are no single flips within $P$. Changing the sign of $g$ by conjugation with the product of all $Z$ acts as a scalar on $P$ since $N$ is even and $s$ is balanced. Hence the matrix is even in $g$.

In the positive orientation, the diagonal block at $e=e_*+O(g^2)$ is $D=e_* I-g^2 K_T+O(g^4)$. Each row flip costs 2, each opposite-pair exchange has two orders, and each block flip costs $2(N-1+\eta q_j)$. These give the three terms in $K_T$. Under full spin reversal the opposite orientation is identified with the positive one by $R:s\mapsto-s$. The block from one orientation to the other, before identification, is

$$
 B=-A_N g^N\operatorname{diag}_s F(q(s);\eta)+O(g^{N+2}).
$$

Indeed all $N$ block spins must flip. The shortest paths preserve $s$ and have $N-1$ negative denominators of magnitudes $2(B_t+\eta S_t)$. The prefactor is $N!/(2^{N-1}\prod_{t=1}^{N-1} B_t)=A_N$. An energy shift $O(g^2)$ changes this term by $O(g^{N+2})$.

The reversal sectors have matrices $D\pm BR$. The lowest eigenvector of $D$ is $u+O(g^2)$, isolated by an eigenvalue spacing of order $g^2$. First-order perturbation by $\pm BR$ gives opposite shifts with error $O(g^{2N-2})=O(g^{N+2})$ since $N\ge4$. Solving each lowest eigenvalue equation self-consistently in $e$ changes their difference by a relative $O(g^2)$ by the derivative bound. The remaining levels are higher by at least a constant times $g^2$. This proves both formulas.

## 3. Comparing a pair

Assume both tables have identical column multisets on every proper subset of rows but distinct full multisets. Label them so that $\delta=\Delta\sum_j\prod_i T_{ij}>0$ with $\Delta f=f_+-f_-$. The multiplicity difference at $w$ must reverse sign on changing any one coordinate. It equals $k\prod_i w_i$ where $k=\delta/2^h$ is a positive integer. Each table thus contains $2^{h-1}$ distinct columns at least, excluding the boundary pathology for $h\ge4$. The [cycle count](../../soliton.pdf#page=4) uses only these multiplicity differences, so the first differing negative cycle count is still $\Delta b_{3a}=(h-1)!(a-1)!\delta/2$.

For every balanced $s$ one has the same scalar

$$
 \boxed{\Delta V(s)=c_0=\frac{(-1)^a h!\,\delta\,\eta^h}
 {2\prod_{j=0}^h(N-1+\eta(2j-h))}.}
$$

Indeed multiplying $w$ coordinatewise by $s$ changes parity by $(-1)^a$. Group by the number $j$ of positive entries and apply

$$
 \sum_{j=0}^h \frac{(-1)^j\binom hj}{x+2\eta j}
 =\frac{h!(2\eta)^h}{\prod_{j=0}^h(x+2\eta j)}
$$

at $x=N-1-\eta h$, by partial fractions. Thus both systems use the very same $u$, and

$$
 \Delta e_i=-c_0 g^2+O(g^4)\quad(i=0,1).
$$

In particular the mean energy differs at second order, even at equal coupling. When the classical wells are strict at $\eta=1$, their strictness persists on a neighbourhood by finiteness. The leading coefficient stays nonzero and the estimates are uniform on a sufficiently small closed neighbourhood, ruling out the odd-block crossing there for small $g$.

For a simple family take $k$ copies of each column of the selected parity and $v$ common pairs of constant columns, one all positive and one all negative per pair. Then $N=k2^{h-1}+2v$. The charge multiset in each table is independent of balanced $s$, so $u$ is uniform and $\gamma_T=2A_N F(q;\eta)$. The factor 2 comes from full weight on the balanced layer, whereas for odd $N$ and row sum $-1$ the balanced layer has weight $1/2$ at $\eta=1$. For $h=4,k=1$ this gives every even total size $12+2v$ and $\Delta b_6=48$.

## 4. Strict ordering for all four-row pairs

For $h=4$, all allowed even $N\ge8$ and $0<\eta\le1$,

$$
 \boxed{\frac{N^4\Delta\gamma}{A_N}>\eta^4\Delta b_6=48k\eta^4.}
$$

For fixed balanced $s$, a single replacement exchanges the charges $(2,-2,2,-2,2,-2,2,-2)$ for $(4,-4,0,0,0,0,0,0)$. Other charges sum to zero. By the [eight-column inequality](../../ordering/ordering.pdf#page=16) for $N\ge9$, and the certificate below for $N=8$, telescoping $k$ replacements gives $N^4\Delta F>48k\eta^4$. No assumptions on the common columns beyond those above are needed.

To control the projection, set $\ell=N-1$. Convexity and the secant over $[-4,4]$ give $N/(2\ell)\le V_T(s)\le N\ell/[2(\ell^2-16\eta^2)]$. The range is at most $8N/[\ell(\ell^2-16)]\le64/231$. The exchange graph is the complete graph on six vertices minus a perfect matching, with top eigenvalue 4 and next eigenvalue 0. After subtracting the minimum diagonal potential, its perturbed top eigenvalue is at least 4. Projecting the eigenvector equation off the constant vector therefore gives $\|u_\perp\|\le16/231$. Hence $2\langle u,Ru\rangle\ge2(1-2\|u_\perp\|^2)>1$, proving the bound.

**Endpoint certificate.** At $N=8$ write $y=\eta^2$, $F_+=\sum p_j y^j$ and $F_-=\sum m_j y^j$. Both series have nonnegative coefficients and converge at 1. In fact each rational factor is the expectation of $\exp(-\eta S_t E_t/B_t)$ for independent mean-one exponentials $E_t$. For both charge sets $|S_t|<B_t$ on every proper nonempty subset by Section 1 applied with both orientations. This gives absolute convergence in a neighbourhood of $[-1,1]$. Reversal cancels odd powers and even moments are nonnegative.

The [exact calculation](even.py) averages by conditioning on the last label of each subset. Starting with the empty product 1, take the mean over all single deletions, then divide by $1+\eta S_t/B_t$ except at the full set. For the degree-six expansion division just replaces each coefficient $a_j$ successively by $a_j-(S_t/B_t)a_{j-1}$ using the updated preceding coefficient. It gives $p_0=m_0,p_1=m_1$ and

$$
 8^4(p_2-m_2)=\frac{70900526272}{283618125},\qquad
 8^4\left(\sum_{j=0}^3p_j-F_-(1)\right)=\frac{608252978331649652}{3665290226290875}.
$$

For $0<y\le1$ bound the positive series below by its cubic truncation and the negative series above by $m_0+m_1y+m_2y^2+y^3\sum_{j\ge3}m_j$. Thus $8^4\Delta F/y^2$ is at least the linear interpolation of the two displayed numbers, both greater than 48. At $\eta=1$ the [output](even.txt) gives $c_0=64/3465$ and $\gamma_+/\gamma_-=301009105994220/277047615202699$. This twelve-spin system has eight block spins. The earlier twelve-spin construction with three active spins and nine block spins has order ten because one extra active flip is needed.
