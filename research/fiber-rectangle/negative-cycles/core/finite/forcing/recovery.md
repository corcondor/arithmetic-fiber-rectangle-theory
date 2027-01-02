# Recovery by five residues

Yuta Shibahara (corcondor) and AI, 2 January 2027. Unrefereed. This continues the [first congruence class](../orbittrace/global.md).

**Finite theorem.** Let $13\le p\le257$ be prime, $p\equiv5\bmod6$, $f=\lfloor p/6\rfloor$. Over $k=\overline{\mathbb F}_p$, the marked component of $\rho''=2\rho-2u\rho^2$ has degree $1+pf$ over the time line. It contains all $f$ labels at infinity and every nonzero finite pole on the nontrivial horizontal components. The proof uses only $T_4,T_6,T_8,T_{10},T_{12}$, and often fewer.

## 1. Quantities known at infinity

Put $s=1/u$. The point marked by $\rho=s\sum_{j\ge0}c_j s^{2j}$ has

$$
c_0=1,\qquad c_j=-j(2j-1)c_{j-1}-\sum_{i=1}^{j-1}c_i c_{j-i}.
$$

Its residue of $u^{2j}\rho\,du$ is $-c_j$. The other points above infinity are drawn from the simple roots $h$ of

$$
H(h)=[X^{p-1}](4X^3-X/3+h)^{(p-1)/2}.
$$

Every such point has index $p$. The [classification over infinity](../branches/branches.pdf) shows that the total degree of all nonzero horizontal solutions is $1+pf$. In the notation of [the local residue formula](../orbittrace/global.md), the label contributes

$$
T_{2j}(h)=[q^{2j-1}]\frac{q w'(q)}{w(q)}
\left(U_1+2jq U_0+w(q)\sum_{l=2}^{2j}\binom{2j}{l}q^l U_{p+1-l}\right).
$$

Here the centered series $u=1/q+t$, $t^p=w(q)$ and $\rho=q U/t^2$ are those at infinity, **not** the finite coordinates of (4). The marked point is defined over the prime field, so the selected subset $S$ of roots is stable under Frobenius. The degree sought is $1+p|S|$. Time reversal $(u,\rho,v)\mapsto(-u,-\rho,v)$ preserves this component as well.

## 2. The full set of finite contributions

At zero there is no contribution for $j\ge2$ by the integrality of $u^3\rho$ proved in [the second chart](scale.md). At nonzero times only the roots of $P$ and $Q$ in (1) of [the normalization](normalize.md) can occur. Let $m_i$ be the number of ordinary sheets for one sign of the time above a root $z_i$ of $P$, independent of sign. For the extra point above one sign for a root $y_i$ of $Q$, write $\epsilon_i\in\{0,1\}$ for its inclusion. When $p=227$ and the root is shared, add its $\epsilon_i$ to the corresponding $m_i$. Thus, even in the merged case, we may use $0\le m_i\le f$. Use this larger box without imposing further correlations. If a quadratic is irreducible, its two coordinates must be equal.

The residue theorem, (9) and (11) give the necessary equations

$$
\sum_{h\in S}T_{2j}(h)=c_j+
(12j-18/5)\sum_{i=1}^2 m_i z_i^{j-1}
+2\sum_{i=1}^2\epsilon_i\left(j+5-\frac{y_i}{y_i-1}\right)y_i^{j-1}.
\tag{12}
$$

For example (9) contributes $2(9/5-6j)m_i z_i^{j-1}$ on the residue side, giving the opposite sign here. These equations constrain a component without first computing its equation. The union of all nontrivial components always gives a solution with every label and every allowed pole, by the exact multiplicity counts. The code checks that solution. A unique solution in the larger box therefore forces the marked component to realize the entire union. No independence assumption on the residue coordinates is made.

## 3. Finite certificate

[scenarios.py](scenarios.py) uses the recursive implementation [moments.cpp](../orbittrace/moments.cpp) at the roots of each irreducible factor. The [shared driver](../orbittrace/profiles.py) checks the reflected formulas and takes field traces, giving one vector in $\mathbb F_p^5$ per orbit when five observations are used. For the two roots of an irreducible $Q$, writing $t_i=y_1^i+y_2^i$ gives

$$
\sum_i \frac{y_i^j}{y_i-1}=\sum_{n=0}^{j-1}t_n
$$

since $\sum_i1/(y_i-1)=0$. This avoids any need to choose an ordering for such roots. Both split roots are counted separately. The output counts solutions with multiplicity **as choices**, including different choices producing identical vectors. More precisely, for each number of retained coordinates, split the orbits in two, tabulate the multiplicities $A(v),B(w)$ of their subset sums, and sum $A(t-w)B(w)$ over all $w$ and all allowed right-hand choices $t$. The script stops at the first count of one.

The [complete output](scenarios.txt) checks all 26 primes. At 227 the counts are $13342776,58774,268,2,1$. At 251 they are $471558398,1878392,7446,28,1$. These are counts of orbit selections and pole data passing tests, not counts of actual curves. At 23 the first coordinate already suffices. In the largest degree, $p=257$, only three coordinates are needed: $45280,179,1$ through $T_8$.

Together with [the earlier classification](../orbittrace/global.md) this accounts for all 50 primes in the interval, with the two rational exceptions $37,79$. For the other 48 primes the geometric group in this action is symmetric by [the group tests](groups.md). These facts do not by themselves decide whether any integer bracket vanishes.
