# The 7-adic rescaling of the zeta jets and the failure of unscaled interpolation

Yuta Shibahara proposed relating the first variation of the normalized complex determinant to its 7-adic branch. This argument was developed by ChatGPT. Unrefereed.

## 1. Statement

Use [Part XVII](../seventeenth/spectrum.md) and the [variation formula](../oscillation/zeros.md). Write $\mathcal R=\mathcal D/T$, $R_m(t)=\mathcal R(m,t)=L_m(t)/L_m(0)$, $J_q=-q[t^q]\log\mathcal R$ for $q\ge1$. For each Taylor coefficient in $s$ at a positive integer $m$ use the canonical partial fractions for $J_q$, keeping its zeta symbols formal. Assign **any** fixed values $c_j\in\mathbb Q_7$ to $\zeta(j)$ for all $j\ge2$. Exponentiate the resulting logarithm as a formal series in $t$. Write $\mathcal R_{m,c}(z,t)$ for this formal Taylor expansion at $s=m+z$, so $\mathcal R_{m,c}(0,t)=R_m(t)$. These are rules on expressions, with no assumed embedding from real numbers into the 7-adic field.

Fix any integer $m_0\ge1$. Put
$$
 m=m_0+7^a,\qquad A=3m_0/2,\qquad
 \mathcal X=\mathbb Z[1/7]\cap(0,1].
$$
The interval describes ordinary positive rationals. In $\mathbb Q_7$ the set consists of 1 and the points $i/7^h$ with $h\ge1$, $1\le i<7^h$, $7\nmid i$.

**Theorem.** As $a\to\infty$ there is coefficientwise convergence in $\mathbb Q_7[[y,u]]$,
$$
 \boxed{\displaystyle
 \mathcal R_{m,c}(7^a y,7^{2a}u)
 \longrightarrow
 \Pi_A(y,u)=\prod_{x\in\mathcal X}
 \left(1-\frac{Au}{(x+y)^2}\right).} \tag{1}
$$
It is independent of all assigned zeta values. In particular, the scaled first variation $7^a\partial_z\mathcal R_{m,c}(0,7^{2a}u)$ tends coefficientwise to
$$
 \partial_y\Pi_A(0,u)=\Pi_A(0,u)
         \sum_{x\in\mathcal X}\frac{2Au}{x(x^2-Au)} .
$$
At $y=0$ the polynomial convergence $R_m(7^{2a}u)\to\Pi_A(0,u)$ holds uniformly in the coefficient norm on every fixed bounded 7-adic disk about zero. No such analytic convergence is claimed for arbitrary assignments in the higher jets.

This applies with the sequence confined to any of the two residue classes $13,29$ modulo 49, or to the two families $7\mid m$, $49\mid m+1$, by taking $m_0$ in the desired class and $a\ge2$.

## 2. Proof by partial fractions

Let $v=\nu_7$. For each positive integer $j$ set $M_j=\sum_{x\in\mathcal X}x^{-j}$. The summands in the shell with denominator $7^h$ have valuation $hj$, so the sum converges and $M_j\equiv1\bmod7$. The infinite product in (1) is well defined by the same estimates. For each fixed $d\ge0$,
$$
 7^{aj}H_{m+d}^{(j)}\longrightarrow M_j,
 \qquad H_b^{(j)}=\sum_{i=1}^b i^{-j}.
$$
In fact $1\le i\le7^a$ supplies exactly the shells through denominator $7^a$ after reduction of $i/7^a$. The $m_0+d$ remaining indices $7^a+l$ satisfy $v(7^a+l)=v(l)$ for sufficiently large $a$.

In the formula for $J_q$ the paired terms indexed by $(d,k)$ have constant term $H_{m+d}^{(k)}-H_d^{(k)}$ in $z$. For $b\ge1$ their coefficient of $z^b$ after assignment is
$$
 (-1)^b\binom{k+b-1}b\big(H_{m+d}^{(k+b)}-c_{k+b}\big).
$$
These are multiplied by the polynomials $c_{d,k}(m+z)$ of Part XVII, which are unrelated to the freely assigned constants $c_j$. The separate first-column correction is also polynomial. All polynomial coefficients in each fixed order remain bounded 7-adically as $m\to m_0$. In
$$
 7^{(2q+b)a}[z^b]J_q(m+z)
$$
only $k=2q$ with no derivatives on the polynomial multiplier can survive. Indeed each contributing harmonic exponent $j$ is at most $2q+b$, with strict inequality for all other terms. The sum of the top polynomial multipliers is $(3m/2)^q$. Consequently the limit with the indicated substitutions is
$$
 (-1)^b\binom{2q+b-1}b A^q M_{2q+b}
 =[y^b]\sum_{x\in\mathcal X}\frac{A^q}{(x+y)^{2q}} .
$$
Multiplication by $-u^q/q$, summation and formal exponentiation prove (1). At any fixed bidegree they require only finitely many coefficients from the logarithm.

## 3. Analytic convergence and the roots at each fixed scale

Use the finite matrix $C_m$ of [Part XVI](../sixteenth/norms.md). Its basic column factors are $d_j=(m-j)/(2j^2(j+1))$, $1\le j<m$. The remaining matrix entries before multiplication by these factors are integers because $W/x$ is an integral unit series. For $a$ large enough $m<7^{a+1}$, hence
$$
 v(7^{2a}d_j)\ge 2a-2v(j)-v(j+1)\ge0 .
$$
For each fixed positive integer $H$ the number of columns with this valuation below $H$ is bounded independently of $a$. For $a\ge H$ only $j$ divisible by $7^{a-H}$ can occur, since $v(j+1)\le a$ and consecutive integers cannot both be divisible by 7. There are at most $7^{H+1}$ such indices, and the same bound suffices for $a<H$.

The coefficient of degree $n$ in $R_m(7^{2a}u)$ is a sum of principal minors. Thus its valuation is at least $H\max(0,n-7^{H+1})$. For any fixed disk $|u|_7\le7^B$ choose $H>B$. The tails in the norm $\sup_n |[u^n]f|_7\,7^{Bn}$ tend to zero uniformly in $a$. Together with (1) this proves the analytic assertion. The product at $y=0$ also converges in that norm directly from its factors.

Each $x\in\mathcal X$ yields a simple zero $u_x=x^2/A$ of $\Pi_A(0,u)$ since the $x$ are distinct positive rationals, and all other factors have nonzero product there. For each fixed $x$, a sufficiently small closed disk about $u_x$ therefore contains exactly one simple root $u_{a,x}\in\mathbb Q_7$ of $R_m(7^{2a}u)$ for all large $a$, and $u_{a,x}\to u_x$. Indeed, after translating and rescaling that disk to the unit disk, the linear coefficient of the limit strictly dominates all other coefficients. This persists under norm convergence and gives a unique root by the contraction mapping principle. The same argument on smaller disks gives convergence.

Thus $C_m$ has a corresponding simple eigenvalue $\lambda_{a,x}$ satisfying
$$
 7^{2a}\lambda_{a,x}\longrightarrow A/x^2,\qquad
 v(\lambda_{a,x})=v(m_0)-2a+2h
$$
eventually for each fixed shell $h=-v(x)$. These branches all miss 1 for large $a$. The estimates keep $h$ fixed. A unit eigenvalue would require $u=7^{-2a}$, escaping all fixed bounded disks, so (1) leaves precisely that question open.

## 4. Obstruction at the unscaled origin

Already in degree one, for all sufficiently large $a$,
$$
 \begin{aligned}
 v([t]R_m(t))&=v(m_0)-2a,\\
 v([zt]\mathcal R_{m,c})&=v(m_0)-3a .
 \end{aligned}
$$
Indeed by (1) the corresponding scaled limits are $-AM_2$ and $2AM_3$, and both moment sums are units. Equivalently the expressions before scaling are
$$
 -\frac{m-7}{4}-\frac{3m}{2}H_m^{(2)},\qquad
 -\frac14-\frac32 H_m^{(2)}-3m(c_3-H_m^{(3)}).
$$
No scalar normalization with constant coefficient tending to a nonzero value at $m_0$ can give even coefficientwise continuity of the unscaled determinant there. Replacing real zeta values by fixed 7-adic constants cannot repair that failure.

For the high-weight projection of [the diagonal argument](diagonal.md), $Z_{n,1}=r_1+P_1(n)$ for $n\ge2$. The polynomial $P_1$ in that notation has coefficients Laurent polynomial in $m$ over $\mathbb Q$, by its fixed excursion formula. Thus $P_1(n)$ is 7-adically bounded uniformly for all integers $n\ge2$ and $m=m_0+7^a$ near $m_0$. Hence $v(Z_{n,1})=v(m_0)-2a$ uniformly in those weights as well. Continuity in the projected weight at fixed index and continuity in the index at fixed weight are different requirements. The [isometry near $t=1$](../kernel/roots/README.md) uses a separate normalization on a different disk.
