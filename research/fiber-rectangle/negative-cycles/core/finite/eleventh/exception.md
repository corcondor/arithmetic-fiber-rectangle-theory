# At most one integer zero off the two structural residues modulo 11

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. Unrefereed.

Write $\nu=\nu_{11}$, $\nu(0)=+\infty$. Use the notation and factorization of [the power-saving theorem](layers.md) for the original single bracket.

**Theorem.** There is a unique $\alpha\in\mathbb Z_{11}$ for the interpolation below, with
$$
 \alpha\equiv73\,080\,417\pmod{11^8}.
$$
For every $m\ge1$ with $11\nmid m(m+1)$,
$$
 \nu(L_m)=
 \begin{cases}
 0 & m\not\equiv6\pmod{11},\\
 A(m,q) & m=6+22q,\\
 A(m,q)+\nu(q-\alpha) & m=17+22q,
 \end{cases}
 \qquad
 A(m,q)=\nu((m-1)!)-q-\nu(q!).
$$

Thus these nine residue classes together contain at most one integer zero. Any such zero would satisfy
$$
 m\equiv 1\,607\,769\,191 \pmod{4\,715\,895\,382}.
$$
Whether $\alpha$ is an ordinary nonnegative integer remains open. On the separate class $11\mid m+1$ the argument in Section 4 of [the power-saving theorem](layers.md) gives at most $O(\sqrt{X\log(2X)})$ zeros through $X$ by choosing $11^H$ comparable to $\sqrt{X/\log(2X)}$ for that class alone.

## 1. A single analytic function for each progression of step 22

For $m\bmod11$ in $1,2,3,4,5,7,8,9$, both the seed and multiplier are units in [the earlier test](../eighth/lift.md), as [rechecked here](exception.txt). The remaining class has $k=2$, $s=0$. Put $m=r+22q$, $r\in\{6,17\}$. In the construction of [the interpolation lemma](layers.md) use $a=22$, $m_0=r$ and take $q$ itself as the variable, without separating it into residue classes. Thus
$$
 \sigma=\frac{N_{22}(m)-N_2(r)}2,\qquad
 F_r(q)=\sum_{l\ge0}11^l q_{\underline l}\sigma^{-l}[x^{r+22l}]R(x,q).
$$
We prove
$$
 \nu([q^j]F_r)\ge j/10-r/30,\qquad
 F_r(q)=11^q q!\,\sigma(q)^{-q}\frac{S_m}{m+1}
 \quad(q\in\mathbb Z_{\ge0}).
 \tag{1}
$$

Use $v_*(B)=\inf_j(\nu([q^j]B)-j/10)$. Since $v_*(m-r)=9/10$, the series $\sigma$ and $\sigma^{-1}$ have weighted valuation zero, using $\delta_2=6$ and $f(r)\ne0\bmod 11$. The residual logarithm in the lemma has $v_*(e_d)\ge9/10$ for $d<22$, $d\ne11$, and $v_*(e_{11})\ge-1/10$. Even after factorial denominators the contribution of $e_{11}^j/j!$ has lower bound $-j/5$, or $-2/5$ per 22 units of degree. For $d>22$ the lemma gives the bound $-\theta$ per 22 units with $\theta=11/15$. Thus
$$
 v_*([x^n]R)\ge-n/30 .
$$
Now $v_*(q_{\underline l})\ge-l/10$, so term $l$ of $F_r$ has lower bound $l/6-r/30$. This proves convergence and the coefficient bound in (1). Evaluation at integer $q\ge0$ again terminates and gives the second identity.

## 2. Reduction to an affine polynomial

In the unweighted coefficient valuation the same bound $-n/30$ holds for $[x^n]R$, and the falling factorials are integral. Thus $l\ge3$ contributes zero modulo 11 since $l-(r+22l)/30>0$.

For $l\le2$ the required degree is at most 61. In this range only $e_{33},e_{44},e_{55}$ can have denominators divisible by 11, each costing at most one digit. Their products in pairs cannot occur. Indeed $e_{11}$ is integral and affine modulo 11 by expanding $(N_{11}(r+22q)-N_{11}(r))/11$. All other $d<22$ contribute only their constant exponential term modulo 11 since $e_d$ is divisible by 11. For $d\ge11$ the exponential multiplicities are at most five here, with unit factorials.

Consequently $l=2$ vanishes modulo 11. At $l=1$ a surviving term must use $e_{33}$ and can occur only for $r=17$. The remaining degree is six. Since $11e_{33}$, $\sigma$ and the coefficients of $\beta G C$ are constant modulo 11 as functions of $q$, the total is a constant times $q$ modulo 11. At $l=0$ at most one $e_{11}$ can occur. Thus both $F_r$ are coefficientwise affine modulo 11. Evaluation at $q=0,1$ gives
$$
 F_6(q)\equiv8,\qquad F_{17}(q)\equiv7+5q\pmod{11}.
$$
The second function has a single root modulo 11, namely 3. Its divided difference at distinct arguments is always a unit by the affine reduction. The root therefore lifts uniquely one digit at a time to $\alpha\in\mathbb Z_{11}$ and $\nu(F_{17}(q))=\nu(q-\alpha)$. Equation (1) now proves the theorem.

## 3. Eight certified digits

For the forward difference $\Delta F(q)=F(q+1)-F(q)$, (1) gives
$$
 \nu(\Delta^i F_{17}(0))\ge i/10-17/30+\nu(i!).
$$
Indeed the $i$th difference of the monomial $q^j$ at zero vanishes for $j<i$ and is divisible by $i!$ for $j\ge i$, by counting surjections onto $i$ labeled points. The bound exceeds seven from $i=44$ onward. Newton's finite difference identity therefore gives $F_{17}(q)$ modulo $11^8$ on every nonnegative integer using just $q=0,\ldots,43$ as samples, since $\binom qi$ is integral. This suffices for lifting the root.

Run `python3 -B exception.py` in this directory. The [script](exception.py) forms $w_d=d!z_d$ using
$$
 w_0=1,\qquad w_d=f(m-d)\sum_{i<d}\frac{(d-1)!}{i!}k_{d-i}w_i.
$$
For $F_r(q)$ it computes $(m-1)![x^m]\beta z$ modulo $11^{8+A(m,q)}$, removes $11^{A(m,q)}$, and multiplies by the remaining units in (1). The initial series are computed with guard digits for every divisor $i+1$ of the seed coefficients. [Exact output](exception.txt) records the eight lifts.
