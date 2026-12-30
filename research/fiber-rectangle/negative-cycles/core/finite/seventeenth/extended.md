# Finite curvature order suffices for ordinary interpolation, and a sixth prime in all layers

Original idea by Yuta Shibahara (corcondor). Research developed jointly by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

Write $L_m=L_m(1)$ for the integer of the original single repeated bracket, and $Z(X)=\#\{1\le m\le X:L_m=0\}$.

**Results.**

* For each prime $p\ge5$ and $1\le r\le p-2$, if the [rank-three curvature determinant](../thirteenth/curvature.md) at $(p,r)$ is not identically zero, then there are only finitely many integer zeros $m\equiv r\bmod p$. Across all such rows at that prime their number is $O(p^{20}(\log(2p))^2)$ with an absolute constant.
* We extend the [all-layer interpolation](../fourteenth/nineteen.md) from first discrepancy index $k<p$ to **every $k<p^2$**. This covers the entire finite side of the ordinary curvature dichotomy.
* Adding 29 to the [five certified primes](cartier.md) gives
$$
 \boxed{Z(X)=O\big(X^{1/3}(\log(2X))^{2/3}\big).}
$$
Along any sequence of distinct positive integer zeros the minimum of $\nu_p(m(m+1))$ over $p\in\{11,13,17,19,23,29\}$ tends to infinity.

No assumption on large primes is used for these statements. The separate implication in Section 4 requires a hypothesis explicitly stated there. None of the bounds proves that the zero set is empty.

## 1. A unique largest exponential term

Use the [integral exponent representation](../eleventh/layers.md). With $f(m)=2m^2(m+1)$ and $\nu=\nu_p$, fix $m\bmod p$ and $s=\nu(f(m))$. Write $P=p^{s+1}$ and
$$
 \frac{L_m}{4^{m-1}(m-1)!(m+1)}
  =[x^m]\beta G(m)\exp\left(\sum_{i\ge1}N_i(m)x^i/i\right),
 \quad N_i(m)=f(m)[x^i]U(m).
$$
The coefficients of $G,U$ are integral polynomials in $m$ and $\beta$ is integral at $p$. Assume for some $1\le k<p^2$ that
$$
 \delta_k=[x^{kP}]U(m)-[x^{kP/p}]U(m)\ne0\bmod p.
$$
The hypothesis is constant on this layer and residue.

First fix $m$ in one residue class modulo $p^{s+5}$, with positive representative $m_0$ below the modulus. Write $N_{i/p}=0$ for $p\nmid i$. Let $i_0$ be the first index for which
$$
 (N_i(m_0)-N_{i/p}(m_0))/i\notin\mathbb Z_p .
$$
It exists by testing $kP$. All $N_i(m_0)$ are divisible by $p^s$, so $i_0=j_0P$ with $1\le j_0\le k$. Use
$$
 C=\prod_{1\le i<i_0}\mathcal A(x^i)^{(N_i(m_0)-N_{i/p}(m_0))/i},
 \quad \mathcal A(x)=\exp\left(\sum_{j\ge0}x^{p^j}/p^j\right),
 \quad h_i=[x^i]\,xC'/C .
$$
This is an integral Artin–Hasse product, by [the product formula](../eleventh/layers.md). Telescoping gives $h_i=N_i(m_0)$ for $i<i_0$, $h_{i_0}=N_{i_0/p}(m_0)$, and $\nu(h_i)\ge s$ everywhere.

For $i\ge i_0$ define
$$
 e_i(m)=(N_i(m)-h_i)/i,\qquad
 c=1/(p-1),\qquad
 \lambda_i=(c-\nu(e_i(m_0)))P/i .
$$
A zero coefficient has score $-\infty$. At $i_0$ the score is at least $(1+c)/j_0$. We show the maximum $\lambda$ is attained at a **unique** $a=j_*P$ with $j_*<p^3$. Its weight $w=-\nu(e_a(m_0))$ is 1, 2 or 3.

For $P\nmid i$ or an integral coefficient the score is at most $c/j_0$. For $i=jP$ it is at most $(1+\nu(j)+c)/j$. Therefore $j\ge p^3$ gives at most $(4+c)/p^3$: group the indices by the intervals $p^b\le j<p^{b+1}$ and use monotone decrease for $b\ge3$. This is strictly below $(1+c)/(p^2-1)$. All contenders now have $j<p^3$, positive weight $w\le1+\nu(j)$ and score $(w+c)/j$.

Equal scores for two different weights would require the following ratios of their indices:
$$
 j_1:j_2=p:(2p-1),\quad
 j_1:j_3=p:(3p-2),\quad
 j_2:j_3=(2p-1):(3p-2).
$$
Each pair is coprime. Weight 2 requires $p\mid j_2$ and weight 3 requires $p^2\mid j_3$. In the first case $j_1$ must be divisible by $p^2$, so the common score is at most $(1+c)/p^2$ and cannot win. In the second case $p^3\mid j_1$ and in the third $j_2\ge(2p-1)p^2$, both impossible. Equal weights give equal indices. This proves uniqueness.

For interpolation we need the gap after scaling by $j_*$. The loss at $j\ne j_*$ among contenders, multiplied by $j_*$, is at least $c/j\ge c/(p^3-1)$ by the nonzero integral cross product. Thus the required bound is
$$
 j_* \lambda_i\le \Theta:=w+c-c/(p^3-1),\qquad i\ne a .
 \tag{1}
$$
The integral-coefficient and tail bounds above satisfy (1) as well, since $1/j_0>c/(p^3-1)$ and $(1+c)/(p^2-1)-(4+c)/p^3>c/(p^3-1)$ for $p\ge5$.

## 2. Analytic interpolation and effective counts

Split the class of $m_0$ into the $j_*$ progressions
$$
 m=m_0+p^{s+5}(b+j_*T)=r'+a q,\quad 0\le b<j_*,
 \quad 0<r'<a,\quad q=q_0+p^4 T .
$$
Here $r'$ is the least nonnegative residue at $T=0$. It is nonzero since $P\nmid m$, and $q_0\ge0$. Use the weighted valuation $v_*(F)=\inf_j(\nu([T^j]F)-j/2)$. For **all** $i$ now put $e_i=(N_i(m)-h_i)/i$. We have
$$
 v_*(N_i(m))\ge s,\quad
 v_*(N_i(m)-N_i(m_0))\ge s+5-1/2
$$
by polynomial integrality. Consequently $v_*(e_i)\ge3/2$ for $i<i_0$, since $\nu(i)\le s+3$ there. At $i=jP,\ j<p^3$, the same $3/2$ bound for the change preserves all negative valuations used in (1), and all integral terms stay integral in $v_*$. The tail bound for $j\ge p^3$ used only $v_*(N_i-h_i)\ge s$, and applies unchanged. In particular $\sigma(T)=p^w e_a$ has unit constant term and $v_*(\sigma)=v_*(\sigma^{-1})=0$.

Remove the winning exponential term and write
$$
 R=\beta G(m) C\exp\left(\sum_{i\ne a}e_i x^i\right).
$$
For $i<i_0$ the exponential is integral in $v_*$ since $\nu(l!)\le cl$. For every other retained term (1) gives $v_*(e_i^l/l!)\ge-\Theta il/a$. Hence $v_*([x^n]R)\ge-\Theta n/a$.

Consider
$$
 F(T)=\sum_{l\ge0} p^{wl} q_{\underline l}\,\sigma^{-l}
 [x^{r'+al}]R,\qquad q_{\underline l}=\prod_{j=0}^{l-1}(q-j).
$$
Each factor $q-j$ has weighted valuation at least $\min(\nu(q_0-j),3)$, so
$$
 v_*(q_{\underline l})\ge\sum_{i=1}^3\lfloor l/p^i\rfloor
 \ge c(1-p^{-3})l-3 .
$$
Using three levels here is crucial for a bound uniform in the competing indices. The $l$th summand has weighted valuation at least
$$
 \left(\frac{c}{p^3-1}-\frac{c}{p^3}\right)l-3-\Theta\,r'/a .
$$
The slope is strictly positive. This proves convergence with $\nu([T^i]F)\ge i/2-7$. At nonnegative integers the sum stops at $l=q$, and restoring the removed exponential gives
$$
 F(T)=p^{wq} q!\,\sigma^{-q}\frac{L_m}{4^{m-1}(m-1)!(m+1)}.
 \tag{2}
$$
A single integral sample $T_*$ with $F(T_*)\ne0$ bounds the number of distinct $\mathbb Z_p$ roots by $2(7+\nu(F(T_*)))$. Indeed division by each monic $T-u$ for a root $u$ in $\mathbb Z_p$ increases the weighted lower bound by $1/2$, by the coefficient formula for the quotient in the [previous interpolation argument](../fourteenth/nineteen.md).

**Ordinary rows, with the prime variable.** At $s=0$ the [rank-three criterion](../thirteenth/curvature.md) gives $k\le\lfloor(5(p+2)(p+3)-6)/12\rfloor<p^2$ whenever the determinant is not identically zero. There are at most $p^5$ choices of $m_0$ and fewer than $p^3$ of $b$ each. Every progression has first term at most its step $B=p^5 j_*<p^8$. We need a nonzero sample small enough uniformly in $B$. Use the global estimate in Section 3, which will be proved **independently** of this variable-prime paragraph. Among the first $\lceil C B^{1/2}\log(2B)\rceil$ terms of such a progression at least one must be nonzero for a sufficiently large absolute constant $C$. Otherwise, with $n$ this count, $n\le Z(nB)=O((nB)^{1/3}(\log(2nB))^{2/3})$, a contradiction for large $C$. Thus $m_*=O(B^{3/2}\log(2B))$. The [integer growth bound](../eleventh/layers.md) gives $\nu(L_{m_*})=O(m_*\log(2m_*))$ with an absolute constant. Since $w\le3$ and $q\le m_*$, (2) gives $\nu(F(T_*))=O(B^{3/2}(\log(2B))^2)$. Summing over fewer than $p^8$ progressions proves the first stated bound.

## 3. Characteristic 29 and the unconditional bound

We now establish the global estimate used above without any assumption on variable primes. Take $p=29$. In the ordinary layer the [direct computation](../thirteenth/curvature.txt) has no exceptional residue, so $k=1$. For the two structural residues use the [section criterion and affine-space test](cartier.md). The [zero](section29t0.txt) and [minus-one](section29t1.txt) certificates each have degrees $h=139,d=162$. The resulting check runs to $B_{29}(139,162)=283216$ in the section, or 8213264 in $H$. In each case $P(0,0)=0$ and $P_Y(0,0)\ne0$.

| $\tau$ | Recurrence degree | Width | Stride | Rank | First two differences in coordinate 1 | Phase counts at final three widths |
|---:|---:|---:|---:|---:|---|---|
|0|98|36|3080|33|3, 24|110, 2, 0|
|$-1$|114|35|3224|33|2, 1|3224, 116, 0|

The full recurrence is checked on the Cartier numerator, and the projected affine spaces are checked by finite-field elimination. Thus on every positive layer some discrepancy with $1\le k\le36$ is nonzero, sufficient for Section 1. The [verifier](extended.cpp) reuses the tested routines from 23. To keep each packed convolution within the 32-bit slot bound it computes $F\cdot F^2$ in the series generator by splitting the first factor at its midpoint. All other products satisfy the same bounds directly. See [output](extended.txt).

With $p=29$ fixed, on each progression in Section 2 we may choose an auxiliary prime in $\{17,19,23\}$ not dividing $j_*$. Indeed the winning score is at least $(1+c)/36$ and $w\le3$, so $j_*\le36(3+c)/(1+c)<108$. All three primes have nonzero first discrepancy at residue 1 by [the ordinary table](../thirteenth/curvature.txt). Taking $0\le T_*<23$ to make $m_*$ congruent to 1 at the chosen prime yields a nonzero sample by the prime-step formula. We have $m_*=O(p^s)$ with $p$ fixed, so each progression contains $O((s+1)p^s)$ zeros by (2) and the integer growth bound.

At $p^h\Vert m$ the number of progressions is $O(p^h)$ since $s=2h$ and $p^h\mid m_0$. At $p^h\Vert m+1$ it is $O(1)$ since $s=h$ and $m_0\equiv-1\bmod p^h$. As a result, the number of zeros over the entire positive axis with $\nu_p(m(m+1))\le H$ is $O((H+1)p^{3H})$ at 29 also. This proves the six-prime growth condition.

For $U\ge2$ take $H_p=\lfloor(\log_p U)/3\rfloor$ at all six primes. Outside these layers CRT leaves at most 64 progressions of common modulus at least $U^2$. Thus
$$
 Z(X)=O(U\log(2U)+X/U^2+1).
$$
Taking $U=(X/\log(2X))^{1/3}$ proves the unconditional theorem. Among the possibilities with $b$ primes on the $m+1$ side one may instead take $H_p=\lfloor\log_p U\rfloor$ there, giving the exponent $3/(9+2b)$ with complementary logarithmic exponent. The logarithmic estimates on the $m+1$ sides at 11 and 13 remain stronger.

On the [surviving digit sections at 11](../sixteenth/structural.md), CRT for the five other primes now gives $Q\ge U^{5/3}$. With $\eta=\log_{11}(10.82115296979635)$ the bound for this subfamily becomes
$$
 O\!\left(X^{3\eta/(6+5\eta)}(\log(2X))^{6/(6+5\eta)}\right)
$$
by balancing $U\log(2U)$ with $(X/U^{5/3})^{\eta/2}$ in the cited proof. This last exponent is restricted to the indicated subfamily.

## 4. A conditional consequence for the number of zeros

Let $\mathcal P$ consist of the primes $p\ge5$ at which no ordinary residue $1\le r\le p-2$ has an identically zero curvature determinant. This is a finite test for each specified prime by [the curvature bound](../thirteenth/curvature.md). It allows first discrepancies to vanish and allows some $L_r\equiv0\bmod p$. It excludes 5 and 7.

For any $Y\ge5$ we have the unconditional alternative
$$
 \boxed{
 \prod_{\substack{p\le Y\\p\in\mathcal P}}p>X(X+1)
 \ \Longrightarrow\
 Z(X)=O\big(Y^{21}(\log(2Y))^2\big).
 }
$$
Indeed, each positive index at most $X$ is in an ordinary residue for at least one of those primes by the product bound on $m(m+1)$. Sum Section 2 over the eligible primes. In particular, **if** $\sum_{p\le Y,\ p\in\mathcal P}\log p\gg Y^\alpha$ for some $\alpha>0$ and all sufficiently large $Y$, then
$$
 Z(X)=O_\alpha\!\left((\log(2X))^{21/\alpha}
                  (\log\log(3X))^2\right),
$$
where the constant also depends on the assumed lower bound. No such distribution theorem for $\mathcal P$ is established here. This conditional route only asks for a supply of primes where no curvature determinant is identically zero. It does not require the first two discrepancies to be jointly nonzero.

## 5. Reproduction

In the same checkout as [cartier.cpp](cartier.cpp), run with C++17, GMP and assertions enabled.

~~~sh
c++ -O3 -march=native -std=c++17 extended.cpp -lgmpxx -lgmp -o /tmp/extended17
/tmp/extended17 > /tmp/extended17.out
diff -u extended.txt /tmp/extended17.out
~~~

The file format, algebraic degree proof, recurrence verification and affine-space reduction are as in [the fifth-prime proof](cartier.md). The arithmetic checks use no empirical convergence or numerical fitting assumption.
