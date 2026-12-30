# Bounds in the two structural classes at 11

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Use $L_m(t)$ of the [unit-deformation calculation](eleven.md). Put $p=11$ and fix **any** $t\in1+p\mathbb Z_p$ for Sections 1–3. An integer zero here means an ordinary positive index $m$ with $L_m(t)=0$. Counts of possible indices are upper bounds.

**Theorem.** For $h=\nu_{11}(m)\ge1$, every progression passing the nonzero digit-section test of [Part XII](../twelfth/plus.md) has at most **five** integer zeros. This includes $h=1,\ldots,6$. Previously the bounds were 12 or 17 for $t=1$ and $h\ge7$. The test succeeds everywhere at $h=1,2$ and can fail at larger heights.

In particular at $t=1$, for the original iterated bracket and **without a size cutoff**,

| Condition on $m$ | Maximum possible zeros proved here or in the cited calculation |
|---|---:|
| $11\nmid m(m+1)$ | 1 |
| $\nu_{11}(m+1)=1$ | 1 |
| $\nu_{11}(m+1)=2$ | 0 |
| $\nu_{11}(m)=1$ | 8 |
| $\nu_{11}(m)=2$ | 137 |

Thus at most **147** integer zeros can occur with $\nu_{11}(m(m+1))\le2$. The respective bounds for every $t\equiv1\bmod11$ are $1,3,0,10,137$, totaling 151. An original zero in the second row requires $m\equiv2023\bmod14641$. The [first row](eleven.md) concerns a different analytic branch.

## 1. The side $11\mid m+1$

For $h=\nu_p(m+1)\ge1$, set $d=p^h$, $P=pd$. The [previous bound of 33 per twenty layers](../twelfth/minus.md) holds unchanged throughout $t\equiv1\bmod p$. Here are the details needed for transfer.

All kernel and seed coefficients at fixed $t$ are integral and reduce to their original values. For $h\not\equiv16\bmod20$, apply Section 2 of the cited proof with the same $A_l,D_l,R,F$ and deformed jump and terminal weights. The cancelled path factors are unchanged. The equations reduced in the scaled variables $pJ=pq=Z_0$ therefore give identical coefficients of $\bar F$ through degree two. Only the nonzero leading coefficient at its prescribed power of $p$ is needed. For $h\equiv16\bmod20$, use the product in Section 3 there **at this same fixed $t$**. The discrepancy, divisibility and convergence estimates carry over since the input series are integral in $m$ at each fixed $t$. The lower seed $d_b$ is the reduced terminal path sum at distance less than $P$, and is unchanged. The upper slope $(4H_1+2\delta_3/(3\delta_2))d_b$ is unchanged as well. The upper constant need not be preserved. This proves the stated transfer, in particular the complete exclusion at $h=2$.

At $h=1$ write $m=11b-1+121q$, $t=1+11Z$. Only $b=2,8$ need more work. Let $F_b$ be the path ratio $S_m(t)/((m+1)z_{121q})$ interpolated as in that proof. Its coefficients of total degree $i$ in $(q,Z)$ belong to $11^i\mathbb Z_{11}$ by the same path contraction as in [the ordinary classes](eleven.md). Thus the reductions
$$
 F_2/11\equiv1+7Z,\qquad F_8/11\equiv1+2q+7Z \pmod{11}
$$
follow from three values per affine polynomial. For the first one a root requires $Z=3+11Y$. In this case
$$
 F_2(q,3+11Y)/121\equiv9+9q^2+7Y\pmod{11}.
$$
Indeed the $Y$-coefficient follows from the first reduction, and the quadratic follows by evaluation at $q=0,1,2$ for $t=34$. At $t=1$ the first branch disappears entirely. For the other,
$$
 F_8(q,0)\equiv1100+1232q+605q^2\pmod{1331}.
$$
The divided series $F_8/11$ has a unique integral root by its unit slope. The displayed congruence gives $q\equiv16\bmod121$, hence $m\equiv87+121\cdot16\bmod14641$ as claimed. We have not established that this root is a nonnegative integer.

## 2. The side $11\mid m$ when $5\nmid h$

For the rest of the local argument let $h=\nu_p(m)\ge1$, $d=p^{2h}$, $P=pd$, and write
$$
 m=b p^h+cd+eP+kPq,\qquad
 1\le b<p^h,\quad p\nmid b,\quad 0\le c<p,\quad 0\le e<k .
$$
Here the first nonzero discrepancy has index $k=1$ for $5\nmid h$, $k=2$ for $5\mid h$, by the [all-layer calculation](../eleventh/all11.md). It only uses the reductions of the inputs. Over $\mathbb F_p$ use $K=W^3/x^2$, $D=x\partial_x$ and
$$
 H=K-2KD(D+1)H,\qquad
 C+2(W^3 C')'=(W\partial_x)^3W,\qquad
 H_j=[x^{jd}]H,\qquad C_i=[x^{b p^h+i d}]C .
$$
The digit section in the theorem is $\sum_{i\ge0} C_i T^i$. All $C_i$ and $H_j$ are independent of the lift of $t$.

Suppose $k=1$. Put $r=b p^h+cd$. Use the ratio interpolation for $m=r+Pq$ with the full path convention of [Section 2 of the minus calculation](../twelfth/minus.md). A jump of size $i$ carries $[x^i]K_t$. An intermediate vertex at distance $j$ from the origin carries $f(m-j)/j$. For a block from $(J-l)P$ to $JP$, use intermediate factors only where no interior multiple of $P$ is visited. At the endpoint replace the factor by $f(m-JP)/d$. The tail from $(q-l)P$ can have any length below $r+lP$ without a further visit to a multiple of $P$, with final seed from $\beta_t$. After cancellation every block lies in $\mathbb Z_p[[pJ,pq]]$ and every tail in $\mathbb Z_p[[pq]]$, since at an interior offset $v$ the valuation of $v$ is at most $2h$ and $f(r)$ is divisible by $d$.

Reduce modulo $p$ while setting the two formal variables $pJ=pq=Z$. Write $w=2b^2\bmod p$. At an offset $v$ from the preceding boundary the forward index is $i\equiv-v\bmod p$. For $d\nmid v$ the factor reduces to the base value $-2i(i+1)$. Indeed for $\nu_p(v)<h$ one can cancel the full $p$-part of $v$ and use $m\equiv0\bmod p^h$. For $h\le\nu_p(v)<2h$ the numerator is divisible by $d$ and the factor reduces to zero. At $v=jd$ with $p\nmid j$ the base value is zero, whereas the cancelled factor is $w/(j+Z)$. The base value at a forbidden multiple of $P$ is already zero. The endpoint factor reduces to $w$.

Expand the path product by selecting corrections at a subset of the special offsets. Between two selected corrections the base-path sum at length $jd$ is $H_j$ by its defining equation. At the terminal part it is $C_i$. To verify the latter, the base-path seed series $C^*$ satisfies $C^*=\beta-2KD(D+1)C^*$ and $(D+1)C^*=C$. The required degrees are divisible by $p$, so the coefficients agree. Consequently the reduced block and tail coefficients are
$$
 V_0=1,\quad V_j=
 \begin{cases}
 \dfrac{w}{j+Z}\sum_{u<j}H_{j-u}V_u & p\nmid j,\\
 0 & p\mid j,\ j>0,
 \end{cases}
$$
$$
 A_l=w\sum_{u<lp}H_{lp-u}V_u,\qquad
 D_l=\sum_{u=0}^{c+lp}C_{c+lp-u}V_u .
$$
Here $A_1(0)=w(H_p-H_1)\ne0$ by the computation below. The ratio contraction applies. Reducing its shifted variables identifies all shifts, giving
$$
 R=\sum_{l\ge1}(Z/R)^{l-1}A_l,\qquad
 \bar F=\sum_{l\ge0}(Z/R)^lD_l .
 \tag{1}
$$
Precisely, $\bar F$ is the reduction in the formal variable $Z=pq$ of the integral series for the ratio $S_m(t)/((m+1)z_{qP})$. The denominator is nonzero for every $q\ge0$. The first nonzero coefficient at $Z^j$ means the coefficient of $q^j$ has valuation $j$, and every later coefficient has larger valuation. Division by linear factors bounds the number of integral roots by $j$.

To evaluate (1) through degree five use $H_1,\ldots,H_{66}$ and $C_0,\ldots,C_{65}$. The [finite-state proof](../twelfth/plus.md) gives 2846 nonzero projective states for the $C_i$, together with an absorbing zero. At $h=1$ the ten starting states without initial zero digits also lie in this list, checked directly. Each of the four phases $h\bmod5$ uses the corresponding $H_j$ from the [Cartier period](../eleventh/all11.md). The counts below run over every nonzero state, every $w$ and every $c$ independently, a superset of the actual combinations.

| $h\bmod5$ | $j=0$ | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
|1|142329|12916|1162|116|7|0|
|2|142213|12985|1224|96|11|1|
|3|142354|12894|1154|115|13|0|
|4|142372|12884|1166|98|10|0|

Each row sums to $2846\cdot5\cdot11$. This proves the bound of five for these phases. Substituting the actual digits for $h=1,2$ gives counts $(101,8,1)$ and $(1085,114,10,1)$ at degrees starting from zero. Neither height has a vanishing digit section. The corresponding sums of degrees are 10 and 137. At $h=1$ the sole quadratic case is $r=22$. Its constant divided by 11 reduces to $7-3Z$ for $t=1+11Z$, by direct evaluation at $Z=0,1$. Its coefficient of $q$ is divisible by 121. Therefore this progression is entirely excluded at $t=1$. The remaining eight possible original zeros, each at most one in $m=r+1331q$, require the following digits.

| $r$ |11|132|594|715|891|1045|1133|1298|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $q\bmod11$ |9|10|1|2|10|1|3|2|

## 3. The side $11\mid m$ when $5\mid h$

Now $h\ge5$, $k=2$, $a=2P$ and $r=b p^h+cd+eP$. We use the [exponential construction, Sections 2–4](../twelfth/plus.md) with one modification to the degree estimate. In that construction form the Artin–Hasse product $C_*$ at the **fixed** pair $(r,t)$ and include all indices prime to divisibility by $P$ (that is, $P\nmid i$), together with $i=P$. Write
$$
 h_i=[x^i]D\log C_*,\quad
 a_j=[x^{b p^h+cd+jP}]\beta_t G(r,t)C_*,\quad
 A(y)=\sum_{j\ge0}a_j y^j .
$$
The first six $a_j$ include a unit whenever the digit section is nonzero. Indeed the [six-coefficient certificate](../twelfth/plus.txt) depends only on the $C_i,H_j,w,c$. The additional product factor at index $P$ acts by lower triangular multiplication with diagonal one on this list, so its precise lift has no effect. At $q=0$ the remaining exponential apart from the selected degree $a$ is $D_*(x^P)$ where
$$
 D_*(y)=\exp\Big(\sum_{j\ge3}\gamma_j y^j\Big),\quad
 \gamma_j=\frac{N_{jP}(r,t)-h_{jP}}{jP},\quad
 \nu_p\gamma_j\ge-1-\nu_p(j),\quad
 \delta=p\gamma_3\bmod p=w(H_{3p}-H_3)/3\ne0.
$$

For the interpolated series, the term containing $q_{\underline l}$ has valuation strictly larger than $(4l-11)/15$, using $\theta=11/15$ and $r<a$ in the cited proof. Thus all terms $l\ge14$ vanish modulo $p^4$. For $l\le13$ the required degree is less than $28P$. Since $\nu_p(i)\le2h+2$ through that degree and $N_i(m,t)-N_i(r,t)$ is divisible coefficientwise by $p^{3h+1}$, the change of each residual logarithm coefficient is divisible by $p^{h-1}$. The changes of $G,\sigma$ are divisible by $p^{2h+1},p^{h+1}$. Freezing at $q=0$ in these factors is therefore valid modulo $p^4$ even at $h=5$. Indeed the exponential of the logarithm change is 1 modulo $p^4$, and with the prefactor $p^l$ all lower coefficients of the frozen product are integral by the same estimate. Thus the coefficient of $q_{\underline l}$ in the frozen sum is
$$
 B_l=p^l\sigma(0)^{-l}[y^{e+2l}]A(y)D_*(y),\qquad
 \sigma(0)\equiv w(H_{2p}-H_2)/2\ne0\bmod p .
$$

Take $\pi^3=p$, with valuation normalized to one on $\pi$. Put $M=\min_j(3\nu_p(a_j)+j)\le5$ and $u=M\bmod3$ in $\{0,1,2\}$. Then
$$
 \pi^{-M}A(\pi y)\equiv y^u(\alpha+\eta y^3)\bmod\pi
$$
with $\alpha,\eta$ not both zero. Through degree 27 the series $D_*(\pi y)$ is integral and reduces to $\sum_{j=0}^9 \delta^j y^{3j}/j!$. Indeed $i-3-3\nu_p(i)>0$ for $4\le i\le27$, and fewer than 11 factors occur in every product. Hence
$$
 \nu_p(B_l)\ge(l+M-e)/3\qquad(0\le l\le13).
$$
For $n=u+3j$ the scaled product coefficient is $\delta^j(\alpha+j\eta/\delta)/j!$ modulo $\pi$, including $j=0$. Choose the two $j$ in $\{0,1,2,3\}$ with $n\equiv e\bmod2$. At least one coefficient is nonzero. At that $l=(n-e)/2\le5$ equality holds, so the valuation is at most three. All indices $6\le l\le13$ have strictly higher valuation. On converting the monic falling factorials to powers, the largest index of minimal valuation is still at most five. The omitted terms vanish modulo $p^4$, so this proves the five-root bound.

## 4. A sharper count for the surviving digit sections

Let $R_+=10.82115296979635$ (the displayed decimal is exact), $\eta=\log_{11}R_+$. Consider $h\ge1$ with $11^h\Vert m$ and nonzero digit section. Among the original integer zeros $m\le X$ in this subfamily the count is
$$
 \boxed{\displaystyle
 O\!\left(X^{\eta/(2+\eta)}(\log(2X))^{2/(2+\eta)}\right),\qquad
 \eta/(2+\eta)\simeq 0.331810713 .}
$$

To bound the number of digit words, let $M_*$ have rows and columns indexed by the nonzero projective states. Its entries count digit transitions, omitting transitions to zero. For $u=M_*^{32}\mathbf1$ the exact calculation checks $u>0$ and
$$
 10.82115296979634\,u<M_*u<R_+u
$$
entrywise. By iteration the number of surviving continuations of length $l$ from any fixed state is $O(R_+^l)$. This gives $O(U^\eta)$ surviving choices for $b$ at $U=11^h$. By the preceding sections each gives at most 22 progressions with at most five zeros apiece.

Suppose also that $m$ lies in one residue class modulo $Q$, $11\nmid Q$. The number of zeros at height $h$ is bounded by
$$
 O\left(\min\{U^\eta,(1+X/(UQ))^\eta\}\right).
$$
Indeed the integers $m/U$ now lie on an arithmetic progression of step $Q$ and length at most $1+X/(UQ)$. If this length bound is below $U$, read the least $l$ digits with $11^l\ge1+X/(UQ)$ and $l$ minimal. The residues modulo $11^l$ are distinct since the step is a unit. A surviving full word must survive this prefix, so at most $O(R_+^l)$ are possible. Otherwise use the first bound. Summing over $h$ on either side of $U=\sqrt{X/Q}$ gives $O((X/Q)^{\eta/2}+\log(2X))$ for $1\le Q\le X$.

At $13,17,19$ take the shallow layers $h_p\le\lfloor(\log_p Y)/3\rfloor$ including the ordinary classes. Their union has $O(Y\log(2Y))$ original zeros by [the four-prime proof](../fourteenth/nineteen.md). The remaining indices lie in at most eight progressions with modulus $Q=\prod_{p=13,17,19}p^{1+\lfloor(\log_pY)/3\rfloor}\ge Y$. Applying the preceding estimate and choosing $Y=X^{\eta/(2+\eta)}(\log(2X))^{-2/(2+\eta)}$ proves the claim. For the full set of indices the vanishing sections remain outside this refinement.

## 5. Stability of the global estimates for rational deformations

Write $Z_t(X)=\#\{1\le m\le X:L_m(t)=0\}$. The previous global estimates transfer in the following ranges.

* For any rational $t\equiv1\bmod11$ which is a unit at 5 or at 7,
  $Z_t(X)=O_t(X^{3/4}(\log(2X))^{1/4})$.
* For any rational $t$ congruent to 1 at each of $11,13,17,19$,
  $Z_t(X)=O_t(X^{3/7}(\log(2X))^{4/7})$.
  The estimate in Section 4 also holds for its indicated subfamily, with a constant depending on $t$.

Here congruence requires an integral value at that prime. For each prime used for the layer decomposition the fixed congruence preserves all reduced discrepancies. The [single-prime interpolation](../eleventh/layers.md) and [four-prime version](../fourteenth/nineteen.md) use only integral polynomial dependence on $m$ and the indicated discrepancies. To guarantee a nonzero sample on every progression at 11, choose a unit prime 5 or 7 from the first hypothesis. At 5 the row $r=1$ has both seed and discrepancy nonzero at all four units. At 7 use $r=2$ except at $t\equiv6$ where $r=1$ works. These congruences make every index in the chosen residue nonzero by the ordinary unit test. The step at 11 is prime to both 5 and 7. For the second hypothesis take a sample at $m\equiv1\bmod19$ in the progressions for 11, 13, 17, and $m\equiv1\bmod17$ in those for 19. The step is coprime to the sampling prime by the cited calculations. The first discrepancies at row 1 for 17 and 19 are 6 and 5.

For fixed rational $t$ the numerator of each nonzero $L_m(t)$ has logarithm $O_t(m\log(2m))$. Indeed the path weights acquire powers of $t$ totaling at most $m-1$, preserving the [original size estimate](../eleventh/layers.md), and the integral triangular operator shows that multiplication by the denominator of $t$ to power $m-1$ clears all denominators. Thus the sample valuation and root bounds in the cited arguments are unchanged up to a constant. Summing shallow layers and using the Chinese remainder theorem proves both estimates. Neither estimate precludes isolated integer zeros.

## 6. Reproduction

Run [structural.py](structural.py) using Python 3.10 or later and NumPy, with assertions enabled. Compare [structural.txt](structural.txt).

~~~sh
python3 -B structural.py | diff -u structural.txt -
~~~

The program imports the earlier [digit matrices](../twelfth/plus.py) and [series generator](eleven16.py). It evaluates (1) by iterating $X=Z/(\sum_l A_l X^{l-1})$ to precision $Z^6$, then contracting the tail coefficients with the digit sections. The finite-field arrays use signed 32-bit arithmetic. After modular reduction the longest new dot products have 66 entries of size at most ten, and the block recurrence multiplies such a sum by $w\le10$. The growth ratio test uses Python integers and fractions. As an independent check of every nonunit progression at $h=1$ on the $11\mid m$ side, the code solves the original reversal up to the indicated indices using $p^{\lfloor j/P\rfloor}z_j$. When $P\mid j$, one power of $p$ together with the factor $f(m-j)$ cancels the denominator at the tested $j\le2P+21$. All other divisions have unit denominator after cancellation. For $11\mid m+1$ the check uses the general factorial scaling. The finite arithmetic supplies the stated coefficients. The infinite bounds use the interpolation and period arguments above.
