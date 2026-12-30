# At most 1688 integer zeros in every 546 layers of the 13-adic valuation of m+1

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. Unrefereed.

For the original single word $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ use the [interval normalization](../fourth/intervals.md) of $L_m$. Set $p=13$ and $h=\nu_p(m+1)$. This note concerns the entire side $h\ge1$.

**Theorem.** There are upper bounds $n_h$ for the number of positive integer zeros of $L_m$ at a given $h$, with no restriction on the size of $m$, satisfying
$$
 n_{h+546}=n_h,\qquad \sum_{h=1}^{546} n_h=1688,
 \qquad \max n_h=134,\qquad \#\{1\le h\le546:n_h=0\}=182.
$$
The [table](minus13.txt) lists all 546 bounds in order. In particular
$$
 \#\{1\le m\le X:p\mid m+1,\ L_m=0\}
 \le 1688\left\lceil\frac{\log_{13}(X+1)}{546}\right\rceil .
$$
This gives a logarithmic estimate on the union of this side and the [previously treated side at 11](../twelfth/minus.md), by adding the two estimates. It leaves open the possibility of an individual integer zero. Periodicity is asserted for upper bounds only.

The main issue is the singular case where even the second discrepancy can vanish. An auxiliary coordinate change absorbs the moving coefficient index. The first remaining power whose degree is prime to the step gives a finite test for every residue.

## 1. The seed and the two periodic tables

Write $D=x\partial_x$ and define
$$
 W=x+W^2W'-2xW(WW')',\quad W(0)=0,\qquad K=W^3/x^2,\qquad V=WW',\qquad
 \beta=(W^2V'-V^2/2)/x .
$$
For $d=p^h$, $P=pd$, use the two fixed equations
$$
 C=\beta-2KD^2C,\qquad H=K-2K(D-1)^2H,
 \qquad C_j=[x^{jd-1}]C,\quad H_j=[x^{jd}]H .
$$
Take $C_0=H_0=0$. The entries $1\le j\le91$ are used modulo $p$. Put $\delta_j=H_{jp}-H_j$ for $1\le j\le7$. The first $k$ with $\delta_k\ne0$ is $1,2,3$ in respectively $504,37,5$ of the layers per period. Every layer with $k>1$ has $h\ge7$.

Here is the full certificate for the seed. The [input](seed13.txt) gives polynomials in $(X,Y)$, one per line, as rows of increasing $X$-degree with characters of increasing $Y$-degree in base 13. It contains a polynomial $F$ of shape $46\times33$, followed by $Q,R_0,\ldots,R_{12},S_0,\ldots,S_{12}$ of shape $46\times32$. Set $X=x^p$ and use $R=\sum x^iR_i$, $S=\sum x^iS_i$. We verify $F(0,0)=0$, $F_Y(0,0)Q(0,0)\ne0$, $R(0,0)=S(0,0)=0$ and $[x]R(x,0)=Q(0,0)$. With $B=RR'$ the following are polynomial identities modulo $F(x^p,Y)$:
$$
 \begin{aligned}
 S_0&=X(1+Y)Q,\\
 Q^2(R-xQ)&=R(B-2xB'),\\
 x^2 Q^3 S+2R^3(D-1)^2 S&=x^2(R^2 B'-B^2/2).
 \end{aligned}
$$
Substituting the unique branch $Y(X)$ of zero constant term makes the derivatives of $X,Y$ vanish in characteristic 13. The second equation gives $R/Q=W$. The last then gives $S/Q=xC$ by the triangular equation for $xC$. Consequently $\sum_{j\ge0}[x^{pj-1}]C\ X^j=X(1+Y(X))$. For $H$ we use the [corresponding polynomial](../twelfth/p13t1.txt) and verify [the previous identities](../twelfth/joint.md) again.

By the diagonal identity and Cartier transition in that proof, the starting denominator for the new seed is $B_0=F(uz,z)/z$, the starting numerator $uz(B_0+z F_Y(uz,z))$. The prefactor $uz$ shifts the diagonal by one. For the previous $H$ use its original numerator. If $T$ denotes multiplication by $B_0^{12}$ followed by retaining only both exponents divisible by 13 and dividing them by 13, the [C++ verifier](seed13.cpp) checks on each full starting numerator the annihilating polynomial with ascending coefficients
$$
 (0,1,10,6,11,8,7,10,11,1).
$$
Its array represents $u^i z^{i+j-1}$ with $0\le i\le\deg_X F+1$, $0\le j\le\deg_Y F+1$. These bounds contain the starting numerator and are preserved by the transition as seen by adding the degrees in $B_0^{12}$ and dividing by 13. The forbidden entry $(0,0)$ stays zero. Products use the checked convolution bound of [the previous verifier](../twelfth/states.cpp). In long division at most $46\cdot33$ corrections of size at most $12^2$ affect any entry. The diagonal recurrence uses at most $92^2$ terms of the same bound. All fit signed 32-bit integers.

The [Python verifier](minus13.py) checks $T^{547}=T$ modulo the monic relation and compares rows 1 and 547 for the required 91 entries, establishing the stated period also at $h=1$. The [first nine rows](rows13.txt) for each series suffice. As a separate check it computes row 1 for the new seed by the direct differential recurrence.

## 2. Integral path sums

Write $m=bd-1+Pu$ where $1\le b<p$, $u\ge0$. Let $f(j)=2j^2(j+1)$ and
$$
 T_u=\frac{L_m}{4^{m-1}(m-1)!(m+1)}=[x^m]\beta z,
 \qquad z_0=1,\qquad jz_j=f(m-j)[x^j]Kz\quad(j\ge1).
$$
We use [the reversed path proof, Section 2](../twelfth/minus.md) with the prime changed to 13. We recall all needed formulas. Split each path at the **visited** multiples of $P$. A jump of length $i$ has weight $[x^i]K$. The sum $A_l(j,u)$ from $(j-l)P$ to $jP$ allows no intermediate visit to a multiple. At each intermediate distance $a$ measured from the origin the factor is $f(m-a)/a$, and the endpoint factor is $f(m-jP)/d$. The tail sum $D_l(u)$ from $(u-l)P$ allows no further visit and includes the empty tail. Use the same intermediate factor up to and including the last point $a<m$, followed by the factor $[x^{m-a}]\beta$. Paths jumping over unvisited multiples are retained. If $Z_j=z_{jP}$ then
$$
 pj Z_j=\sum_{l=1}^j A_l(j,u) Z_{j-l},\quad Z_0=1,\qquad T_u=\sum_{l=0}^u D_l(u)Z_{u-l}.
 \tag{1}
$$

The $A_l,D_l$ are integral power series in $pj,pu$ and $pu$, respectively. At internal offsets $v$ from the preceding boundary one can cancel $p^{\nu_p(v)}$ since $\nu_p(v)\le h$ and $d\mid f(bd-1)$. The endpoint also has this integrality. Reduce with $pj=pu=Z$ a formal indeterminate. At offsets not divisible by $d$ the factor reduces to $-2i^2$ at the forward index $i\equiv-1-v\bmod p$. At offsets $nd$ the corrections to this base factor are $2(b+Z)/(n+Z)$ for $p\nmid n$, and $2$ for $p\mid n$ to forbid a visit. Summing base paths between consecutive selected corrections gives $H_j$, and summing the last base path to the seed gives $C_j$, by the two equations above. Hence
$$
 \begin{aligned}
 V_0&=1,\qquad
 V_j=\left\{\begin{array}{ll}
  2(b+Z)/(j+Z)& p\nmid j,\\
  2&p\mid j
 \end{array}\right\}\sum_{i<j} H_{j-i} V_i,\\
 \bar A_l&=2b\sum_{i<lp}H_{lp-i}V_i,\qquad
 \bar D_l=\sum_{i\le b+lp} C_{b+lp-i} V_i .
 \end{aligned}
 \tag{2}
$$

For $k=1$ the constant $\bar A_1(0)=2b\delta_1$ is a unit. The ratio proof in [Section 2 of the earlier calculation](../twelfth/minus.md) applies verbatim since it only uses the path recurrence, integrality and this unit. It gives an analytic function in $pu$, equal to $T_u/Z_u$ with $Z_u\ne0$ at nonnegative integers. Its reduction with $Z=pu$ is
$$
 \bar F=\sum_{l\ge0}(Z/\bar R)^l\bar D_l,\qquad
 \bar R=\sum_{l\ge1}(Z/\bar R)^{l-1}\bar A_l .
$$
The equation for $\bar R$ determines each higher coefficient from lower ones. If the first nonzero coefficient of $\bar F$ is at degree $j$, the corresponding coefficient of the analytic function in $u$ has valuation $j$ and later coefficients have strictly larger valuation. Successive division by linear factors bounds the number of distinct roots by $j$. Through degree four the calculation finds a nonzero coefficient for every such branch.

## 3. Analytic interpolation in singular layers

Assume $k=2$ or $3$. With $r_0=bd-1$, put $u=e+kq$, $0\le e<k$, $r=r_0+eP$, $a=kP$. Use the [integral exponential factorization](../eleventh/layers.md)
$$
 \phi_m(t)=(f(m-t)-f(m))/t,\quad
 G=1+\phi_m(D+f(m)U)U,\quad U=KG,\quad
 N_i(m)=f(m)[x^i]U,\quad
 z=G\exp\left(\sum_{i\ge1}N_i(m)x^i/i\right).
$$
The coefficients of $G,U$ are integer polynomials in $m$. For $m\equiv-1\bmod p$, reversing compositions gives $[x^{jd}]U\equiv H_j$, since an interior factor $\phi_{-1}(v)=-2(v+1)^2$ becomes $-2(v-1)^2$.

Let $A(x)=\exp(\sum_{j\ge0}x^{p^j}/p^j)$ be the integral Artin–Hasse series. At $m=r_0$ put
$$
 I=\{i\ge1:P\nmid i\}\cup\{jP:1\le j<k\},\qquad
 C_*=\prod_{i\in I} A(x^i)^{(N_i(r_0)-N_{i/p}(r_0))/i},\qquad
 g_i=[x^i]D\log C_*,
$$
taking $N_{i/p}=0$ if $p\nmid i$. The exponents are integral since $d\mid f(r_0)$ and $\delta_j=0$ for $1\le j<k$. Telescoping shows $d\mid g_i$ throughout, $g_i=N_i(r_0)$ for $P\nmid i$ or $i<a$, and $g_{jP}=N_{jd}(r_0)$ for $k\le j<p$. Define
$$
 \sigma(q)=\frac{N_a(m)-g_a}{kd},\quad
 R=\beta G C_* \exp\left(\sum_{i\ne a,\ i\ge1}\frac{N_i(m)-g_i}{i}x^i\right),
 \quad
 F_e(q)=\sum_{l\ge0}p^l q_{\underline l}\,\sigma(q)^{-l}[x^{r+al}]R .
$$
Here $q_{\underline l}$ is a falling factorial. We have $\sigma\equiv2b\delta_k/k\ne0\bmod p$ coefficientwise. At nonnegative integer $q$ coefficient extraction yields
$$
 F_e(q)=p^q q!\,\sigma(q)^{-q}T_{e+kq}.
 \tag{3}
$$

Put $w=1/4$ for $k=2$ and $w=11/60$ for $k=3$, $\theta=13k/(12(k+1))$. The weighted valuation $v_*(B)=\inf_j(\nu_p([q^j]B)-wj)$ satisfies
$$
 v_*(F_e)\ge-\theta r/a.
 \tag{4}
$$
Indeed $v_*(m-r_0)\ge h+1-w$ and $v_*(N_i(m))\ge h$. Both $\sigma$ and its inverse have weighted valuation zero. Below $a$, the residual logarithm coefficient has weighted valuation at least $1-w$ except at multiples of $P$, where it is at least $-w$. Above $a$ the bound is $h-\nu_p(i)$. For the exceptional small indices use $k(w+1/12)\le\theta$. For $i>a$ one has
$$
 (\nu_p(i)-h+1/12)a/i\le\theta
$$
by considering $\nu_p(i)\le h$, then $\nu_p(i)=h+1$ with $i\ge(k+1)P$, then $\nu_p(i)=h+t$ with $t\ge2$ and $(t+1/12)/p^{t-1}$ decreasing. Thus even after factorial losses, at most $1/12$ per factor, we have $v_*([x^n]R)\ge-\theta n/a$. Term $l$ of $F_e$ has weighted valuation at least $(1-w-\theta)l-\theta r/a$, tending to infinity. This proves (4), including convergence as a restricted power series with integral coefficients since $-\theta r/a>-1$.

If any value at a nonnegative integer has valuation at most $A$, division by $q-u_0$ at a root in $\mathbb Z_p$ raises the weighted lower bound by $w$ via the convergent quotient formula. Hence the number of roots is at most
$$
 N=\left\lceil\frac{A+\theta(e+b/p)/k}{w}\right\rceil-1 .
 \tag{5}
$$
The strict inequality $r/a<(e+b/p)/k$ accounts for the rounding. We will produce $A\le2$ for all singular progressions.

## 4. Removing dependence on the moving endpoint in the short samples

Use samples $0\le u\le12$. Every extraction for $T_u$ is below degree $13P$. We prove the existence of integral polynomials $B(y)$ and $E(y)$ through degree 12, independent of the sample index, such that
$$
 T_u=[y^u]B(y)\exp(E(y)/p)+\varepsilon_u,
 \qquad \nu_p(\varepsilon_u)\ge4-\lfloor u/k\rfloor .
 \tag{6}
$$
Here $E$ begins at degree $k$, with coefficients given modulo $p$ by
$$
 E_n\equiv \frac{2b}{n}\sum_{j=k}^{n}\delta_j[t^{n-j}]
       \exp\left(2n\sum_{v\ge1} H_{vp}t^v/v\right)\quad (k\le n\le12).
 \tag{7}
$$
Only $n\le7$ is needed in the verifier. All displayed series in this section are truncated to the degrees being used.

To prove (6) split the exponent after $C_*$ as follows. For indices $jP$, $1\le j\le12$, put
$$
 A(t)=\sum_{j=1}^{12}\frac{N'_{jP}(r_0)}j t^j,\qquad
 D_0^*(t)=\sum_{j=k}^{12}\frac{N_{jP}(r_0)-g_{jP}}{jd}t^j
$$
with the prime denoting differentiation in the parameter $m$. Both polynomials are integral. At $t=x^P$ the logarithm on these indices is
$D_0^*(t)/p+uA(t)$ up to coefficients divisible by $P$, by Taylor expansion in $m-r_0=Pu$. In particular $[t^j]A\equiv2H_{jp}/j$, using $f'(-1)=2$.

At indices $i$ not divisible by $P$, the exponent has zero constant in $u$ and coefficient at $u^j$ divisible by $p^j$ since $j(h+1)-\nu_p(i)\ge j$. Exponentiating, the coefficient at $u^j$ has valuation at least $j-\nu_p(j!)$, at least four from $j=4$ onwards. The factor $\beta G C_*$ obeys the same bounds. Extract the subsequence at degrees $r_0+iP$ of this remaining product. Modulo $p^4$ it has the form $\sum_{j=0}^3 (pu)^j V_j(t)$ with integral $V_j$. Exponentiating the omitted terms at $jP$ also causes no change modulo $p^4$ since $h\ge7$. The only negative valuations now arise from $\exp(D_0^*/p)$, costing at most $\lfloor u/k\rfloor$ digits since factorials through $12!$ are units. Consequently, up to the error in (6),
$$
 T_u=[t^u]\left(\sum_{j=0}^3(pu)^j V_j(t)\right)
              \exp(D_0^*(t)/p+u A(t)).
$$

Change variables by $y=t\exp(-A(t))$ and write $t=t(y)$ for its compositional inverse. By change of variable in the coefficient residue $t^{-u}dt/t$, the factor $\exp(uA(t))$ disappears and the remaining Jacobian is $J=y t'(y)/t(y)$. Set $E=D_0^*(t(y))$. Lagrange inversion yields (7) since $[t^j]D_0^*\equiv2b\delta_j/j$. The needed inverse through degree 13 is integral by direct formal inversion of $t\exp(-A)$ through degree 13, which only uses factorials up to $12!$. Hence $J$ is integral through degree 12. Finally multiplication by $pu$ after extraction is the same as applying $p\mathcal D$ before extraction, with $\mathcal D=y\partial_y$. Therefore (6) holds with
$$
 B=\sum_{j=0}^3 (p\mathcal D+\mathcal D E)^j \big(J V_j(t(y))\big)
$$
where $\mathcal D E$ acts by multiplication. This proves the desired integrality.

## 5. Detecting a low-valuation value in every residue

Let $i$ be the least index $0\le i<k$ for which $\bar D_i(0)\ne0$ in (2), or set $i=k$ if there is none. We claim the first unit coefficient of $B$ lies at degree $i$.

For $u<k$, all $Z_j$ used in (1) are integral, because $\bar A_l(0)=0$ for $l<k$ by the checked formulas (2), and these $j$ are smaller than $p$. Consequently the first nonzero $T_u\bmod p$ for $u<k$ coincides with the first nonzero $\bar D_u(0)$. Equation (6) proves the claim when $i<k$. In the two cases with $i=k$ one has $k=2$. Then $D_0(0)$ and $D_1(2)$ are divisible by $p$ and $Z_1$ is integral at sample $u=2$. Since $\bar A_2(0)=2E_2\bmod p$,
$$
 Z_2=E_2/p+O(1),\qquad
 D_0(2)-D_0(0)\equiv 2p[Z]\bar D_0\pmod{p^2}
$$
where $O(1)$ means a $p$-adic integer. Combining (1) and (6) at $u=0,2$ gives
$$
 [y^2]B\equiv T_2-E_2 T_0/p
 \equiv \bar D_2(0)+\bar A_2(0)[Z]\bar D_0\ne0\pmod p.
$$
The two exceptional pairs $(h\bmod546,b)$ are $(7,11)$ and $(482,9)$.

Let $l>k$ be the first index with $k\nmid l$ and $E_l$ a unit. Formula (7) gives $l=3,5$ for $k=2$, and $l=4,5$ for $k=3$. Thus $l$ is prime to $k$. For each $e$ choose $0\le j<k$ with $u=i+lj\equiv e\bmod k$. In all cases $u\le12$. Put $q=\lfloor u/k\rfloor$ and $A=q-j$. The verifier finds $0\le A\le2$.

Remove the multiples of $k$ in $E$ by multiplying $\sum_{u=0}^{12}T_u y^u$ by
$$
 \exp\left(-\sum_{k\mid n,\ 1\le n\le12} E_n y^n/p\right).
$$
Its coefficient at $y^{kv}$ has valuation at least $-v$. The transformed error at index $u$ still has valuation at least $4-q$. Absorb the terms of $E$ of degree less than $l$ left over after removal into $B$ by exponentiating them divided by $p$. This integral unit factor preserves the first unit index $i$. Now all remaining terms of the phase have degree at least $l$. At $u=i+lj$, the transformed coefficient has valuation exactly $-j$. Indeed at most $j$ phase factors fit since $i<l$. After multiplication by $p^j$ the unique contribution modulo $p$ is $[y^i]B\,E_l^j/j!$, since any higher phase index forces a coefficient of $B$ below $i$. The transformed error vanishes at this precision because $q-j<4$.

Thus at least one of the samples $p^{q-v}T_{u-kv}$ for $0\le v\le q$ has valuation at most $A$. Otherwise convolution with the removed exponential would give valuation strictly larger than $-j$. Equations (3) and (5) give the claimed root bounds.

We use one refinement. When $A=0$, (4) bounds the degree of $F_e\bmod p$ by $N$ of (5). If $e=i$ the check gives $kN+e\le12$. For $0\le q\le N$, multiply (6) by $p^q q!\sigma(q)^{-q}$. Only terms with exactly $q$ factors of $E$ survive, with $\sigma(q)\equiv E_k$. Thus the reduction at every sample is
$$
 [y^e]B(y)\left(E(y)/(E_k y^k)\right)^q .
$$
At $e=i$ this is the same nonzero constant for all $N+1$ samples. Since $N<p$, the reduction is constant, so there are no roots. When $e>i$, $l=k+1$ and $kN+e\le12$, the same expression is a polynomial in $q$ of degree exactly $e-i$, with nonzero leading term coming from $[y^i]B\,(E_{k+1}/E_k)^{e-i}/(e-i)!$. Here $A=0$ because $j=e-i$ and $q=j$ in the selected sample. If $N\ge e-i$, interpolation through the samples bounds the number of roots by $e-i$ using the largest index of a unit coefficient. If $N<e-i$, (5) already gives the stated upper bound.

Summing these integer upper bounds over $b,e$ gives the table in the theorem. In particular every fixed branch at $k=2,3$ has at most 11 integer zeros.

## Reproduction

Run `python3 -B minus13.py full` in this directory with Python 3.10 or later and a C++17 compiler. This recomputes the exact polynomial identities and both Cartier recurrences, then verifies every entry in the 546-layer calculation. Compare with [the output](minus13.txt). Running [the verifier](minus13.py) without `full` uses the saved initial rows. It imports the original coefficient recurrence from [minus.py](../twelfth/minus.py) and uses the bivariate arithmetic in [states.cpp](../twelfth/states.cpp). No floating-point or random input is used.
