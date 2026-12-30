# Spectral edge, zeta traces and a holomorphic interpolation of the original determinant

Original idea by Yuta Shibahara (corcondor). Joint work of Yuta Shibahara and AI. 31 December 2026. Unrefereed.

Throughout, $W=x+W^2W'-2xW(WW')'$, $B=(W\partial_x)^3W$, $b_j=[x^j]B$, $k_j=[x^{j+2}]W^3$. Use exactly the [matrix and normalization of Part XVI](../sixteenth/norms.md):
$$
 C_m=A\,\mathrm{diag}\left(\frac{m-j}{2j^2(j+1)}\right)_{1\le j<m},\quad
 A_{ij}=a_{i+1-j}-\mathbf1_{j=1}F_i,\qquad
 \frac{L_m(t)}{L_m(0)}=\det(I-t C_m).
$$
Here $a_i=[x^i](x/W)^3$ (zero for $i<0$) and $F_i=[x^i]x((W')^2/W+2W'')$.

**Spectral theorem.** For every integer $m\ge2$, exactly one eigenvalue of $C_m$, counted with multiplicity, lies in $|\lambda|\ge m$. It is real, simple and strictly greater than $m$. Denote it by $\lambda_m$. There is a holomorphic function $f$ on $|h|<1/64$, extending past its boundary, such that
$$
 \boxed{\quad \lambda_m/m=f(1/m)\quad(m\ge64),\qquad
 1.4318394<f(0)<1.4318400.\quad}
$$
In particular the expansion at the dominant edge in $1/m$ converges. Section 7 further proves $\operatorname{tr}(C_m^n)>m^n$ for every $m\ge2,n\ge1$. This does not rule out the eigenvalue 1 among the other eigenvalues.

**Zeta theorem.** There are polynomials $R_n(s),B_{n,j}(s)\in\mathbb Q[s]$, of degree at most $n$, such that
$$
 P_n(s)=R_n(s)+\sum_{j=2}^{2n} B_{n,j}(s)\zeta(j),\qquad
 \mathcal D(s,t)=\exp\left(-\sum_{n\ge1}P_n(s)t^n/n\right).
$$
The exponential is taken as a *formal power series in $t$ first*. For $\Re s>5/2$ the resulting Taylor series converges absolutely up to $|t|=1$. For every positive integer $m$ the same absolute convergence holds, and
$$
 \boxed{\quad
 \mathcal D(m,1)=\frac{L_m(1)}{L_m(0)}\,T_m,\qquad
 T_m>0,\qquad T_m=1+\frac{3}{4m}+O(m^{-2}).
 \quad}
$$
Thus the zeros and signs at integer arguments agree exactly. The logarithm itself need not converge at $t=1$. The two highest coefficients of the canonical partial-fraction expansion are
$$
 B_{n,2n}(s)=(3s/2)^n,\qquad
 B_{n,2n-1}(s)=-\frac{11n}{3}\left(\frac32\right)^n s^{n-1}(s+1)\qquad(n\ge2).
$$
The integer 11 in the odd-zeta coefficient arises from the same adjacent minor $33$ as in the [prime splitting test](../sixteenth/split.md). No claim about algebraic independence of zeta values is required. This expansion concerns a spectral interpolation of the integer test, distinct from the physical finite-particle expansion.

Finally $\mathcal D(s,1)$ continues meromorphically to $\Re s>3/2$, with its only pole there simple at $s=5/2$. Its residue is $3C/(2\pi)$, where $C$ is the positive [velocity constant](../ninth/borel.md).

## 1. The determinant as a sum over disjoint intervals

For an interval of indices $I=[i,i+\ell-1]$ let
$$
 c(I)=
 \begin{cases}
 2b_{\ell+1}/(\ell+2), & i=1,\\
 k_{\ell+1}, & i>1.
 \end{cases}
$$
The determinant of the corresponding principal block of $A$ is $(-1)^\ell c(I)$. Indeed $A$ is the submatrix of $U^{-1}$ with row index shifted up by one, using $U$ of [Part XVI, Section 1](../sixteenth/norms.md). Restrict $U$ to the consecutive indices $i,\ldots,i+\ell$. The inverse of this restriction is the restriction of the inverse by lower triangularity. The complementary cofactor identity gives the stated determinant since $\det U=1$ on this block and its lower left entry is $c(I)$.

Write $d_j(s)=(s-j)/(2j^2(j+1))$. The determinant of $I-tA\,\mathrm{diag}(d_j(s))$ truncated at any site $N$ is the sum over subsets of $\{1,\ldots,N\}$ of
$$
 \prod_{I} c(I)\prod_{j\in I} t d_j(s),
 \tag{1}
$$
where the product is over the maximal runs of consecutive selected indices (each inner product is taken in its own run). Indeed the corresponding principal submatrix is block lower triangular since only the first superdiagonal can be nonzero above the diagonal. The empty subset contributes 1. The sign of $c(I)$ is $(-1)^\ell$ by the signs of the ODE coefficients.

To bound interval weights put $D_\ell=(\ell+1)(2\ell)!/2^\ell$. We have
$$
 |k_{\ell+1}|\le72D_\ell,\quad
 |b_{\ell+1}|\le432(\ell+1)^3D_\ell,\qquad
 |b_{\ell+1}|=C(\ell+1)^3D_\ell(1+O(\ell^{-1})).
 \tag{2}
$$
In fact $|[x^{j+1}]W|\le2D_j$ by [Part IX](../ninth/borel.md). Since the successive ratios of $D_j/j!$ increase, $D_iD_{\ell-i}/D_\ell\le\binom{\ell}{i}^{-1}$. The sum is at most 3, with the interior terms totaling $O(1/\ell)$ by bounding the indices $2,\ldots,\ell-2$ using $\binom{\ell}2$. Thus each convolution adds a factor at most 3 and all terms with at least two positive indices together cost $O(D_\ell/\ell)$ for any fixed number of factors, by induction. In $B$ the four factors have three derivative weights at most $\ell+1$. Only the innermost large index gives $(\ell+1)^3$ when every other index is zero. This proves (2) using the velocity asymptotic of Part IX.

## 2. Continuation and comparison at integer orders

Define $\mathcal D$ by (1) summed over finite subsets of all positive indices. For compact $s$ in $\Re s>0$, every product $\prod_{j\in I}|1-s/j|$ is bounded uniformly since $|1-s/j|\le\exp(-\Re s/j+|s|^2/(2j^2))$. For $i>1$ the absolute weight at $|t|\le1$ is therefore at most a constant times
$$
 \frac{\ell+1}{\binom{i+\ell-1}{\ell}\binom{i+\ell}{\ell}},
 \tag{3}
$$
using $D_\ell\le(\ell+1)2^\ell(\ell!)^2$. This is summable in $i,\ell$, since the first binomial is at least $i(\ell+1)/2$ and the second at least $(i+1)(\ell+1)(\ell+2)/6$ for $i\ge2$. For $\ell\ge2,i\ge3$ the total for fixed $i$ is $O(i^{-4})$, using $\binom{i+\ell-1}{\ell}\ge\binom{i+1}2\binom{\ell+1}2/6$ and the same bound for the second binomial. These inequalities follow by fixing $\ell$ and comparing ratios in $i$ from the first allowed $i$.

The sum over all subsets using intervals from any allowed list is bounded absolutely by the exponential of the total absolute interval weight. In particular, the sum $T_{a}(s)$ using only sites $\ge a$ at $t=1$ satisfies $T_{a}(s)=1+O(1/a)$ for $a\ge2$, uniformly on the stated compacts. In (1) an initial run of length $\ell$ at $t=1$ contributes a weight
$$
 J_\ell(s)=
 \frac{2|b_{\ell+1}|}{(\ell+2)2^\ell\ell!(\ell+1)!}
 \prod_{j=1}^{\ell}(1-s/j)
 =\frac{2C}{\sqrt{\pi}\,\Gamma(1-s)}\ell^{3/2-s}
  +O(\ell^{1/2-\Re s}).
$$
The uniform estimate follows from (2), the central binomial asymptotic and the gamma ratio for the product, interpreted by continuity at positive integers. Consequently the full sum converges absolutely for $\Re s>5/2$ up to $|t|=1$. At positive integer $s=m$ the initial runs with $\ell\ge m$ vanish. For continuation in $s$, subtract the leading term above in
$$
 \mathcal D(s,1)=T_2(s)+\sum_{\ell\ge1}J_\ell(s) T_{\ell+2}(s).
$$
The remainder converges locally uniformly for $\Re s>3/2$. The subtracted contribution is $2C\,\zeta(s-3/2)/(\sqrt\pi\,\Gamma(1-s))$, which gives the stated residue since $\Gamma(-3/2)=4\sqrt\pi/3$.

At $s=m$, the zero column factor $d_m(m)=0$ separates the head $1,\ldots,m-1$ from the tail $T_m:=T_{m+1}(m)$, where the left side with no argument denotes the factor in the theorem. Every tail interval has positive weight at $t=1$. For $i>m$ the products $|1-m/j|$ are bounded by 1, so (3) is uniform in $m$. Nonsingletons total $O(m^{-3})$ and singletons total
$$
 \sum_{j>m}\frac{3(j-m)}{2j^2(j+1)}=\frac{3}{4m}+O(m^{-2})
$$
by replacing $j+1$ by $j$ and applying integral comparison. Subsets with at least two runs contribute $O(m^{-2})$ by the exponential bound. This proves the comparison.

## 3. Why the logarithm uses only single zeta values

For every fixed $n\ge1$ the trace of the $n$th power of the finite matrix in (1) without $t$ has a limit as the truncation grows. Indeed a closed walk can step down in index by at most one at each step, so its width is at most $n-1$. At minimum site $j$ each shape contributes $O(j^{-2n})$. Local uniform convergence of the determinant near $t=0$ and the finite log-determinant identity give
$$
 P_n(s)=-n[t^n]\log\mathcal D(s,t).
$$
For arbitrary compact $s$ near $t=0$ one can use the same estimates with an extra polynomial in $\ell$ absorbed by $|t|^\ell$.

First omit the special column correction $-\mathbf1_{j=1}F_i$. A walk of minimum $j$ visits each site $j+i$, $0\le i\le w$, some positive number $h_i$ of times, summing to $n$. Sum over walks starting at the minimum, multiplying each weight by $n/h_0$ to restore all cyclic starting positions. This follows by counting marked visits to the minimum, including for periodic walks. Each walk contributes a constant times
$$
 R(x,s)=\prod_{i=0}^w\left(\frac{s-x-i}{2(x+i)^2(x+i+1)}\right)^{h_i},\qquad x=j.
$$
Include the walk constants in the partial fractions, and write the resulting sum as $\sum c_{d,k}(s)/(x+d)^k$ over $0\le d\le n$, $1\le k\le2n$. These coefficients are rational polynomials of degree at most $n$ in $s$. The sum $\sum_d c_{d,1}=0$ follows from decay at infinity. Add the column correction only for $j=1$, writing $\Delta_n(s)$ for the corrected minus uncorrected contributions there. Then
$$
 R_n(s)=\Delta_n(s)-\sum_{d,k} c_{d,k}(s) H_d^{(k)},\qquad
 B_{n,k}=\sum_d c_{d,k},\qquad H_d^{(k)}=\sum_{i=1}^d i^{-k}.
$$
This proves the single-zeta expression by summing over $j$. The finite version is
$$
 \operatorname{tr}(C_m^n)=R_n(m)+\sum_{d,k}c_{d,k}(m)H_{m-1+d}^{(k)}.
 \tag{4}
$$
Indeed a walk with minimum below $m$ that reaches or crosses $m$ visits the zero column, so the sum can stop at $j=m-1$. At $m=1$ the correction also vanishes. In (4) the terms with $H_{m-1}^{(1)}$ cancel; all remaining shifted endpoints differ from $H_{m-1}^{(k)}$ by rational functions.

A pole at $x=-d$ has order at most $2h_d+h_{d-1}$, treating absent counts as zero. Order $2n$ comes from the constant walk with weight $(3/2)^n(s-x)^n/(x^{2n}(1+x)^n)$. Its next term contributes $-n(3/2)^n s^{n-1}(s+1)$. The only further possibility at order $2n-1$, for $n\ge2$, is one visit to the left neighbor and all others to the right site of an adjacent pair. There are $n$ choices of the marked starting position and the two jumps supply $a_0 a_2=-24$. Hence the total coefficient is
$$
 -\frac{n}{2^n}\left(3^n+24\cdot3^{n-2}\right)s^{n-1}(s+1),
$$
giving the claimed 11. For example
$$
 P_1(s)=\frac{s-13}4+\frac{3s}2\zeta(2),\qquad
 P_2(3)=\frac{1469}{8}+30\zeta(2)-198\zeta(3)+\frac{81}{4}\zeta(4).
$$
Only the rational finite trace, including the endpoint terms or equivalently subtracting the tail, enters $L_m$. The odd-zeta coefficient here is a canonical sum of residues. It is not an irreducibility result about motivic or real multiple zeta values.

## 4. The scaled family and a uniform Rouché test

Set
$$
 \mathcal E(z,h)=\sum_{\text{finite subsets}}\prod_I
 \left(c(I)\prod_{j\in I}\frac{z(1-hj)}{2j^2(j+1)}\right).
$$
For $h\ne0$ this is (1) with $s=1/h,t=zh$. It is jointly holomorphic near $|z|\le1, |h|\le1/64$. Indeed by (2) an interval at $i>1$ has absolute weight bounded by
$$
 \frac{72(\ell+1)|z|^\ell}
 {\binom{i+\ell-1}{\ell}\binom{i+\ell}{\ell}}
 \prod_{j=i}^{i+\ell-1}(1/j+|h|).
 \tag{5}
$$
For $i=1$ replace $72(\ell+1)$ by $864(\ell+1)^3$; the second binomial then equals $\ell+1$. The bounds below have geometric decay in $\ell$ and summable decay in $i$, also in a slightly larger bidisk.

Use $N=64$, and let $D_N(z,h)$ be the sum through site $N$. On the closed bidisk, the total absolute weight of intervals not contained in the first $N$ sites is below $1/500$. Here are explicit bounds.

* For $\ell\ge33$, in the product in (5) the first four factors have product below 2, and each later factor is below $1/4$. For all $i$, including 1, the prefactor is at most $864(\ell+1)^2/(i(i+1))$ for $i>1$ and $864(\ell+1)^2$ for $i=1$. More precisely one may use $72(\ell+1)/(i(i+1))$ for $i>1$. To avoid any rounding, for $i=1$ the first four factors have product below 1, and the same is true for $i>1$. Thus the sum at fixed $\ell$ is at most $2\cdot864(\ell+1)^2/4^{\ell-4}$. Summing by the ratio bound $1/3$ gives a total below $10^{-10}$.
* For $i\ge33$, the singleton sum is at most $\tfrac32(1/(2\cdot32^2)+1/(64\cdot32))$. For lengths at least two, the binomial product in (5) is at least $i^4/4$, and every product factor is below $1/20$. Thus the sum is at most $72\cdot4\cdot(3\cdot32^3)^{-1}(3/20^2)(10/9)$ by integral and geometric comparison.

Here and below $\|P\|$ means the sum of absolute polynomial coefficients. The [rational certificate](edge.py) checks
$$
 S=D_N(-1,-1/N)<9,\quad
 \|Q\|<4,\qquad
 \sup_{|z|\le1,\ |h|\le1/N}|Q(z)D_N(z,h)-(1-1.432z)|<3/20 .
 \tag{6}
$$
The degree-seven polynomial $Q$ is obtained by truncating $(1-1.432z)/D_N(z,0)$ at degree seven. It has nonnegative coefficients and constant term one. To see exactly how (6) is checked, write $D_N=\sum_k h^k D_{N,k}$. Its bivariate coefficients have signs $(-1)^{i+k}$ at $z^i h^k$ by (1). Therefore $S$ bounds the entire absolute sum. Use the exact norm on $QD_{N,0}-(1-1.432z)$ and on $QD_{N,k}$ for $1\le k\le4$, weighted by $N^{-k}$. For later terms add
$$
 \|Q\|\left(S-\sum_{k=0}^4 N^{-k}\|D_{N,k}\|\right).
$$
These finite checks use only integers and fractions. For the recurrence set $D_0=D_{-1}=1$. At site $j$ either that site is absent or a final interval starts at $i$ and ends at $j$. Multiply its weight by $D_{i-2}$ and sum over $i$. The program clears the denominators by $\prod_{a=1}^j 2a^2(a+1)$, additionally multiplying the value at $(-1,-1/N)$ by $N^j$.

Every omitted term includes at least one interval outside the truncation. Summing those intervals independently of the others bounds the error in (6) for $\mathcal E$ by
$$
 3/20+4\cdot9\,(\exp(1/500)-1)\le 3/20+36/499<9/40.
$$
On the unit circle $|1-1.432z|\ge0.432$. Rouché's theorem gives exactly one zero of $Q\mathcal E$ in the disk. For $h=0$ the signs at $z=0$ and $1$ are opposite and $Q$ is positive there and in between. Thus this zero belongs to $\mathcal E$ and $Q$ has no zero on the closed disk. The conclusion persists for every $|h|\le1/64$, with no boundary zeros. The unique simple zero $\rho(h)$ is holomorphic by the implicit function theorem, and the uniform strict inequalities extend its domain past the closed disk. It never vanishes; put $f(h)=1/\rho(h)$.

For $h=1/m$ with $m\ge64$ the column $m$ separates $\mathcal E$ into $\det(I-zC_m/m)$ and a tail. The tail differs from 1 by at most $\exp(1/500)-1$, since all its sites exceed 64. Therefore the unique zero lies in the finite determinant. It is positive by the same sign test. For $2\le m<64$ the certificate uses the original integer polynomial $D(z)=L_m(z/m)/L_m(0)$. With $u_j=[z^j]1/D$, set $\lambda=u_9/u_8$ and $Q$ the truncation of $(1-\lambda z)/D$ at degree 8. The verifier checks nonnegative coefficients of $Q$ and
$$
 \|QD-(1-\lambda z)\|<3/1000<\lambda-1 .
$$
The same sign and Rouché proof applies. This completes the all-orders count.

## 5. Enclosing the limiting spectral edge

At $h=0$ and either $x=0.6984021$ or $0.6984023$, separate the subsets according to whether they contain site 65. If absent their contribution is $D_{64}(x,0)$ times the sum over sites at least 66. The latter differs from 1 by less than $1/499$. If present, the unique interval covering site 65 has length $\ell$ and start $i$. Its left factor is $D_{i-2}(x,0)$ of absolute value below 9 and the right factor has absolute value at most $500/499$.

The singleton uses the sharper bound $|D_{63}(x,0)|<10^{-4}$, checked directly. The two intervals of length two have total weight at most $2\cdot33/(4\cdot64^6)$. For $3\le\ell\le32$ there are at most $\ell$ choices of start, all $i\ge33$. The binomial product in (5) is at least $33^6/36$ and each product factor at most $1/33$. Summing the resulting geometric majorant and adding longer intervals bounds the entire contribution involving site 65 by
$$
 \frac{500}{499}\left(\frac{3\cdot10^{-4}}{2\cdot65^2\cdot66}
 +9\left(\frac{66}{4\cdot64^6}+\frac{72\cdot36\cdot12}{33^9}\frac{10}{9}+10^{-10}\right)\right)
 <2\cdot10^{-8}.
$$
The finite values $D_{64}(x,0)$ are respectively above $4\cdot10^{-8}$ and below $-4\cdot10^{-8}$. This proves $0.6984021<\rho(0)<0.6984023$ and the displayed bounds on $f(0)$.

## 6. Reproduction and limits

Use standard Python 3.10 or later in this directory with the preceding notes present.

~~~sh
python3 -B spectrum.py | diff -u spectrum.txt -
python3 -B edge.py | diff -u edge.txt -
~~~

[The walk verifier](spectrum.py) checks the interval identity against the ODE through $m=34$. It computes Laurent coefficients at the shifted poles by truncated Taylor products, checks trace identity (4) against Newton identities and verifies the two highest coefficients through $n=8$ at $n+2$ integer arguments. See [trace output](spectrum.txt) and [edge output](edge.txt).

The spectral edge is separated from the rest for all $m$, but the eigenvalue relevant to $L_m(1)=0$ lies inside the remaining disk. The analytic interpolation gives a second equivalent zero problem, with explicitly identified single-zeta coefficients. It does not yet rule out integer zeros.

## 7. Strict moments at every spectral power

**Theorem.** For the unmodified matrices, with no restriction on the matrix size or power,
$$
 \boxed{\qquad\operatorname{tr}(C_m^n)>m^n\qquad(m\ge2,\ n\ge1).\qquad}
$$
In particular, if $u_n=[t^n]L_m(0)/L_m(t)$, then $u_0=1$ and $u_n>m u_{n-1}$ for every $n\ge1$. Indeed $(1-mt)L_m(0)/L_m(t)$ is the exponential of a series with strictly positive coefficients in all positive degrees. The trace assertion is not automatic from a single dominant eigenvalue, since all other eigenvalues enter the power sum.

Write $D(z)=\det(I-z C_m/m)$ and $p_n(H)=-n[z^n]\log H$. Section 4 gives
$$
 QD=1-\lambda z+R(z),\qquad R(0)=0,\qquad \|R\|\le\epsilon
$$
with $(\lambda,\epsilon)=(1.432,9/40)$ for $m\ge64$. Indeed the very same coefficient-norm proof works for the finite truncation at $m-1$ since it sums a subcollection of the same omitted intervals (at $m=64$ column 64 vanishes). For $2\le m<64$ the certificate gives $\lambda\ge6/5$ and $\epsilon=3/1000$. In each case $Q$ has no zero on the closed unit disk, whence $|p_n(Q)|\le\deg Q$ by taking powers of its reciprocal roots.

Write $1/(QD)=\sum v_n z^n$. For $1<r\le\lambda-\epsilon$, coefficient comparison and induction give
$$
 v_n=\lambda v_{n-1}-\sum_{j=1}^n R_j v_{n-j}\ge r v_{n-1},\qquad v_0=1.
$$
Using the logarithmic derivative now gives
$$
 p_n(D)=\lambda v_{n-1}-\sum_{j=1}^n jR_j v_{n-j}-p_n(Q)
 \ \ge\ (\lambda-\epsilon\sup_{j\ge1}j r^{1-j})\, r^{n-1}-p_n(Q)
$$
when the parenthesis is positive. For the first range take $r=6/5$. The supremum is less than $5/2$, so the parenthesis exceeds $433/500$. For $n\ge14$ this gives $p_n(D)>1$ since $(433/500)(6/5)^{13}>8$ and $\deg Q\le7$. For $1\le n\le13$ the exact Newton sums of $Q$ in [edge.py](edge.py) give $(433/500)(6/5)^{n-1}-p_n(Q)>1$. For the second range take $r=119/100$. The supremum is less than 3, and the parenthesis exceeds $119/100$. Since $(119/100)^{13}>9$ and $\deg Q\le8$, it suffices to check the first twelve Newton sums of $D$ for each of the 62 matrices, as done by the same verifier. Both elementary suprema follow by taking consecutive ratios. This proves the assertion.

**A zeta limit for the dominant constant.** Let $\xi_n=[s^n]P_n(s)$, the top polynomial coefficient in the single-zeta formula. Since $\mathcal E(z,h)=\mathcal D(1/h,hz)$ at the level of Taylor series for $h\ne0$, we obtain $-n[z^n]\log\mathcal E(z,0)=\xi_n$. The preceding large-matrix proof also applies to $\mathcal E(z,0)$, hence $\xi_n>1$. The simple zero $\rho(0)$ is the only zero in a slightly enlarged closed unit disk. Divide out $1-f(0)z$ and take a holomorphic logarithm of the remaining nonvanishing factor there. Cauchy's estimate gives, for some $R>1$,
$$
 \xi_n=f(0)^n+O(R^{-n}),\qquad
 \lim_{n\to\infty}\frac{\xi_{n+1}}{\xi_n}
 =\lim_{m\to\infty}\frac{\lambda_m}{m}.
$$
This is a relation between the spectral limit and a sequence of linear combinations of single zeta values. Positivity of all the traces does not exclude a unit eigenvalue in the interior.
