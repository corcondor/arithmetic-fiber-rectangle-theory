# Prime moments for deformations of the triangular operator

Original idea by Yuta Shibahara. Research developed jointly with AI.

The [sixth note](../sixth/README.md) fixes one series $W$ by a nonlinear differential equation. Below we first prove a deterministic identity for that very series. We then vary the coefficients of $W$, keeping both the cubic differential operator and its **dependent** seed. This gives a comparison theorem. The comparison does not prove a prime distribution law for the distinguished solution of the nonlinear equation.

## 1. A common setup and a comparison theorem

Let $W=x-x^2+\sum_{i\ge3}w_i x^i$ with integer coefficients, $D=x\partial$, $\partial=d/dx$, and set

$$
 B=(W\partial)^3 W,\qquad P=D+2\partial\big(W^3\partial D\big),
 \qquad H_1=B,\quad H_{n+1}=(P-n)H_n,\quad
 L_n=4^{n-1}[x^n]H_n .
$$

$H_n$ starts in degree at least $n$. For the original series

$$
 W=x+W^2\partial W-2xW\partial(W\partial W)
$$

these integers coincide with those for the single repeated bracket, by [the change of coordinate](../sixth/next.md). The deformation drops this last equation. No change is made to the formulas for $B$ or $P$. For a prime $p\ge5$ define

$$
 E_p=\#\{1\le j\le p-2:p\mid L_{p+j}\}.
$$

A prime with $E_p=0$ is called good.

**Integer deformation theorem.** Fix any initial segment $w_1,\ldots,w_h$ with $h\ge2$, $w_1=1$, $w_2=-1$. For $i>h$ independently choose $w_i$ uniformly among the ordinary integers in $[-2^{i^2},2^{i^2}]$. With probability one, $Z=\#\{n\ge1:L_n=0\}$ is finite, and for every fixed integer $s\ge0$,

$$
 \lim_{X\to\infty}\frac{1}{\pi(X)-2}\sum_{5\le p\le X}\binom{E_p}{s}
 =\sum_{a=0}^s \binom Za\,\frac{2^{s-a}}{(s-a)!}.
 \tag{1}
$$

In particular the empirical law over primes is a Poisson law of mean two translated by $Z$. The relative density of good primes is $e^{-2}$ when $Z=0$ and zero when $Z>0$.

If the fixed segment has no zero through $h$, then $Z=0$ has probability at least $1-\sum_{i>h}(2^{i^2+1}+1)^{-1}>0$. Consequently **every such segment** admits an ordinary integer continuation with all five requested moment limits, indeed all the limits with $Z=0$, and a positive density of good primes. This is an existence result about continuations. A particular prescribed continuation is an event of probability zero.

## 2. An exact formula for the original multiplier

Write $k_d=[x^{d+2}]W^3$ for $d\ge1$, so $k_1=1$, and put $f(j)=2j^2(j+1)$. The entry of $P$ from index $i$ to $j>i$ is $2(j+1)i^2 k_{j-i}$. Thus for $1\le j\le p-2$ one has the following polynomial in $k_1,\ldots,k_p$ over the field:

$$
 \begin{aligned}
 \beta_p(j)&= f(j)
 \sum_{d_1+\cdots+d_m=p}
 \prod_{\nu=1}^{m} k_{d_\nu}
 \prod_{\nu=1}^{m-1}\frac{-f(j+s_\nu)}{s_\nu},
 \qquad s_\nu=d_1+\cdots+d_\nu,\\
 L_{n+p}&\equiv -4\beta_p(j)L_n\pmod p,\qquad n\equiv j\pmod p .
 \end{aligned}
 \tag{2}
$$

The sum runs over all compositions into positive parts. In the matrix $P$ the diagonal consists of successive integers. On each block of $p$ consecutive powers it has distinct diagonal entries modulo $p$, so $P^p-P$ raises degree by at least $p$. Solve $(P-j)V=O(x^{j+p})$ with $V=x^j+\cdots$ through degree $j+p-1$. At each intermediate step the diagonal contributes the divisor $-s_\nu$ in the solution. Multiplying entries along a path gives the two products in (2), so $[x^{j+p}](P-j)V=\beta_p(j)$. In the field $P^p-P=(P-j)^p-(P-j)$ and the diagonal of $P-j$ at $j+p$ vanishes. Thus $[x^{j+p}](P^p-P)x^j=-\beta_p(j)$. Using $H_{n+p}\equiv(P^p-P)H_n$ proves (2), since $4^p\equiv4$. The same argument shows the multiplier vanishes at $0,-1$ because $f$ vanishes there. In particular, all surviving classes are exactly $0,-1$ together with the $E_p$ extra ones.

For the original $W$ this multiplier agrees with the sixth note even when the initial value vanishes. Indeed, use its notation $F(t)$ on page 6, so $x=F(t)$, $D_t F=W(F)$. The operator conjugate to $P$ in $t$ is

$$
 D_t+2D_t^2(F D_t)-(D_t^2F)D_t .
$$

All the entries needed through increment $p$ are integral at $p$, since only the coefficients of $F$ through degree $p$ enter these entries. In changing variables in $V$ itself, solve for $V$ over the localization at $p$ and use a polynomial truncation through degree $j+p-1$. Its residual has order at least $j+p$. The coefficient of $t^{j+p}$ in $V(F(t))$ has a possible nonintegral part $j g_{p+1}/(4^p p!)$. The diagonal multiplication by $p$ thus contributes $-jg_{p+1}/4$ modulo $p$. The remaining obstruction is the sixth note's $b_j/4$, since the coordinate in its page 2 is $t/4$. Hence $-4\beta_p(j)=jg_{p+1}-b_j$ even before multiplying by $L_j$.

Define

$$
 U_p=\{1\le j\le p-2:L_j=0\bmod p\},\qquad
 W_p=\{1\le j\le p-2:\beta_p(j)=0\}.
$$

Then $E_p=|U_p\cup W_p|$. The same definitions restricted to $h<j\le p-2$ carry a superscript $(h)$ below.

## 3. The top coefficients act by polynomials of increasing even degree

Fix $m\ge1$ with $p>2m+2$. In (2) at most one part is $\ge p-m$. Consequently $\beta_p(j)/f(j)$ is affine in $k_p,k_{p-1},\ldots,k_{p-m}$ and

$$
 \frac{1}{f(j)}\frac{\partial\beta_p(j)}{\partial k_{p-l}}=Q_l(j),\qquad 0\le l\le m .
 \tag{3}
$$

Here $Q_0=1$. For $l>0$, take each composition $d_1+\cdots+d_b=l$ with $s_0=0$, $s_i=\sum_{\nu=1}^i d_\nu$. The polynomial $Q_l$ is the sum of

$$
 \left(\prod_{\nu=1}^b k_{d_\nu}\right)
 \sum_{a=0}^{b}
 \frac{\prod_{i\ne a} f(j+s_i-s_a)}{\prod_{i\ne a}(s_a-s_i)}
 \tag{4}
$$

over these compositions. Indeed, start the small parts immediately after the unique long jump and read them cyclically. Choose the starting vertex of the original path at $s_a$. This lists each path in the derivative exactly once.

Put $t=j+1/3$. For each fixed $l$ and all sufficiently large primes, uniformly in the small coefficients,

$$
 Q_l(t-1/3)=(-2)^l\binom{3l+3}{l}t^{2l}+O_{\deg}(t^{2l-2}),
 \tag{5}
$$

where the remainder means degree at most $2l-2$. To prove this, multiply the inner sum in (4) by $f(j)$. It becomes the $b$th divided difference at $s_0,\ldots,s_b$ of the polynomial

$$
 R(T)=\prod_{i=0}^b f(j+s_i-T).
$$

The divided difference kills degrees below $b$ in $T$ and takes $T^b$ to one, by Lagrange interpolation. The total degree in $t,T$ is at most $3b+3$. After division by $f(j)$ the result has degree at most $2b$ in $t$. Only the composition of all ones can reach degree $2l$. Its leading coefficient comes from $2^{l+1}(t-T)^{3l+3}$ divided in the leading term by $2t^3$, which gives (5). The coefficient of $t^{2l-1}$ is zero. Indeed

$$
 f(j+u)=2\big((t+u)^3-(t+u)/3+2/27\big).
$$

Changing $t$ to $-t$ and reversing the all-ones composition reflects the nodes, so the expression is even if the constant $2/27$ is omitted. Introducing a constant in any factor of $R$ lowers total degree by three, and the change in the divisor also first affects degree three below the top. This proves (5).

Normalize the shifted polynomials to be monic, writing $q_i(t)=t^{2i}+\cdots$. In particular $q_0=1$, $q_1=t^2+\text{constant}$ and

$$
 q_2=t^4+c t^2+\frac1{54}t+d.
 \tag{6}
$$

The coefficient of $t$ is independent of $k_2$. In (4) the composition $(2)$ gives $k_2(f(j-2)-f(j+2))/2$, even in $t$, while $(1,1)$ gives $(f(j+1)f(j+2)+f(j-1)f(j-2))/2-f(j+1)f(j-1)$ with linear coefficient $8/3$ and leading coefficient $144$.

In particular, just the six top coefficients give six independent polynomial directions for all sufficiently large $p$. The same holds for the six top coefficients of $W$ since $k_i=3w_i+$ a polynomial of earlier coefficients for $i\ge2$. This change of variables is triangular and affine throughout the top range, since products of two top coefficients cannot contribute there.

## 4. The exceptional ranks are rare

Fix $b\ge2$ and $m\ge b$. All bounds here depend only on the fixed indices. Let $v(t)=(q_0(t),\ldots,q_m(t))$. For $b$ distinct values $t_1,\ldots,t_b$, the number of ordered tuples whose rows have rank $r<b$ is

$$
 O_m(p^{r-1}).
 \tag{7}
$$

First consider the two $b$ by $b$ determinants $A,B_*$ using the columns $0,\ldots,b-1$ and $0,\ldots,b-2,b$ respectively. Divide both by the Vandermonde $\Delta=\prod_{i<j}(t_j-t_i)$. The top homogeneous part of $A/\Delta$ is $\prod_{i<j}(t_j+t_i)$. This product is squarefree. The gcd of the two quotients is preserved up to a scalar by any permutation of the variables. The leading homogeneous term of a nonconstant gcd must thus contain every pair sum by transitivity. This would force $A$ to divide $B_*$.

Such divisibility is impossible. Write $d=b(b-1)$ for the degree of $A$. The top parts of the two determinants have quotient $\sum_j t_j^2$ by the Vandermonde formula in the squares, and both determinants lack the next homogeneous degree by (5). The only possible exact quotient is $\sum_j t_j^2+$ a constant. Multiplying $A$ by $\sum_j t_j^2$ gives the sum of the determinants with one column $q_i$ replaced by $t^2q_i$. Subtract $B_*$ and, in each replacement, subtract $q_{i+1}$ from that column. For $i<b-1$ this subtraction changes nothing by a repeated column. The remaining polynomial has degree at most $2i$. Removing its $t^{2i}$ term by a multiple of $q_i$ changes the sum only by a constant times $A$. For $i=0$ this leaves zero. For $i\ge1$ the degree $d-1$ part now consists of alternants with exponents $0,2,\ldots,2b-2$, with the single exponent $2i$ replaced by $2i-1$. These alternants have disjoint monomial supports. The term for $i=1$ has nonzero coefficient $-1/54$ by (6). Thus the difference cannot be a constant times $A$.

The quotients are therefore coprime, and their common zero set has $O_b(p^{b-2})$ points. For an elementary count, make an invertible linear change of variables so that the first quotient has a nonzero constant leading coefficient in the last variable. Such a direction exists for sufficiently large $p$ by its nonzero top part. The resultant in the last variable is a nonzero polynomial of bounded degree. It vanishes on at most $O_b(p^{b-2})$ choices of the other variables by the polynomial root bound applied inductively. Above each such choice the first polynomial has boundedly many roots.

For rank $r<b$ choose $r$ independent rows and one more. Applying the same argument to these $r+1$ rows gives $O_m(p^{r-1})$ choices. All further rows lie in their span, imposing a nonzero polynomial equation of degree at most $2m$ on each further input. Rank zero is impossible since $q_0=1$. This proves (7).

We also use a weaker observation after imposing linear conditions on the coefficient parameters. For any subspace of these polynomials of dimension at least $b$, tuples with rank $r<b$ on that subspace number at most $O_m(p^r)$. Choose $r$ independent evaluations freely. A nonzero polynomial in the subspace annihilated by the $r$ evaluations then vanishes at every remaining input.

## 5. Prime-field moments with one random series

Fix a positive integer $s$. Choose $w_{h+1},\ldots,w_p$ independently and uniformly in $\mathbb F_p$ after conditioning on any $h\ge2$ initial coefficients, $w_1=1,w_2=-1$. Assume $p>(h+2)^2$ and $p$ sufficiently large in terms of $s$. We claim that for $0\le a,b\le s$,

$$
 \mathbb E\left[\binom{|U_p^{(h)}|}a\binom{|W_p^{(h)}|}b\right]
 =\frac1{a!b!}+O_s((h+1)/p).
 \tag{8}
$$

In particular, the fixed coefficients need not solve a differential equation.

**Multiplier constraints.** First keep all but the top $m+1$ coefficients fixed, with $m=2s$. Equations (3)--(5) express the multiplier, up to nonzero factors at each allowed index, as an affine function of the top coefficients whose direction space is spanned by the $q_i$. A tuple of $b$ indices with full rank gives probability $p^{-b}$ of simultaneous vanishing. A tuple of rank $r<b$ gives probability at most $p^{-r}$, by counting solutions of affine equations. By (7) the exceptional tuples have total contribution $O_s(1/p)$. The expected binomial moment is therefore $\binom{p-2-h}b p^{-b}+O_s(1/p)$. This assertion alone holds also for just $m=s$, hence for six random top coefficients for the first five moments.

Even if at most $s$ independent affine equations on the top coefficients have already been imposed, the expected binomial moment of order $b\le s$ stays $O_s(1)$ when $m=2s$. The dimension left is at least $s+1$, and the weaker rank estimate at the end of Section 4 suffices.

**Initial constraints.** The seed depends on the same coefficients. For $j>h$ consider

$$
 S_j=\frac{L_j}{4^{j-1}(j-1)!}.
$$

All fractions are defined for $j\le p-2$. The left eigenvector calculation of the sixth note gives
$$
 c_\ell=[x^\ell]B+
 2(\ell+1)\sum_{i<\ell}\frac{i^2}{j-i}\, k_{\ell-i} c_i,
 \qquad S_j=c_j,\qquad 1\le \ell\le j .
$$

Give $w_i$ weight $i-1$. Each monomial in $c_\ell$ has weight at most $\ell-1$. The seed has weight $\ell-1$ and $k_{\ell-i}$ has weight $\ell-i-1$, so a nonempty path contributes only terms of weight at most $\ell-2$. In particular $S_j$ is affine in $w_j$ with coefficient $A(j)=(j+1)(j^2+1)$, coming only from $B$. This follows by placing $w_j$ in each of the four factors of

$$
 [x^j]B=\sum_{u+v+c+d=j+3}(v+c+d-2)(c+d-1)d\, w_u w_v w_c w_d .
$$

For the at most two exceptional indices $j^2=-1$ in the field, we use $w_{j-1}$. These satisfy $j>h+1$ and are large for sufficiently large $p$. The coefficient of $w_{j-1}$ in $S_j$ is

$$
 - (3j^3-2j^2+8j+13)
 +2(j+1)\left(\frac3{j-1}+(j-1)^2 A(j-1)\right).
 \tag{9}
$$

Indeed the seed term is obtained by permuting $(j-1,2,1,1)$ and using $w_2=-1$. The other terms come from $i=1,j-1$ respectively. Multiplying (9) by $j-1$ and using $j^2=-1$ gives $12j+18$, nonzero for $p>13$. Thus in a list of initial conditions the pivot index is $j$ at a regular index and $j-1$ at an exceptional one. The latter is regular for $p>5$.

For a subset $C$ of $a$ indices, if there are $d$ repeated pivots, the probability of all the initial conditions is at most $p^{-a+d}$. Each distinct pivot solves a triangular equation with nonzero constant slope. Each repetition requires both a particular exceptional index and its immediate predecessor, so the count of subsets with $d\ge1$ repetitions is $O_s(p^{a-2d})$. The total weight of these subsets is $O_s(1/p)$. Subsets without repetitions that meet either an exceptional index or the top range $[p-m,p]$ also have total weight $O_s(1/p)$, since they have at most $O_s(p^{a-1})$ choices and weight $p^{-a}$ each.

After fixing all lower coefficients, the initial equations in the top range are affine in the remaining parameters by the weight rule. Conditional on consistency, the top parameters are uniform on the affine solution space of codimension at most $a$. Thus for every discarded subset, the conditional multiplier moment remains bounded by the second paragraph on multiplier constraints. For every other subset the exact initial probability is $p^{-a}$ and the top parameters remain unrestricted. This proves (8) after summation. The field size conditions ensure $p-2s>h$ and $p-2s>2s+2$ for all sufficiently large $p$ in terms of $s$.

**Passing to the union.** The top parameter $w_p$ does not affect any initial test and enters every multiplier with nonzero slope by (3) with $l=0$. The expected size of the intersection is therefore $O(1/p)$. By Cauchy--Schwarz and (8) applied also at twice the order, replacing the sum of the two counts by the size of their union changes its $s$th binomial moment by $O_s(p^{-1/2})$. Vandermonde's identity now yields

$$
 \mathbb E\binom{E_p^{(h)}}s=\frac{2^s}{s!}
 +O_s\left(\frac{h+1}p+p^{-1/2}\right),\qquad
 E_p^{(h)}=|U_p^{(h)}\cup W_p^{(h)}|.
 \tag{10}
$$

Here the expectation is across field coefficients. The next step produces prime averages for a single random ordinary integer continuation.

## 6. From the field calculation to one ordinary integer series

First, the nonzero integer slope $A(j)$ of $S_j$ shows that for $j$ after the prescribed prefix, conditional on all previous choices, at most one integer choice gives $L_j=0$. The sum of these probabilities is finite, so $Z<\infty$ almost surely. The same union bound proves the positive-probability assertion after (1).

Fix $s\ge1$. Let $M$ count the first $M$ primes starting at 5. Their largest member is $\le M^2$ for all large $M$. For instance, the central binomial coefficient $\binom{2n}n\ge 4^n/(2n+1)$ is at most $(2n)^{\pi(2n)}$, since each prime power dividing it is at most $2n$ by the factorial valuation formula. Take $n=\lfloor M^2/2\rfloor$.

Condition on the coefficients through

$$
 H=\left\lceil\sqrt{(16s+32)\log_2 M}\right\rceil .
$$

Eventually $H$ exceeds the prescribed prefix. In this proof call primes $p>(H+2)^2$ large, also excluding the fixed finite exceptions for the largest moment used in (10). Define $X_p=E_p^{(H)}$ for large primes in the list and $X_p=0$ otherwise.

For any two distinct large primes $p,q$ on the list, the joint law of the still random coefficients reduced modulo those primes differs from independent uniform coefficient lists in total variation by at most

$$
 pq\sum_{i>H}(2^{i^2+1}+1)^{-1}=O_s(M^{-16s-28}).
$$

Indeed the probabilities of the residue classes of a uniform integer interval differ from uniform by at most the inverse interval length per class. Apply the Chinese remainder theorem and sum the coupling errors over the indices. Only the first $\max(p,q)$ coefficients are needed. The analogous bound holds for a single prime.

It follows that, conditionally on the prefix, the expectations of the averages $M^{-1}\sum_p\binom{X_p}j$ tend uniformly to $2^j/j!$ for $0\le j\le2s$ by (10). The errors in (10) vanish in the mean, since $H=O_s(\sqrt{\log M})$ and the $i$th prime is at least $i$. The discarded small primes are $O_s(H^2+1)$ in number. The conditional variance of each average is $O_s(1/M)$. Indeed the diagonal second moments are bounded by using (10) up to order $4s$. The off-diagonal conditional covariance is $O_s(M^{-10})$ by the joint total-variation estimate, since each product is at most $M^{8s}$. These estimates are uniform in the prefix.

Chebyshev's inequality and the summability of $1/m^2$ imply almost sure convergence for each of these averages along $M=m^2$, by the first Borel--Cantelli lemma. In particular $M^{-1}\sum X_p^{2s}$ remains bounded there almost surely.

For large primes the contribution of the indices through $H$ to $E_p$ equals $Z_H=\#\{j\le H:L_j=0\}$, with two possible exceptions:

* A nonzero $L_j$ for $j\le H$ is divisible by $p$.
* A multiplier at $1\le j\le H$ vanishes modulo $p$.

The first kind involves at most $O_s(H^2\log M)$ primes. To see this, bound all $|w_i|$ through $H$ by $R=\max(2^{H^2},1,\max_{i\le h}|w_i|)$. The seed coefficients through $H$ are bounded by $O(H^6 R^4)$ by the four-factor formula. Each step $P-r$ has row sums of absolute values at most $O(H^6 R^3)$ through $H$ for $r\le H$. Consequently each nonzero coefficient satisfies $\log |L_j|=O_s(H\log M)$ for $j\le H$, for large $M$ with the prescribed prefix fixed.

For the second kind the conditional expectation of the prime count is $O_s(H\log M+1)$ by the free $w_p$ direction, the single-prime coupling and $\sum_p 1/p\le1+\log(M^2)$. Markov's inequality gives at most $M^{2/3}$ such primes eventually almost surely along $M=m^2$, since the error probabilities are summable. Together with the discarded primes this gives $O_s(M^{2/3})$ exceptions there. At every large prime $E_p\le H+X_p$, and at a discarded prime $E_p=O_s(H^2+1)$. Cauchy--Schwarz and the bounded average of $X_p^{2s}$ now show that the exceptional primes contribute $o(1)$ to the average difference between $\binom{E_p}s$ and $\binom{Z_H+X_p}s$.

Since $Z_H=Z$ eventually almost surely, Vandermonde's identity proves (1) on the subsequence. The original unnormalized sums of $\binom{E_p}s$ are nondecreasing, and $(m+1)^2/m^2\to1$, so (1) follows for all $M$. Taking the intersection of these probability-one events over all $s$ proves the assertion simultaneously. For each fixed value of $Z$ the moments on the right are those of $Z$ plus an independent Poisson variable of mean two. These determine the law. For example, finite alternating inclusion-exclusion for each point mass bounds it between successive truncations of the corresponding absolutely convergent series.

## 7. The limit of the comparison

Equations (2)--(7) apply to the original sequence with no probability assumptions. The uniform-field and integer-continuation assertions use variation of coefficients. The actual $w_p$ in particular is fixed by all lower coefficients through the nonlinear equation. A proof that its simultaneous affine tests across primes exhibit the required cancellation would be additional arithmetic input.

The companion [program](deformation.py) checks the original multiplier and the initial roots against the stored prime data, the ranks of the response polynomials in finite examples, the obstruction after independent high-coefficient changes, and the conditional moment formula for the multiplier as a finite count. See [the output](deformation.txt).
