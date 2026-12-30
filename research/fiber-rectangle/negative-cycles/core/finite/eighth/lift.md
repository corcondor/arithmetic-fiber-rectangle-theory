# A local analytic test for the original single bracket

Original idea by Yuta Shibahara. Research developed jointly with AI.

Use the [series and conventions](method.md) and fix an odd prime $p$. Write $\nu=\nu_p$, $\nu(0)=\infty$,

$$
 f(i)=2i^2(i+1),\quad K=W^3/x^2=\sum_{i\ge1}k_ix^i,\quad
 \beta_i=\frac{[x^i]B}{i+1},\quad S_m=\frac{L_m}{4^{m-1}(m-1)!}.
$$

All $k_i,\beta_i$ are integral at $p$. For the second assertion put $V=W\partial W$ and use $B=\partial(W^2\partial V-V^2/2)$.

## 1. Statement

Choose $s\ge0$, $P=p^{s+1}$ and $1\le r<P$ with $\nu(f(r))=s$. Write $m=r+qP$ with $q\ge0$. These progressions partition the positive integers as $s,r$ vary. Start with $z_0(m)=1$ and define

$$
 c_d(m)=\sum_{i<d,\ i\ge0} k_{d-i}z_i(m),\qquad
 z_d(m)=\frac{f(m-d)}{d}\,c_d(m)\quad(d\ge1).
$$

For computing $c_P(r)$ one may continue this recursion past $r$. All terms with $d<P$ are integral at $p$. The single hypothesis of the following theorem is

$$
                        c_P(r)\not\equiv0\pmod p. \tag{1}
$$

For $s=0$ this is exactly the condition $\lambda_p(r)\ne0$, since $\lambda_p(r)=-4 f(r)c_p(r)$.

**Theorem.** The numbers $p^q q!\,z_{qP}(m)$ are units. There exists a power series $F(X)=\sum_{d\ge0}a_d X^d$ with $a_d\in p^d\mathbb Z_p$ such that

$$
 \begin{aligned}
 F(q)&=\frac{\sum_{d=0}^{m-1}z_d(m)\beta_{m-d}}{z_{qP}(m)}
       =\frac{S_m}{(m+1)z_{qP}(m)},\\
 \nu(L_m)&=\nu((m-1)!)+\nu(r+1)-q-\nu(q!)+\nu(F(q)).
 \end{aligned} \tag{2}
$$

In particular $F(0)=S_r/(r+1)$. For $s=0$ the factorial contribution cancels and $\nu(L_{r+pq})=\nu(F(q))$.

If $F(0)\ne0$, the progression has at most $\nu(F(0))$ integer zeros of $L_m$. More precisely, any distinct nonnegative integer roots $q_i$ satisfy

$$
                      \sum_i(1+\nu(q_i))\le\nu(F(0)). \tag{3}
$$

If $F(0)\equiv0\bmod p$ and $u=(F(1)-F(0))/p\ne0\bmod p$, then a unique $\alpha\in\mathbb Z_p$ satisfies $F(\alpha)=0$, and $\nu(F(q))=1+\nu(q-\alpha)$. Such a root need not be a nonnegative integer.

## 2. Proof by reversing paths and taking ratios

The eigenvector in [the joint recurrence](method.md) is a rational identity before reduction. Applying it at general $m$ yields $S_m/(m+1)=\sum_{d<m}z_d(m)\beta_{m-d}$ with the summation starting at zero.

Write $\mathcal A$ for the ring of series in $J,X$ whose coefficient at total degree $e$ belongs to $p^e\mathbb Z_p$. It is complete for the uniform coefficient metric. Substitution of integral affine forms preserves the ring and does not enlarge this metric. Every element with unit constant term has inverse in $\mathcal A$ by the geometric series after factoring out its constant. Use the analogous ring in one variable too.

Group a path according to the multiples of $P$ it visits. For $l\ge1$ let $A_l(J,X)$ be the sum over increasing paths from $(J-l)P$ to $JP$, with no intermediate multiple of $P$. Each jump of length $h$ contributes $k_h$. At each intermediate distance $d=JP-b$ use the factor

$$
             \frac{f(r+(X-J)P+b)}{JP-b},\qquad
             0<b<lP,\quad P\nmid b.
$$

At the endpoint use $f(r+(X-J)P)/p^s$ in place of the factor with denominator $JP$. These are formal expressions in the two variables. For $v=\nu(b)\le s$, the numerator at an intermediate point is divisible by $p^v$ because $f(r)$ is and $b$ is. Every positive-degree coefficient of degree $e$ has a factor $P^e$. After removing $p^v$, the denominator has unit constant term and linear coefficient in $p\mathbb Z_p$. The endpoint satisfies the same degree estimate. Thus $A_l\in\mathcal A$. Reduction modulo $p$ gives a constant and, in particular, by evaluating at $J=X=1$,

$$
             A_1\equiv (f(r)/p^s)c_P(r)\not\equiv0\pmod p.
$$

For fixed $m=r+qP$ put $Y_j=p^j j!\,z_{jP}(m)$ for $0\le j\le q$. Splitting at the preceding visited multiple and cancelling the endpoint denominator gives $Y_0=1$ and

$$
 Y_j=\sum_{l=1}^j p^{l-1}(j-1)_{\underline{l-1}} A_l(j,q)Y_{j-l},
 \qquad a_{\underline b}=a(a-1)\cdots(a-b+1).
$$

The empty product is one. Reduction shows $Y_j$ is always a unit. We interpolate the ratios, so no interpolation of a varying power of a unit is required. The equation

$$
 R(J,X)=A_1(J,X)+\sum_{l\ge2}
 \frac{p^{l-1}(J-1)_{\underline{l-1}} A_l(J,X)}
      {\prod_{i=1}^{l-1}R(J-i,X)}
 \tag{4}
$$

is a strict contraction on the closed subset of $\mathcal A$ congruent to $A_1$ modulo $p$. Indeed inversion of units is nonexpanding, and each term involving an unknown on the right has a factor $p$. Iteration gives a unique solution there. At integer $j\ge1$ the falling factorial kills all terms with $l>j$. Induction gives $R(j,q)=Y_j/Y_{j-1}$.

To terminate a path let its last visited multiple be $(q-l)P$. Its remaining length $b$ satisfies $0\le b\le r+lP-1$. A jump may cross a multiple of $P$ without visiting it. Define $D_l(X)$ by adding over these lengths all compositions of $b$ for which no positive partial sum is divisible by $P$, with the usual $k$ factors, including the empty path at zero. At each positive partial sum $a$ including the endpoint use the factor

$$
 \frac{f(r+lP-a)}{(X-l)P+a}.
$$

Multiply each path by $\beta_{r+lP-b}$. The same divisibility argument shows $D_l$ belongs to the one-variable ring. The sum

$$
 F(X)=\sum_{l\ge0}
 \frac{p^l X_{\underline l}\,D_l(X)}
      {\prod_{i=0}^{l-1} R(X-i,X)}
$$

belongs to that ring by uniform convergence. At $X=q$ it stops after $l=q$, and the ratio multiplying $D_l$ is $z_{(q-l)P}(m)/z_{qP}(m)$. This proves (2) since $\nu(m+1)=\nu(r+1)$. For $s=0$ use $\nu((m-1)!)=q+\nu(q!)$.

For any root $a\in\mathbb Z_p$, the coefficients of $F(X)/(X-a)$ are $\sum_{j>i}a_j a^{j-i-1}$ at degree $i$, divisible by $p^{i+1}$. Dividing successively by distinct factors then evaluating at zero proves (3). In the simple-slope case $F/p$ is integral and reduces to an affine function of nonzero slope. Each successive digit of its root is uniquely obtained by solving a linear congruence with that slope. The divided difference at any two distinct arguments is a unit, proving the last valuation assertion.

**Correction, 31 December 2026.** The earlier extra restriction $b<P$ excluded paths jumping across an unvisited multiple. The corrected formula above keeps exactly the tails with $P\nmid a$ for each positive partial sum $a$, so the denominator estimates are unchanged. The numerical recurrence already retained these paths. See the [eight direct checks](../twelfth/residues.py) and [their results](../twelfth/residues.txt).

## 3. Consequence for density

Take any finite collection of primes $p\ge5$ with $L_r\ne0$ verified for $1\le r\le p-2$. For $r\notin W_p$ the hypothesis of the theorem holds with $s=0$. Hence only finitely many integer zeros are possible in those classes, including when $r\in U_p$. By the Chinese remainder theorem the upper natural density of all integer zeros is at most

$$
                   \prod_p\frac{2+|W_p|}{p}.
$$

This improves the product with $|U_p\cup W_p|$ for an asymptotic upper density. It does not license discarding the finitely many exceptional integers in a finite-interval proof. For that purpose [the certificate](certificate.md) locates the possible exceptions to high precision. The two structural classes $0,-1$ require $s>0$ for deeper tests. For an explicit application see [the 13-adic layer](thirteen.md).
