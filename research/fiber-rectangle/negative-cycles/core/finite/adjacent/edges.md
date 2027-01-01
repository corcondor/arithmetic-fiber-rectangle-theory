# The two end intervals of the binomial product at adjacent depths

This note develops Yuta Shibahara's question about the actual equal-weight scalar at neighboring depths. ChatGPT derived the argument and checks below. Unrefereed. We use the [dyadic moving exponent, §§2–7](../hamming/dyadic.md) and its [residue calculation](../hamming/residue.py). The comparison uses the depth-dependent exponent of the original scalar. No mark or Lie generator is changed.

## 1. Statement

Write $v=\nu_2$, $v(0)=+\infty$,

$$
 S_n=\frac{L_n}{4^{n-1}(n-1)!},\qquad
 \Lambda(n)=2n^2(n+1)R(n),\qquad
 B_n=\binom{2n-1-\Lambda(n)}{n-1}.
$$

Here $R$ is the analytic residue defined in §3 of the dyadic note. Say the **valuation formula holds at $n$** if

$$
 \boxed{v(S_n)=v(B_n)<\infty.} \tag{1}
$$

In particular $V_n(1)\ne0$ in that case. The older sufficient condition bounded the valuation of the entire product. Here we allow unrestricted valuation in the middle of the product and control the two ends separately.

Fix $a\ge7$, put $q=2^a$, $c=3q/8$ and consider $n=qk+\delta$, where $k$ is positive and odd and $\delta=0,-1$. The following upper relative densities as $k\to\infty$ apply **inside each fixed progression $k\equiv b\bmod M$ of odd modulus $M$**, among odd $k$. In particular the progression may encode any prescribed finite collection of compatible congruences at odd primes, including seven.

| Event | Upper relative density |
|---|---:|
| At least one of $qk,qk-1$ fails (1) | $\le 512\cdot 2^{-c}$ |
| Both fail (1) | $\le 512\cdot 2^{-31c}$ |
| Both fail (1), $a\ge13$ | $\le 512\cdot 2^{-371c}$ |

For example the second bound at $a=7$ is $2^{-1479}$. More generally the bound in the second row can be taken to be $512\cdot 2^{-Jc}$ for **any** prescribed $J$ once $a$ is sufficiently large in terms of $J$. A finite congruence test for the threshold is given below. The density claims concern failure of a precise valuation formula, a larger event than vanishing. They do not sharpen an existing sublinear count of exact zeros in the whole positive integers.

A pointwise form of the result, prior to taking any densities, is in §§3–4. It gives a uniform test on both neighbors and a separation rule on their exceptional indices. It does not rule out every possible zero.

## 2. A bound with different weights at the two ends

The residue calculation gives
$$
 R(0)\equiv33940,\quad R(-1)\equiv36468\bmod 2^{16},
 \qquad R'(-1)\equiv0\bmod64 .
$$
The restricted power series $R$ is integral over $\mathbb Z_2$. Consequently $v(\Lambda(n))=2a+3$ if $\delta=0$ and $a+3$ if $\delta=-1$.

To avoid relying on a small valuation of $B_n$, use the change of coordinate and notation from the dyadic note, $y=1-z$. Its coefficient identity is

$$
 S_n=[z^{n-1}]y^{-n-1+\Lambda(n)}
       \left(\sum_{j\ge0}a_j z^j +\sum_{j\in\mathbb Z}E_j y^j\right),
 \qquad a_0=1.
$$

We need the more asymmetric estimate
$$
 v(E_j)\ge a-5+\omega(j),\qquad
 \omega(j)=\max(3j/16,-3j/8). \tag{2}
$$

Indeed $\omega$ is subadditive. The weighted minimum of $v(F_j)-\omega(j)$ for Laurent series in $y$ is superadditive under products. The static estimates give $v(a_j)\ge j/5$ and hence a nonnegative weighted minimum for $\sum a_j(1-y)^j$. For $U$ the bounds $[-2r-2,5r-1]$ on exponents of digit $r$ give a minimum at least $-1$. For the primitive $I$ the nonzero coefficients satisfy
$$
 v(I_j)\ge (j+2)/5-\log_2 j\quad(j>0),
 \qquad v(I_{-j})\ge (j-2)/2-\log_2 j\quad(j>0).
$$
Subtracting the weights leaves the two lower bounds $j/80+2/5-\log_2 j$ and $j/8-1-\log_2 j$, both greater than $-6$ by elementary minimization. The constant of $I$ is integral up to a factor two. The coefficient $f=2n^2(n+1)$ has valuation at least $a+1$. Thus $fI$ has weighted minimum at least $a-5\ge2$, as does $\exp(fI)-1$ by $v(l!)\le l-1$ for $l\ge1$. Applying the bounds to
$$
 \sum E_jy^j=\sum a_j(1-y)^j
 \left((1-2n(n+1)U)\exp(fI)-1\right)
$$
proves (2). The Laurent series converge coefficientwise at $z=0$ as in the earlier note.

## 3. An exceptional value must be close to one end

Set $\lambda=\Lambda(n)$. For $e=1,2$ let $\sigma_1=-1$, $\sigma_2=1$, and define
$$
 F_{\delta,e}(k)=k-\frac{\Lambda(qk+\delta)}{eq}.
$$

**Necessary condition.** If (1) fails, then for some $e\in\{1,2\}$ and positive odd $j$,
$$
 \boxed{v\big(F_{\delta,e}(k)-\sigma_e j\big)\ge cj-6.} \tag{3}
$$
Here $e=1$ means the end $n+i$ with $i=qj-\delta$, and $e=2$ means $2n-i$ with $i=2qj+2\delta$. In either case $1\le i\le n-1$. In particular $j<k$. This test is finite at each input.

**Proof.** If $B_n=0$, a factor $n+i-\lambda$ vanishes with $1\le i<n$, so we can directly use the left end. Otherwise divide the binomial expansion by $B_n$. The static term with $a_\ell$ has multiplier
$$
 \prod_{i=1}^{\ell}\frac{n-i}{2n-\lambda-i}\quad(1\le\ell<n).
$$
For $E_\ell$ and $E_{-\ell}$ with $\ell\ge1$ the two multipliers are
$$
 \prod_{i=1}^\ell\frac{n+1-\lambda-i}{2n-\lambda-i},\qquad
 \prod_{i=1}^\ell\frac{2n-1-\lambda+i}{n-\lambda+i}.
$$
If $\ell>n-1$, first cancel the overlapping intervals in these last two products. The denominators then use $i=1,\ldots,n-1$ only. Both numerator and denominator in each reduced product run over intervals of equal length with consecutive terms. The product valuation is bounded below by the negative of the **largest single denominator valuation**. Indeed at each power of two the counts of divisible terms differ by at most one and above the largest denominator valuation no negative contribution remains.

The terms with $1\le\ell<q/2$ have strictly positive relative valuation by the short-product calculation in §4 of the dyadic note, which uses no bound on $v(B_n)$. The term $E_0$ does too. Thus failure of (1) implies some $\ell\ge q/2$ and some $i\le\min(\ell,n-1)$ with
$$
 \begin{array}{ll}
 v(n+i-\lambda)\ge a-5+3\ell/8 &\text{for the negative shifts},\\
 v(2n-i-\lambda)\ge a-5+3\ell/16 &\text{for the positive shifts},\\
 v(2n-i-\lambda)\ge \ell/5 &\text{for the static terms}.
 \end{array}
$$
All lower bounds exceed $a+1$ for $a\ge7$. In the first case $i+\delta=qj$ with $j$ odd, and in the last two $i-2\delta=2qj$ with $j$ odd, by comparing valuations. In all cases $j>0$. For the static terms now $\ell\ge i\ge2q-2\ge80(a-5)$, so their lower bound is at least $a-5+3\ell/16$ as well. Substituting each $i$ and using integral valuations gives $v(n+i-\lambda)$ or $v(2n-i-\lambda)$ at least $a-5+cj$. Division by $eq$ proves (3). The exact zero of a binomial factor satisfies the same conclusion with infinite precision.


Each $F_{\delta,e}$ is an isometry on odd $k$ and induces a permutation of odd residues modulo every $2^b$. Indeed for $T=qk$,
$$
 F_{0,e}(k)=k(1-T A_e(T)),\qquad F_{-1,e}(k)=k(1-P(T)/e),
$$
where
$$
 A_e(T)=2(1+T)R(T)/e,\qquad P(T)=2(T-1)^2 R(T-1).
$$
The multipliers are odd, and their differences at $k,k'$ are divisible by $q(k-k')$ in $\mathbb Z_2$. Thus the change in $F_{\delta,e}$ has valuation exactly $v(k-k')$. For each $j$, (3) specifies one odd residue class. For $e=1$ the preceding proof actually gives one extra digit, $cj-5$.

## 4. A simultaneous failure at the two neighboring depths

Suppose both $qk$ and $qk-1$ fail (1), and select any witnesses $(e,j)$ and $(o,l)$ respectively from (3). Put
$$
 D_{e,o}(T)=\frac{1-P(T)/o}{1-T A_e(T)},\quad
 d_o=1-\frac{2R(-1)}o,\quad
 (\rho_{e,o})_{e,o=1,2}=
 \begin{pmatrix}3&4\\2&2\end{pmatrix}.
$$
Then there is an **exact valuation condition**
$$
 \boxed{ v(\sigma_o l-d_o\sigma_e j)=a+\rho_{e,o}.} \tag{4}
$$
This condition relates integers from two different binomial products. In particular a fixed pair of witnesses and choices of ends can occur at at most one dyadic exponent $a$.

To see this, $P'(0)=-4R(-1)+2R'(-1)$, so
$$
 D'_{e,o}(0)=-P'(0)/o+d_o A_e(0)
     \equiv \begin{pmatrix}56&48\\4&44\end{pmatrix}_{e,o}\pmod{64}.
$$
All Taylor coefficients of $D_{e,o}$ at zero are integral by the unit constant denominator. Hence $v(D_{e,o}(T)-d_o)=a+\rho_{e,o}$ for $T=qk$. The quotient of the two approximations in (3) differs from $D_{e,o}(T)$ by a term of valuation at least $c-6>a+4$. Both approximate entries are odd, so this proves (4).

For a lower bound $a\ge a_0$, a finite check is to reduce (4) modulo $2^{a_0+\rho_{e,o}}$, or to any smaller available precision. The [check](edges.py) uses $\min(16,a_0+\rho_{e,o})$ bits, examines the odd residues of $j$ and takes the least possible positive $l$ in its class. The minima of $\max(j,l)$ over the four choices of ends are at least 31 for $a_0=7$ and 371 for $a_0=13$. The exact valuation in (4) gives more than these finite tests. For any $J$ there are only finitely many possible choices with $\max(j,l)<J$. Each permits at most one $a$, with none if the difference on the left is zero. Consequently the minimum possible $\max(j,l)$ tends to infinity with $a$.

## 5. Counting the tests uniformly in a fixed progression

The union in (3) contains unboundedly many classes. Summing the densities of individual classes alone would not justify an upper density for this union. Here is a separate estimate for the tail. Fix $q$ and $M$. Let $k\le K$ and $H=qK$. Split the witnesses at $cj-6=5\log_2(2H)+10$. For witnesses **above** this threshold, there is an integer $b$ in $(n,2n)$ with
$$
 v(b-\Lambda(n))>5\log_2(2H)+10 .
$$

For each $\delta$ separately take
$$
 A=\max(a,\lceil(2\log_2 H+5)/3\rceil).
$$
There cannot be three distinct such $n$ in one class modulo $2^A$. Otherwise form the determinant with rows $(1,n,b)$. With $\Lambda(n)$ in place of $b$ it is the Vandermonde product times a second divided difference. For $n\equiv\delta\bmod q$ the latter has valuation 3 at $\delta=0$ and 4 at $\delta=-1$: indeed $\Lambda''(0)/2=2R(0)$ and $\Lambda''(-1)/2=2(R'(-1)-2R(-1))$. The higher terms in the Taylor expansion at $\delta$ contribute multiples of $2^a$ because the divided difference of a monomial of degree at least three is an integral homogeneous polynomial of positive degree in the three offsets. This follows by applying the divided difference to $(1-tx)^{-1}$ and comparing powers of $t$.

The analytic determinant therefore has valuation between $3A+3$ and $3\log_2 H+4$, since all three nonzero differences have absolute value at most $H$. Restoring the integers $b$ does not change that valuation by the precision above and linearity in the final column. But this would give a nonzero integer of magnitude at least $2^{3A+3}$ and at most $12H^2$, impossible. Thus the tail contributes $O_q(K^{2/3})$ integers.

Below the threshold there are only $O_q(1+\log K)$ classes. For fixed $(\delta,e,j)$ the intersection with the prescribed odd progression has relative density $2^{1-p}$, $p=cj-6+\mathbf1_{e=1}$, with a counting error of at most a constant by coprimality. For either depth to fail, sum over both $\delta$, both ends and all positive odd $j$. For both to fail, §4 permits restricting the same sum to $j\ge J$, where $J=31$, or $371$ if $a\ge13$, or any fixed $J$ for $a$ sufficiently large. Either way the resulting upper relative density is bounded by
$$
 \frac{384}{1-2^{-2c}}\,2^{-cJ} <512\,2^{-cJ}.
$$
Use $J=1$ for the single-failure union. This proves the claims in §1, including the adjacent bound. None of these statements infers that an individual input in the surviving classes vanishes.

## Checks

The Python 3.10+ script uses no external packages. It recomputes the finite residues and verifies the four end orientations. The proof uses the analytic estimates of the earlier note, not any finite spreadsheet of zeros.

~~~sh
python3 -B edges.py | diff -u edges.txt -
~~~

