# Sparse prime pairs in the integer deformation model

Original idea by Yuta Shibahara. Research developed jointly with AI.

This extends the [integer deformation of the triangular operator](../seventh/deformation.md) to sparse prime pairs and to random perturbations that are superexponentially small relative to the original coefficients. The nonlinear differential equation determining the original arithmetic series fixes those coefficients instead. This theorem supplies no distribution estimate for that particular solution.

## 1. A relative law with no lower bound on the number of pairs

Keep the notation of the deformation theorem. Thus $W=x-x^2+\sum_{i\ge3}w_ix^i$ has an arbitrary fixed integer prefix through $h\ge2$, followed by $w_i=a_i+D_i\xi_i$, where $\xi_i$ are independent and uniform on the integers in $[-r_i,r_i]$. The integer centers, positive steps and radii are deterministic and satisfy

$$
 r_i\ge2^i,\qquad |a_i|+D_i r_i\le 2^{C_0 i^2}
$$

for some fixed $C_0$. Assume also that for every sufficiently large prime $p$ all steps $D_i$ with $h<i\le p$ are coprime to $p$. These hypotheses include the previous model $a_i=0$, $D_i=1$, $r_i=2^{i^2}$ and also perturbations preserving any fixed finite list of congruences about the actual coefficients. Put $D=x\partial_x$ and define

$$
 B=(W\partial_x)^3W,\qquad P=D+2\partial_x(W^3\partial_x D),
 \qquad H_1=B,\quad H_{n+1}=(P-n)H_n,\quad L_n=4^{n-1}[x^n]H_n.
$$

Write $Z=\#\{n\ge1:L_n=0\}$, $E_p=\#\{1\le j\le p-2:p\mid L_{p+j}\}$, and

$$
 b_s(z)=\sum_{a=0}^s\binom za\frac{2^{s-a}}{(s-a)!}.
$$

**Theorem.** Fix an infinite deterministic list of prime pairs $(p_i,q_i)$ with $5\le p_i<q_i$, $p_1<p_2<\cdots$ and all endpoints distinct. There is no restriction on $q_i/p_i$ or on the growth of $p_i$. With probability one $Z$ is finite and for every $s,t\ge0$ and every $\epsilon>0$,

$$
 \frac1m\sum_{i=1}^m\binom{E_{p_i}}s\binom{E_{q_i}}t
 = b_s(Z)b_t(Z)+
 O\!\left(m^{-1/2}(\log(2m))^{2+\epsilon}\right).
 \tag{1}
$$

The constant may depend on the realization, the list and the fixed parameters. The same statement holds on any fixed infinite sequence of increasing single primes, with the second factor omitted. Each list is fixed independently of the random coefficients. The probability-one set need not be common to all possible lists.

The empirical law on pairs is the product of two Poisson laws of mean two, both translated by the *same realized* $Z$. Thus, if $Z=0$, the proportion of pairs with two good endpoints tends to $e^{-4}$. If $Z>0$, there are only finitely many good endpoints. With a prefix having no integer zero through $h$, the event $Z=0$ has probability at least $1-2^{-h}$ by the slope bound in Section 4. On this event the single-prime estimates also imply the [four-moment rate criterion](rate.md).

In particular, **if** infinitely many ordinary twin primes exist, their list starting at 5 qualifies. Two pairs could share a prime only through $p,p+2,p+4$, one of which is divisible by 3. Hence almost surely on $Z=0$ the count of good twin pairs divided by the ordinary twin count tends to $e^{-4}$. No asymptotic formula for the ordinary twin count is required. Conversely, a finite list of ordinary twins can yield only finitely many good twins. Neither the infinitude of ordinary twins nor the asserted relative law for the distinguished arithmetic series follows here.

### Size of a perturbation around the original solution

Let $w_i^*$ denote the coefficients of the original solution $W^*=x+(W^*)^2(W^*)'-2xW^*(W^*(W^*)')'$. The recursion for $n\ge2$ is

$$
 w_n^*=-\sum_{\substack{a+b+c=n+1\\a,b,c\ge1}}
 c(2b+2c-3)\,w_a^*w_b^*w_c^* .
$$

The signs alternate by induction. Keeping the term $a=b=1$, $c=n-1$ at each step gives the lower bound

$$
 (n-1)!(2n-3)!!\le |w_n^*|\le16^{n-1}((n-1)!)^4.
$$

For the upper bound use induction, $(a-1)!(b-1)!(c-1)!\le(n-2)!$, fewer than $n^2/2$ terms, and multipliers at most $2n^2$. Then $n^4\le16(n-1)^4$ closes the induction.

In particular for **any fixed positive integer $M$** take $a_i=w_i^*$, $D_i=M(i-1)!$ and $r_i=2^i$, with the entire fixed prefix taken from $W^*$. For each prime $p\nmid M$, all steps through index $p$ are units modulo $p$. This choice satisfies the hypotheses. Its relative error is bounded by $M2^i/(2i-3)!!$, so

$$
 \lim_{i\to\infty}\left|\frac{w_i-w_i^*}{w_i^*}\right|^{1/i}=0.
$$

The coefficients therefore have superexponentially small relative perturbations. They also satisfy $w_i\equiv w_i^*\bmod M(i-1)!$ at every index. Since the operator and seed use integer polynomial operations, $L_n\equiv L_n^*\bmod M$ for every $n$. In particular **every** continuation reproduces all original initial and multiplier root sets on any prescribed finite prime set by taking $M$ divisible by its primes. Each fixed prime power also divides all sufficiently late coefficient differences. These congruences do not control $E_p$ uniformly as $p$ increases. The last perturbed coefficient needed at a new prime is $w_p$, whose step $M(p-1)!$ is a unit if $p\nmid M$.

### Opposite outcomes with identical finite prime data

For the same factorial steps, assume the prescribed prefix has no integer zero. The probability-one result and the positive probability of $Z=0$ give a continuation with limiting good-prime proportion $e^{-2}$. In the same intervals one can also construct deterministically a continuation with $Z=0$ and only finitely many good primes.

Indeed choose the coefficients in increasing order. At a prime index $p>h$, $p\ge5$, $p\nmid M$, impose $\beta_p(1)=0\bmod p$ on the multiplier from [the earlier proof](../seventh/deformation.md). In its composition formula (2), only the composition with the single part $p$ can involve $w_p$. Its contribution is $f(1)k_p$ with $f(1)=4$ and $k_p=3w_p+$ terms involving earlier coefficients. Thus the slope in $\xi_p$ is $12M(p-1)!$, a unit modulo $p$. One residue class suffices, and $[-2^p,2^p]$ contains at least two representatives. At each index $i>h$ at most one integer choice yields $L_i=0$, by the triangular slope in Section 4. Avoid that choice while satisfying the congruence when imposed. Then $1$ belongs to the multiplier zero set at every such prime, so $E_p\ge1$ there. Neither the fixed prefix nor any test modulo $M$ changes.

These opposite outcomes apply to the larger deformation family. They explain why reproducing a finite set of prime data, controlling relative errors and proving nonvanishing of every $L_n$ in that family still leave the role of the original differential equation to be resolved.

As a finite check, [pairs.py](pairs.py) preserves the first six coefficients and uses $M=37182145$, the product of the primes from 5 through 23. The integer operator gives nonzero $L_n$ through 74 with unchanged residues modulo $M$. At 23 both series are good. At 29 the original extra roots are $14,25$ and the deformed roots are $1,23$. The [output](pairs.txt) checks the forced root 1 for every prime from 29 through 73. This checks the deterministic example only.

## 2. A prime-specific cutoff and the conditional field calculation

Fix the orders $s,t$ in (1) and put $d=\max(1,s,t)$. For a prime $p$ put

$$
 h_p=\max\{h,\lceil(100d+100)\log_2 p\rceil\}.
$$

For all sufficiently large $p$ the inequalities $p>(h_p+2)^2$ and $h_p<p-2$ hold. In the notation of [Sections 2 and 5 of the previous proof](../seventh/deformation.md), $E_p=|U_p\cup W_p|$, where $U_p$ consists of initial zeros and $W_p$ of multiplier zeros. Only coefficients through $w_p$ are needed. Restrict both sets to indices $j>h_p$ and set

$$
 Y_p=|U_p^{(h_p)}|+|W_p^{(h_p)}|,\qquad
 F_{p,a}=\binom{Y_p}a,\qquad \mu_a=2^a/a!.
$$

The sum counts common roots twice. This convention allows the direct use of the mixed factorial moments. Under the uniform field law on coefficients $h_p<i\le p$, with an arbitrary prescribed prefix through $h_p$, equation (8) in the previous proof and Vandermonde's identity give

$$
 \mathbb E_{\mathrm{field}} F_{p,a}=\mu_a+O_d(h_p/p)
 \qquad(0\le a\le 8d).
 \tag{2}
$$

The implied constant is uniform in the prefix and its length under the displayed size condition. In particular the exceptional pivots satisfying $j^2=-1\bmod p$ lie beyond $h_p+1$. The high-coefficient rank estimates depend only on the fixed orders.

**Conditioning on smaller primes.** Let $Q$ be the product of at most three distinct primes less than $p$, possibly $Q=1$. Condition on the ordinary integer coefficients through $h_p$ and on the residues modulo $Q$ of each subsequent coefficient through $p$. For each remaining index $i$ the conditional constraint fixes $\xi_i$ in one residue class modulo $Q/\gcd(Q,D_i)$. The possible values of $w_i$ thus form a progression of step $D_iQ/\gcd(Q,D_i)$ containing at least $2^i/Q$ terms for all sufficiently large $p$. Conditional independence across indices is preserved. The step is prime to $p$, so one complete period of length $p$ is uniform modulo $p$. Hence the total variation distance of the joint reductions from independent uniform field coefficients is at most

$$
 pQ\sum_{i>h_p}2^{-i}\ll p^{4-(100d+100)} .
$$

This bound is uniform on conditioning events of positive probability. As $F_{p,a}\le(2p)^{8d}$ for $a\le8d$, (2) remains valid for conditional expectations in the integer model. In particular $Y_p$ has uniformly bounded moments through order $8d$, using the binomial basis, with finitely many small primes absorbed into the constant.

## 3. Eliminating large endpoints in descending order

For any at most four distinct primes and assigned orders $0\le a\le d$, in an expectation of a product of $F_{p,a}$ factors we may replace every factor with prime $p\ge y$ by $\mu_a$ at total additive cost

$$
 O_d(\rho(y)),\qquad \rho(y)=\log(2y)/y .
 \tag{3}
$$

To see this, condition as above at the largest remaining prime $p$, using the product of all smaller remaining primes as $Q$. Their factors are measurable under this conditioning, since each uses only coefficients through its own prime reduced modulo that prime. By (2) the error after expectation is $O_d(\rho(p))$ times the expected product of the smaller factors. This product has bounded expectation by Hölder's inequality and the moment bounds. Iterate until all remaining primes are below $y$. The same argument works if the endpoints of different pairs interlace or are arbitrarily far apart.

Write $V_i=F_{p_i,s}F_{q_i,t}$ and $\mu=\mu_s\mu_t$. For $i<j$, apply (3) at $y=p_j$ in the expansion of $\mathbb E[(V_i-\mu)(V_j-\mu)]$. Both factors of $V_j$ become their constants, as does the factor at $q_i$ whenever $q_i>p_j$. The main terms cancel, giving

$$
 |\mathbb E[(V_i-\mu)(V_j-\mu)]|\ll_d\rho(p_j).
$$

The diagonal second moments are bounded by Hölder. For any interval $I\subseteq[1,M]$ the second moment of $\sum_{i\in I}(V_i-\mu)$ is therefore $O_d(|I|\log(2M))$, since $p_j\ge j$ and $j\rho(p_j)\ll\log(2j)$. The proof with one factor at each index is identical.

Take $M=2^k$. Every prefix of $[1,M]$ is a disjoint union of at most $k+1$ intervals from the dyadic partitions of this range. By Cauchy--Schwarz the maximum squared prefix sum is at most $k+1$ times the sum of squares of all interval sums over all $k+1$ partitions. Thus its expectation is $O_d(M(k+1)^3)$. Markov's inequality with threshold $M(k+1)^{4+2\epsilon}$ and the first Borel--Cantelli lemma give almost surely

$$
 \sum_{i\le m}(V_i-\mu)=O\!\left(\sqrt m(\log(2m))^{2+\epsilon}\right)
$$

at all $m$, by the next dyadic cutoff. This also holds for all smaller orders.

## 4. Recovering the low indices and removing overlap

First $Z$ has moments of every fixed order. Conditional on earlier coefficients, for each $j>h$ at most one choice of $w_j$ produces an integer zero, since its slope in $L_j$ is $4^{j-1}(j-1)!(j+1)(j^2+1)$. The probability of a zero beyond $r\ge h$ is at most $\sum_{j>r}2^{-j}=2^{-r}$. This controls the tail of $Z$ as well.

**A height bound.** Uniformly over all continuations of the fixed prefix, for $L_j\ne0$,

$$
 \log_2|L_j|\ll_{h,C_0}j^2,
 \tag{4}
$$

where the constant may depend on the prescribed coefficients. Indeed, give $w_i$ weight $i-1$. In the seed the coefficient of $x^\ell$ has weight $\ell-1$. The transition from degree $i$ to $\ell>i$ in $P$ has weight $\ell-i-1$, and diagonal transitions have weight zero. Thus each monomial of $L_j$ has total weight at most $j-1$. For the factors with indices $i\ge2$, counted with multiplicity, $\sum i^2\le(j-1)^2+3(j-1)$ by writing $i=(i-1)+1$. Fixed prefix values contribute at most another $O_h(j)$ bits. Finally the sum of absolute polynomial coefficients of $L_j$ is at most $(C_1 j^6)^j$ for an absolute $C_1$. In degrees through $j$ the seed has at most $j^3$ summands per coefficient with derivative factors bounded by $j^3$. Each row of $P-r$ for $r<j$ has at most $j$ entries with at most $O(j^2)$ cubic summands per entry and factors $O(j^3)$. Include $4^{j-1}$ in the constant. This proves (4).

Write $A_p$ for the event $E_p\ne Z+Y_p$. First consider a low initial index $j\le h_p$ with $L_j\ne0$ divisible by $p$. By (4) this is impossible for $j\le u_p=\lfloor c\sqrt{\log p}\rfloor$ with a sufficiently small constant $c>0$. For $u_p<j\le h_p$ the slope in $w_j$ is a unit modulo $p$ for large $p$, since $p>(h_p+2)^2$. The same holds for the slope in $\xi_j$ by the hypothesis on $D_j$. Conditional on preceding coefficients the chance of divisibility is at most $1/p+2^{-j}$. Summing gives $O_d(h_p/p+2^{-u_p})$.

All remaining possible errors have total probability $O_d(h_p/p)$. A zero beyond $h_p$ has probability at most $2^{-h_p}$. Any given multiplier vanishes with probability at most $1/p+2^{-p}$ conditional on coefficients through $p-1$, because the $w_p$ direction has nonzero slope by (3) of the previous proof and $p\nmid D_p$ for all sufficiently large $p$. This controls the $h_p$ low multipliers. The overlap of the high sets has probability $O_d(1/p)$ by conditioning the same way, since the high initial set is determined before $w_p$ and its expected size is bounded by $\mathbb E Y_p$.

It follows that $E_p$ has uniformly bounded moments through order $8d$. On $A_p$ use $E_p\le Y_p+h_p$ and $h_p^{8d}\Pr(A_p)=O_d(1)$, since $2^{-u_p}$ beats any inverse power of $\log p$. Elsewhere use $Z+Y_p$.

**Averaging the low-index errors on arbitrarily sparse primes.** For any set $\mathcal P$ of at most $2M$ primes put $R=\max(h,\lceil4\log_2(2M)\rceil)$. Among all nonzero $L_j$ with $j\le R$, at most $O(R^3)$ distinct primes divide even one of them, by (4). This bound holds for every realization. At indices $R<j\le h_p$ the bound $1/p+2^{-j}$ above gives a sum at most $h_p/p+2^{-R}$ for each sufficiently large prime. Therefore

$$
 \sum_{p\in\mathcal P}\Pr(A_p)
 \ll_d R^3+M2^{-R}+1+\sum_{p\in\mathcal P}\frac{\log(2p)}p
 \ll_d (\log(2M))^3 .
 \tag{5}
$$

The last step uses that the $i$th smallest prime in the set is at least $i$ and $\log(2p)/p$ decreases for $p\ge5$. In particular, no upper bound on the largest prime is needed.

For a pair, let $\Delta_i$ be the absolute difference between the target product in (1) and its replacement using $Z+Y_p$ at both endpoints. It vanishes outside $A_{p_i}\cup A_{q_i}$. Its fourth moment is uniformly bounded by Hölder and the $8d$ moment bounds. Thus by Hölder applied to the probability space and the sum over indices,

$$
 \sum_{i\le M}\mathbb E\Delta_i
 \ll_d M^{1/4}\left(\sum_{i\le M}(\Pr(A_{p_i})+\Pr(A_{q_i}))\right)^{3/4}
 \ll_d M^{1/4}(\log(2M))^{9/4}.
$$

Markov's inequality and Borel--Cantelli along powers of two show that the actual sum of the $\Delta_i$ is $O(\sqrt m)$ almost surely through $m$ pairs, by monotonicity.

Finally expand both $\binom{Z+Y_p}s$ and $\binom{Z+Y_q}t$ by Vandermonde's identity. For each realization with finite $Z$ the factors involving $Z$ are fixed, so Section 3 gives (1). Intersect the probability-one events for the countably many orders and positive rational $\epsilon$.

## 5. Passage from moments to frequencies

For completeness, the empirical pair measures are tight by their bounded first moments. Any subsequential probability limit has the moments in (1) by uniform integrability, using bounded higher moments. For a pair $(U,V)$ with this limit law and real $a,b\ge0$, the binomial expansions and monotone convergence give

$$
 \mathbb E(1+a)^U(1+b)^V
 =(1+a)^Z(1+b)^Z\exp(2a+2b).
$$

Thus the joint probability generating function is entire, and the identity extends in both variables by the one-variable identity theorem applied twice. Evaluating at $a=b=-1$ gives mass $e^{-4}$ if $Z=0$ and zero if $Z>0$. This determines all the probabilities and hence the full empirical limit. The moment rate in (1) is for each fixed order. No matching rate for the frequency of twin pairs with two good endpoints is asserted.
