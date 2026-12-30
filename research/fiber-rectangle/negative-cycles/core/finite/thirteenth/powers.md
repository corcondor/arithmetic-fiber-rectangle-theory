# Unbounded cofactors with restricted prime support, and 469 tests for the exceptional root

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Write $L_m$ for the integer of the original single bracket. A positive integer is $B$-smooth when every prime factor is at most $B$. This includes 1. We bound the primes, allowing arbitrary multiplicities.

## 1. Three uniform exclusions

**Theorem.** The following statements hold without an upper bound on $m$.

1. If $m$ is 2609-smooth then $L_m\ne0$.
2. If $m+1$ is 1129-smooth and $11\mid m+1$ then $L_m\ne0$.
3. If $m+1$ is 2707-smooth and $11\nmid m(m+1)$ then $L_m\ne0$.

Consequently for every $h\ge1$,
$$
 \boxed{\begin{aligned}
 L_{c11^h}&\ne0 &&\text{for every 2609-smooth } c,\\
 L_{c11^h-1}&\ne0 &&\text{for every 1129-smooth } c .
 \end{aligned}}
$$
For instance $c=2^A3^B5^C7^D$ is allowed for arbitrary nonnegative exponents. In both statements one can also multiply $c$ by $z^{60}$ for any positive $z$ coprime to every prime in the tables used below, including 11 and 14407. In the first statement $z^2$ already suffices. The [previous bound](../twelfth/cofactor.md) for every $c\le10^{56}$ and the present result complement one another. Neither covers arbitrary $c$.

### Necessary residues and their parity

Assume $L_m=0$. The [finite theorem](../twelfth/parity.md) makes $m>10^{740}$. Let $e=m\bmod2$ and use all primes $5\le q\le10000$ plus the good prime 14407 checked in [the earlier verification](../eleventh/sieve.py). For the two sets $U_q,W_q$ of initial and multiplier roots in the [prime tables](../eighth/method.md), put
$$
 S_q=U_q\cup\{r\in W_q:q<11\ \text{or}\ r\not\equiv e\bmod2\
                         \text{or}\ \delta_2(q,r)=0\}.
$$
Then $m\bmod q\in\{0,-1\}\cup S_q$. Indeed the [prime-step formula](../fifth/scalar.md) first restricts the residue to $\{0,-1\}\cup U_q\cup W_q$. At an omitted residue of $W_q$, we have $q\nmid L_r$, $\delta_1=0$, $\delta_2\ne0$ by [the direct scan](scan.md), and $2q\mid m-r$. The [parity lemma](../twelfth/parity.md) rules out a zero in this entire progression. This test is applied separately at each residue, even when other residues of $W_q$ remain possible.

### Character matrices

For $d\mid q-1$ choose a generator $g$ of the group of $d$th roots of unity modulo $q$. For $q\nmid x$ define $\chi_{q,d}(x)\in\mathbb Z/d$ by
$$
 x^{(q-1)/d}=g^{\chi_{q,d}(x)}\pmod q.
$$
This additive notation for a multiplicative character gives zero exactly on $d$th powers. The code uses $d=2,3,4,5$ only and checks the order of $g$. The columns for a smooth positive integer $y=m+t$ are the primes $p\le B$ except that 2 is omitted if $y$ is odd. Its vector of exponents is $v$. Take rows only at $q>B$, so $y$ is a unit there. A row consists of $\chi_{q,d}(p)$ over those columns. Its product with $v$ gives $\chi_{q,d}(y)$.

For $y=m$ take $B=2609,d=2$. Retain $q$ if every $r\in S_q$ has the same quadratic character as $-1$. Append $\chi_{q,2}(-1)$ as a final column. The vector $(v,-1)$ must lie in the kernel. The verified full column rank gives a contradiction. An added square coprime to the test primes contributes zero to every row.

For $y=m+1$, suppose inductively that $y$ is an $N$th power, starting with $N=1$. Retain $q>B$ with $d\mid q-1$ for which every $r+1$ with $r\in S_q$ that is an $N$th power modulo $q$ is also a $d$th power. The structural residue $m=0\bmod q$ gives $y=1\bmod q$, while $m=-1\bmod q$ is impossible. Now $v$ belongs to the kernel modulo $d$. Full column rank over the field of order $d$ gives $v=0\bmod d$ for prime $d$. For $d=4$, full rank modulo 2 gives an odd maximal minor, invertible modulo 4. Therefore $y$ is an $\mathrm{lcm}(N,d)$th power. An additional factor $z^{60}$ coprime to the test primes preserves this induction since every $d$ divides 60.

| Tested integer | $B$ | $N$ | $d$ | Even $m$, rows / columns / rank | Odd $m$, rows / columns / rank |
|---|---:|---:|---:|---:|---:|
| $m$, augmented |2609|1|2|381 / 380 / 380|392 / 379 / 379|
| $m+1$ |2707|1|2|420 / 393 / 393|407 / 394 / 394|
| $m+1$ |1129|2|4|360 / 188 / 188|362 / 189 / 189|
| $m+1$ |1129|4|3|354 / 188 / 188|341 / 189 / 189|
| $m+1$ |1129|12|5|191 / 188 / 188|189 / 189 / 189|

If $11\nmid m(m+1)$, an integer zero would have $m\equiv6\bmod11$ by [the exceptional-branch theorem](../eleventh/exception.md). But $m+1\equiv7\bmod11$ is not a square. This proves the third assertion after the first square test on $m+1$.

If $m+1$ is 1129-smooth, all four tests on $m+1$ apply and force $m+1$ to be a perfect 60th power. When $11\mid m+1$, this gives
$$
 h=\nu_{11}(m+1)\equiv0\bmod20,\qquad (m+1)/11^h\equiv1\bmod11
$$
by Fermat's theorem. On precisely this layer the [20-row table](../twelfth/minus.txt) and [its proof](../twelfth/minus.md) allow only the first unit digit 9 at a zero. This contradicts the digit 1. It completes the proof.

## 2. Every known prefix of a putative integer root

For the root $\alpha$ let $u_b=\alpha\bmod11^b$ in the least nonnegative convention, $0\le b\le512$. These 513 prefixes have 469 distinct values by [the verified lift](../twelfth/root.txt).

**Necessary condition.** If $\alpha$ is a nonnegative integer, every $\alpha-u_b$ has a prime factor larger than 1100 occurring to an odd exponent. We may choose the factors so that distinct prefixes in any interval of eleven consecutive digit positions have distinct factors. In particular the first eleven prefixes are distinct. This gives at least eleven distinct primes across their tails. A single tail need not have eleven such factors.

**Proof.** At an integer root we would have $m=17+22\alpha>10^{819}$ by [the finite theorem](../twelfth/parity.md), so all these tails are positive. For a distinct prefix $v$ take its last position $b$ and set $a=17+22v$. Form the set $P$ consisting of all primes through 1100 and all prime divisors of
$$
 (u_j-v)/11^b,\qquad b<j\le\min(b+10,512).
$$
These blocks are positive integers below $11^{10}$, so division by primes up to $11^5$ suffices. At primes $q>1100$ outside $P$ take $R_q=\{0,-1\}\cup S_q$ for odd $m$. Retain only rows where all $x-a$ for $x\in R_q$ have the same nonzero Legendre symbol. Let $w_q$ be this sign in additive notation modulo 2.

For each of the 469 systems, binary elimination produces the equation $0=1$ from the equations
$$
 \sum_{p\in P}\chi_{q,2}(p) v_p=w_q .
$$
If every prime factor of $m-a$ outside $P$ had even exponent, the exponents inside $P$ would solve these equations since $m-a$ is a unit at each retained $q$. Thus some prime outside $P$ occurs to odd exponent, and it divides $\alpha-v$ to the same exponent. It cannot divide a later distinct tail within ten positions since it would then divide the difference included in $P$. Taking the last occurrence of $v$ covers all its previous repetitions as well. This proves the assertion. The 512-digit truncation and these conditions do not exclude a finite expansion with additional digits.

## Reproduction

Run `python3 -B powers.py` and compare [powers.txt](powers.txt). The [verifier](powers.py) uses Python and NumPy for elimination with entries reduced modulo 2, 3 or 5, and binary row elimination for the tails. All calculations are exact. The first rank test on $m+1$ at 2707 also applies when the support is restricted to 1129. No probabilistic assumption on quadratic or higher characters is used.
