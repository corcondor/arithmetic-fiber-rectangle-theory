# A uniform theorem for the two high powers of 11

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

**Theorem.** For every $h\ge1$ and every $1\le c\le10^{56}$ with $11\nmid c$,

$$
\boxed{L_{c11^h}\ne0,\qquad L_{c11^h-1}\ne0.}
$$

In fact the coprimality restriction can be dropped by absorbing all factors of 11 in $c$ into $h$. This theorem has no upper bound on $h$ or on the resulting index. It uses the same unmodified bracket as in [the preceding calculation](../eleventh/exception.md). It is not uniform over arbitrarily large 11-free parts.

## 1. Why a finite calculation covers every exponent

Let $s=0,1$ and $m=c11^h-s$. For a prime $p$ in [the original prime tables](../eighth/method.md), put

$$
D_p=\{0,p-1\}\cup U_p\cup W_p.
$$

By [the prime-step identity](../fifth/scalar.md), $L_m=0$ implies $m\bmod p\in D_p$. Small indices are covered by the [earlier finite bound](../eleventh/sieve.md). Select all primes $5\le p\le10000$ with $11^{14400}\equiv1\bmod p$, exactly 45 primes. Consequently the necessary conditions on $c$ depend only on $s$ and $j=h\bmod14400$:

$$
c\bmod p\in 11^{-j}(s+D_p).
$$

The following two lists supply 19 of the primes. Let $P$ be their product.

* $A=(4801,3457,9601,1801,1117,5851,751,3001,401)$.
* $B=(9001,5281,4001,8641,241,193,7681,631,3361,2689)$.

There are $15552$ choices for $A$ and $18432$ for $B$, giving $4\,127\,824\,281\,600$ assignments per shift when all exponent residues are included. Since $T=10^{56}< P$, each assignment represents at most one possible positive integer $c\le T$. We look only for these small representatives and impose the other 26 conditions on them.

## 2. Certifying the interval without a floating-point comparison

For $d_p\in D_p$ take $v_p$ to be the least nonnegative residue of $11^{-j}(s+d_p)(P/p)^{-1}$ modulo $p$. The Chinese remainder theorem gives

$$
\frac{c}{P}\equiv\sum_{p\in A\cup B}\frac{v_p}{p}\pmod 1 .
$$

Use $Q=2^{64}$, $t_p=\lfloor Qv_p/p\rfloor$, $w=\lfloor QT/P\rfloor$. If the least representative is in $[0,T]$, the integer $\sum t_p$ must lie in the circular interval $[-19,w]\bmod Q$. Indeed the discarded sum is in $[0,19)$. This necessary condition deliberately permits false positives.

Form the left list $a=(-19-\sum_{p\in A}t_p)\bmod Q$ and the right list $b=(\sum_{p\in B}t_p)\bmod Q$. For each sorted $a$, the sorted right list is scanned for every $b$ in $[a,a+w+19]\bmod Q$. A pointer tracks the first $b\ge a$ and never goes backwards. When the interval crosses $Q$, a separate scan from zero includes the entire wrapped part. Ties retain separate indices. [The C++ enumerator](cofactor.cpp) uses unsigned arithmetic modulo $Q$ and 128-bit unsigned arithmetic for the wider comparisons. Each identifier stores the chosen digit in every list in mixed radix. Updating all $v_p$ by $11^{-1}$ moves to the next exponent residue.

[The Python verifier](cofactor.py) reconstructs each exact CRT representative by arbitrary-precision integers. It rejects $c=0$, $c>T$ and $11\mid c$, then checks the additional primes. At eight exponent residues per shift it also compares the whole range $[0,T]$ for the 19 primes against a separate exact-integer CRT calculation without scaling.

| Shift $s$ | In circular interval | In $[1,T]$ with $11\nmid c$ | Remaining pairs $(j,c)$ |
|---|---:|---:|---|
|0|86738|65904|none|
|1|87110|66076|$(0,1)$|

The last pair is genuine as a congruence obstruction to this method. Every selected prime sees $11^h-1\equiv0$ for $14400\mid h$.

## 3. Removing the last pair using the 11-adic calculation

For the remaining possibility $m=11^h-1$ and $14400\mid h$, we have $h\equiv0\bmod20$. In the notation of [the minus-side proof](minus.md) we have $b=1,q=0$. In row 20 of the [full cycle](minus.txt) the **only** nonunit progression is $b=9$. Thus $b=1$ is a unit progression. The remaining pair is impossible, proving the theorem. Using just the total bound of one zero in row 20 would not suffice here.

Run `python3 -B cofactor.py` with GCC or Clang supporting C++17 and unsigned 128-bit integers, and compare [the output](cofactor.txt). Also run `python3 -B minus.py`. The test uses neither an assumed distribution of good primes nor an estimate for the digits of the exceptional root.

## 4. A bound on how a finite expansion could end

Let $u=\alpha\bmod11^{512}$ be the least nonnegative residue in [the root table](root.txt). If $\alpha$ is a nonnegative integer, then $\alpha\ne u$ by [the finite theorem](parity.md). Write

$$
\alpha=u+11^h c,\qquad h\ge512,\qquad c>0,\qquad 11\nmid c .
$$

Then **$c>10^{56}$**. This bound is independent of the number of zero digits between position 511 and the next occupied position. In particular, if there is a last occupied digit, its distance from the first occupied position at or above 512 is at least 53, since $11^{53}<10^{56}$. This counts positions, not the number of nonzero digits.

Indeed an integer root would give $L_m=0$ at $m=17+22u+22\cdot11^h c$. Run exactly the same scan with $s=-(17+22u)$ and replace $(P/p)^{-1}$ by $(22P/p)^{-1}$ in every weight. These inverses exist since all selected primes exceed 3 and none equals 11. In the remaining conditions use $22c11^j-s$ in place of $c11^j-s$. Of 72795 circular candidates, 66205 were positive 11-adic units in range. None passed all 26 remaining primes. Eight direct exact comparisons were performed here as well. This removes a family of possible finite tails of arbitrarily large position. It leaves open tails of arbitrarily large span.
