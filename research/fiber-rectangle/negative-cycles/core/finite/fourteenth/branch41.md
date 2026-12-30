# A direct role for 41 in the integer-zero test

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

This argument puts 41 in the conductor of an auxiliary field using the actual residues of the original repeated bracket. It does not use the Fourier denominator at 41 or assume the conjectured prime exclusion.

## 1. A square forced by two exceptional residues

**Proposition.** Every positive integer zero $L_m=0$ satisfies
$$
 \left(\frac{m-1}{41}\right)=1,\qquad
 \left(\frac{m-1}{127}\right)=-1.
$$

By the [prime-step recurrence](../fifth/scalar.md), the allowed residues of $m$ modulo $q$ at a zero are contained in $0,-1$, the initial zeros $L_r=0\bmod q$ and the multiplier zeros $\delta_1(q,r)=0$, with $1\le r\le q-2$. Directly computing the original interval recurrence and the series $U$ gives empty initial sets for 41 and 127. The multiplier sets are $\{22,38\}$ and the empty set. Thus the full list to be tested is

| $q$ | Possible $m$ modulo $q$ | $m-1$ in the same order | Legendre symbols |
|---:|---|---|---|
|41|$-1,0,22,38$|$-2,-1,21,37$|$+,+,+,+$|
|127|$-1,0$|$-2,-1$|$-,-$|

For 41 the four square roots can be taken as $11,9,12,18$, respectively, since the squares reduce to $39,40,21,37$. At 127, $-1$ is a nonsquare and 2 a square. This proves the proposition.

## 2. A second field for row 1

Put
$$
 D'=-41\cdot127=-5207,\qquad
 \eta(n)=\left(\frac n{41}\right)\left(\frac n{127}\right)=\left(\frac{D'}n\right).
$$
The last equality follows by reciprocity including the sign at 2. Here $D'$ is a fundamental discriminant. The reduced-form count gives $h(D')=56$. Now 41 ramifies, in contrast to its splitting in the [field for the original sign](fields41.md).

**Theorem.** If $L_m=0$, there is a prime $\ell>100000$ inert in $\mathbb Q(\sqrt{-5207})$ with odd $\nu_\ell(m-1)$ and $\delta_1(\ell,1)=0$. For odd $m$ one also has $\ell^2\mid L_{2\ell+1}$.

**Proof.** The proposition gives $\eta(m-1)=-1$, and $m>1$ since $L_1=1$. An inert prime occurs to an odd exponent. As $\eta(2)=\eta(3)=1$, it is at least 5. Formula (5) of [the sampling theorem](sampling.md) applied to the shift 1 rules out $\delta_1\ne0$ and for odd $m$ rules out $\delta_1=0,\delta_2\ne0$. The only first failures in row 1 through 100000 are 7 and 9043. Both have positive $\eta$. The theorem follows.

In $32000<p\le100000$ there are 3092 primes with $\eta(p)=-1$. Of these, 1508 also have $\chi(p)=-1$ for the original sign. All have nonzero first discrepancy in row 1. A putative odd zero therefore requires either a prime with both negative signs satisfying the square divisibility or at least two different primes satisfying it, one of each mixed sign. Indeed, in the absence of the first possibility the counts of odd-exponent prime divisors of each mixed type must both be odd. Nothing forces the two witnesses to coincide.

## 3. What 41 says about an integer representative of the 11-adic root

At $q=41$, the first nonzero discrepancy at 22 and 38 is the second, respectively 27 and 17. Use the [offset theorem](../thirteenth/slopes.md), valid here since $41>(2+1)^2$. Write $m=r+41(e+2T)$ with $e=0,1$. The analytic functions controlling zeros have the following reductions, computed by [the reversed triangular equation](../thirteenth/reductions.py) at $T=0$ and, for $e=1$, also at $T=1$. The polynomial degree bound is $e$.

| $r$ | $e=0$ | $e=1$ | Necessary $T\bmod41$ | Necessary $m\bmod1681$ |
|---:|---:|---|---:|---:|
|22|29|$7+19T$|32|1006|
|38|1|$26+10T$|22|202|

Both linear reductions have nonzero slope, so each entire residue at 41 contains at most one positive integer zero. Even $m$ in these two residues are excluded. This permits at most two integer zeros off $41\mid m(m+1)$.

Let $\alpha\in\mathbb Z_{11}$ be the [unique root of $F_{17}$](../eleventh/exception.md). **Only under the hypothesis that $\alpha$ is an ordinary nonnegative integer**, we may set $m=17+22\alpha$ and conclude $L_m=0$. Substitution gives
$$
 \boxed{\alpha\equiv16,29\pmod{41}
 \quad\text{or}\quad\alpha\equiv427,1613\pmod{1681}.}
$$
These are precisely 84 residue classes modulo 1681. The two classes of modulus 41 come from $m=0,-1$ in that order. The other two are the only remaining candidates from the table. In addition, $11\alpha+8=(m-1)/2$ needs the prime or primes of Section 2, since both signs are positive at 2.

An arbitrary 11-adic integer cannot be reduced modulo 41. This constraint concerns an ordinary representative if one exists. Each fixed finite 11-adic prefix can be combined with every class above by the Chinese remainder theorem. In particular, the new restriction alone cannot disprove integrality.

[Code](branch41.py) and [exact output](branch41.txt) verify the initial and multiplier sets, both offset computations, class number and all the sign comparisons. Run `python3 -B branch41.py` in this directory.
