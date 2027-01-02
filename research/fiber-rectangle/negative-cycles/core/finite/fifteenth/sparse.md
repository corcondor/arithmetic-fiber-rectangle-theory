# How many nonzero digits must a zero have?

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Let $L_m$ be the integer for the single bracket $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ in the [interval convention](../fourth/intervals.md), and $w(x)$ the number of nonzero digits in the ordinary base-eleven expansion of a nonnegative integer. Let $u$ be the least residue of the [exceptional root](../eleventh/exception.md) $\alpha$ modulo $11^{512}$ from [the certified lift](../twelfth/root.md).

**Theorem (finite computation with unbounded exponents).**

1. If $\alpha$ is an ordinary nonnegative integer then $w(\alpha-u)\ge10$.
2. For every $m\ge1$, if $w(m)\le8$ or $w(m+1)\le3$ then $L_m\ne0$.

In particular a terminating root must have at least ten occupied positions at or above position 512, numbering from zero. The certified first 512 digits have 468 occupied positions, so such a root must have at least 478 in total. The [earlier bound on the span](../twelfth/cofactor.md) allows two nonzero digits very far apart. The new test counts occupied positions even with arbitrary gaps. It does not rule out dense finite expansions or prove universal nonvanishing.

## 1. Required residues

Every hypothetical zero has $m>10^{740}$ by [the parity bounds](../twelfth/parity.md). For each auxiliary prime $p$ use the [two tests](../eighth/method.md), with $U_p$ the initial roots and $W_p$ the first discrepancy roots among $1,\ldots,p-2$. By [the unit test](../eighth/lift.md), a zero needs

$$
m\bmod p\in D_p=\{0,p-1\}\cup U_p\cup W_p.
$$

Use the following primes, selected by $11^H\equiv1\pmod p$ at the first indicated period among the four.

| $H$ | New primes |
|---:|---|
|12|5, 7, 13, 19, 37, 61, 1117|
|24|7321|
|48|17, 97, 241, 1777|
|240|31, 41, 3121, 3221, 5281|

For assertion 1, a nonnegative integer root gives an odd zero at $m=17+22\alpha$. Hence $x=\alpha-u>0$ by the size bound. At $p\ge11$ remove from $W_p$ every odd $r$ with $\delta_2(p,r)\ne0$, keeping $U_p$ unchanged. Indeed if $p\mid m-r$ then $2p\mid m-r$, so for $r\notin U_p$ the [second discrepancy lemma](../twelfth/parity.md) gives a finite valuation. For $x$ the required sets are therefore $(D_p-17-22u)/22$ modulo each $p$, using these reduced $D_p$. All divisors 22 are units here.

For assertion 2 use the original $D_p$ for $x=m$ and $D_p+1$ for $x=m+1$. No parity test is used.

## 2. Folding and lifting the exponents

For a cap $K\le9$, test all sums

$$
x=\sum_{j=1}^n a_j11^{e_j},\qquad
0\le n\le K,\quad 1\le a_j\le10,\quad e_j\ge0.
$$

The empty sum is retained for accounting. At a given period $H$ retain the multiset of pairs $(e_j\bmod H,a_j)$. Exponents may coincide after reduction even if they were distinct. Merging coefficients into canonical digits at intermediate stages could lose later lifts.

Put $M=11^{12}-1$. The Chinese remainder theorem gives all $y\in[0,M)$ passing the first seven prime tests on $x\bmod M$. Let $y_i$ be its twelve base-eleven digits. At period 12 let $x_i$ be the sum of coefficients assigned to position $i$. Enumerate the cyclic carries

$$
x_i+c_{i-1}=y_i+11c_i,\qquad c_{-1}=c_{11}.
$$

These are necessary, since $c_{11}=(\sum x_i11^i-y)/M$ is a nonnegative integer, and ordinary carrying after adding this integer at position zero produces $y+11^{12}c_{11}$. Conversely the equations give the required congruence by summing with weights $11^i$. We have $11\max c_i\le10n+\max c_i$, hence every carry is at most $n$.

It is safe to skip $w(y)>K$. A nonzero $y_i$ at a position with $x_i=0$ forces a positive incoming carry and a zero outgoing carry, since $n<11$. There are at most as many such positions as starts of positive carries with zero incoming carry, by cyclicity. Each start needs $x_i\ge11$ and hence at least two terms. The extra terms pay for all positions just counted, proving $w(y)\le n$.

Fix the incoming carry at position zero. For each transition from $c$ to $d$ at position $i$ the required sum is $s=y_i+11d-c$. Discard negative sums. A backwards recursion computes the minimum remaining term count using cost $\lceil s/10\rceil$, requiring the last carry to equal the initially fixed one. In the forward recursion use this minimum to prune. For every feasible count between $\lceil s/10\rceil$ and $s$, take all unordered partitions of $s$ into that many parts between 1 and 10. This includes the empty partition at zero.

For a lift $H\to H'$ replace each exponent residue $b$ independently with $b+jH$, $0\le j< H'/H$. Identical pairs can be lifted in nondecreasing order because their permutations are immaterial. Test only the new primes. This inductively covers every multiset including those with repeated pairs. The largest modulus explicitly formed is $11^{12}-1<2^{42}$, all prime products in the initial enumeration divide this modulus, and lifted modular sums are below $9\cdot10\cdot10000$.

## 3. Results

The counts below exclude the empty sum and include all multiplicities $1\le n\le K$. Each column describes the number of surviving multisets after testing all primes through that period.

| $x$ | $K$ | 12 | 24 | 48 | 240 |
|---|---:|---:|---:|---:|---:|
| $\alpha-u$ | 9 | 7,943,526 | 3,181,623 | 85 | 0 |
| $m$ | 8 | 1,044,137 | 287,066 | 8 | 0 |
| $m+1$ | 3 | 26 | 21 | 21 | 21 |

The first two rows settle the corresponding exclusions. For the last row read the [full output](sparse.txt), where each survivor is a sequence of exponent residue and coefficient pairs. Either the sole pair is $(0,1)$ or every exponent residue belongs to $\{238,239\}$. Apply this to the **ordinary** digits of $m+1$. In the first case $m+1=11^h$ with $240\mid h$. The value $h=0$ gives $m=0$, excluded. For $h>0$ the unit digit after dividing by $11^h$ is 1, whereas [row 20 of the layer table](../twelfth/minus.txt) requires 9. In the second case $h=\nu_{11}(m+1)$ is the least actual exponent, hence $h\equiv18,19\pmod{20}$. Both rows exclude all zeros by [the layer theorem](../twelfth/minus.md). This proves assertion 2.

## 4. Reproduction

Run `python3 -B sparse.py` with C++17 and assertions enabled. The [driver](sparse.py) reads the earlier [prime and discrepancy tables](../thirteenth/scan.py) and the [root table](../twelfth/root.txt). The [enumerator](sparse.cpp) prints counts for $n=0,1,\ldots,K$ in each period row. The argument `quick` lowers the caps to 7, 6 and 3. These are exhaustive integer calculations relative to the cited certificates. They use no conjecture on the distribution of auxiliary primes.

## 5. The stronger tail bound using all 768 digits

Let $v$ be the least residue from [the 768-digit calculation](integer.md). If $\alpha$ is a nonnegative integer, its ordinary expansion agrees with $v$ below position 768. Repeat the preceding argument with $a=17+22v$ in place of $17+22u$ and $x=\alpha-v$. Since $m=a+22x$ is odd, the parity exclusions remain valid. Testing the larger set of all nonnegative exponent positions still includes every possible tail. The [driver](tail768.py) uses the identical C++ enumerator and the [output](tail768.txt) has one survivor with eight summands and 108 with nine at period 48. At period 240 even the empty sum is excluded, and all counts up to nine vanish. Thus

$$
\alpha\in\mathbb Z_{\ge0}\quad\Longrightarrow\quad
w(\alpha-v)\ge10,\qquad w(\alpha)\ge690+10=700 .
$$

The count concerns occupied positions. It imposes no upper bound on gaps and does not rule out larger finite counts.
