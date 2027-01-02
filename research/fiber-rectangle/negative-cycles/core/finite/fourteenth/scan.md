# Three shifted prime divisors of a hypothetical integer zero

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Take $D=-32231$, $K=\mathbb Q(\sqrt D)$ and $\chi(p)=(p/167)(p/193)$ in Legendre notation. A prime with $\chi(p)=-1$ is inert in this field by [quadratic reciprocity](fields41.md). In particular the prime 41 has positive sign. We use the ordinary differences of [the previous note](../thirteenth/scan.md), with $1\le r\le p-2$. Our finite test concerns the original $W$.

## 1. The consequence of a zero for this exact sign

**Theorem.** Suppose $L_m=0$ for a positive index of the original single bracket. For each $r=1,2,3$ there is a prime $p_r$ such that

$$
\boxed{p_r>100000,\quad \chi(p_r)=-1,\quad
\nu_{p_r}(m-r)>0\ \text{odd},\quad \delta_1(p_r,r)=0.}
$$

The three primes are distinct. For $m\equiv r\bmod2$ we must further have

$$
\delta_2(p_r,r)=0,\qquad p_r^2\mid L_{r+2p_r}.
$$

In particular an odd zero would require two distinct failures of the two-discrepancy test, at rows 1 and 3. An even zero would require such a failure at row 2.

**Proof.** The [earlier finite theorem](../twelfth/parity.md) gives $m>10^{740}$. At $q=167,193$ both initial and multiplier root sets are empty (see [the prime table](../sixth/spectrum.txt)), so $m\equiv0,-1\bmod q$. At 167 all four integers $-1,-2,-3,-4$ have Legendre symbol $-1$ and at 193 they all have symbol $+1$. Thus $\chi(m-r)=-1$ for all three shifts, including when the choices of $0,-1$ at the two primes differ. Each positive integer $m-r$ has at least one inert prime divisor to an odd power. None divides two of them, since 2 and 3 split.

Every such prime satisfies $p\ge5$, $1\le r\le p-2$, and $p\nmid L_r$ since $L_1,L_2,L_3=1,-36,1728$. If $\delta_1\ne0$, use [the valuation formula (5)](sampling.md) with $a=(m-r)/p$, $j=1$ to obtain a finite valuation, impossible. Likewise if $m\equiv r\bmod2$ the same $a$ is even, so the formula excludes a first nonzero discrepancy at $j=2$. The equivalence to the prime square then follows from (1) in that note.

In the complete signed range through 100000 the only occurrence of $\delta_1=0$ in these rows is $(p,r)=(43,3)$, with $\delta_2=38$. At 43 row 3, the [offset proof](../thirteenth/slopes.md) gives a unit on offset zero, and a constant reduction 33 on offset one by [direct calculation](../thirteenth/reductions.txt). Thus $L_m=0$ is impossible on that entire residue, including the opposite parity. This proves the theorem.

The condition on $r=1$ in the question, if proved for the remaining primes, would exclude all odd zeros. This includes every candidate $m=17+22\alpha$ of the [exceptional 11-adic branch](../eleventh/exception.md). The same condition for $r=2$ would exclude all even zeros. The proof does not derive the latter assertion from the former. There is a further [linear-span version](characters.md) allowing the field to vary.

## 2. Computed range

The [stored rows](residues.txt) are four integers each: $p$, $r$, $\delta_1$, and $\delta_2$ if needed. The sentinel $-1$ in the last column means that $\delta_1\ne0$ already settled the test. It makes no assertion about the second value. The three tested residues are fixed. See [the summary](verify.txt).

| Prime set | Prime count | Row count |
|---|---:|---:|
| $5\le p\le32000$, all signs |3430|10290|
| $32000< p\le100000$, sign $-1$ |3014|9042|
| $32000< p\le100000$, sign $+1$ |3146|9438|

All 9042 negative-sign rows and 9438 positive-sign rows in the displayed range above 32000 have **nonzero first discrepancy**. In the earlier range the code recomputes every entry of the three rows, including every sign. The [rational identities](../thirteenth/scan.md) at $(5,3)$ and $(7,1)$ still give actual infinite strings of zeros, but both primes have positive sign.

For an independent check at the first two inert primes above 32000, use $p=32009,32027$. The separate [scaled reversal](square.cpp) calculates the original unmodified integer modulo $p^2$, using no discrepancy data.

| $p$ | $r$ | $\delta_1$ | $m=2p+r$ | $L_m\bmod p^2$ | $L_m\bmod p$ |
|---:|---:|---:|---:|---:|---:|
|32009|1|13638|64019|196598664|31395|
|32009|2|19865|64020|954105029|12766|
|32009|3|20923|64021|244895666|26816|
|32027|1|29558|64055|128895062|18414|
|32027|2|5423|64056|298349149|17644|
|32027|3|12356|64057|410659848|9654|

The last column equals $L_r(-4f(r)\delta_1)^2\bmod p$. At $p=9043,r=1$, the first discrepancy vanishes. [The independent square test](sampling.txt) also reproduces the second value 7134 after removing the factor $64p$. This positive-sign example checks the second stage, which the new negative-sign range did not require.

## 3. Verification algorithm

We use the [Newton orbit recurrence (9)](../thirteenth/curvature.md). Set $a_0=1$, $u_0=r$, $v_0=J_0=0$. With brackets denoting ordinary coefficients of products, the successive computations are

$$
\begin{aligned}
a_n&=-n(2n-1)a_{n-1}-[x^n](a-1)^2,\\
J_n&=2(n+r)[x^{n-1}]au-[x^n](a-1)J,\\
h_n&=(n+r)J_n+[x^n](a-1)v .
\end{aligned}
$$

When $p\nmid n$ set $y_n=-h_n/n$, $u_n=(n+r)y_n$, $v_n=-h_n$. At $p\mid n$ use $u_n=v_n=0$. At the first multiple $jp$ with $h_{jp}\ne0$ we have $h_{jp}=f(r)\delta_j$. Only first failures are read from this recurrence. The second pass runs through $2p$ only if $h_p=0$.

### Exact convolution by blocks

[blocks.cpp](blocks.cpp) splits the four arrays $a-1,u-r,J,v$ (constant terms zero) into blocks of 512. To form products with $a-1$ at indices in block $k$, completed pairs of blocks have indices summing to $k$ or $k-1$. Their contributions use respectively the lower and upper halves of ordinary block products. The transform of the sum for index $k$ is saved, and the two missing endpoint products are added after block $k$ is known (one product for $k=0$). Pairs involving the current block use earlier entries of that block and the beginning of block zero directly. For $au$ the two constant terms are restored explicitly. This partitions every term of each convolution.

Products of completed blocks have degree at most 1022. Use the length-1024 discrete Fourier transform over the two prime fields of orders $74100737$ and $74592257$. Both have 3 as a quadratic nonresidue and 1024 dividing the group order, verified by trial division and powering. Therefore $3^{(P-1)/1024}$ has order exactly 1024 in each case. The inverse is obtained by reversing the nonzero frequency indices and dividing by 1024. All entries are integers. In reconstructing signed coefficients from the two residues we use centered inputs. The sum of the absolute values for any coefficient through $N$ is at most $N\lfloor p/2\rfloor^2$, checked to be less than half the product of the moduli. The unreduced product sum at each frequency is bounded by $(1+\lfloor N/512\rfloor)74592257^2<2^{62}$ in the tested range. No real-number rounding is involved.

[primes.cpp](primes.cpp) and [wide.cpp](wide.cpp) implement direct dot products using respectively 16- and 32-bit centered inputs and signed 64-bit accumulation. The first program widens sums of two products immediately, since $2\cdot32767^2<2^{31}$. The second uses signed 64-bit products. Extra lanes on the forward input array are zero, and the storage has padding. Scalar paths give the same sums without the vector instructions. Direct convolution independently matched every first discrepancy in all 3014 negative-sign rows for $r=1$ in $32000< p\le100000$ and in all 1473 negative-sign rows for $r=2$ in $32000< p\le65535$. [verify.py](verify.py) separately tests against the original series $U$ at primes through 151. Neither cross-check samples only the zero values.

### Reproduction

Run `python3 -B verify.py` for checks on the saved table and original series, `python3 -B verify.py exact` to add executable cross-checks, and `python3 -B verify.py full` to regenerate the table and the six large square residues. The C++ scan takes four arguments: lower endpoint, upper endpoint, row, sign. The sign selector 0 includes all primes. Parallel output is compared by keys. The [reproduction script](reproduce.sh) also checks the other results in this directory.

The stated results cover the displayed finite prime sets. They supply no bound on the next possible failure.
