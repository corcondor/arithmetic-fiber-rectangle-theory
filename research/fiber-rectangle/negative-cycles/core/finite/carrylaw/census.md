# What the finite census establishes

**Yuta Shibahara (corcondor) × AI**, 1 January 2027.
This computation is conditional on the analytic identities and
coefficient bounds in the earlier, unrefereed notes. It is not a
million independent runs of the original Lie recurrence. It uses a
finite cover by residue classes followed by an exact pass over
the inputs. No float decides any valuation, count or subdivision.

## 1. The high-precision grid

[Code](census.py) and [complete output](census.txt) use
$H=2^{20}$, $1\le m\le H$, $B=62$ bits for
$S=m-\Lambda(m)/2$, $s=2S-m$ and $r=m-1$.
The Newton coefficients modulo $2^{84}$ from
[the prior interpolation](../binaryresidue/precision.md) suffice.
The [radius estimate](../binaryresidue/radius.md) makes all
indices $i\ge72$ of $R_0$ vanish at 62 bits. The code checks
$[s]_B+r<2^B$ for every $m$. Thus there can be no further carry.
It obtains $\nu(B_m)$ and $G$ directly from the bits.

To bound all pole losses $e_a=\nu(S-a)$ with $1\le a\le H/2$,
notice that $e_a\ge20$ requires $a=[S]_{20}$. The map $S$ is
isometric. A single pass checks every possible such pair and
finds $\max e_a=40$. There is no exact pole on this sample.
Use
$$
           q_a=\nu(\rho_a)\ge\max(5,\lceil 7a/8+1/2\rceil)
$$
from [the fixed-pole proof](../hamming/syndromes/sharp.md).
Therefore all poles above 64 together have valuation at least
$58-40=18$. This bound is for their **sum with denominators**,
not an assumption of equality.

For $a\le16$ compute at the solution $x_a$ of $S(x_a)=a$:
$$
 \rho_a=a\binom{x_a-1}{2a}
           \sum_{j\ge0}M_{2a+j}(x_a)\binom{x_a+j-1}j .
$$
The contraction $x\mapsto a+\Lambda(x)/2$ gains at least two
bits. The code verifies the fixed point modulo $2^{78}$.
The [analytic bound](../hamming/syndromes/sharp.md) on
$A_{2a-1}/2$ on $x_0+4\mathbb Z_2$ makes this precision more
than sufficient for 22 bits. The binomials at an integer sample
are integral. Use [the Laurent computation](../binaryresidue/series.py)
at 22 bits. A zero residue gives only a lower bound. Only
values strictly below 22 are used for exact comparisons.

## 2. Certification on a residue class

Use $D_0=H/2$ in
$$
              F(m)=c_m/B_m=U_{D_0}(m)+
                     \sum_{a=1}^{D_0}\rho_a/(S-a).
$$
Here $U_{D_0}$ is a unit with integral coefficients on a
modulo-four chart. All bounds on classes below are on their
intersection with the finite sample. For two arguments agreeing
modulo $2^d$ the regular terms agree modulo $2^{d-2}$.
For $a\le64$ with $e_a<d$, the denominator valuation is constant
and the difference of fractions has valuation at least
$d+q_a-2e_a$. Otherwise use $q_a-\max_m e_a(m)$ for that
specific index. Take the minimum of these bounds, $d-2$ and
the tail bound 18. Call it the separation precision.

An exact unique minimum among the term valuations (including
the unit) settles a class if every competing lower bound is
strictly larger. Otherwise, when useful, evaluate one
representative. If its valuation is strictly below the separation
precision, the whole class has the same valuation. Subdivide
any remaining class until it is settled or a singleton. Always
compute unresolved singletons from their full series. This gives
344 terminal classes and 99 distinct representatives. The program
also prints a SHA-256 digest of the signed-byte error vector in
increasing depth order. A slower check without the shortcut for
a strictly dominant pole used 892 representatives and gave the
same displayed histograms and covariance numerators.

### Why the representative test has enough bits

At the representative write $N=2S-1$, $b=\nu(B_m)$. Choose a
large ordinary integer $N'$ congruent to $N$ modulo $2^{62}$.
For any integral shift $i$, Vandermonde's identity gives
$$
 \nu\left(\binom{N'-i}r-\binom{N-i}r\right)
                  \ge62-\lfloor\log_2 r\rfloor\quad(r>0).
$$
Indeed $\binom{N'-N}j=\frac{N'-N}j\binom{N'-N-1}{j-1}$.
The case $r=0$ is exact. With working precision $P\le42$ this
replacement preserves every shifted coefficient modulo $2^P$ and
also $b$ (the carry tail gives $b\le20+17=37$). The quotient
$$
              2^b\frac{\binom{N'-i}r}{\binom{N'}r}
$$
is integral at 2 and computed by products of only $|i|$
consecutive integers. The common multiplier
$2^b/\binom{N'}r$ is a unit. The sum against the full Laurent
dictionary therefore has the valuation of $c_m$ whenever the
computed residue is nonzero. The series is reevaluated at higher
precision on ambiguous samples and raises an error at the cap.
For example $m=715954$ has $b=16$, $\nu(c_m)=29$.
An initial 28-bit test did not suffice. At no point is a
truncated zero declared an exact zero.

## 3. Independent checks and the prediction experiment

The first 128 depths also use the integer Lie recurrence with
the factorial divided out only at the end. All valuations agree.
[Moment checks](moments.py) test the carry chain by exact enumeration
through seven pairs of bits, the long-run covariance by rational
arithmetic, and primitive complete sums by comparing the two halves
of a root-of-unity count vector. [Block checks](blocks.py) test
affine linearization, the last carry, slope classes and finite
Fourier identities. Only the complex-transform diagnostics in
that file use a numerical tolerance ($10^{-10}$).

For [the prediction theorem](entropy.md), count all depths by
$(U_k,D)$ and $(U_k,E,D)$. Sum the largest count within each
observed class. This is the exact optimal hit count even for an
arbitrary table of predictions. Compare with the explicit guess
$P_k$ calculated from the same low word. Conditional entropies
use base-two logarithms of exact frequencies and are reported
as rounded diagnostics. They are not certified decimal intervals.

For $k=10$ the three hit counts (digit guess, optimal, optimal
with the error disclosed) are $177713,197192,197698$ out of
$1048576$. The information of the low word is about $0.5215424$
bits. The extra information from the error is about $0.0029447$
bits. The asymptotic equalities are **not** exact finite identities.
