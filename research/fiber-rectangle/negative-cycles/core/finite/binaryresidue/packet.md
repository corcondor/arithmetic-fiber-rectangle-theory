# Computing the digits with one large binomial after precomputation

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed proof
proposal. Shibahara proposed combining the positive Laurent shifts with
the binary digits of the integer sum, including carries. This note uses
the [two-ended formula](left.md) to do that for repeated queries.

The [previous uniform formula](../hamming/syndromes/sharp.md) uses at
most $8q+23$ shifts for $q$ bits. Here the number of binomials whose
**lower argument can grow with the depth** is at most one after a
table depending only on $q$ has been made. The table costs time.
This is an exact formula, not a timing claim for isolated examples.

## 1. A polynomial in place of a possible division by zero

Use $S_m=c_m=L_m/(4^{m-1}(m-1)!)$ as in [the one-end proof](left.md).
Set
$$
 r=m-1,\quad s=m-\Lambda(m),\quad b=m+s,\quad N=b-1,\quad
 B=\binom Nr,\qquad g=s_2(r\mathbin{\&}s).
$$
The function $s_2$ counts one bits. Only positions present in $r$
matter. The notation $S$ of the [fixed-pole paper](../hamming/syndromes/disks.md)
equals $b/2$, not $S_m$. For $1\le i\le r$ define
$$
 C_i=\binom N{i-1}\binom{N-i}{r-i},\qquad p_i=i\binom ri.
$$
Set $C_i=0$ for $i=0$ or $i>r$. Cancellation of factorials, then
polynomial continuation in $b$, give
$$
             (b-i)C_i=p_i B\quad (1\le i\le r).
$$
At $b=i$ the cleared factor is $C_i=(-1)^{r-i}$. No reciprocal of
a vanishing factor is taken.

By counting binary carries in $r+s$ and $(r-i)+s$,
$$
    \nu(B)\ge g,\qquad \nu(C_i)\ge g-s_2(i).
                                                        \tag{1}
$$
Indeed $\nu\binom{n+s}n\ge s_2(n\mathbin{\&}s)$ for $n\ge0$,
first for nonnegative integer $s$ by the factorial valuation
formula, then on $\mathbb Z_2$ by continuity. Subtracting one power of
two from a nonnegative integer without underflow kills just one set
bit and may set other bits. Subtract each set bit of $i$ in turn.
This proves (1), including valuations $+\infty$.

## 2. One residue class, one exceptional shift

Given $q\ge1$, take the smallest $d\ge6$ with
$$
        11\cdot 2^d\ge16(q+d+1),\qquad M=2^d,\quad P=q+d.
$$
Use $c=m\bmod M$, $0\le c<M$, and $z=(m-c)/M-1$. Put $i_0=b(c)\bmod M$.
It is even and is fixed throughout the class. Use $B_i^\pm$ of
[§4 of the one-end proof](left.md). On the class set
$$
\begin{aligned}
 U&=M\left(T_m(1)+\sum_{i\ge1}\frac{(-1)^{i-1}p_iB_i^-}{s+i}
     +\sum_{\substack{1\le i<M\\i\ne i_0}}
             \frac{(-1)^i p_iB_i^+}{b-i}\right),\\
 W_*&=\begin{cases} B_{i_0}^+&i_0>0,\\0&i_0=0.\end{cases}
\end{aligned}
$$
The two letters refer only to this query. In particular $W_*$ has
no role in the differential equation for $W$. Evaluation at $u=0$
of the static factors, using $\zeta'(0)=-1$, gives $T_m(1)=(-1)^{m+1}$.
At every lower denominator use the analytic continuation of
$B_i^-/(s+i)$ before multiplying by $p_i$. Existence follows from
[§5 there](left.md). Hence terms beyond $r$ vanish at integer inputs
even in the removable case.

**Digit formula.** At every positive integer depth,
$$
 \boxed{\,S_m\equiv B\,U/M+C_{i_0} W_*
                          \pmod {2^{g+q}}.\,}              \tag{2}
$$
In the cleared partial fractions the omitted terms are
$(-1)^i C_i B_i^+$ for $M\le i\le r$. The integer-input bound in
[§3 of the same proof](left.md) gives $\nu(B_i^+)\ge11i/16$.
In each interval $2^e\le i<2^{e+1}$ with $e\ge d$ the excess over
$g$ is at least $11\cdot2^e/16-(e+1)\ge q$, by (1).
The exceptional term has positive sign since $i_0$ is even. All
other upper denominators are nonzero. This proves (2) also for
$B=0$, by the polynomial identity in §1. In particular $S_m\in
2^g\mathbb Z_2$ since $11i/16\le\nu(B_i^+)$ implies
$\nu(B_i^+)\ge s_2(i)$ (check $i=1,2,3$ and then dyadic intervals),
and the unscaled lower quotients are integral at integer inputs.
Since $s_2(i_0)\le d$, both $U$ and $W_*$ need only $P$ digits.

## 3. Storing each class using $2P$ residues

Consider the larger disk $m=c+2^{d-1}Z$. By [the Gauss estimates,
§1](tail.md), valid on any such parameter disk of step at least
$2^5$ in divisibility, the two numerators $p_iB_i^-,p_iB_i^+$
have Gauss valuations at least $3i/32,15i/32$ respectively and
$B_i^+$ has bound $i/2$. Every lower quotient costs at most $d-1$
digits in this norm. If a root is in the disk use the removable
factor as above. For each retained regular upper term, $\nu(b(c)-i)
\le d-1$, whereas $b(m)-b(c)$ has Gauss valuation at least $d$.
Factoring out the constant content therefore leaves a unit.
Thus both $U,W_*$ are integral restricted series in $Z$. For
$T_m(1)$ use its constant value on this disk.

On substituting $Z=2(z+1)$, the terms of degree $\ge P$ in $Z$
disappear modulo $2^P$. Each of the two functions $A$ can therefore
be recovered from the $P$ samples at $z=0,\ldots,P-1$ by
$$
         A(z)\equiv\sum_{j=0}^{P-1}\Delta^j A(0)\binom zj
                       \pmod {2^P}.
$$
Here $\Delta A(z)=A(z+1)-A(z)$. Apply Newton interpolation to the
truncated polynomial, then use integrality of the binomials on
$\mathbb Z_2$. No precision is lost. In fact $\nu(\Delta^j A(0))\ge j$.
This includes $z=-1$, needed for the smallest depths. The table has
$2MP=O((q+1)^2)$ residues of $P$ bits plus the class indices. A single
class can be computed and cached independently.

**Sampling without a root test.** Truncate the lower sum after
$H=\lceil32P/3\rceil$ by its scaled Gauss bound.
Use $m=c+M(j+1)$ and $B'=d+P$. If $\Lambda(m)-m\bmod 2^{B'+1}$
lies in $[1,H]$, increase $m$ by $2^{B'}$. This changes $z$ by
$2^P$ and is invisible to both stored functions. It changes $s$
by $2^{B'}\bmod2^{B'+1}$, since all coefficients of $\Lambda$ are
divisible by eight. As $H<2^{B'}$, it ensures that
$D=\max(d,\max_{1\le i\le H}\nu(s+i))\le B'$.
Use $q+2B'$ digits of $\Lambda$ and $q+D$ of the Laurent series.
Dividing by a denominator of valuation $v\le D$ at absolute
precision $q$ needs at most $q+v$ digits of an integral numerator
and $q+2v$ of the denominator. Multiplication by $M$ then gives
the stated $P$ digits. See [implementation precision](precision.md).

## 4. Query including the binary factorial

Let $\ell$ be the bit length of $m$. Given $\Lambda(m)$ at precision
$K=g+P+\ell$ (one can start with $\ell$ bits to find $g$), replace
$b$ by the common nonnegative representative $b'=(b\bmod 2^K)+2^K$.
For every lower argument $1\le j\le r$ this changes a binomial by a
multiple of $2^{K-\lfloor\log_2 j\rfloor}$, by Vandermonde and
$\binom hj=(h/j)\binom{h-1}{j-1}$. Hence the changes of $B,C_i$
cost no bit in (2), including after division by $M$.

If $i_0=0$ or $i_0>r$, evaluate only $B$. Otherwise evaluate just
$\binom{b'-1-i_0}{r-i_0}$ with a potentially large lower argument,
then multiply by $\binom{b'-1}{i_0-1}$. Use the exact valuation and
$P$ significant binary digits of each odd part. Recover $B$ at this
same representative from the resulting $C_{i_0}$ by multiplying by
$(b'-i_0)/p_{i_0}$. The other binomials have lower arguments below
$M$. The only inversions after recording valuations are of odd
integers. Equation (1) ensures that these significant digits suffice.
The lift to $b'$ is important when $b=i_0$.

An exponential factorial table is unnecessary. For $V(n)=(2n-1)!!$
with $V(0)=1$, set $d_j=\Delta^j V(0)$. Taking differences of
$V(n+1)=(2n+1)V(n)$ gives
$$
 d_0=1,\qquad d_1=0,\qquad d_{j+1}=2j(d_j+d_{j-1})\quad(j\ge1).
$$
Thus $\nu(d_j)\ge\lceil j/2\rceil$ by induction. For $V(n)$ modulo
$2^P$ only the first $2P$ Newton coefficients are needed. The odd
part of $n!$ equals $V(\lceil n/2\rceil)$ times the odd part of
$\lfloor n/2\rfloor!$. Iterate and use the digit sum formula for its
valuation. For fixed $q$, given the required bits of $\Lambda(m)$ and
the table, this takes $O(\ell+1)$ steps on bounded-size digits and
bit scans with ordinary sequential access (keep valuation counts
in a word of $O(\log(\ell+2))$ bits). In particular the few short
falling products can use valuations and $P$ significant bits of their
factors. This is neither a bit-complexity estimate for generating
$\Lambda$ nor a linear-time assertion about Python big integers.

## 5. Scope and reproducibility

[packet.py](packet.py) and [output](packet.txt) compare all depths
1–128 with the integer recurrence, all 64 rows for $q=6$, and five
depths beyond the sampling range with a direct Laurent calculation.
Four six-bit windows at small depths contain no one. The extended
checks give $\nu(c_{39}),\nu(c_{84}),\nu(c_{92}),\nu(c_{93})=
13,9,9,9$. These are finite, and say nothing by themselves about
an integer zero elsewhere.

The design question was prompted by the predictor and exceptional
recovery in [OpenAI, *The logarithmic exponent of finite Fourier
transforms*, §Prediction and exact spectral repair (2026/11)](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/repair.tex).
The decomposition here follows from analytic division and the
specific partial fractions of this bracket. It uses no Fourier
inversion modulo two, coding assumption or complexity theorem
from that paper.
