# A 768-digit residue and a finite exclusion for the exceptional index

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

We use the [exceptional-branch theorem](../eleventh/exception.md) for the original $G_m$. Away from $m=0,-1\bmod11$, an integer zero is equivalent to $m=17+22\alpha$ with the unique root $\alpha\in\mathbb Z_{11}$ of $F_{17}$ an ordinary nonnegative integer. The reduction of $F_{17}$ is $7+5q$. The distinction between a residue and an integer is essential.

**Finite theorem.** If $\alpha$ is an ordinary nonnegative integer then $17+22\alpha>10^{1003}$. Equivalently,

$$
m\ge1,\quad 11\nmid m(m+1),\quad m\le10^{1003}
\quad\Longrightarrow\quad L_m\ne0 .
$$

The exponent 1003 is **not** a bound for all indices. The [digit theorem](sparse.md) gives separate classes without a size limit.

## 1. A 256-digit correction with two evaluations

Let $h=11^{256}$, $u=\alpha\bmod h^2$ represented by the [previous 512 digits](../twelfth/root.txt). Use the [finite evaluation formula (1)](../twelfth/root.md) with $H(q)=a(q)F_{17}(q)$ at nonnegative integers, where $a(q)=(\sigma(q)/5)^q$ is a unit. As shown there, $a(q+h)\equiv a(q)\bmod h$ and $a(q+h^2t)\equiv a(q)\bmod h^2$ for every $t\ge0$. Compute

$$
x=H(u+h)\bmod h^2,\qquad y=H(u)\bmod h^3 .
$$

The [two samples](samples.txt) list the exponent of 11, argument and least residue. In particular $h^2\mid y$ and $h\mid x$. Taylor expansion of the restricted integral series $F_{17}$ gives

$$
d=x/h\equiv a(u)F_{17}'(u)\pmod h,\quad d\equiv5\bmod11,
\qquad H(u+h^2t)\equiv y+h^2td\bmod h^3 .
$$

Indeed the constant contribution to $x$ vanishes modulo $h^2$, and replacing the unit factor in the second formula introduces an error divisible by $h^4$. Thus the least residue $v$ of $\alpha$ modulo $11^{768}$ is

$$
v=u+h^2\left(-\frac{y}{h^2}d^{-1}\bmod h\right).
$$

The unit makes this the unique lift. The [C++ evaluator](value.cpp) reuses the original precision guard and degree cutoff for each sample. The [verifier](integer.py) reconstructs $v$ and checks both divisibilities. Its [output](integer.txt) gives the entire residue in decimal and statistics for the base-eleven digits.

## 2. The short interval in a product of residue fields

Suppose the exceptional index is a positive integer zero at most $10^{1003}$. Write

$$
a=17+22v,\quad M=22\cdot11^{768},\quad m=a+Mz,\qquad
0\le z\le T=\lfloor(10^{1003}-a)/M\rfloor .
$$

The index is odd. Use all primes $13\le q\le10000$ with no initial roots and with every multiplier root odd and having nonzero second discrepancy. Empty multiplier sets qualify. The [parity lemma](../twelfth/parity.md) implies $m\equiv0,-1\bmod q$. Add the [good prime 14407](../eleventh/sieve.md). The input tables and filters are identified in the verifier.

Take the 54 largest primes from this list, form their product $P$, and check $T< P$. For each of these primes choose a bit $\epsilon_q$ with $m\equiv-\epsilon_q\bmod q$. With least residues

$$
b=-aM^{-1}\bmod P,\qquad b_q=-(M(P/q))^{-1}\bmod q
$$

the Chinese remainder theorem gives

$$
\frac zP\equiv\frac bP+\sum_q\epsilon_q\frac{b_q}q\pmod 1 .
$$

No invertibility at 11 is required here.

**Rounding lemma.** Set $S=2^{64}$. Every surviving mask must satisfy

$$
\left(55+\lfloor Sb/P\rfloor+\sum_q\epsilon_q\lfloor S b_q/q\rfloor\right)\bmod S
\ \le\ 55+\lfloor ST/P\rfloor .
$$

The sum of the floor losses is nonnegative and strictly less than 55. Adding 55 ensures the corrected representative is nonnegative even at $z=0$. Its upper bound is smaller than $S$, checked in the program. The inequality follows. Extra masks are removed by exact integer arithmetic.

## 3. Exhaustive enumeration

The [window search](windows.cpp) stores sorted subset sums of blocks of 24, 24 and 6 bits. The first block includes the fixed offset. For each third sum $c$ and first sum $a'$ the second sum must be in the circular interval beginning at $-c-a'\bmod S$ of the given width. To process these starting points in increasing order, read the first sums up to $-c\bmod S$ in reverse order and then those above it in reverse order. The lower endpoint in the sorted second array can only advance. Visit all entries up to the inclusive endpoint and, in case of wrap, all entries in the corresponding initial segment. Equal sums keep their distinct masks. Unsigned arithmetic is exactly arithmetic modulo $S$.

This covers all $2^{54}$ choices implicitly. Recompute each listed mask modulo $P$ without rounding, retain $z\le T$ and test the remaining primes in descending order. The [counts](integer.txt) reach zero. The conclusion concerns a finite interval. None of the congruences forces the expansion of $\alpha$ to have infinitely many nonzero digits.
