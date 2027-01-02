# Finite certificates for both binary ends

**Yuta Shibahara (corcondor) × AI**, 2 January 2027. Unrefereed.
Shibahara proposed following the digit after carries in the integer
sum. We work with the equal specialization of the original $(3,5)$
word throughout. This is a proof for selected families, not an
exhaustive test of every integer up to their largest member.

Use [the notations and criterion](scales.md) and $D=2^b$. For either
parity

$$
v(B_m)\le \max_{m<i<2m}v(i-\Lambda(m)) .                         \tag{1}
$$

This follows by counting multiples in a block of $m-1$ consecutive
shifts: at each level the numerator has the floor or the ceiling
of $(m-1)/2^j$ hits and the denominator has the floor. The empty
case $m=1$ is immaterial here.

## 1. No upper cutoff in the spacing argument

For every $b\ge9$ consider **all** odd $r$ with $0< r<4D$, and set
$m=20D^2+rD$. Define a selected pair by

$$
v(h_m)\ \ge\ \min\{2b-2,b+8190\}.                               \tag{2}
$$

There are no such pairs for $b\le8192$. At larger scales any two
selected pairs have

$$
\boxed{|b-b'|\ge 8185}.
$$

Every zero in the family satisfies (2). The estimate describes
the spacing of hypothetical occurrences. It does not assert existence.

For $b\le8192$ it suffices to check the two reference words of
[§3](scales.md). There are 16,368 of them. The largest excess
$v(h_m)-b-2$ is 12, attained only at $b=4064$, $r\equiv3\bmod4$.
[even.py](even.py) checks (2) for each individually, including small
$b$ where an excess bound alone would not suffice. The computation uses
$k^2(p_0+p_1Dk)-5\bmod2^{\min(2b+1,b+20)}$, since the discarded
terms have valuation at least $2b+3$. Every test is nonzero at that
precision, and (1) of the two-scale proof determines the valuation.
A mismatch from both reference words gives $v(h_m)< b+2$.

For two larger scales take $g=8190$ in (6) of the two-scale proof.
Then $N=8191$. The case of equal scales was excluded there by the
two-word sum. For $t>0$ and each choice $Q=\pm 2^t$, let $l,h$
be the **open** bounds in (6). The exact finite test is

$$
l+1+[(Q-1)U-l-1]_{2^{8191}}\ \ge\ h.
$$

The left side is the first integer above $l$ with the required
residue. [gap.py](gap.py) finds the first gap where this test fails
for some sign. This is a necessary test only, not a construction
of two occurrences. For a smaller certificate, 1024 bits and the tests
through $b=1025$ alone suffice to force a gap at least 1019 for the
stronger valuation threshold $2b-2$.

## 2. Even depths independent of the swap construction

Let $m=Dk$, $k$ odd positive. Then

$$
\boxed{10\le b\le8192,\quad m< 2^{\min(3b-4,2b+14)}
\quad\Longrightarrow\quad L_m\ne0.}                       \tag{3}
$$

Write $C_b=\min(2^{14},D/16)$. To violate the binomial criterion
there must be some $i$ in (1) with $v(i-\Lambda)\ge T_b$.
As $\Lambda=8D^2 k^2 P(m)$, $k^2 P(m)\equiv5\bmod8$ and
$T_b>2b+6$, it is necessary that

$$
i=dD^2,\qquad 0<d<2C_b,\quad d\equiv40\bmod64,\quad
dD/2<k<\min(C_b,d)D .
$$

Write $\ell=d/8$. In (2) of [the two-scale calculation](scales.md),
replace 5 by $\ell$, so $c_\ell^2=\ell/p_0$, $c_\ell\equiv1\bmod4$
and $U_\ell=-\ell p_1/p_0^2$. The identical calculation gives

$$
v(k^2P(m)-\ell)=1+v(k-\epsilon\psi_\ell(\epsilon D)), \qquad
\epsilon k\equiv1\bmod4 .
$$

Put $n=b+\min(b-3,23)$. For $b\ge10$,
$T_b\ge2b+3+n+1$ (even $4b+1\le T_b$).
Thus every possible failure must have

$$
k\equiv\epsilon c_\ell+U_\ell D/2\bmod2^n.
$$

The **upper** bound for $k$ is at most $2^n$ since
$C_b\le 2^{\min(b-4,14)}$. Each sign therefore leaves at most
one candidate. No loop over all depths is needed.

[even.py](even.py) checks 8,372,220 signed tests, leaving 4,476
candidates inside the intervals. For these use
$w=k^2P(m)-\ell$ modulo $2^{\min(2b+3,b+44)}$ with only $p_0,p_1$;
$v(p_2)=3$ suffices because $b\ge10$. In 11 cases this vanishes to
the indicated precision. Evaluate $R(m)$ then with the independent
small jet to 95 bits, which gives $w$ to 93 bits. In **every**
surviving case the script verifies $2b+3+v(w)< T_b$ by exact integer
comparison. This proves (3). In particular $v(S_m)=v(B_m)$
throughout (3). In fact the largest observed $v(w)-b$ among the
4,476 survivors is 37, and for all others $v(w)\le n$. Integers
$i$ outside the tested congruences have $v(i-\Lambda)<2b+6$.
Thus $v(S_m)\le3b+40$ throughout (3).

## 3. Odd depths and two-dimensional reduction

Let $m=JD-1$, $J$ odd positive. Then

$$
\boxed{10\le b\le4096,\quad J^2<2^{b+12}
\quad\Longrightarrow\quad L_m\ne0.}                       \tag{4}
$$

For this section write

$$
P_-(x)=(x-1)^2 R(x-1)/4=A+Bx+\cdots .
$$

All its coefficients are 2-adically integral, $A=R(-1)/4$ is odd and
$v(B)=1$. We have $\Lambda(m)=8DJ P_-(DJ)$. To fail (1) at the
threshold, one must have

$$
i=8D\ell,\quad J\le8\ell<2J,\qquad
v(\ell-JP_-(DJ))\ge T_b-b-3 .
$$

Indeed the endpoints of the interval for $i$ are $JD-1$ and
$2JD-2$, and $D>2$. In particular $\ell\equiv AJ\bmod2^{b+1}$.
We use this necessary linear congruence and keep **all** lifts.

In coordinates $(J,V)=(J,16\ell-3J)$ this is a rank two integer
lattice with index $16\cdot2^{b+1}$. The cone test is
$-J\le V< J$. At the initial modulus 1 a basis is $(1,-3),(0,16)$.
To add a bit, retain a good vector (adding the two vectors if both
miss) and double a missing vector. The index doubles, so checking
membership and the determinant certifies a complete basis. Gauss
reduction uses only swaps and subtraction of integer multiples.
It terminates by the strict decrease in the smaller squared norm
when another swap is needed, with ties resolved by the indicated
nearest integer rule.

For the resulting basis $p,q$ set $a=p\cdot p$, $d=|\det(p,q)|$,
$e=p\cdot q$. For any integers $j,k$,

$$
a\|jp+kq\|^2=(aj+ek)^2+(dk)^2.
$$

Both right-hand terms are therefore at most $2a\cdot 2^{b+12}$
for every possible candidate. [odd.py](odd.py) uses integer
square roots and both ends of the interval for $j$; it then tests
the cone, oddness, positivity and the size of $J$. For each survivor
take $z=\ell-J(A+BDJ)$ modulo $2^{\min(2b,b+23)}$. The Taylor
tail is divisible by $2^{2b}$. In case of a tie the program repeats
the small-jet evaluation, and never assigns a finite valuation to
a zero residue. The final comparison is $20(v(z)+5)< D$, precisely
$b+3+v(z)< T_b$. The lattice leaves 280,450 tests. All are decided in the first
Taylor step, and the maximum $v(z)-b$ is 20, attained at $b=3973$.
When the linear condition fails, $v(z)\le b$. This proves (4)
and $v(S_m)=v(B_m)\le 2b+23$ also in this range.

## 4. Scope of the certificates

* The large inputs are $R(0),R'(0)$ modulo $2^{8256}$ and $R(-1)$
  modulo $2^{4160}$. Their generation and precision proof are in
  [germ.md](germ.md). Only the first two are needed for the
  scale-gap bound. The two-scale root routine checks an extra bit
  when taking a square root in the class $1\bmod4$.
* The small Taylor jet uses [the independent Newton interpolation](../binaryresidue/digits.py)
  on [105 nodes](../momenttransfer/dyadic_window/README.md). The
  loss is at most $\lfloor104/4\rfloor+\lfloor104/16\rfloor+ \lfloor104/64\rfloor=33$ bits from 128, and the tail from
  degree 105 has valuation at least 95 by the
  [radius bound](../binaryresidue/radius.md). This proves accuracy
  **at** $-1$, as well as for either derivative used here.
* All tests take place in integer rings, with exact integer interval
  and lattice operations. No distributional assumption or real
  floating point cutoff is used. The bound on $b$ in (3)–(4) is
  finite; the gap result in §1 extends to unbounded $b$.

## 5. The odd-prime intersection

The previous [critical-word paper](../hamming/escape/README.md)
certified a spacing of 32 for any two reference words missed by
its 13 odd primes; that result does not require (2). We now use both
conditions. If two points in (2) are missed by **all** the same primes,
their scales differ by at least **8212**, with no limit on either
scale. In particular this applies to two zeros. Here is a finite
certificate for the extra part of the assertion.

For two scales in increasing order put $Q=\pm2^t$ and let $B$ be
the integer in equations (6)–(7) of [the two-scale proof](scales.md).
Direct substitution of $m_i=X_iY_i$ gives

$$
m_2-Qm_1=4^b (Q/2)B.                                              \tag{5}
$$

Let $D_p$ denote the bad classes (including zero) listed in
[separation.txt](../hamming/escape/separation.txt), computed by
[separation.py](../hamming/escape/separation.py) using the prime-step
recurrence. Both indices exceed all these primes. Failure of every
test requires at every prime

$$
4^b (Q/2)B \in \{y-Qx:x,y\in D_p\}\pmod p.
$$

It is safe to allow different hypothetical $x,y$ at different primes.
For each sign and $1\le t\le8211$, take the first permitted $B_0$
of §1 and write $B=B_0+2^{8191}j$ with
$0\le j<1+\lfloor(h-1-B_0)/2^{8191}\rfloor$ if $B_0< h$.
This gives 50 nonempty signed cases with 33,554,432 candidate
integers before the prime tests.

For each modulus $e$ from $1680,936,1320,432,180$, and each prime
with $\operatorname{ord}_p(4)\mid e$, build a mask of possible
$b\bmod e$ for each $j\bmod p$. For a fixed $j$ the intersection
over all such primes must be nonempty in **each** group. The masks
need not be compatible between groups for this necessary condition.
[combine.py](combine.py) uses the Chinese remainder theorem on an
initial segment of the first group, retaining the common mask, and
enumerates all lifts through the stated interval for $j$. Every
case fails one of the necessary conditions. The 16-bit and 64-bit
comparisons in [the output](combine.txt) use only those lower bits
of the slope; no search beyond the stated limits is claimed.

In particular, over any interval of 8212 consecutive scales starting
at $b\ge9$, at most **one** pair $(b,r)$ among all the swaps can
be a zero. This uses no independence hypothesis on the odd primes
or on the digits of either constant.


## 6. Uniform extension to the larger window

We now compare with [Bit windows](../hamming/words/README.md), a manuscript
added during this work. Its two constants $g,Y$ are our $c,U$.
It already proves a gap of 2,026 in the region below, the restriction
to $(20,40)$, and the transcendence alternative for infinitely many
zeros. The additional assertions here are the longer gap and the
combined test in this larger region. We use the preceding jet method,
not a hypothesis on digit distribution.

**For the entire set $b=v(m)\ge9,\ m<52D^2,\ D=2^b$, every zero
has $b\ge8193$, and any two zeros have $|b-b'|\ge8212$.**
Thus two points in the original swap region are not required.

Here are details independently of the gap argument in Bit windows.
By (1) and the binomial criterion a zero requires $v(i-\Lambda)\ge T_b$
for some $m< i<2m$. As $T_b>2b+6$, we have
$i/D^2\equiv40\bmod64$, so $i=40D^2$ is the only possibility.
In particular $20D^2< m<40D^2$. For $10\le b\le8192$ use (3).
When $b=9$, $T_b=32.6$ and $2b+3=21$. We must have
$k^2(p_0+p_1Dk)\equiv5\bmod2^{12}$ for $k=m/D$.
Of the 10,240 odd multipliers in this interval exactly ten survive.
Each is excluded by at least one of the 13 prime tests of §5.
See [combine.txt](combine.txt). This proves the lower limit on $b$.

For $b\ge8193$ a zero requires $v(k^2P(m)-5)\ge T_b-2b-3$,
so by the factorization in [scales.md](scales.md) we have
$v(Y-c-UX/2)=2b-3$. For one scale the sign of $Y$ is fixed by
$k\bmod4$. Two solutions with the same sign would have $k_1-k_2$
divisible by $2^{2b-3}$, impossible since $|k_1-k_2|<20D$.
For opposite signs their sum divided by $D$ is an integer in $(40,80)$
congruent to $U$ modulo $2^{b-3}$. But $U\equiv15\bmod128$.
This excludes the other case as well.

For distinct scales replace 48 by 80 in (6) of the two-scale proof.
With $B,Q$ as there we still have

$$
B\equiv(Q-1)U\pmod{2^{8191}},\qquad
\min(40Q,80Q)-80 < B < \max(40Q,80Q)-40.
$$

Equation (5) of this file is unchanged. [combine.py](combine.py)
uses the same exact masks for all 56 nonempty signed intervals with
$t\le8211$. There are 167,772,160 integers in the progressions
before imposing the odd-prime tests. None pass. The program also
compares **both** $R(0)$ and $R'(0)$ with the independent
[2,051-bit data](../hamming/words/digits.json) from Bit windows.

The limit on an infinite sequence under algebraicity of just $R(0)$
from [subspace.md](subspace.md) extends to this whole region for zeros:
replace the real bound $4\cdot2^{b+t}$ for $A$ by $20\cdot2^{b+t}$
and the bound for $B$ by $80(2^t+1)$. For any fixed $Q$ there
are still only finitely many possible $B$, each determining $b$.
The change in constants does not affect the Subspace Theorem.
