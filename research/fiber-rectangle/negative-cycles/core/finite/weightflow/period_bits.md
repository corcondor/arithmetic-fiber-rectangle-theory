# Binary precision of the quench-period coefficients

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. This applies Shibahara's information and Hamming-weight
approach to the [moving observation](moving.md), not to the integer
$L_m$ itself. The reality and positivity of the coefficients are
addressed separately in [the interval theorem](period_law.md).

## 1. Three exact statements

Let $y(1-y)=t$, $y(0)=0$, $F=y/t$, $P=P_y$ as in (1) of the
moving observation. Put $a_M=[t^{M-1}]P$ for $M\ge1$ and let
$s(M)$ count binary ones. Then

1. $a_M$ is odd exactly if $M=1$ or $s(M)=2$.
   At $M=2$ the value is $8$, and for $M=2^j$, $j\ge2$, the
   valuation is exactly one.
2. $\nu_2(a_M)\ge s(M)-2$. Equality holds exactly if an **odd**
   number of integers $k$ satisfy
   $$
     1\le k\le M/2,\quad k\mathbin{\&}M=k,\quad
           (2(M-2k))\mathbin{\&}(k-1)=0 .                       \tag{1}
   $$
   The ampersand denotes bitwise AND.
3. Let $h_l$ count equalities for $1\le M<2^l$. Then
   $$
     \boxed{\sum_{l\ge0}h_l z^l=
         \frac{z^2(1+z^2+z^3)}{(1-z)(1-2z+z^3-z^4-z^5)}}.        \tag{2}
   $$
   In particular $h_l=\Theta(\theta^l)$, where $1.94<\theta<1.95$
   is the Perron root satisfying $\theta^5-2\theta^4+\theta^2-\theta-1=0$.
   Among integers up to $X$ the count is
   $\Theta(X^{\log_2\theta})$, hence has density zero. At $M=2^l-1$
   equality holds precisely for even $l\ge1$.

## 2. Modulo two and four

Set $Z=t(1-y)F(16t^2)$. Then $tP=\sum_{k\ge1}q_k Z^k$ with
$\nu_2(q_k)=2s(k)-2$ by the binary factorial formula.
Modulo two only powers of two remain, so $U=tP$ satisfies
$U+U^2=Z$ over $\mathbb F_2$. The equation $y=t+y^2$ gives
$Z=t+\sum_{j\ge0}t^{1+2^j}$ there. In
$U=\sum_{i\ge0}Z^{2^i}$ the powers of two cancel in pairs
except the initial $t$; all integers with exactly two binary
ones occur once. In particular the odd count below $2^l$ is
$1+\binom l2$ for $l\ge1$.

Modulo four the contributing $q_k$ are again the same and are
one, being odd squares. At $M=2^j$ the term $k=M$ contributes one.
For $k=2^i<M$, put $n=M/k-1$. Lagrange inversion gives
$$
 [t^{nk}](1-y)^k=-\frac1n\binom{(2n-1)k-1}{nk-1}
                 =-\frac1{2n-1}\binom{(2n-1)k}{nk}.
$$
This is congruent modulo four to its value at $k=1$, namely
$-\mathrm{Cat}_{n-1}$. Indeed $\binom{2u}{2v}\equiv\binom uv$
modulo four by expanding $(1+2x+x^2)^u$ at even powers.
The valuation of $\mathrm{Cat}_{n-1}$ is $s(n)-1=j-i-1$.
For $j\ge2$ the sum is therefore $1-1-2=2$ modulo four.

## 3. Retaining exactly the lowest possible bit

For $n\ge h\ge1$, Lagrange inversion gives
$$
 [t^n]y^h=\frac hn\binom{2n-h-1}{n-1}.
$$
Its valuation is
$$
 s(n)-1+\nu_2(h)+s(n-h)-s(2n-h-1)\ \ge\ s(n)-s(h).
$$
Use $2n-h-1=2(n-h)+(h-1)$ and $s(h-1)=s(h)-1+\nu_2(h)$.
Equality is precisely the absence of a carry in this addition.

In $(1-y)^k$ the contribution from $h$ in degree $n>0$ thus has
valuation at least $s(n)+s(k-h)-s(k)$. Only $h=k$ can attain
$s(n)-s(k)$. Multiply by $q_k$ and put $n=M-k$. The result is at
least $s(n)+s(k)-2\ge s(M)-2$. Equality in both steps gives
exactly (1). The term $k=M$ has valuation $2s(M)-2$, strictly higher.
Any contribution of degree $2i>0$ in $F(16t^2)^k$ costs at least
$4i$ additional bits while $s(M)-s(M-2i)\le s(i)$. Consequently
none of them changes equality. Adding everything at the lowest
bit counts the successful submasks modulo two. This proves part 2.

## 4. From individual submasks to a rational count

Read $M$ from its least significant bit. At input bit $x$, guess
the bit $e\le x$ of $k$. Track a triple $(b,w,j)$ where $b$ is
the borrow when forming $k-1$, $w$ is the previous bit of $k$
plus the incoming borrow when forming $M-2k$, and $j$ is the
preceding difference bit. Start in $(1,0,0)$. Require
$(b\mathbin{\rm XOR}e)j=0$, and update by
$$
       (b,w,j)\mapsto
       (b(1-e),e+\mathbf1_{x<w},(x-w)\bmod 2).
$$
At the end require $b=w=0$, which excludes $k=0$ and enforces
$2k\le M$. All further bits of $k-1$ are zero. Keep path counts
modulo two in a mask, at bit $6b+2w+j$. The entire reachable table is

|index|mask|next on 0|next on 1|accept|
|---:|---:|---:|---:|---:|
|0|64|0|1|0|
|1|136|2|3|0|
|2|8|2|4|0|
|3|9|3|5|1|
|4|1|4|6|1|
|5|11|2|3|0|
|6|10|3|7|1|
|7|3|8|2|0|
|8|0|8|8|0|

For counts of lengths now use ordinary integer addition.
Let $A$ have the two indicated transitions in each row and let
$g$ be the accept column. Then $e_0^t(I-zA)^{-1}g$ gives (2) by
elimination. Equivalently the state series have constant term
their accept entry and higher coefficients given by the sum of
the previous-order coefficients at the two successors.
States 2 through 7 are strongly connected with a self-loop,
reachable and coaccessible. Their matrix has characteristic
polynomial $(x-1)(x^5-2x^4+x^2-x-1)$. Its row sums are at most
two, and at least one is smaller than two. The positive root
in the indicated interval is the largest positive root (the
quintic is increasing thereafter). Perron–Frobenius yields
the growth assertion, since the other contributing states
have spectral radius at most one. Dyadic sandwiching proves the
general count. Repeating the digit one alternates between
states 3 and 5 after the first two steps.

[Independent checks](period_bits.py) · [full output](period_bits.txt).
For 4096 indices we use the quadratic polynomial for $1-y$
and direct truncated powering modulo $2^{16}$, compare the mask
criterion with submask enumeration, and check parity and exact
equality. The first 98 values are also recomputed as ordinary
series. No recurrence is inferred from a numerical fit.
