# Which Hamming layers have a nonzero bit?

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara proposed studying the loss of information
by Hamming weight and after arithmetic summation. AI developed
the interchange, the support theorem and the tests.

## 1. Binary criterion

Consider the specialization $h$ from [the word note](unbalanced.md)
on a weight $w\ge2$ and depth $d\ge1$. Let $N=\lfloor w/2\rfloor$.
Write $N=B_1+\cdots+B_k$ and $d=q_1+\cdots+q_l$ in binary, with
**strictly decreasing** powers of two in each sum.
Let $s_2$ count 1 bits, with $s_2(0)=0$.

**Theorem 1.** Some convergent ordinary MZV word of weight $w$
and depth $d$ has bit 1 if and only if
$$
 \boxed{\begin{gathered}
       l\le k,\qquad q_i\le B_i\quad(1\le i\le l),\\[2pt]
       s_2(d-1)\ \le\
       \begin{cases}
          s_2(N-1)& w\text{ even},\\
          s_2(N)-1& w\text{ odd}.
       \end{cases}
       \end{gathered}}                                        \tag{1}
$$
For $w$ a power of two, the bit is the **same for all** admissible
words with that depth. It is 1 precisely for powers $d\le w/2$
of two. For $d=1$ the bit is always 1. In all remaining supported
cases there are adjacent words with different bits.

Here are the full sets at four weights.
$$
 \begin{array}{c|l}
  14 & 1,2,3,4,5,6,7\\
  16 & 1,2,4,8\\
  17 & 1\\
  18 & 1,2,3,5,9
 \end{array}
$$
A passing test at $(w,d)$ implies that the depth-$d$ lattice
strictly enlarges the depth-$(d-1)$ lattice at 2. In fact the
class modulo lower-depth inputs and twice the current lattice
is nonzero, by the normalization. Failure of (1) is an exact
statement of blindness of this **one test**, not a claim of
equality of those lattices.

## 2. Interchanges give a recursion

Let $D(w)$ be the supported depths and use $D(1)=\varnothing$.
A sum $w=u+v$ below means $u,v\ge2$ with no binary carry.
The [interchange identity](walks.md) implies
$$
 D(w)=\{d:T(w,d)\text{ odd}\}
             \ \cup\ \bigcup_{w=u+v}\left(D(u)+D(v)\right),    \tag{2}
$$
where $T(w,d)$ counts partitions without singleton blocks.
Indeed the height-one word has that bit. Admissible words with
the same letter counts are connected by interchanging unlike
adjacent interior letters. Any change forces both shorter words
to have bit 1. Conversely given such shorter words $UY,XV$,
one of $UXYV,UYXV$ has bit 1 and the other bit 0. This also gives
a constructive algorithm for producing witnesses.

For a power $w$ there is no split. Alternatively the graph
of [the walk formula](walks.md) then has just the two possible
masks 0 and $w$, hence exactly the powers $d\le w/2$ give bit 1.

**Removing redundant starting cases.** We next prove that for
$w$ not a power of two, the first set on the right of (2) can be
replaced by $\{1\}$. Suppose $T(w,d)$ is odd, $d\ge2$. Then
$d\le N$, $d$ is odd if $w$ is odd, and
$$
                 (N-d)\mathbin{\&}\lfloor(d-1)/2\rfloor=0     \tag{3}
$$
by the [partition formula](unbalanced.md). Set $P=B_1$ and
write $N=P+u$, $d=q+t$ with $q$ the largest power **strictly**
below $d$. Thus $1\le t\le q\le P$. For $q=1$, $d=2$,
$w$ is even and $u\ge1$, so both desired summands have depth 1.

If $q\ge2$, the second integer in (3) is
$q/2+\lfloor(t-1)/2\rfloor$. Suppose $u<t$.
The bottom $\log_2 q$ bits of $N-d$ represent $q+u-t$.
By disjointness, their sum with $q/2+\lfloor(t-1)/2\rfloor$
is at most $q-1$. That forces
$q/2+u\le\lfloor t/2\rfloor$ and thus $u=0,\ t=q$.
This would make $d$ even and $w=2P$, excluded. Consequently
$u\ge t$. The bottom bits in (3) now imply
$(u-t)\mathbin{\&}\lfloor(t-1)/2\rfloor=0$.
If $w$ is odd, $t$ is odd. It follows that $T(w-2P,t)$ is odd.
The split into $2P$ with depth $q$ and $w-2P$ with depth $t$
has no carry, as required.

## 3. From the recursion to a test on the digits

Iterate (2) with these starting cases. Think of the bits of $w$
as distinct labels. Each final piece has weight at least 2.
A piece with a single bit $2B_i$ may be assigned **any** power
of two at most $B_i$ as depth. A piece containing several bits
may always be assigned depth 1, and only this option is needed.
The low bit 1 of an odd $w$ has to be included in a piece with
another bit. The sum of the assigned depths must be $d$.
These rules are necessary and sufficient by (2).

Equivalently one can choose a nonincreasing list of powers
$p_1,\ldots,p_s$, with repetitions allowed, summing to $d$,
with $s\le k$ and $p_i\le B_i$. If $s<k$ or $w$ is odd, the last
power must be 1. Necessity follows by sorting the chosen capacities.
Conversely use $2B_i$ for the $i$th entry, placing any unused
bits at the last 1.

Here is a greedy version. At depth 1 stop successfully with all
remaining bits together. If just one capacity remains, it accepts
any power up to that capacity for even $w$ and only 1 for odd
$w$. Otherwise take the largest power strictly below the remaining
depth at the largest available capacity. Failure to fit is final.
To see necessity, take a feasible sorted list of length at least
two. Its initial segment must sum to the greedy power: all terms
are at most that power, and the next term divides both the power
and the previous partial sum. Hence it cannot overshoot.
Combining this initial segment frees places at the **start**
of the remaining capacities. The last 1, if required, is still
present. If the original list filled all capacities and had no 1,
split the largest remaining term in halves until all free places
are used or a 1 occurs. Both halves fit, as the newly used capacity
is larger than the old one. This produces a feasible remainder.
The one-entry case with more than one capacity already has depth 1.

The greedy steps first remove the high bits $q_i$ of $d$ down
to the last bit $q_l=2^t$. Thus $l\le k$ and the componentwise
bound in (1) are necessary. To see the last bound on $q_l$ even
when more places are available, the remaining sum cannot exceed
$B_l+\cdots+B_k<2B_l$. Once it is a power of two it must be
$\le B_l$.

If $w$ is odd, the remaining power must be halved until a 1 occurs,
so $t\le k-l$. This also suffices: strict decrease of the available
powers ensures every intermediate fit. For even $w$ one can
stop with the final capacity $B_k$, giving exactly
$t\le k-l+\nu_2(N)$. The same strict decrease shows sufficiency.
Since $s_2(d-1)=l+t-1$ and $s_2(N-1)=k+\nu_2(N)-1$, we get
(1). This proves the theorem. $\square$

## 4. A bit independent of all successive odd cuts

Take $w=3r+2,\ d=r$ and consider **both** $v$ and $h$, where
$v$ is the entire length-$r$ unipotent cut vector of
[§4 of the precision law](valuation.md). In this weight the
coordinates of $v$ have exactly one 5 among $r-1$ threes. The
domain here is the integer span of convergent motivic MZVs of
weight $w$ and depth at most $r$.

**Theorem 2.** For every $r\ge2$ we have the exact joint image
$$
 \boxed{\quad\operatorname{im}(v,h)=
   \begin{cases}
       \mathbb Z^r\times\mathbb F_2 &\text{if (1) holds},\\
       \mathbb Z^r\times\{0\}&\text{otherwise}.
   \end{cases}\quad}                                          \tag{4}
$$
Thus whenever the bit is supported, every prescribed top
vector, including **zero**, can be observed with either bit.
Neither equality nor nonequality of this bit at two inputs
would, by itself, decide the single-bracket test on their
top vectors. At $r=1$ the only depth-one input is $\zeta(5)$,
so the bit is the cut coordinate modulo 2.

Indeed $v$ is onto over the integers by
[the inverse construction](valuation.md) or [the Smith theorem](smith.md).
Write $n=r-1$ and
$Z_j=\zeta(\{3\}^j,5,\{3\}^{n-j})$ in motivic notation.
The columns of $v$ on $Z_0,\ldots,Z_n$ are $-5$ times the first
$n$ standard vectors followed by $(6,\ldots,6,1)^t$. If an
integral observation $W$ has vector $V$ then
$$
          5W+\sum_{j<n}(V_j-6V_n) Z_j-5V_n Z_n                \tag{5}
$$
has **exactly** zero top vector. At $r\ge4$ all $h(Z_j)$ are
zero by the [terminal-weight formulas](terminal.md). Therefore
whenever (1) holds, take $W$ with $h(W)=1$. Formula (5) proves
the required independence, without dividing by an even number.
In the two small cases use
$$
 \begin{array}{c|c|c|c|c}
 r&W&V&h(W)&(h(Z_j))_j\\ \hline
 2&\zeta(7,1)&(-1,-1)&1&(1,1)\\
 3&\zeta(9,1,1)&(1,1,1)&1&(0,1,1)
 \end{array}
$$
by the ordinary two-boundary cut rule and the height-one formula.
The output of (5) has bit 1 in both cases. When (1) fails every
summand at depth $r$ has bit zero, and smaller depths vanish
automatically. This proves (4). $\square$

For example, at $r=4$ take $W=\zeta(7,2,4,1)$. A witness in
$\ker v$ with bit 1 is
$$
      5W+52Z_0+32Z_1+42Z_2+50Z_3 .
$$
At $r=5$ there is no such witness, even though the cut vector
itself still has full integral image. The
[counting theorem](frequency.md) determines how often the two
cases in (4) occur.

[Exact testing script](walks.py) · [Output](walks.txt) ·
[Adjacent interchange and the two directed graphs](walks.md)
