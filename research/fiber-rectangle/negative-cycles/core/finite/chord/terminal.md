# The depth selected by a single exceptional index

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. The question of reading bits after addition, the
comparison of ordered tests and a fixed equal-weight test, and
the link to the original nonvanishing question are Shibahara's.
The formulas, rank-one method and checks below were developed by AI.

## 1. Statement

Write $\zeta(\cdot)$ for ordinary **motivic** MZVs, with summation
indices strictly decreasing. For $n\ge1$ and distinct odd $a,b\ge3$
define the integer-coefficient test
$$
 Z_{a,b,n}=\sum_{i=0}^n(-1)^i\binom ni
              \zeta(\{a\}^i,b,\{a\}^{n-i}).
$$
Let $h$ be the [leading bit](unbalanced.md) at weight $an+b$ and
depth $n+1$, extended linearly. It uses the Galois projection at
cyclotomic character 5, scaled by $4^{n+1}(an+b)!$. Put
$$
     A=2^{1+\lfloor\log_2 a\rfloor},\qquad c=A-a,
     \qquad 0<c<A/2 .
$$

**Theorem.** The exact test for a 1 is
$$
 \boxed{\quad h(Z_{a,b,n})=1
 \quad\Longleftrightarrow\quad
 n=2^{\nu_2(b-a)}\quad\text{and}\quad
 \frac{b-a}{n}\equiv-a\pmod{A/2}.\quad}                       \tag{1}
$$
Thus **at most one depth** $n+1$ is detected for a fixed ordered
pair, and for $a=3$ exactly one. In particular:

| $a,b$ | detected depth $n+1$ |
|---|---:|
| 3,5 | 3 |
| 3,7 | 5 |
| 3,35 | 33 |
| 5,3 | 3 |
| 5,7 | none |
| 9,5 | 5 |
| 41,1681 | none |

Whenever the bit is 1, $Z_{a,b,n}$ cannot be expressed as a
$\mathbb Z_{(2)}$-linear combination of ordinary motivic MZVs of
the same weight and smaller depth. This also holds modulo twice
the integral-at-two span at depth $\le n+1$. This says nothing about
arbitrary rational reductions. Zero bit does not prove a reduction.

The binomial test is on the **original indices**. The same binomial
coefficients on the **order of successive cuts** give a different
functional. The prescribed spin test is in turn on a specified
input to that second functional. See
[§5 of the precision law](valuation.md). In particular (1)
does not assert a zero of a single-bracket coefficient.

## 2. All positions before addition

For $b\ge2$ (also even or equal to $a$) set $x=b-1$. Use $h_i(n)$ for
the bit of the summand with $i$ copies of $a$ at the start, before
multiplication by the binomial. Define
$$
 T_l=\left\lfloor\frac{x-(l-1)c}{A}\right\rfloor,\qquad
 V_j=\binom{T_{2j}+j-1}{j}\quad(j\ge0).
$$
Negative upper indices use generalized binomials; here the only
possible negative top is $-1$. Use $u\mathbin{\&}v$ for binary AND.
We prove
$$
 \begin{aligned}
 h_0(2j)&=V_j,\\
 h_0(2j+1)&=\mathbf1_{\,a\,\&\,(x+2ja)=0}\, V_j,                \tag{2}\\
 h_i(n)&=\binom ni h_0(n)
       +\binom{n-1}{i-1}\binom{an+b}a h_0(n-1)\quad(1\le i\le n).
                                                                    \tag{3}
 \end{aligned}
$$
All bit equations are in $\mathbb F_2$. For $a=3,b=5$ the vectors
starting at $n=0$ are $1,\ 11,\ 011$, and then the zero vector at
every $n\ge3$. Indeed for $x=4$, $V_j=0$ for $j\ge2$, and the
second term of (3) vanishes at $n=3$. A
[separate finite certificate](cyclic.md) for $a=3$ does not use
the general proof of (2).

## 3. A single outer product suffices

Work throughout in the divided-power algebra of
[the word recurrence](unbalanced.md). For a square matrix $X$
write $E=\sum_{l\ge0}t^{[l]}X^l$. In a scalar commutative
divided-power algebra over $\mathbb F_2$ the square of any
positive-order series is zero. In particular any scalar series
with constant term 1 squares to 1. This applies with central
formal variables adjoined.

Take $X$ block diagonal with entries $z$ and $X_0$, where $X_0$
is the shift with ones directly above the diagonal on indices
$0,\ldots,a-1$. Put
$$
        v=\binom{1}{e_{a-1}},\qquad R=(0,e_0^t),\qquad Y=vR .
$$
Then $R X^j v=\mathbf1_{j=a-1}$ and $Rv=0$. The matrix $F$ of
(1) in the word note has constant upper left block 1 and zero
lower left block. Its upper right row is denoted $f$.
The degree $x+1+an$, coefficient $z^x$ in $f_0$ reads exactly
$h(X^xY(X^{a-1}Y)^n)$: the first $Y$ enters the cycle, and
every circuit starting and ending at 0 reads $X^{a-1}Y$.

Set $s=t^{[a-1]}$ and introduce two scalar series in $t$ with
a polynomial variable $u$:
$$
  p'=s q,\qquad q'=u q+s p,\qquad p(0,u)=q(0,u)=1 .
$$
Then $q(t,u)=p(t,u)\sum_{l\ge0}u^l t^{[l]}$, and $p^2=1$.
We claim
$$
                   F^{-1}v=p(t,X)v,\qquad RF=R p(t,X).
$$
Indeed for $U=F^{-1}v,\ B=RF$ the word equation gives
$U'=E U(B E U)$ and $B'=(B E U) B E$. The proposed pair solves
these equations because $R p E p v=R E v=s$, and the initial
conditions determine the answer. This step avoids any unproved
assumption about rank or a truncation at finite weight.

Write $p_j=[u^j]p,\ q_j=[u^j]q$ and let $C$ be the top entry
of $FEp(t,X)v$. From $F'=v R p+C_{\rm col} R q$ with
$C_{\rm col}=F E p(t,X)v$, we obtain
$$
       C=q(t,z)+\sum_{j=0}^{a-1} f_j q_{a-1-j},\qquad
       f_j'=p_j+C q_j,\quad f_j(0)=0 .                         \tag{4}
$$
Only positive $z$ powers will be needed. The $p_j$ in the second
formula have none. In particular $[z^x]f_0'=[z^x]C q_0$ for $x>0$.

## 4. The scalar factors

Each monomial of $q$ has the form $u^j t^{[j+al]}$. Denote its
coefficient by $Q_l(j)$. We have $Q_0(j)=Q_1(j)=1$ and
$$
 Q_l(j)=\sum_{\substack{0\le b'\le j\\ b'\equiv(l-1)c\bmod A}}
                         Q_{l-2}(b')\qquad(l\ge2).              \tag{5}
$$
In fact $q'=uq+sp$ gives the first difference in $j$, using zero
at $j=-1$. For $l\ge2$ the $p$ equation then gives two binomials
with lower argument $a-1$ and upper arguments $j+al-1$ and
$j+a(l-1)-1$. An odd binomial forces the residue modulo $A$ of
its upper argument to be at least $a-1$. The two residues differ
by $a$. If the first is $\ge a$, the second is $\le c-1<a-1$.
Thus the first is $a-1$ and the second $A-1$, which also suffices
by the binary binomial rule. This gives (5).

Unroll (5). The choices in increasing order have values
$(i-1)c+A k_i$ for $i=2,4,\ldots,l$ or $i=3,5,\ldots,l$.
The first offset is $c$ or $2c<A$. Since $0<2c<A$, exactly
the weakly increasing nonnegative $k_i$ occur. Hence, with
$j=x$ and $p_*=\lfloor l/2\rfloor$,
$$
             Q_l(x)=\binom{T_l+p_*}{p_*}\pmod2.               \tag{6}
$$
Here $T_l\ge-p_*$ for $x\ge0$, so when $T_l<0$ the displayed
coefficient is zero. In particular
$$
 q_j=\sum_{\substack{l\ge0\\ (l-1)c\le j}} t^{[j+al]}
       \quad(0\le j<a),\qquad q_0=1+t^{[a]}.                 \tag{7}
$$

## 5. Folding a binomial sum by its residue class

Define $V(n)=[z^x t^{[x+an]}]C$, with $x>0$. By (4) and (7)
no other degrees at $z^x$ can occur. For $l\ge1$ define
$$
 K_l(s_0)=
 \sum_{\substack{0\le i<la\\ i=j+ad,\ 0\le j<a\\
           j\ge (d-1)c,\ a-1-j\ge(l-2-d)c}}
   \binom{s_0+i}i\binom{s_0+la}{la-1-i}.
$$
Here and below $s_0$ is an integer, not the series $s$. These
binomials multiply a term of $C$ first by $q_j$, then, after
one integration, by $q_{a-1-j}$. Thus
$$
 V(n)=Q_n(x)+\sum_{k=0}^{n-1} K_{n-k}(x+ka)V(k).             \tag{8}
$$

**Folding lemma.** $K_1(s_0)=1$. For $l\ge2$,
$$
         K_l(s_0)=\mathbf1_{(s_0-c)\bmod A\ \ge(l-2)c}          \tag{9}
$$
with least nonnegative residues.

**Proof.** Put $L=la$. Without the restriction on $i$, weight each
term by $U^i$. Its sum is the divided coefficient of degree $s_0+L$
in
$$
 D(t)=\exp(t)\int_0^t u^{[s_0]}\exp(Uu)\,du ,
$$
where the exponential uses divided powers and the integral shifts
the index by one. From $D'=D+t^{[s_0]}\exp((1+U)t)$, the sum is
$\sum_{i=0}^{L-1}\binom{s_0+i}i(1+U)^i$. At $U=1$ this is 1,
settling $l=1,2$. When $L\ge A$ its reduction modulo
$1+U^A=(1+U)^A$ is the binomial series of **$U^{-s_0-1}$**.
So summing over any union of residue classes modulo $A$ tests
membership of the single class $-s_0-1$.

For $l\ge2$ in the original range $0\le i<L$, the allowed
intervals are
$$
              dA-c\le i<(d+1)A-(l-1)c,\qquad 0\le d<l .
$$
Indeed $i=j+ad$ and the two bounds on $j$ give these endpoints.
For $d=0$ or $d=l-1$, intersect with $[0,L)$; for the other
endpoints $ad\le i<(d+1)a$ is automatic. Equivalently
$(i+c)\bmod A<A-(l-2)c$. This remains true when all intervals
are empty. Since $L\ge A$, testing $i=-s_0-1$ gives (9).
$\square$

## 6. Telescoping to a single binomial

For $k\le n-2$ the condition in (9) reads $T_{k+2}=T_n$:
one subtracts $(n-k-2)c$ from $x-(k+1)c$ without crossing
a multiple of $A$. The term $k=n-1$ always occurs.
The floors $T_j$ stay the same or drop by one, and two drops
cannot be consecutive because $2c<A$.

Initially $V(0)=1,\ V(1)=0$. When $n\ge2$ and $T_n=T_{n-1}$,
comparison of (8) at $n$ and $n-1$ gives
$V(n)=Q_n(x)+Q_{n-1}(x)$. More explicitly the common earlier
sum cancels and the extra term is $V(n-1)$. By (6), this is
$V_{n/2}$ for $n$ even and zero for $n$ odd. If
$T_n=T_{n-1}-1$, only $V(n-1),V(n-2)$ occur in (8).
For $n=2j$ the latter, by induction, is
$\binom{T_n+j-1}{j-1}$, since $T_{n-2}=T_n+1$.
For $n=2j+1$ the former is $\binom{T_n+j}{j}$.
In each case the remaining one is zero. Thus by Pascal,
including top argument $-1$ where necessary,
$$
                  V(2j)=V_j,\qquad V(2j+1)=0.
$$
Finally multiplying $C$ by $q_0=1+t^{[a]}$ in (4) adds precisely
the no-carry condition in (2). This proves the first-slot formula.

## 7. Moving the exceptional index

For $b=a$ the first-slot result gives the bit 1 for $\zeta(a)$
and 0 for all longer pure repetitions. In fact for $j\ge1$ the
floor in $V_j$ is $1-\lceil(2jc+1)/A\rceil$, between $1-j$
and 0. At $j=0$ the odd case is zero since $a$ is not a power
of two.

Apply the usual convergent stuffle product, in the common
specialization. This can also be read directly on the stable
associator, by [Furusho, Theorem 0.2](https://arxiv.org/pdf/0808.0319#page=2)
and the [Galois fixed-point construction, §3](https://arxiv.org/pdf/1002.2331#page=5).
With the signs of our iterated integrals each index contributes
one minus sign, immaterial here. In the product of $j$ copies
of $a$ in one word with the word starting with $b$ followed by
$n-j$ copies of $a$, merged indices have lower depth and thus
an extra factor of 4. The factorial on the total weight gives
$$
 \sum_{i=0}^j\binom{n-i}{j-i}h_i(n)=
 \binom{an+b}{aj} h(\{a\}^j) h_0(n-j).
$$
For $j=0$ the empty word gives 1. The matrix on the left is
self-inverse modulo 2, by the binomial theorem. Only columns
0 and 1 of its inverse are needed, proving (3).

## 8. The depth test

In the binomial test (1), (3) gives the residue
$$
       \binom{2n-1}{n-1}\binom{an+b}a\, h_0(n-1),              \tag{10}
$$
by Vandermonde and the evenness of $\binom{2n}n$.
The first factor requires $n$ a power of two by the no-carry
rule for $n+(n-1)$. At $n=1$ the middle factor is even. Take
$n=2^u\ge2$ and $j=n/2-1$. Write
$$
                x-(n-2)c=A k+t,\qquad 0\le t<A .
$$
By (2), $t\mathbin{\&}a=0$ is necessary, whence $t\le c-1$.
Now $(an+b)\bmod A=2a+1+t-A$ is positive and at most $a$.
For $\binom{an+b}a$ to be odd this residue must be at least
$a$. Therefore $t=c-1$, which also suffices for both conditions.

Since $t+c<A$, $T_{2j}=k$. The remaining factor
$\binom{k+j-1}j$ is odd exactly when $k\equiv1\bmod n/2$.
Indeed $j=2^{u-1}-1$ and the low $u-1$ bits of the top must all
be 1, also valid for the generalized top $-1$. Thus
$b-a=(k-1)A+nc$ is congruent to $nc$ modulo $nA/2$.
Conversely this congruence forces $t=c-1$ and
$k\equiv1\bmod n/2$. As $c$ is odd and $A/2$ even this proves
(1), including $b<a$. $\square$

[Python, three calculations](terminal.py) · [Exact output](terminal.txt)
· [A second proof at outer weight 3](cyclic.md) ·
[The projection on cut orders](valuation.md)
