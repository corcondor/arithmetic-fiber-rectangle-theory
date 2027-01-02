# The nine initial depths for each positive excess

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Companion proof to [raising by nine](operation.md).
Unrefereed. The finite part requires only small integers and powers,
not a truncated search over all possible weights.

## 1. Explicit words

Write $d=w-3r$ and $B_d=\sigma_{3+d}$. For **every** positive
even $d$ write $r=s+9k$, $1\le s\le9$. Use
$$
 H_0=\operatorname{ad}_A^{s-1} B_d,\qquad
 H_{i+1}=\{H_i,O\},\quad 0\le i<k .
$$
Then $F=H_k$ has weight $w$, depth $r$ and $L_F\ne0$. Moreover its
sign is exactly the sign in the following table at depth $s$.
The sign string lists $d=2,4,\ldots,D-2$ in order. From $D$ on
the sign is $(-1)^{s-1}$.

| $s$ | $D$ | earlier signs |
|---:|---:|:---|
| 1 | 2 | — |
| 2 | 2 | — |
| 3 | 6 | `++` |
| 4 | 10 | `+---` |
| 5 | 18 | `+-++++++` |
| 6 | 28 | `+------------` |
| 7 | 40 | `---++++++++++++++++` |
| 8 | 52 | `-++----------------------` |
| 9 | 68 | `-++-+++++++++++++++++++++++++++++` |

This is not a sign prediction for the repeated $A$-bracket beyond
the initial strip. For instance $r=10,d=2$ now uses $\{B,O\}$
instead of the ninth power of $\operatorname{ad}_A$ on $B$.

For $d=0,r\ge4$, take $4\le s\le12$ with $s\equiv r\pmod9$
and start at $\operatorname{ad}_A^{s-4}E$. The values $L$ for
these nine words are as follows.
$$
 \begin{array}{r|r}
 s&L\\\hline
4&-27520\\
5&589824\\
6&3631939584\\
7&4581174018048\\
8&3426996329644032\\
9&-18460053305347276800\\
10&-226691143472002828861440\\
11&-2200634309106973650997739520\\
12&-22871724806069449069766545244160
 \end{array}
$$
They follow by the symbol rule
[(6)](operation.md), [symbol.py](symbol.py), or independently from
[the older calculation](../fourth/seeds.py) after multiplying its
scaled values by $2^{s-1}$. From each initial word repeat the same
operation, preserving the sign. For $d=0,r=1$ use $A$. In
depths 2 and 3 there is no class of excess zero, by generation
through depth three by the odd letters and $\{A,A\}=0$
([Brown, §7](https://arxiv.org/abs/1301.3053)). No assertion
below excess zero is needed.

## 2. Short, uniform certificate for all the larger terminal weights

We include the recurrence for the positive-excess strip so that the
proof does not need the larger [certificate through depth 1024](../resonance/README.md).
It uses the leading symbol of (6) of [the operation proof](operation.md).
Start at $U=\sum u_i v^{4i-4}p^i$ and write $D$ for its variation
in direction $[A,U]$ in the symbol rule. On the variables this gives
$$
 D u_m=-m\sum_{i+j=m}(ij+2(i-j)^2)u_i u_j.
$$
Indeed $A$ multiplies frequency $i$ by $i^2$ and increases the
offset by two. Use (6) and average the two orders of $i,j$.
At $u_1=1$ and all others zero, write $g_m=(D^{m-1}u_m)(e)$.
Leibniz gives
$$
 g_1=1,\qquad
 g_m=-m\sum_{i+j=m}\binom{m-2}{i-1}
             (ij+2(i-j)^2)g_i g_j .
$$
For the leading scalar of $\operatorname{ad}_A^{n-1}B_d$ write
$h_{n,t}$ for the value of its $t$-th $D$ derivative at $e$,
summing frequencies. It can only have come from frequency $n+t$
by degree and frequency. At step $n\to n+1$ the derivative of the
old symbol gives $h_{n,t+1}$. In the two other terms in (4) the
frequency-$i$ symbol meets one input of frequency $j$ with $m=i+j$.
The factor $-D_H A+[H,A]$ is
$$
 -(m^2-j^2)(-4i-j(d-2))+2ij^2
       =2i(2m^2-j^2)+(d-2)j(m^2-j^2).
$$
This proves
$$
\begin{split}
 h_{1,t}&=(t+1)^{d+2}g_{t+1},\\
 h_{n+1,t}&=h_{n,t+1}+\sum_{l=0}^t\binom tl g_j h_{n,l}
             \{2i(2m^2-j^2)+(d-2)j(m^2-j^2)\},\\
 i&=n+l,\quad j=t-l+1,\quad m=n+t+1 .
\end{split}
$$
In particular $L_{H_0}=2^{s-1}h_{s,0}$. The $g_m$ here are
the [old unscaled integers](../fourth/intervals.py) divided by
$2^{m-1}$. This explains the different power of two.

Propagate coefficients in the basis $j^d d^i$ by this recurrence
for $n+t\le9$. At the final step
$$
 h_{s,0}=s^2g_s\,s^d+\sum_{1\le j<s,\ 0\le i<s}a_{ji}j^d d^i .
$$
Indeed reaching index $s$ requires the derivative term at every
step and there are at most $s-1$ affine factors. At $d=D$ check
$$
 |s^2g_s|\,s^D>\sum |a_{ji}|j^D D^i,\qquad
 (s-1)(D+1)^{s-1}<sD^{s-1}.
$$
The second inequality makes every summand divided by $s^d$ decrease
with each subsequent integer $d$. The first therefore persists.
Only the indicated short strings remain to be tested. The complete
calculation is [initial.py](initial.py) with
[output](initial.txt). Finally apply (2) of the operation proof $k$
times. Every multiplier used here is positive. This proves the
corollary in all the stated bidegrees.
