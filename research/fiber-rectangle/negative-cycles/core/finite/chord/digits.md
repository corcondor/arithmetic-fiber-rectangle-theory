# Digit classification of every prime in the ordered tensor

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed companion to the [valuation recurrence](denominator.md).
The question of controlling a signed sum *after* integer addition
and the use of extra ordered observations come from Shibahara.
The finite graph, digit classification and checks here are the
AI's proposed solution of the top-cut version of this question.

## 1. There is no need to build the graph

Use the same odd weights $a\ne b$, $a,b\ge3$, and put
$d=a-1,e=b-1$. Write $s_p$ for base-$p$ digit sum and
$\operatorname{wt}$ for binary digit sum. For a nonzero rational
vector its valuation is the minimum of the entry valuations.

Define the positive **symmetric** integer
$$
 D(a,b)=\gcd_{\min(d,e)<k<d+e,\ k\ \mathrm{even}}
            \left\{\binom kd-\binom ke\right\}.                 \tag{1}
$$
At $k=\max(d,e)$ the entry is, up to sign, $K_e-1>0$. In the
notation of [§3](denominator.md), $\mu_e(1)=\nu_p(D(a,b))$.
This is different from the [Smith obstruction](smith.md) for
*all* integral probes. Here the input is a particular pair
of odd zetas, with every odd two-cut output allowed.

**Theorem A (all first defects).** $D(a,b)$ is squarefree.
For each prime $p$ put $x=\min(a,b),y=\max(a,b)$. The complete
list for $p\mid D(a,b)$ is as follows, subject to $3\le x<y$.
The exponents in the table are integers.

| prime | $(x,y)$ | conditions |
|---|---|---|
| $2$ | $(2^h-1-2^i,\,2^h-1)$ | $1\le i<h$ |
| odd $p$ | $(p^s,3p^s)$ | $s\ge1$ |
| odd $p$ | $(p^h-p^i-p^j,\,p^h)$ | $0\le i\le j<h$ |
| $5$ only | $(5^h-4\cdot5^i,\,5^h-2\cdot5^i)$ | $0\le i<h$ |

Overlaps count once. In particular the only possible loss of
one denominator bit in (7) of the valuation recurrence occurs for
the first line. At even depth at least four it is **exactly**
one bit in that case.

**Theorem B (all heights).** The height from the terminal weight
$b$ in [the graph criterion](denominator.md), with $a$ fixed,
is as follows. Use the first applicable rule.

1. If $p$ is odd and $a=p^s$, use
$$
 h_p=
 \begin{cases}
   \dfrac{s_p(a-1)-s_p(b-1)}2-1& b<a,\\[3pt]
   \dfrac{b/a-3}{2}& b>a,\ a\mid b,\\
   \infty&\text{otherwise}.
 \end{cases}                                                    \tag{2}
$$
2. If $p=2$ and $a+1$ is a power of two, use
$$
 h_2=
 \begin{cases}
   \operatorname{wt}(a-1)-\operatorname{wt}(b-1)-1& b<a,\\
   \dfrac{b+1}{a+1}-2& b>a,\ (a+1)\mid(b+1),\\
   \infty&\text{otherwise}.
 \end{cases}                                                    \tag{3}
$$
3. In all remaining cases
$$
 h_p=
 \begin{cases}
  0 & p\mid D(a,b),\\
  1 & p=5,\ b=5^h,\ a=5^h-4\cdot5^i,\ 0\le i\le h-2,\\
  \infty&\text{otherwise}.
 \end{cases}                                                    \tag{4}
$$
Together with the graph criterion this determines the **exact
common denominator at every depth**, by integer operations on the
two weights and the depth. There is no test of individual MZVs.
For example, for $(41,1681)$ the all-probe Smith loss occurs
at 41 in all depths. Here $h_{41}=19$ and 41 occurs in the
denominator of the ordered tensor exactly for
$$
        r\ge41,\qquad (r-1)\bmod 40\le19 .
$$
This gives $41\ldots60$, then $81\ldots100$, and so on.
At $(21,23)$ the height at 5 is 0, but at $(21,25)$ it is 1.
Reversing $(3,25)$ changes the height at 5 from infinity to 2
by (2), since $s_5(24)=8$ and $s_5(2)=2$.

## 2. Proof of Theorem A

For odd $p$ and $x<y$ put $g=y-x$. The gcd in (1) is the gcd
of the even coefficients in degrees $0<k<y-1$ of
$$
      F(z)=(1-z)^{-x}-z^g(1-z)^{-y}.
                                                               \tag{5}
$$
This follows by shifting $k$ in (1) by $x-1$. Arithmetic below
is in $\mathbb F_p[[z]]$ unless a valuation is stated. As
$g<y-1$, vanishing requires that the first positive even degree
of $(1-z)^{-x}$ be $g$, with coefficient **one**.

Write $x=A c$, $A=p^i$, $p\nmid c$, and put $t=z^A$. We use
$(1-z)^A=1-t$. If $c\equiv-1\bmod p$, write
$c+1=p^l f$, $l\ge1$, $p\nmid f$. Then
$$
       (1-t)^{-c}=(1-t)(1-t^{p^l})^{-f}
$$
has its first positive even degree $1+p^l$ in $t$, with
coefficient $-f$. Thus $g=A+V$ with $V=A p^l$, and
$y=(f+1)V$ is divisible by $pV$. If $c\not\equiv-1$,
that first degree is 2 with coefficient $c(c+1)/2$. Hence
$g=2A$ and $c\equiv-2$ or $1$. With $c\equiv-2$ this again
gives $g=A+V$ with $V=A$ and $pV\mid y$.

In either case with $pV\mid y$, put $Q=p^{\nu_p(y)}>V$.
Now
$$
                   F(z)=(1-z^A-z^V)(1-z^Q)^{-y/Q}.
$$
Its first positive even degree is $Q+A$ with nonzero coefficient,
including when $A=V$ since $p$ is odd. Therefore vanishing through
all the required degrees is equivalent to $y=Q$: if $y>Q$,
then $y\ge3Q$ and $Q+A<y-1$. This proves both directions for
the third line of the table.

In the remaining case $c\equiv1$ and $p\ge5$ (at 3 the two
residues coincide). If $c=1$, $y=3A$ and there are no other
degrees to test after $2A$ before $3A-1$. This also gives the
second line for every odd prime, since at 3 it is covered above.
If $c>1$, the coefficient at $4A<y-1$ is
$\binom{c+3}{4}-\binom{c+3}2\equiv-5$, so only $p=5$ remains.
Set $Q=5^{\nu_5(x+4A)}\ge5A$. In this case
$$
 F(z)=(1-2t)(1-t)^2(1-z^Q)^{-(x+4A)/Q}
      =(1+t-2t^3)(1-z^Q)^{-(x+4A)/Q}.
$$
Again the first positive even term is at $Q+A$. For
$x+4A=Q$ it is outside the range. Otherwise
$y\ge3Q-2A$ so it is inside. This proves exactly the last line.

### No second factor at any odd prime

If $i=\nu_p(x)\ge1$ in the preceding cases (including
$x=p^s$), take $k=2p^{i-1}<g$. The binomial
$\binom{x+k-1}{k}$ has valuation $i-\nu_p(k)=1$, by cancelling
$(x+j)/j$ for $1\le j<k$. If $i=0$ in the third line, with
$y=Q$ and $x=Q-1-p^j$, $j\ge1$, take $k=1+p^{j-1}<g$. Then
$$
 \nu_p\binom{x+k-1}{k}=j-\nu_p(k(k-1))=1
$$
by cancelling the factors after $x+1=Q-p^j$.
For $x=Q-2$ use (5) over the integers as
$(1-2z)(1-z)^{-Q}$. At $k=1+p^{h-1}$ its coefficient is
$$
                 \frac{Q-1-k}{k}\binom{Q+k-2}{k-1}.
$$
For $h>1$ the prefactor is a unit and the binomial has valuation
one. For $h=1$ the coefficient is $Q(Q-3)/2$ and $Q\ge5$.
For the last line at $i=0$, $Q=5^h\ge25$ and $k=2$ gives
$Q(Q-7)/2+5$ of valuation one. These witnesses all lie in
$0<k<y-1$.

### The prime 2

Set $D=(x-1)/2,E=(y-1)/2$. The elementary congruence
$\binom{2k}{2D}\equiv\binom{k}{D}\bmod 4$ follows by expanding
$(1+2z+z^2)^k$ in even degrees. Thus after division of the
indices by two we must test *all* degrees $1,\dots,E-1$ of
$$
         (1-z)^{-D-1}-z^{E-D}(1-z)^{-E-1}.
$$
Substituting $z=t/(1+t)$ modulo 2, the condition reads
$$
       (1+t)^{D+1}(1+t^{E-D})=1\bmod t^E .
$$
Necessarily $E-D=2^{\nu_2(D+1)}=U$. Then the left side is
$(1+t)^{E+1}$ so $E+1$ must be a power of two. Conversely these
conditions hold for precisely the pairs in the first line.
For $U>1$ take $k=U/2$ in the halved series. The coefficient
$\binom{D+k}{k}$ has valuation one by the same cancellation as
above. For $U=1$, $k=1$ gives $D=2^{h-1}-2$ of valuation one.
This proves Theorem A.

## 3. Proof of Theorem B

A finite height entails an unmarked directed acyclic graph
on all reachable vertices. All vertices then have $K_v=1$
and the same $t_v$ modulo $p$. Above $d$ this means $t_v=1$,
below $d$ it means $t_v=0$. Thus no edge may cross the threshold.
There must be a reachable sink, exactly a pair in Theorem A.
We use the digit test for a binomial throughout: in the expansion
of $(1+z)^n$ modulo $p$, multiply
$\prod_i (1+z^{p^i})^{n_i}$ for the digits $n_i$ of $n$.
In particular $\binom nk$ is nonzero precisely for digitwise
containment.

### 3.1. Outer prime powers

First take $a=P=p^s$ at odd $p$. Then
$\binom{P-1}{v}=(-1)^v$ for $0\le v<P$. For even $v<d$
and $k=d+z>d$ with $0<z<v$, both binomials in the edge test
are zero modulo $p$ because $k\bmod P=z-1$. For $k<d$,
the targets are $v<u<d$. In fact
$$
 \binom{k}{v}=\binom{P-1-(u-v)}v=\binom{u}v\bmod p
$$
as $v$ is even (expand $(1+z)^{P-1-(u-v)}$).
Thus all strict digitwise increases between even vertices below
$d$ are allowed. Each step adds at least two to digit sum and
one can always add exactly two while leaving a deficit of at
least two, by filling digit positions of $d$. This gives (2)
for $b<a$.

Above $d$, $K_v=1$ requires $v=L P-1$ so $L=b/a$ is odd.
For $k>v$ one has $k\bmod P<P-1$ and no edges. For $d<k<v$
the allowed $k$ are precisely $k=L'P-1$ with odd
$1<L'<L$. The targets are **all** odd multiples strictly between
$a$ and $b$ in weight notation, proving (2).

At 2 first halve all exponents by the digit test. If
$P=(a+1)/2$ is a power of two, the halved threshold is
$P-1$ and there is no parity constraint on the halved exponents.
The preceding argument works verbatim with each digit step of
size one, and every integral multiple above $P$. This proves (3).

### 3.2. Non-powers with the terminal weight above the outer one

Suppose $b>a$ has finite height. Write
$\phi_a(z)$ for the even part of $(1-z)^{-a}$ modulo odd $p$,
and $t$ for its smallest positive occupied degree. For
$0<j<b-a$ even, an edge goes to weight $b-j$ exactly when the
coefficient at $j$ is nonzero: here the edge letter is $k=d+j<e$.
At $j=b-a$ the coefficient must be one by the vertex condition.
It follows by repeatedly subtracting $t$ that $b=a+m t$ for an
integer $m\ge1$, with every weight $a+t,\ldots,a+m t$ at step
$t$ reachable, and $a+t$ a sink. In particular each of the
coefficients at $t,2t,\ldots,m t$ must be one.

A sink of the form $(p^s,3p^s)$ has already been treated.
For $a=Q-A-V$, where $Q=p^h$ and $A\le V<Q$ are powers of
$p$, its $t$ is $A+V$. The even part comes from
$$
              (1-z^A-z^V+z^{A+V})(1-z^Q)^{-1}.
$$
Here $2t<Q+A$ since $A+2V<Q$ except for $p=3$,
$A=V=Q/3$, which has power outer weight. Thus $2t$ has
zero coefficient. For the extra case $a=5^h-4A=Q-4A$
with $Q\ge25A$, $t=2A$; the even coefficients from
$(1-z^A)^4/(1-z^Q)$ in degrees $2A,4A,6A$ are $1,1,0$.
For $b=Q$ the only downward edge below $k=e$ goes to $Q-2A$,
the sink. There are no crossing edges: the even part of
$$
          ((1-z^A)^4-z^{4A})/(1-z^Q)
$$
has no coefficients at $4A<j<Q-1$, exactly the test at $k>e$.
Hence this case has height one.

At $p=2$ use the halved exponents again. Put $D=(a-1)/2$.
By the first line of Theorem A the necessary sink has
$D+1=P-U$ with $P,U$ powers of two and $P>U$. The generating
series $(1-z)^{-D-1}=(1+z^U)/(1+z^P)$ has first positive
index $U$. Index $2U$ is zero unless $P=2U$, the power case
of (3). This settles all $b>a$.

### 3.3. Non-powers with terminal weight below the outer one

It remains to exclude extra vertices with finite height below $d$.
At 2 the presence of a sink on this side forces (3). At odd
$p$, a sink below the threshold leaves only
$a=3A,\ A=p^s,\ p\ge5$, or $p=5,\ a=Q-2A,\ Q=5^h\ge25A$,
where $A$ is a power of 5. For $Q=5A$ the latter would reduce
to the former. We check these cases directly. We use the
following observation: if $0\le l<A-1$, some power $I$ of $p$
can be added to $l$ without a carry and with $l+I<A$.
Choose one base-$p$ digit that is not full.

* Suppose $a=3A$. Write $v=jA+l<d$ with $0\le l<A$.
The unmarked condition gives $1=(-1)^j\binom 2j$, so $j=0,2$.
If $l=A-1$ only the sink is possible. Otherwise take
$k=v+A+I$. Since $l$ is even, $l+I<A-1$. We have
$\binom kd=0$ and $\binom kv=(j+1)\binom{l+I}l\ne0$ modulo $p$.
The target $u=d-A-I$ has leading block 1 and is marked.
The requirements $k\ne d,v$ and $k<d+v$ follow from these
block digits and $A+I<d$.

* Suppose $a=Q-2A$, $M=Q/A\ge25$. As before write $v=jA+l$.
Now the unmarked condition is
$$
             1=(-1)^j\binom{M-3}j=\binom{j+2}2\bmod 5,
$$
so $j\equiv0,2\bmod5$. If $l<A-1$, take $k=v+A+I$.
When $l+I=A-1$ one could not infer $\binom kd=0$ from the
last block alone. In that case $j$ is odd and $j\le M-5$,
so $k<d$ instead. In all cases $\binom kd=0$ and
$\binom kv=(j+1)\binom{l+I}l\ne0$ modulo 5. The target
$u=d-A-I$ has leading block $M-4\equiv1\bmod5$, so it is marked.

  Finally let $l=A-1$, so $j$ is even. For $j\equiv0\bmod5$
other than the sink $j=M-5$, take $k=v+4A<d$.
The coefficient $\binom kv$ is nonzero by the digit test,
and $u=d-4A$ has block $M-7\equiv3\bmod5$.
For $j\equiv2\bmod5$, $j<M-3$, some digit above the units is
not full in the base-5 expansion of $j$ within $M$.
Choose $I=5^z$ at such a digit position $z>0$. Then $j+1+I$ has no carry, is less than
$M$ and ends in 3, so it is less than $M-3$.
With $k=v+(1+I)A<d$ the coefficient $\binom kv$ is nonzero
and $u=d-(1+I)A$ has block $M-4-I\equiv1\bmod5$.
All these edges reach a marked vertex.

This completes the proof with no size restrictions. In particular
cycles do not supply any missing finite-height families.

[Exact integer tests](denominator.py) · [record](denominator.txt).
