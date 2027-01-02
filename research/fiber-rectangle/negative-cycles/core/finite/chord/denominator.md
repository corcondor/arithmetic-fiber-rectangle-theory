# A finite graph for the exact denominator of each ordered logarithm

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Research draft. Shibahara proposed using the order of the letters
and graph-theoretic tests alongside the arithmetic of the rectangle.
The translation of the logarithm into a graph and the proofs and
checks in this note are AI's development of that question.

## 1. One graph per prime and outer weight

For ordered odd weights $a\ne b$, $a,b\ge3$, put $d=a-1,e=b-1$.
Let $C_r$ be the [ordered logarithm](valuation.md) at depth $r=n+1$.
We compute the least common denominator of **every entry taken
together** in its top unipotent cut tensor, normalized by the
ordinary odd zeta letters. Neither a basis of real numbers nor
the integrality of the full motivic period is in question here.
The answer applies for every $r$ using the same graph.

Fix a prime $p$. Use the positive even vertices $v\le\max(d,e)$
other than $d$. Arithmetic in the following graph is modulo $p$.
Put
$$
 K_v=\binom{\max(v,d)}{\min(v,d)},\qquad
 t_v=1-\binom dv.
$$
Mark $v$ if $K_v\ne1$. For every even $k$ with
$2\le k<d+v$, $k\ne d,v$ and
$$
                         \binom kd-\binom kv\ne0,
$$
draw a directed edge from $v$ to $u=d+v-k$. This is a legal
vertex since the binomial condition requires $k\ge\min(v,d)$.
Mark the source too if $t_u\ne t_v$.

Define $h_p$ to be infinite if a marked vertex or a directed cycle
is reachable from $e$, and otherwise to be the longest length of
a path from $e$, in edges. Thus a safe isolated vertex has height
zero. Define
$$
 S_p=\begin{cases}
   \{p-1,2(p-1),\ldots\}&p>2,\\
   \{1,2,4,6,8,\ldots\}&p=2 .
 \end{cases}
$$
**Theorem.** The common denominator is squarefree, and
$$
 \boxed{p\text{ occurs}\quad\Longleftrightarrow\quad
          \exists l\in S_p,\qquad 0\le n-l\le h_p.}            \tag{1}
$$
In particular only $p\le r$ need testing. For odd $p$ this is
$n\ge p-1$ and $n\bmod(p-1)\le h_p$. At 2 and $r\ge2$ the only
way to miss 2 is to have odd $n\ge3$ and $h_2=0$.
Primes not dividing $K_e-1$ always occur once $p\le r$. Thus for
fixed $a,b$ only finitely many primes even need a graph.
This is an exact criterion on the tensor, and does not assert
that every projected scalar has this denominator.

## 2. Proof by removal of the first letter

In this proof label cut letters by their **exponents**, so
$A$ is the letter $d$, $V$ the letter $v$, and $[k]$ the letter
$k$. In the tensor shuffle algebra use
$$
 E(c)=\sum_{j\ge0} c^j A^j x^j,\qquad
 E(c)\shuffle E(f)=E(c+f).
$$
Products of letters in a word use concatenation. Removal of a
specified first letter is a derivation for shuffle. Let
$W_{v,j}$ be the top cut tensor of
$\zeta^{\mathfrak m}(\{a\}^j,v+1)$, and put
$H_v=\sum_{j\ge0} W_{v,j}x^j$. In particular $H_d=(E(1)-1)/x$.
For $v\ne d$ the rule on the final pair gives
$$
 D_k H_v = [k=v]+x\bigg(\binom kd-\binom kv+[k=v]\bigg)
                         H_{d+v-k},                            \tag{2}
$$
for $k<d+v$ even positive and zero otherwise. Equal neighboring
$a$'s cancel and the final term at $k=v$ in the parentheses is
the deletion of the last index. In particular
$D_d H_v=x t_v H_v$. Here $D_k$ removes $[k]$ from the left in
a cut word, and scalar brackets on the right are indicators.

Take the **integer** series
$$
         T_v= E(-t_v)\shuffle H_v,\qquad D_d T_v=0 .
$$
So no word of $T_v$ starts with $A$. We claim
$$
       [x^j]T_v\ne0\bmod p
          \quad\Longleftrightarrow\quad
            0\le j\le\text{height from }v.                     \tag{3}
$$
The constant term is $V$. At letter $v$ we have
$$
 D_v T_v=
 \begin{cases}
   K_v+(1-K_v) E(-1)&v>d,\\
   E(K_v-1)&v<d .
 \end{cases}
$$
Thus a failure of $K_v=1$ gives every positive degree. For a
letter giving an edge to $u$ the derivative is
$$
 x\bigg(\binom kd-\binom kv\bigg)
                  E(t_u-t_v)\shuffle T_u .
$$
When $t_u\ne t_v$ the coefficient on $A^{j-1}[u]$ is nonzero
at each positive $j$ because $T_u$ has no leading $A$. If the
two parameters agree, degree $j$ of this derivative is nonzero
exactly for degree $j-1$ at the new vertex. Distinct edges from a
vertex use distinct first letters. This proves (3) by induction
on degree, including the cycle case.

By the [ordered logarithm calculation, (9)](valuation.md), the
series of the desired tensors is
$$
 \left(\sum_{l\ge0}B_l A^l x^l\right)\shuffle H_e
 =
 \left(\sum_{l\ge0} B_l(t_e) A^l x^l\right)\shuffle T_e,
$$
where the right side uses the ordinary Bernoulli **polynomial**.
Here $t_e$ can be the original signed integer. Its translation
does not affect the fractional part of a Bernoulli number by
$B_l(t+1)-B_l(t)=l t^{l-1}$ for $l>0$.
By [von Staudt–Clausen](https://dlmf.nist.gov/24.10),
$pB_l(t_e)$ is integral at $p$, and reduces to a nonzero value
precisely for $l\in S_p$. Multiply by $p$ and reduce. At a fixed
total degree $n$, if a surviving term exists, choose the **largest**
such $l$. Only it can have an initial run of $l$ letters $A$,
since $T_e$ has no such first letter. The coefficient with all
$l$ letters at the front is unchanged by any shuffle multiplicity.
Thus there is no final cancellation. This proves (1).

## 3. Exact valuations, including numerator factors

A weighted version also detects common factors of **numerators**.
The following is an identity of valuations after addition. Put
$\mu_v(j)=\nu_p([x^j]T_v)$, let $\nu_p(0)=+\infty$, and use
$0\cdot\infty=0$. For any tensor series $T$ with no word starting
with $A$, and scalar coefficients $c_l$,
$$
 \nu_p\left([x^j]\left(\left(\sum_l c_l A^l x^l\right)\shuffle T\right)\right)
    =\min_{0\le l\le j}\big(\nu_p(c_l)+\nu_p([x^{j-l}]T)\big).
                                                                  \tag{4}
$$
Here coefficient extraction applies to the **whole** shuffle.
If the minimum is finite, normalize by that power of $p$ and
reduce. Take the largest minimizing $l$. Its initial run of
length $l$ isolates an entry attaining the minimum. This proves
the reverse inequality, the substantive part of (4).

For the following recurrence keep **all** nonzero integer edge
coefficients $c_{v,k}=\binom kd-\binom kv$ for $k\ne v,d$ in
the range of §1, including multiples of $p$. Put
$\delta_v=\nu_p(K_v-1)$ and $u=d+v-k$ on an edge.
Then $\mu_v(0)=0$ and for $j\ge1$
$$
 \mu_v(j)=
 \min\left\{
 \begin{array}{l}
      \delta_v\ (v>d)\quad\text{or}\quad j\delta_v\ (v<d),\\
      \displaystyle\min_{k}\left(\nu_p(c_{v,k})+
          \min_{0\le i\le j-1}
            \left(i\nu_p(t_u-t_v)+\mu_u(j-1-i)\right)\right)
 \end{array}
 \right.                                                       \tag{5}
$$
Take the minimum of the applicable first line and all second-line
values, with the empty minimum infinite. This follows at once from
the disjoint first letters and (4). Finally
$$
 \boxed{\nu_p(v(C_r))=\min_{0\le l\le n}
         \big(\nu_p(B_l(t_e))+\mu_e(n-l)\big).}                 \tag{6}
$$
Here $v(C_r)$ denotes the complete top vector. The symbol $v$ in
a subscript of (5) is instead a vertex. Formula (6) includes
common numerator divisibility at arbitrary primes. It never
requires enumerating all words.

The inner minima at a fixed edge are updated in constant time for
successive $j$: keep the minimum of $\mu_u(j-1)$ and the preceding
answer plus $\nu_p(t_u-t_v)$. This costs $O(n(V+E))$ scalar steps
after computing the weights and Bernoulli input, for $V$ vertices
and $E$ integer edges. Storage for the recurrence is $O(V+E)$
in addition to the one target sequence when stored. This counts
integer valuation arithmetic, without charging constant bit cost
to evaluation of large binomial or Bernoulli numbers.

### The first occupied binary digit at every weight

Write
$$
 \delta=\nu_2\gcd\left(K_e-1,\{c_{e,k}: k\ne d,e\}\right).
$$
This single *two-letter* content suffices for **all** $r\ge2$:
$$
 \nu_2(v(C_r))=
 \begin{cases}
   -1 & n=1\text{ or }n\text{ even},\\
   \delta-1 & n>1\text{ odd}.
 \end{cases}                                                   \tag{7}
$$
Indeed $\mu_e(1)=\delta$ and $\mu_e(j)\ge\delta$ for all positive
$j$ by (5). In the second case $l=n-1$ in (6) attains
$\delta-1$. At $l=n$ one has $B_n(1)=0$ if $e>d$; otherwise
$t_e=1-K_e$ has valuation at least $\delta$, and $B_n(0)=0$.
Every other term of the Bernoulli polynomial at $t_e$ has
valuation at least $\delta-1$ (this bound holds also for $\delta=0$).
In the first case use $l=n$. The least order is always finite.

In particular with $w=(r-1)a+b$, the exact valuation of the chord
coordinate vector is $2w-r-1$ plus $\delta$ **only** when $r\ge4$
is even, by the [precision law](valuation.md). In the other cases
it is $2w-r-1$. This conclusion about the ordered logarithms does
not by itself transfer to the single bracket applied to the spin
coefficient.

For the graph-free closed form at **all primes**, including
a classification of the first defect and the base-5 exception,
see [the digit theorem](digits.md). In particular $\delta$ in
(7) never exceeds one.

[Exact checks](denominator.py) · [record](denominator.txt).
