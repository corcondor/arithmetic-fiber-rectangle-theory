# A decomposition of the adjoint paths

This is the path lemma for [the logarithmic bound](logarithmic.md).
Keep its assumptions $512\log m\le d<m$, $T<12m$. In particular
$m>4096$, $-1<\beta<12m$, $s\le m+1$.

## 1. Telescoping two triangular recurrences

Extend $\gamma_j,b_j,C_j=\gamma_j/b_j$ from
[adjoint.md](adjoint.md) to all $j\ge1$. We have $0<\gamma_j\le1$,
since for $n\ge2$ the $l\ge2$ terms in that recurrence together
cost at most $n^{1-d}<\alpha/n$ by induction and positivity follows
by symmetrization. Also $b_{n+1}\ge1/(2n)$ by comparing factors
after the first with $1-1/j$. Thus
$|C_{n+1}-C_n|\le2n^{2-d}$ for $n\ge2$, and $C_1=C_2=1$.
In particular $1/2<C_j,C_\infty<2$, where $C_\infty$ is the limit.
Set $c_j=C_j/C_\infty$. Then
$$
 c_j=1-\sum_{n\ge j}\sum_{1\le p\le n/2}
      \bigl(A_p(n)c_{n-p}+\mathbf1_{2p<n}D_p(n)c_{n+1-p}\bigr),
                                                                    \tag{1}
$$
$$
 \begin{aligned}
 A_p(n)&=\binom n p^{-d}
    \gamma_{p+1}\frac{n-p-\alpha(p+1)}n
    \prod_{l=0}^p\frac{n-l}{n-l-\alpha},\\
 D_p(n)&=\binom n p^{-d}
    \gamma_p\frac{p-\alpha(n+1-p)}n
    \prod_{l=0}^{p-1}\frac{n-l}{n-l-\alpha}.
 \end{aligned}
$$
Indeed in $C_{n+1}-C_n$ split the index $l-1$ as $p$ or $n-p$.
At equality one must keep only one term.

Write $t_i=\sum_{l=1}^{m-i}V_{i,l}t_{i+l}$, $t_m=1$, for the
full recurrence (4) of [adjoint.md](adjoint.md) with $\beta$ in
place of $k-\alpha$. There are two kinds of transitions. Retain
$l=1$ and $l=p+1$ with $p\le i$ in the restricted recurrence
$t_i^\circ$, with $t_m^\circ=1$. A transition with $p>i$ will be
handled separately. Here are the coefficients after removing the
identity in the first transition:
$$
 \begin{aligned}
 V_{i,1}-1&=v_0(i)=-\frac{\alpha i+\beta}{i+\beta}(i+1)^{-d},\\
 V_{i,p+1}&=v_p(i)=
 \frac{(-1)^p\gamma_{p+1}}i
 \frac{\binom{m-i-1}p}{\binom{i+p}p^{d+1}}
 \prod_{l=0}^p\frac{i+l}{i+l+\beta}\\
 &\hspace{6mm}\cdot\left(i+\beta(p+1)-(\alpha i+\beta(p+1))
                  \left(\frac{p+1}{i+p+1}\right)^d\right) \quad(p\ge1).
 \end{aligned}
$$
Use the polynomial definition of the numerator binomial even when
its upper argument is negative. Define the bounded solution
$$
 t^*_j=1+\sum_{i\ge j}
       \left(v_0(i)t^*_{i+1}+\sum_{p=1}^i v_p(i)t^*_{i+p+1}\right).  \tag{2}
$$
The norm bounds below prove existence and $1/2<t^*_j<2$.
Subtract the next equation. If $j<m$ then
$\binom{m-j-1}p=0$ for $m-j\le p\le j$. It follows that
$$
 t_j^\circ=t_j^*/t_m^*\quad(1\le j\le m).                          \tag{3}
$$
This extension to infinity avoids moving upper limits in the
continuations below.

## 2. Grouping by the sum of the step sizes

Expand (1), (2) by iteration. Assign cost $p$ to $A_p,D_p,v_p$
for $p\ge1$, and cost one to $v_0$. For an integer offset $h\ge0$
let $W_{P,h}(j)$ collect all terms of total cost $P$ in the product
$c_jt^*_{j+h}$. In particular $W_{0,h}=1$. Write
$\rho=m^{18}2^{-d}<m^{-335}$. We will use the following bounds.
* The expansion converges absolutely and $|W_{P,h}(j)|\le\rho^P$.
* At integers $j\ge8P+1$, $P\ge1$, it agrees with a holomorphic
  function $W_{P,h}(z)$ on a neighborhood of
  $\Re z\ge8P+1/2$ or $|\Im z|\ge8P$. There the same bound holds.
  Only this term of fixed cost is continued. We need no global
  interpolation of the integer sequence.
* For $P\ge2$, at integers $1\le j\le m$ and on the vertical
  line $\Re z=8P+1/2$ (where we use $8P<m$),
  $$
   |z^d W_{P,h}(z)|\le m^{24P}(2/3)^{(P-1)d}.                    \tag{4}
  $$
  At small integers the left side means the actual integer argument
  in the expansion, including the restrictions in (1), (2).

### Integer bounds

At any step with fixed cost $p\ge1$, the sum in absolute value
of its possible coefficients, including all choices of the summation
index and all types of that cost, is at most $m^{15p}2^{-pd}$.
To see this, for (1) use
$\binom n p\ge(n/p)^p$ at $n\ge2p$ and bound the factors in the
two products by 2. For $v_p$ use
$$
 \left|\frac{\binom{m-i-1}p}{\binom{i+p}p}\right|
 =\prod_{l=1}^p |1-m/(i+l)|\le(1+m)^p,\qquad
 \binom{i+p}p\ge ((i+p)/p)^p .
$$
Here $i\ge p$, each factor $(i+l)/(i+l+\beta)$ costs at most
$m+1$, and the bracket divided by $i$ costs at most
$2+24m(p+1)\le m^{3p}$. For $v_0$ the multiplier of
$(i+1)^{-d}$ is at most $m^3$. The sum of the remaining powers
uses $\sum_{n\ge2p}(p/n)^{pd}\le 2^{-pd}(1+2p/(pd-1))$,
also applicable at $n=i+p$ or at $p=1,n=i+1$.
These estimates give the claimed bound with slack, also for $p>m$.
They prove convergence by the geometric series in operator norm
on bounded sequences. In each product, compose the costs in at
most $2^P$ ways and choose a split between the two factors in at
most $P+1$ ways. This proves $|W_{P,h}(j)|\le\rho^P$.

For (4) at an integer we need only sharpen the *first* step in a
nonempty factor. The relevant binomial is $\binom n p$, with
$n\ge\max(j,2p)$, including $n=i+1$ for $v_0$.
The inequality
$$
 \binom n p\ge n(3/2)^{p-1}
$$
follows since $\binom n p/n$ is nondecreasing in $n$ and
the ratio of $\binom{2p}p/(2p)$ at consecutive $p$ is
$2p(2p+1)/(p+1)^2\ge3/2$.
Thus summing after multiplication by $j^d$ costs at most
$(2/3)^{(p-1)d}(1+j/(d-1))$ in the power factor. Later steps retain
$2^{-pd}$ at their respective costs. This proves (4) on the integers.

### Complex bounds

In a word of cost $P$ starting at $j\ge8P+1$, write each summation
index in (1) or (2) as the current argument plus $l\ge0$.
The argument in (1) drops by at most the cost so far. In (2) it
increases. Thus $2p<n$ and $p\le i$ throughout. Every variable $n$
or $i$ now has the form $z+$ an integer shift, with shifts bounded
below by $-P$. Continue these words only, summing over the
nonnegative $l$'s. In the stated complex domain,
$|n|,|i|\ge7P$, and denominators with bounded downward shifts are
separated from zero. In particular $|i+l+\beta|\ge1$ for
$l\ge0$ and $|(p+1)/(i+p+1)|\le1$.

As before, the prefactors outside the negative binomial powers
cost at most $m^{10p}$ for each type. For example use
$|1-m/(i+l)|\le1+m$ for $l\ge1$ and
$|(i+l)/(i+l+\beta)|\le1+|\beta|$. With $w=n$ or $w=i$,
each inverse binomial power is at most
$(2p/|w|)^{pd}$, also for the cost-one step $v_0$.
For fixed preceding choices, $w$ runs on a unit horizontal progression.
The annulus $7P\cdot2^j\le|w|<7P\cdot2^{j+1}$ contains at most
$30P\cdot2^j$ such points for $j\ge0$. Summing gives at most
$60P(2/7)^{pd}$, within the same $m^{15p}2^{-pd}$ allowance
after multiplying by prefactors and counting the types.
The resulting series are locally normally convergent (on a compact
set the tail of each horizontal sum is uniformly bounded by the
corresponding inverse power tail). This proves the continuation
assertion, with room to enlarge the domain slightly.

On the line $\Re z=8P+1/2$, each linear factor defining a binomial
has argument $z+$ a real shift at least $-P$ and hence has modulus
at least $7|z|/8$. Keep two of the $d$ powers to sum the horizontal
progression, using the same annuli with exponent $2p$. Applying the
remaining $d-2$ powers to the factors gives, after composition,
$$
 |W_{P,h}(z)|\le m^{18P}\left(\frac{5P}{4|z|}\right)^{P(d-2)}.
$$
For $P\ge2$ the expression after multiplication by $|z|^d$ is
largest at the lower bound $8P$ on $|z|$. Now
$8P(5/32)^P\le(2/3)^{P-1}$ for $P\ge2$, by checking $P=2$ and
taking ratios. This proves (4).

## 3. Cut at the last large transition

The following is an equality of finite sums before continuation.
For the full triangular matrix $V$ let $p_{j,i}$ be the sum of
products of transition weights on all increasing paths from $j$
to $i$, including the empty path at equality. Put
$$
 \Pi_i=\sum_{j=1}^i(-1)^{j-1}\binom r{j-1}f(j) C_j p_{j,i},\qquad
 J_i(z)=\binom{z+i-1}i=\prod_{l=0}^{i-1}\frac{z+l}{1+l},
$$
$$
 U_i(z)=
 \frac{B_iG(z)}{iJ_i(z)^{d+1}}\prod_{l=0}^{i-1}
 \frac{z+l}{z+\beta+l}\,
 \left[i+\beta z-(\alpha i+\beta z)
                        \left(\frac z{z+i}\right)^d\right].
$$
For $\ell\ge i+2$, $i+\ell\le m$,
$$
 V_{i,\ell}=(-1)^{\ell-1}\binom{m-i-1}{\ell-1}
                          C_\infty c_\ell U_i(\ell)
$$
by $\gamma_\ell=b_\ell C_\infty c_\ell$ and the product for $B$.
Each path either uses no transition with $\ell\ge i+2$ or has
a unique last such transition. The part after that step has the
restricted value (3). Substituting in the exact sum gives
$$
\begin{aligned}
 Z\,t_m^*/C_\infty
  ={}&\sum_{j=1}^m(-1)^{j-1}\binom r{j-1}f(j)c_j t_j^*\\
   &+\sum_{2i+2\le m}\Pi_i\!
     \sum_{\ell=i+2}^{m-i}(-1)^{\ell-1}
         \binom{m-i-1}{\ell-1} U_i(\ell)c_\ell t^*_{i+\ell}.
\end{aligned}                                                     \tag{5}
$$
In particular we have **not** assumed an absolute bound on the full
$t_j$ uniform in $m$. A long step from $i=1$ already contains a
binomial coefficient that can be exponential in $m$.

Here are bounds for (5) used in [sum.md](sum.md).
Let $B=|P_{\rm main}|$ in the first three cases of that proof
($P_{\rm main}=\mathcal D_m f$) and $B=1$ in the fourth. Let
$D_i'=1$ in the first three cases and $D_i'=i^d$ in the fourth.
Then
$$
 |\Pi_i|\le m^{34i} B D_i',\qquad
 |U_i(z)|\le m^{15i}(1+|z|)^3(D_i')^{-1}2^{-id} .               \tag{6}
$$
The second estimate is used at positive integers $z\ge i+2$ and
on $\Re z\ge8i+1/2$. For the first estimate, the integer comparison
in [comparison.md](comparison.md) gives $|f(j)|\le m^{20i}B$ for
$j\le i$, or directly $|f(j)|\le m^2 i^d$ for $T=s$. There are
at most $2^i$ paths per start. Each step of length $l$ costs
at most $m^{7l}$ by the displayed formula for $V$, using
$\binom{m-i-1}{l-1}\le m^{l-1}$ and $|(i+n)/(i+n+\beta)|\le m+1$.
This gives the first assertion.

For the second, $J_i(\ell)\ge\binom{2i+1}i\ge i2^i$ for
$\ell\ge i+2$. The last inequality follows directly for $i=1,2$
and then by successive ratios. On the right half-plane specified
above $|J_i(z)|\ge8^i\ge i2^i$. Moreover $|G(z)|\le1$ there
for $T>0$ by the beta integral, and $|G(z)|\le m^3(1+|z|)^2$
for $T<0$ by the same argument as in [comparison.md](comparison.md).
For the other factors use $|z/(z+i)|\le1$, $B_i\le(1+12m)^i$
and $|(z+l)/(z+l+\beta)|\le1+12m$. This proves (6).
