# A linear terminal-weight bound for a single repeated Ihara bracket

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Research draft.
Shibahara proposed the conjecture, the extension in the weights and the
comparison of ordered and equal-weight observations. The argument below
is an AI derivation. It uses the recurrence of the
[generalized-bracket paper](../rectangleperiods/NCV_general_brackets_ja.tex)
with the normalization of [the equal-weight proof](../rectangleperiods/specialization/region.md).
No independence theorem for periods is used.

## Statement

Take $m\ge2$ and distinct odd $a,b\ge3$. Write
$d=a-1$, $e=b-1$, $s=d+2$, $T=e-d$, $\alpha=2/s$.
For the **original equal-weight quadratic-lattice evaluation**,
$$
 \boxed{\quad T\ge12m\quad\Longrightarrow\quad
            (-1)^{m-1}L_m^{(a,b)}>0.\quad}                 \tag{1}
$$
Combining (1) with [the previous outer-weight estimate](../rectangleperiods/specialization/linear.md)
gives the same linear scale on **both** sides. Any zero must have
$$
       d<12m,\qquad e<d+12m<24m.
$$
In particular there are at most $(6m-1)(18m-1)$ candidate ordered
pairs at a given depth. The [more recent outer result](../rectangleperiods/specialization/all-depths.md)
at `c6a10b2` even forces $a\le m$. With (1) this gives the sharper
count at most $\lfloor(m-1)/2\rfloor(6m+\lfloor(m-1)/2\rfloor-2)$:
for each odd $3\le a\le m$ there are $(a-3)/2$ lower choices and
$6m-1$ higher choices. On the small side keep the earlier
$T\ge 2m\log(4m)$ bound whenever stronger. For $2\le m\le100$ it
already implies (1), so below assume $m\ge100$. This leaves $(3,5)$
open at unbounded depths.

The main difficulty is that even a small fixed error in one step need
not stay small over $m$ steps. We mark **total displacement** by a
formal variable $u$. For coefficients through a positive fraction of
$m$ the logarithm obeys a difference equation whose increments admit
uniform analytic bounds. The remaining coefficients are exponentially
small in total absolute value. Truncating the logarithm gives a
strictly positive approximant on the real axis.

## 1. The exact signed evolution

For reference the integer recurrence is
$$
\begin{aligned}
 g_1&=1,\qquad
 g_M=\sum_{i+l=M} 2\binom{M-2}{l-1}i^d(2l-si)g_i g_l,\\
 H_{1,M-1}&=M^e g_M,\quad L_m^{(a,b)}=H_{m,0},\\
 H_{n+1,M-n-1}
 &= H_{n,M-n}+\sum_{l=1}^{M-n}2\binom{M-n-1}{l-1}
 \big((si+(T-2)l)M^d-(2i+(T-2)l)l^d\big)H_{n,i-n}g_l ,
\end{aligned}
$$
where $i=M-l$. Put
$$
 \gamma_M=\frac{(-1)^{M-1}g_M}{(2s)^{M-1}((M-1)!)^{d+1}},
 \qquad r_M=\gamma_M/\gamma_{M-1}\quad(M\ge2).
$$
In particular $\gamma_1=1$. We prove positivity below. Mark the term
from $i=M-l$ by $u^l$ and divide the $M$-th entry by $M^e g_M$,
**including its sign**. The result is $X_1(M,u)=1$ and
$$
 X_{n+1}(M,u)=X_n(M,u)-
  \sum_{l=1}^{M-n}u^l K_{n,l}(M)X_n(M-l,u),                 \tag{2}
$$
where
$$
\begin{aligned}
 K_{n,l}(z)={}&\gamma_l \prod_{h=0}^{l-1} r_{z-h}^{-1}
 \frac{\binom{z-n-1}{l-1}}{\binom{z-2}{l-1}}
 \binom{z-1}{l-1}^{-d}
 \left(1-\frac lz\right)^T \\
 &\quad\cdot
 \frac{s(z-l)+(T-2)l-(2(z-l)+(T-2)l)(l/z)^d}{s(z-1)} .
                                                               \tag{3}
\end{aligned}
$$
At this stage $z=M$ is an integer. In particular
$L_m^{(a,b)}=m^e g_m X_m(m,1)$.

For $M\ge2$,
$$
 \gamma_M=\sum_{l=1}^{M-1}
 \frac{M-l-\alpha l}{M-1}\binom{M-1}{l-1}^{-d}
 \gamma_{M-l}\gamma_l .
$$
Pairing $l$ with $M-l$ gives positive contributions since
$i^{d+1}+l^{d+1}\ge i^dl+l^di$. For the upper bound retain the
$l=1$ term and bound all other terms above, inductively, by dropping
$-\alpha l$. This gives
$$
 0<\gamma_M\le1-\frac\alpha{M-1}
       +\frac{M-2}{2(M-1)^d}\le1.
$$
For the last inequality use $(M-2)(d+2)\le4(M-1)^{d-1}$, first
at $d=2$, then increase $d$ for $M\ge3$.

Another consequence of pairing in the $g_M$ recurrence is
$|g_M|\ge 2(s-2)\binom{M-2}{l-1}i^{d+1}|g_i g_l|$ for every
$i+l=M$, including the middle term. Thus, as in the earlier proof,
for every permissible integer step we have, with $q=1/5000$,
$$
 0\le K_{n,l}(M)
 \le (2+Tl/(2M))\exp(-(T-1)l/M)\le q^l .                   \tag{4}
$$
For clarity, the bound before the exponential is
$[si+(T-2)l](1-l/M)^T/((s-2)i)$, so a power of $1-l/M$
can pay for $M/i$. The exponential bound decreases with $T$ and
with $l/M$ here. Substitute $T=12m$, $M=m$ and use
$2+6l\le8^l$.

## 2. Analytic replacement of a ratio

Let $J=\lfloor m/20\rfloor$. We only need analyticity near $m$.
Write the paired factor for $j=l-1$ as
$$
 A_j(z)=\binom{z-1}{j}^{-d}
 \frac{z-l-\alpha l+(l-\alpha(z-l))(l/(z-l))^d}{z-1}.
$$
Then for $M\ge3$,
$$
 r_M=\sum_{j=0}^{\lfloor M/2\rfloor-1}{}'
 A_j(M)\gamma_{j+1}\prod_{h=1}^{j} r_{M-h}^{-1},            \tag{5}
$$
where the prime halves the term for $2l=M$. In particular
$$
 r_M\ge A_0(M)\ge1-\frac{3}{4(M-1)},\qquad r_2=1-\alpha.
$$
Each product in (5) is at most $2$: for $M\ge4$ telescope using
$r_{M-h}\ge1-1/(M-h-1)$, and for $M=3$ the product is empty.

Define rational functions recursively for $0\le k\le J$ by
$$
 R_k(z)=\sum_{j=0}^k A_j(z)\gamma_{j+1}
                       \prod_{h=1}^j R_{k-j}(z-h)^{-1}.
$$
The empty product uses no earlier function. We claim
$$
 \begin{array}{ll}
 |R_k(z)-1|\le1/20 & (|z-m|\le m/4-k),\\
 |R_k(M)-r_M|\le 2^{-k} & (|M-m|\le m/4-k,\ M\text{ integral}).
 \end{array}                                                \tag{6}
$$
The functions are holomorphic on the indicated disks. Indeed the
shift $h\le j$ always respects the smaller budget $k-j$. On
$|z-m|\le m/4$ we have $|A_0-1|<1/100$ and for $1\le j\le J$
$$
 |A_j(z)|\le2\left(\frac{j}{0.70m}\right)^{2j}\le2/196^j .
$$
Use $|z-h|\ge0.70m$ for $1\le h\le j$, $j!\le j^j$,
$l\le0.06m$, $|z-l|\ge0.69m$, $|z-1|\ge0.74m$.
The fraction following the binomial is bounded by two by writing
$(z-l)/(z-1)=1-j/(z-1)$. Inductively the inverse factors are
bounded by two, so the total beyond $A_0$ is at most $2/97$.

For the integer comparison the tail of (5) beyond $k$ is at most
$$
 2M\binom{M-1}{k+1}^{-2}\le
 \frac4m(k+1)^2 (3/37)^{2k}\le 2^{-k}/8,
$$
by monotonicity up to the middle and $\binom uv\ge (u/v)^v$.
Here $|A_j(M)|\le2\binom{M-1}j^{-d}$ even in the tail because
$l\le M/2$. No halved term occurs for $j\le k$.
In the first $k+1$ terms all true ratios in the products are
greater than $1/2$. Replacing the $j$ factors one at a time costs
at most $j\,2^{j+1}2^{-(k-j)}$ in the product. After multiplication
by the $A_j$ bounds this costs at most
$2^{-k}\,4\sum_{j\ge1}j/49^j<2^{-k}/8$. This proves (6).

## 3. A bound uniform in the step number

Use (3) for $1\le l\le J$, now with $R_J(z-h)$ in place of each
$r_{z-h}$. Call this holomorphic expression $B_{n,l}(z)$.
For $|z-m|\le3m/20$ and $1\le n\le m-1$,
$$
                     |B_{n,l}(z)|\le q^l .                  \tag{7}
$$
The shifts stay within $m/4-J$. The ratio of binomials has modulus
at most one, factor by factor: subtracting $n-1$ from
$z-2-h$ ($0\le h\le l-2$) cannot increase its modulus.
The inverse binomial has modulus at most one. Further,
$$
 \log|1-l/z|=-\int_0^l\Re(1/(z-t))\,dt\le-\frac{20l}{23m},
$$
since inversion on a disk centered at $m-t$ of radius $3m/20$
has minimum real part $1/(m-t+3m/20)$.
The last fraction of (3) has modulus at most $1.02+0.32Tl/m$:
$|z-l|\le|z-1|$ and $|l/z|\le1/17$.
Together these give (7), since
$$
 (20/19)^l(1.02+0.32Tl/m)e^{-20Tl/(23m)}
 \le\left((20/19)\,4.86\,e^{-240/23}\right)^l<q^l.
$$
On the integer paths of total displacement $\le J$ starting at
$m$ and read backwards, every argument of a ratio is at least
$m-J$. Its true and approximate values both exceed $19/20$.
Replacing factors one at a time and using the same bound gives
$$
 |K_{n,l}(M)-B_{n,l}(M)|\le (20/19)\,l\,2^{-J} q^l.          \tag{8}
$$

## 4. A majorant for the logarithm

Use (2) formally modulo $u^{J+1}$, with $B$ replacing $K$, and
sum over $1\le l\le J$ without the boundary restriction. This
defines series $Y_n(z,u)$ with $Y_1=1$. Coefficients of order $k$
are defined for $|z-m|\le m/20-k$; all their recursive arguments
lie within the needed domains. When working at an integer $M\ge n+1$
the extra terms $l>M-n$ vanish by the numerator binomial. In
particular the coefficients at $z=m,n=m$ use exactly the integer
paths with the approximate ratios.

Put $F_n=m^{-1}\log Y_n$. The recurrence for it is
$$
 F_{n+1}=F_n+\frac1m\log\left(1-
 \sum_{l=1}^J u^l B_{n,l}(z)
 e^{m(F_n(z-l,u)-F_n(z,u))}\right).                          \tag{9}
$$
Let $P(v)$ be the unique series of zero constant term satisfying
$$
 P=-\log\left(1-\frac{v e^{20P}}{1-v e^{20P}}\right),
 \qquad H(v)=\sum_{k\ge1}P_k v^k/k,\quad P_k=[v^k]P .
$$
Its coefficients are nonnegative by iteration from zero.
At $v=1/100$ the same iteration is bounded above by $1/50$:
put $P=1/50$ on the right and use $e^{2/5}<3/2$.
Thus $0\le H(v)\le P(v)\le2v$ for $0\le v\le1/100$.

Use coefficientwise absolute majorization in $u,y$. We claim that
for every $k\le J$ and every center $|z_0-m|\le m/20-k$,
$$
 [u^k] F_n(z_0+my,u)\ \preceq\ [u^k]\Phi((n-1)/m,y,u),
 \quad
 \Phi(t,y,u)=(1-10y)H\left(\frac{qe^t u}{(1-10y)^2}\right).   \tag{10}
$$
Only the Taylor coefficients in $y$ are compared on this line.
The coefficients of $\Phi$ and all their $t$ derivatives are
nonnegative for $t\ge0$. The bound holds for $n=1$.
If $F_n$ satisfies (10), a coefficient of order $j$ used inside
a term with displacement $l$ satisfies $j+l\le k$. The entire
segment of centers $z_0-[0,l]$ is then allowed for that coefficient.
In particular
$$
 m\big(F_n(z-l,u)-F_n(z,u)\big)
 =-\int_0^l\partial_y F_n(z_0-r+my,u)\,dr
 \ \preceq\ l\partial_y\Phi,\qquad z=z_0+my,
$$
in the orders used. This is where keeping track of total displacement
is essential. By Cauchy's bound on a circle of radius $m/10$
and (7), the corresponding majorant for $B_{n,l}$ is
$q^l/(1-10y)$.

To verify (10), set $v=qe^t u/(1-10y)^2$. We have
$\partial_y\Phi=10(2P(v)-H(v))\preceq20P(v)$.
Consequently the absolute majorant for the logarithm in (9) is
bounded by
$$
 -\log\left(1-\sum_{l\ge1}\frac{(qu)^l}{1-10y}
                                  e^{20lP(v)}\right)
 \preceq (1-10y) P(v)=\partial_t\Phi .
$$
Indeed expand the outer logarithm. A product of $p$ summands of
total displacement $l$ has $p\le l$, and replacing
$(qu)^l(1-10y)^{-p}$ by $(1-10y)v^l$ only increases all
coefficients, since $2l-1\ge p$. The defining equation of $P$
now gives the inequality. Since
$\Phi(t+1/m)\succeq\Phi(t)+m^{-1}\partial_t\Phi(t)$,
(9) proves (10) by induction.

## 5. Returning to the exact value

Set $D(u)=m F_m(m,u)$ truncated through degree $J$, and
$Z(u)=\exp D(u)$ **without** truncation. For a series $f$ put
$\|f\|_R=\sum_k|f_k|R^k$. By (10),
$$
 \|D\|_R\le 2m\mathrm e q R\quad (R=1,8),
$$
where $\mathrm e=\exp(1)$, and $8q\mathrm e<1/100$.
Hence $Z(1)\ge\exp(-m/800)>0$ and $\|Z\|_8\le\exp(m/100)$.
By (4), $\|X_m(m,\cdot)\|_8\le(1-8q)^{-m}\le\exp(m/100)$.
The two tails above degree $J$ at $u=1$ thus cost together at most
$2\exp(m/100)8^{-(J+1)}\le2\exp(-0.09m)$.

Through order $J$, $Z$ agrees with $Y_m(m,u)$. Compare the paths
of (2) with these approximate paths by telescoping. At any of at most
$m$ steps, the sum of bounds for the replaced entry is at most
$(20/19)\,2^{-J}\sum_{l\ge1}lq^l$, by (8). Each other step costs at
most $1/(1-q)$ in total absolute value, by (4) or (7). Thus
$$
 |X_m(m,1)-Z(1)|\le
 2e^{-0.09m}+\frac{20}{19}m\,2^{-J}q(1-q)^{-m-1}
 <e^{-m/800}.
$$
For the last inequality use $2^{-J}\le2\exp(-0.034m)$ and
$(1-q)^{-m-1}\le\exp(0.0003m)$. After multiplication by
$\exp(m/800)$ both bounds decrease for $m\ge100$ and their sum
there is less than $1/100$. This proves (1).

The constants were chosen to keep the convergence margins visible.
See [the rational test](terminal.py) and [its output](terminal.txt).
The proof uses the stated recurrence for the equal-weight specialization,
without changing the point of evaluation or adding a second observable.
