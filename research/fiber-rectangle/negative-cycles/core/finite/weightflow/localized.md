# Localizing errors in the two weights

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed proof.
Shibahara led the extension of the single-bracket question to two
weights. This is an AI derivation using the [earlier normalization](../rectangleperiods/specialization/linear.md).
All logarithms in this note except $\log_2$ are natural.

At `c6a10b2` the [earlier bound](../rectangleperiods/specialization/sublinear.md)
is $96m/\log m$ in the same three cases. The separate
[all-depth proof](../rectangleperiods/specialization/all-depths.md)
handles $a>m$ without exceptions, including the finitely many small
depths. Here we improve the sublinear threshold by retaining the
location of a transition in the error sum.

## 1. A sublinear bound away from a short list of multiples

Let $a,b\ge3$ be distinct odd integers. Write
$$
 r=m-1,\quad d=a-1,\quad e=b-1,\quad s=d+2,\quad T=b-a,\quad
 \alpha=2/s,\quad u=\log m,\quad \kappa=\log(5+2\sqrt6).
$$
For $m\ge512$ set
$$
 D(m)=\max\left\{\frac{u^2+20u+30}{\log 2},
       \frac{\kappa m+u^2+14u+21}{u-\log 5}\right\}.
$$
In particular $2m/u<D(m)<4m/u$ and $D(m)\sim\kappa m/u$.
For the upper bound divide by $m$ after clearing the denominators:
the two decreasing functions
$u(u^2+20u+30)/(m\log 2)$ and
$(\kappa+(u^2+14u+21)/m)/(1-\log(5)/u)$ are below four at 512.

**Theorem.** Suppose $m\ge512$ and $d\ge D(m)$. For $T>0$ put
$\delta=T/s,\ K=\lceil\delta\rceil$. The following signs of the
**equal-weight integer** hold:
$$
\begin{array}{c|c}
 \text{case} & \operatorname{sgn} L_m^{(a,b)}\\ \hline
 T<0 & +1\\
 T\ge r+K & (-1)^r\\
 0<T<r+K,\quad\delta\notin\mathbb Z &(-1)^{\lfloor\delta\rfloor}.
\end{array}                                                    \tag{1}
$$
The only omitted pairs have $b+1=(k+1)(a+1)$,
$1\le k$ and $k(d+1)<r$. In particular $d\ge m-2$ suffices
unconditionally at these depths. The cases $d\ge12m$ and $T\ge12m$
are already covered by the earlier proof and [terminal.md](terminal.md)
respectively. In the former case $T>r$ implies $T\ge r+K$, and
in the latter $K\le T/4+1$, so the signs agree. Below we assume
$d<12m$ and $T<12m$, hence $s\le13m$.

The number of possible zero pairs for **each** $m$ is now
$O(m^2/\log m)$. Indeed $d<D(m)$ leaves $O(m/u)$ choices and
$e<d+12m$; the omitted multiples above the threshold contribute
$O(m\log\log m)$ by summing $r/(d+1)$ over $D(m)\le d<m$.
This is a statement about the distribution in the two weights at
a fixed depth. It says nothing uniform about $(a,b)=(3,5)$ as $m$
increases.

## 2. Retaining the row where an error enters

Use the integer $g_j$ and array $H_{n,M-n}$ in
[the recurrence](../rectangleperiods/specialization/region.md), and put
$$
 \gamma_M=\frac{|g_M|}{(2s)^{M-1}((M-1)!)^{d+1}},
 \quad b_M=\prod_{j<M}(1-\alpha/j),\quad
 B_M=\prod_{1\le j<M}\left(1+\frac{\max(T-2,0)}{sj}\right).
$$
All products start at one. Let $V_M=M^T/B_M$ for $T>0$ and $V_M=1$
for $T<0$. This envelope is nondecreasing by Bernoulli's inequality.
Write $\beta_M=\max(2,M-1)$ and
$$
 Z=\frac{L_m^{(a,b)}}{(2s)^r r!(m!)^d B_m},\qquad
 P=\sum_{j=1}^m(-1)^{j-1}\binom r{j-1}j^T G_j,
 \quad
 G_j=\begin{cases}b_j/B_j&T>0,\\
 b_j\prod_{l=j}^{r}(1+(T-2)/(sl))&T<0.\end{cases}
$$
Our comparison uses the **same scalar** $C=\gamma_m/b_m$ at every
starting index. We claim
$$
 1/2\le C\le2,\qquad
 |Z-CP|\le 8m^2\sum_{M=1}^m
       2^M\binom{m-1}{M-1}\beta_M^{-d}V_M.                    \tag{2}
$$
Here $2^{-d}\le\exp(-u^2-20u-30)$, $s>2m/u$, and
$b_M\ge1-2(1+u)/s>3/4$. For reference the normalized recurrence is
$$
 \gamma_M=\sum_{i+l=M}\frac{i-\alpha l}{M-1}
        \binom{M-1}{l-1}^{-d}\gamma_i\gamma_l,\qquad \gamma_1=1 .
$$
The sign assertion for $g_M$ in the earlier proof gives positivity.
The $l=1$ term has multiplier $1-\alpha/(M-1)$. The sum of absolute
multipliers for the others is at most $m\beta_M^{-d}$, smaller
than $\alpha/(M-1)$, using $s\le13m$. This proves $\gamma_M\le1$.
Thus $|\gamma_M/b_M-\gamma_{M-1}/b_{M-1}|\le2m\beta_M^{-d}$.
Sum **backwards from $m$** to obtain the bounds on $C$ and
$|\gamma_M-Cb_M|\le2m^2\beta_M^{-d}$.

Normalize $H_{n,M-n}$ by $(2s)^{M-1}(M-1)!(M!)^d B_M$.
The initial array is $(-1)^{M-1}\gamma_M M^T/B_M$.
A step from $n$ to $n+1$ has stay coefficient 1. For $l=M-i\ge1$
the coefficient from $i$ to $M$, $p=M-n-1$, is
$$
 (-1)^{l-1}\gamma_l
 \frac{\binom{p}{l-1}}{\binom{M-2}{l-1}}
 \binom{M-1}{l-1}^{-d}\frac{B_i}{B_M}
 \frac{si+(T-2)l-(2i+(T-2)l)(l/M)^d}{s(M-1)} .
$$
Keep the stays and the $l=1$ term without $(l/M)^d$. The latter
is in $(0,1]$. The actual row differs by at most
$6m^2\beta_M^{-d}$ in absolute sum. For $l=1$ the lost term is
bounded by $2M^{-d}$, and for $l\ge2$ the last two fractions are
bounded together by $2l$ for $T>0$ and by 4 for $T<0$. For the
first bound use $B_i/B_M\le(1+(T-2)/(s(M-1)))^{-1}$, and for
the second use $|T-2|<s$.

The normalized entries at step $n$ and indices at most $M$ are at
most $(2+6m^2 2^{-d})^{n-1} V_M\le2^n V_M$ in modulus.
Use exact steps before the step being replaced and approximate
ones after it. A discrepancy entering at output $M$ on step $n+1$
can reach the final entry by at most
$\binom{m-n-1}{m-M}\le\binom{m-1}{M-1}$ paths, each of weight at
most one. Sum $2^n$ for $1\le n<M$ and add the initial discrepancy
above. The approximate evolution from the modified initial array
is exactly $CP$ by selecting the $m-j$ rising steps. This proves (2).
The localization and the common scalar are both important: a
uniform starting error multiplied by an exponential in $m$ loses
the sublinear bound.

## 3. The small positive side and cancellation of polynomials

Assume $0<T<r+K$ and $\delta$ is nonintegral. Then
$\delta(s-1)<m$ and $K\le u/2+1$.
The beta expansion from the earlier proof is still absolutely
summable at the finitely many arguments $j$:
$$
 G_j=\frac{1}{\mathrm B(1-\alpha,\delta)}
       \sum_{k\ge0}\frac{A_k}{j+k-\alpha},\qquad
 A_k=\frac{(1-\delta)_k}{k!}.
$$
Here $(x)_k$ is rising. The generating function is
$(1-z)^{\delta-1}$, and $|A_k|=O_\delta(k^{-\delta})$
by the gamma quotient, or by multiplying $1-\delta/i$ for
$i>\delta$ and bounding its logarithm. Consequently
$\sum A_k k^v=0$ for integers $0\le v<\delta-1$ by applying
$(z\,d/dz)^v$ and taking $z\uparrow1$.

Put $c=k-\alpha$. Divide $j^T$ by $j+c$ and take the alternating
binomial sum in $j$. The polynomial part, after that sum, is a
polynomial in $c$ of degree at most $T-1-r$ (empty if $T\le r$).
This degree is at most $K-2<\delta-1$. Therefore it disappears
after summing in $k$ **even when $T>r$**. The remaining series is
absolutely convergent since $T-m<\delta-1$. As $T$ is even we get
$$
 P=\frac1{\mathrm B(1-\alpha,\delta)}
     \sum_{k\ge0} A_k
     \frac{r!(k-\alpha)^T}{\prod_{j=1}^m(j+k-\alpha)} .       \tag{3}
$$
The rational factor is obtained by integrating
$x^{k-\alpha}(1-x)^r$.

All terms with $k\ge K-1$ have sign $(-1)^{K-1}$.
For $k\ge K$,
$$
 |A_k|\ \ge\ s^{-2}k^{-K}.
$$
Indeed use $|A_k|=\prod_{i=1}^k|i-\delta|/k!$.
At the two adjacent integers use $1/s$ when present, for
$i\le K-2$ use $K-1-i$, and for $i>K$ use $i-K$.
For $0\le k<K-1$ use $|A_k|\le2^K$ by the binomial product.
Compare this whole initial segment to just the term $k=2K$.
The ratio of absolute sums is at most
$$
 2K\,2^K s^2(2K)^K \binom{m+2K}{2K} 2^{-T}<1/2              \tag{4}
$$
when the segment is nonempty. Here $|k-\alpha|/(2K-\alpha)\le1/2$,
$b_m>1/2$, and $T>d$. For the last inequality use
$(2K)!\ge(2K)^K$ by pairing the factors, $2K\le u+2$,
$m+2K\le2m$ and $s\le13m$. The logarithm before $2^{-T}$ is
at most $\log(u+2)+(u/2+1)\log2+2\log(13m)+(u+2)\log(2m)$,
less than $u^2+20u+29$.

For every position $M$, select the tail term $k=M+K$ in (3).
We have $k-\alpha\ge M$, $\mathrm B(1-\alpha,\delta)\le4s$
(split at $1/2$ when $\delta<1$), and
$\binom{m+M+K}{M+K}\le(3m)^K\binom{m+M}M$. Thus the sign
is as in (1) and
$$
 \frac{V_M}{|P|}
 \le8s^3m(6m^2)^K\binom{m+M}M .                             \tag{5}
$$
When $\delta$ is an integer, $A_k$ terminates before these tail
terms. This is the precise obstruction to this estimate.

## 4. The large positive side

Suppose $T\ge r+K$. The positive rational decomposition in
[the earlier proof, §4](../rectangleperiods/specialization/linear.md)
works without a linear lower bound on $d$. Explicitly set $D=K-1$,
$\theta=\delta-D\in(0,1]$. Apart from a common positive multiplier,
$G_j$ is $\mathrm B(j+D-\alpha,\theta)/
\prod_{i=0}^{D-1}(j+i-\alpha)$. Expanding the beta integral gives
a nonnegative combination of rational functions
$1/\prod_{i=1}^K(j+c_i)$, with shifts
$-\alpha,\ldots,D-1-\alpha$ followed by $D+k-\alpha$,
$k\ge0$. The initial list is empty for $D=0$.

For $F(x)=x^T/\prod(x+c_i)$ on $1\le x\le m$ one has
$$
 F^{(r)}(x)\ge\frac{r!}2\binom{T-K}r
                  \frac{x^{T-r}}{\prod(m+c_i)}.
$$
Indeed, after removing $r! x^{T-r}/\prod(x+c_i)$, the derivative
is the coefficient of $z^r$ in
$(1+z)^{T-K}\prod(1-p_i z/(1+z))^{-1}$ with $p_i=c_i/(x+c_i)$.
There is at most one negative $p_i$, of modulus at most $1/3$.
For fixed total degree $j$ from the other factors, its degree $h$
has multiplier $\binom{T-K-j-h}{r-j-h}$, nonincreasing in $h$.
It can cancel at most half the $h=0$ contribution. Keep just $j=0$.

Integrate at $x=1+\sum_{i=1}^r t_i$ over the full unit cube.
Comparing with the same derivative integral for $x^T$ yields
$$
 (-1)^r P\ge\frac12\frac{\binom{T-K}r}{\binom Tr}
       G_m\Delta^r(x^T)|_{x=1}
 \ \ge\ \frac14\frac{\binom{T-K}r}{\binom Tr} V_m e^{-m}.
$$
Indeed $\Delta^r(x^T)|_{x=1}/m^T$ is the probability of observing
all $r$ specified outcomes in $T$ uniform draws from $m$ symbols.
The first $r$ draws suffice with probability $r!/m^r\ge e^{-m}$,
using $m!\ge(m/e)^m$. Also $b_m>1/2$. The ratio
$\binom Tr/\binom{T-K}r$ is at most $(2m)^{u+1}$ when $T<2m$
since $K\le u+1$. Otherwise it is at most $3^{6u+1}$, since
$K\le6u+1<m/3$, by taking the $K$ successive ratios.

Finally, $B_m/B_M\le(m/M)^K$. Thus $V_M/V_m\le(M/m)^r$ and
$e^m (M/m)^r\le e^{M+1}\le 3(2m+1)\binom{m+M}M$.
The last bound uses $\binom{2M}M\ge4^M/(2M+1)$.
This controls the growing initial envelope without a cost
exponential in $m$ at small $M$.

## 5. The negative side

Let $q=-T\ge2$, $c=(q+2)/s<1$ and
$A_j(t)=\mathbb E(1-tU_1\cdots U_j)^r$ for independent uniform
variables on $[0,1]$. As in the earlier proof, $G_j/(j-c)$
is the $(j-1)$st moment of a measure of density proportional to
$t^{-\alpha}(1-t)^{-q/s}$ on $(0,1)$; this follows by the consecutive
ratio $(j-\alpha)/(j+1-c)$. Its mass is
$\prod_{i=2}^{m-1}(1-c/i)\ge1/(m-1)$. Thus $P$ is the integral
of $A_{q-1}-cA_q$ against this measure.

For $j\ge1$ we have $A_{j+1}\le\mathcal H_m A_j$, where
$\mathcal H_m=\sum_{i=1}^m1/i$. Indeed
$A_1(t)=(1-(1-t)^m)/(mt)$ and its logarithmic derivative
$t A_1'(t)/A_1(t)=m/\sum_{i=0}^{m-1}(1-t)^{-i}-1$ is decreasing.
Therefore $A_1(vt)/A_1(t)$ is nondecreasing for $0\le v\le1$.
Average over $v$ and use $A_2(1)/A_1(1)=\mathcal H_m$.
Further averages give the claim. If $q<1+\log_2(52m^2)$ then
$c\mathcal H_m<4/5$. To check this for $6\le u\le8$, bound the
ratio above by $(2u+\log52+3\log2)(u+1)/(u^2+20u+30)$ using
the first term in $D(m)$. For $u\ge8$ the bound from $2m/u$ is
$(2u+\log52+3\log2)(u+1)u/(2e^u\log2)$, decreasing from less
than $2/5$. Thus the integrand is at least $1/(5m)$.
For larger $q$, $A_{q-1}\ge1-r2^{1-q}\ge1-1/s$ while
$1-c=e/s\ge2/s$. Here $e$ in $e/s$ denotes the terminal exponent
$b-1$. This proves $P\ge1/(13m^2)$ throughout the negative side.

## 6. One uniform estimate

By (2), (5) and §§4–5,
$$
 \frac{|Z-CP|}{C|P|}
 \le \exp(u^2+13u+20)
 S,\qquad
 S=\sum_{M=1}^m
  2^M\binom{m-1}{M-1}\binom{m+M}M\beta_M^{-d}.                 \tag{6}
$$
For example the multiplier on the small positive side is at most
$128m^3(13m)^3(6m^2)^{u/2+1}$, and on the large side at most
$192m^2(2m+1)\max((2m)^{u+1},3^{6u+1})$.

For $M\ge m/4$ the logarithm of the combinatorial product in
each term of $S$ is at most
$$
 m\left[x\log 2-2x\log x-(1-x)\log(1-x)+(1+x)\log(1+x)\right],
 \qquad x=M/m.
$$
Use $\binom{m-1}{M-1}\le\binom mM$ and the binomial theorem with
probabilities $M/m$ and $M/(m+M)$ respectively. The maximum is
$\kappa m$ at $x=\sqrt{2/3}$, by differentiation. Here
$\beta_M\ge m/5$.

For $3\le M\le m/4$ the log of the whole summand is at most
$$
 f(M)=M\log(20m^2/M^2)-d\log(M-1),
$$
by $\binom nk\le(\exp(1)n/k)^k$. The maximum on this interval
occurs at an endpoint. Indeed $f''=-2/M+d/(M-1)^2\ge0$
for $M\le d/2$; above $d/2$ the derivative is at least
$\log320-2-2M/(M-1)>0$. At the right endpoint its first term is
less than $\kappa m$. The bound at $3$ also covers $M=1,2$ by
monotonicity of the first term. It follows that
$$
 S\le m\max\left(\exp(\kappa m-d(u-\log 5)),
                  \exp(3\log20+6u-d\log 2)\right).
$$
After multiplication by the prefactor in (6) both terms are
strictly below one by the definition of $D(m)$. This concludes
the proof.

## 7. Checks and scope

[Exact checks](localized.py) compare the finite recurrence, a
separate two-diagonal evolution and the stated inequalities.
The sample grid includes boundary cases and multiples deliberately
outside (1). In the latter cases the program prints both signs,
without imposing the nonresonant formula. [Stored output](localized.txt).
The argument above does not rely on extrapolation or a finite search.
