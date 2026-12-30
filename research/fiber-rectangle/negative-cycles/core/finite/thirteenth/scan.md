# Two exact exceptions, a finite scan and 24 larger prime divisors

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Use $m$ for the actual index of the original bracket, $r$ for a local residue, $p\ge5$ prime and $1\le r\le p-2$. The ordinary layer has $s=0$ since $p\nmid f(r)$. With $D=x\,d/dx$ define
$$
\begin{aligned}
 W&=x+W^2W'-2xW(WW')',\qquad W(0)=0,\qquad K=W^3/x^2,\\
 f(r)&=2r^2(r+1),\qquad \phi_r(t)=(f(r-t)-f(r))/t,\\
 U&=K(1+\phi_r(D+f(r)U)U),\qquad
 \delta_j(p,r)=[x^{jp}]U-[x^j]U\quad\text{in }\mathbb F_p.
\end{aligned}
$$
Here $f(r)U$ inside an operator means multiplication, and powers mean composition. Both series are uniquely determined degree by degree, with $W=x+O(x^2)$ and $U=x+O(x^2)$.

## 1. An infinite string of zero discrepancies

**Proposition.** All $\delta_j$, $j\ge1$, vanish for $(5,3)$ and $(7,1)$. In both cases $p\nmid L_r$, since $L_3=1728$ and $L_1=1$.

**Proof.** The following rational parametrizations are over the indicated field. Write $X=X(t)$, $w=W(X)$, $Z=Z(X)$. At [5](../seventh/five.md) take
$$
 X=t(1-t)^2,\qquad w=t(1-3t),\qquad
 Z=2(t-2)^2(t-1)^2(t^2-t+2).
$$
At [7](../seventh/seven.md) take
$$
\begin{aligned}
 X&=\frac{-2t(t-3)^5(t+1)}{3(t-1)^3(t+2)^4},\qquad
 w=\frac{t(t-3)^2(t^2-2t-2)}{(t-1)^2(t+2)^3},\\
 Z&=3(t-1)^6(t+1)^3(t+2)^4(t^2-2t-2)^4
        (t^3-t+2)(t^4-2t^3-2t-2).
\end{aligned}
$$
In both cases $X(0)=w(0)=0$, $X'(0)=w'(0)\ne0$, $Z(0)=1$. Thus $t$ is a series in $x=X(t)$. Substitution with $\partial_x=(X')^{-1}\partial_t$ gives the equation for $W$ and
$$
 DZ=f(r-D)(KZ).
$$
For an exact check, [horizontal.py](horizontal.py) clears the denominators of $w-X-wV+2Xw\partial_x V$ with $V=w\partial_xw$, and of $DZ-2T^2(1+T)(w^3Z/X^2)$ with $T=r-D$. Every numerator coefficient is zero. This computation takes place in rational functions without any truncation.

Put $Y=Z-\phi_r(D)(KZ)$. Then $Y(0)=1$ and $DY=f(r)KZ$. For $u=KZ/Y$ we have $Y^{-1}DY=f(r)u$ as a logarithmic derivative. Conjugating the operator $D$ by multiplication by $Y$ yields $D+f(r)u$. Dividing the equation for $Y$ by $Y$ now gives
$$
 Z/Y=1+\phi_r(D+f(r)u)u.
$$
Thus $u=U$ by uniqueness. Every series $Y\in1+x\mathbb F_p[[x]]$ admits a recursively chosen product $\prod_{d\ge1}(1-x^d)^{a_d}$, $0\le a_d<p$, by matching one new coefficient at a time. The coefficient of $x^n$ in $(DY)/Y$ is $-\sum_{d\mid n}d a_d$. Passing from $n$ to $pn$ adds only terms divisible by $p$. Since $f(r)$ is a unit, this proves the proposition.

This disproves the unrestricted claim even in the ordinary layer. A separate issue for positive layers is that the exponents become $jp^{s+1},jp^s$. The [earlier analysis](../twelfth/states.txt) already records failures at 17. Neither observation decides the large-prime problem in Section 3.

## 2. Exhaustion in two finite ranges

The [multiplier](../eighth/method.md) $\lambda_p(r)$ equals $-4f(r)\delta_1$. To see this let $Z=\sum_{d=0}^{p-1}z_dx^d$, $z_0=1$, $d z_d=f(r-d)[x^d]KZ$ for $1\le d<p$, and put $c_p=[x^p]KZ$. In the determinant of $\mathcal R=D-f(r-D)K$ over the constants $\mathbb F_p[[X]]$, now $X=x^p$, replace the first input basis vector $1$ by $Z$. This leaves the determinant unchanged. The new first column is divisible by $X$, with first entry $-f(r)c_p X+O(X^2)$. The other entries in the first row vanish modulo $X$ and the complementary minor reduces to a triangular determinant $(p-1)!=-1$. Hence the coefficient of $X$ in the determinant is $f(r)c_p$. By [identity (3)](curvature.md) this is $f(r)\delta_1$. The multiplier formula follows from the reversed composition sum.

| Range | Primes | Pairs | First nonzero at 1 | At 2 | At 3 | Never |
|---|---:|---:|---:|---:|---:|---:|
| $5\le p\le10000$, all $1\le r\le p-2$ |1227|5733937|5732712|1221|2|2|
| $10000<p\le32000$, $1\le r\le24$ |2203|52872|52869|3|0|0|

The first line uses the [existing prime tables](../eighth/bounds.py) for the first test. For **every** one of the 1225 multiplier roots [the second column of differences](discrepancies.txt) is computed directly from $U$ through degree $2p$. The only finite first failures beyond two give the four-tuples $(0,0,5,3)$ at $(13,5)$ and $(0,0,379,215)$ at $(509,56)$. The second line uses the recurrence for $c_p$ on all pairs. The [file](anchors32.txt) has one row per prime followed by the residues with $\delta_1=0$. These three pairs have the following values, also checked using [a separate recurrence](resonance.txt).

| $p$ | $r$ | $\delta_2$ |
|---:|---:|---:|
|11423|15|4760|
|19543|15|13614|
|26489|20|8183|

In [the C++ scan](scan.cpp), $F=W/x$, $T=F^2$, $H_i=-(i+2)(2i+1)T_i/2$, so $F=1+xFH$ and $K=xTF$. Coefficients are centered modulo $p$. The optional vectorized dot product sums in blocks $B=2048,1024,512,256,128$ chosen so $(B/16)\lfloor p/2\rfloor^2<2^{31}$. Extra slots of the final 32-entry chunk are zero in the forward array. The total absolute dot sum is at most $64001\cdot16000^2$, and dots are reduced before large multiplications. A scalar path uses signed 64-bit sums. Run `python3 -B scan.py full` to regenerate both new tables in memory and compare. The short run checks their layout and computes the four exceptional tuples directly.

## 3. Larger necessary divisors of an integer zero

**Theorem.** If $L_m=0$ with $m\ge1$, there are 24 distinct primes $p_r>32000$, $1\le r\le24$, such that
$$
 p_r\nmid L_r,\qquad \nu_{p_r}(m-r)\text{ is positive and odd},\qquad
 \chi_r(p_r)=-1,\qquad
 \delta_j(p_r,r)=0\quad(1\le j\le b_r).
$$
Here $b_r$ is the largest $b\le4$ with $\operatorname{lcm}(1,\ldots,b)\mid m-r$ and $\chi_r$ is the product of Legendre symbols at the primes listed after the first two entries of [row $r$](upgrade.txt). At least 24, 12, 4 and 2 of these primes respectively require the first 1, 2, 3 and 4 discrepancies to vanish.

**Proof.** Start with $S_r$ of [the previous proof, Section 2](../twelfth/anchors.md). Enlarge $S_{15}$ by 11423 and 19543, and $S_{20}$ by 26489. If $10000<p\le32000$ divides $m-r$ and $p\nmid L_r$, Section 1 of that proof forces $\delta_1(p,r)=0$. Thus every prime dividing $m-r$ outside the enlarged set exceeds 32000. The [verifier](upgrade.py) repeats the factor and character certificates with these larger sets. For $r=15$ and $20$ respectively the character moduli are
$$
 \{59,131,241,311,727,773,1091\},\qquad
 \{23,59,131,211,313,727,919,947,1049\}.
$$
For all 24 rows we have $\chi_r(p)=1$ on $S_r$ while $\chi_r(m-r)=\chi_r(-r)=-1$, because every selected modulus is good and has equal signs at $-r$ and $-r-1$. Since $m>10^{740}$, $m-r$ is positive. Some prime divisor outside $S_r$ has negative character and odd exponent. Different rows give distinct primes by subtraction. The progression valuation in the previous proof forces vanishing through $b_r$. Counting residues modulo $1,2,6,12$ gives the stated counts.

**A restricted sufficient condition, still open.** For each $b=1,\ldots,12$ it would suffice to choose **one** of $r=b,b+12$ and prove that no prime $p>32000$ with $p\nmid L_r$ and $\chi_r(p)=-1$ has all four discrepancies zero there. Indeed take $b\equiv m\bmod12$. For the exceptional 11-adic branch only odd $b$ occur. More economically, it would suffice for that branch to exclude $\delta_1(p,1)=\delta_2(p,1)=0$ at $p>32000$ with $(p/167)(p/193)=-1$, because $m$ is odd. The symbols in this product are Legendre symbols. The small counterexamples in Section 1 do not satisfy these hypotheses.
