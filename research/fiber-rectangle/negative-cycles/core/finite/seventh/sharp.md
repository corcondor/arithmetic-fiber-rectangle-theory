# Exactly how much would the five moments prove?

Here $E_p$ counts extra residue classes for the **original** series, $5\le p\le X$. Let $M_j(X)$ be the average of $\binom{E_p}{j}$ over these primes. Let $g(X)$ be the relative frequency of $E_p=0$.

**Unconditional inequalities.** For every $X\ge5$,

$$
\begin{aligned}
 g(X)&\ge 1-M_1+\tfrac{77}{81}M_2-\tfrac{23}{27}M_3+\tfrac23 M_4-\tfrac{10}{27}M_5,\\
 g(X)&\le 1-\tfrac{21}{25}M_1+\tfrac{17}{25}M_2-\tfrac{12}{25}M_3+\tfrac6{25} M_4 .
\end{aligned}
$$

Indeed for every nonnegative integer $x$ one has

$$
 P(x)=\frac{(1-x)(x-3)^2(x-6)^2}{324}
 \ \le\ \mathbf 1_{\{0\}}(x)\ \le\
 Q(x)=\frac{(x-2)^2(x-5)^2}{100}.
$$

Use the forward differences at zero to expand in $\binom xj$. In particular a strictly positive upper limit of the first expression suffices for infinitely many good primes. This is one scalar inequality on the averages.

**Conditional theorem.** If the five proposed limits $M_j(X)\to 2^j/j!$ hold, then

$$
 \frac19 \ \le\ \liminf g(X)\ \le\ \limsup g(X)\ \le\ \frac15 .
$$

The lower constant improves the alternating inclusion-exclusion bound $1/15$. The positive lower limit would contradict the finiteness of the prime divisors of $n(n+1)$ for any integer zero $L_n=0$ by [the prime-step identity](../sixth/README.md). *Neither the five limits nor the required lower inequality in the limit have been proved for the original series.*

## Sharpness and the number of moments

Both endpoints are optimal given just these five limits and nonnegative integer support. The distribution with masses

$$
 \Pr(0)=1/9,\qquad \Pr(1)=2/5,\qquad
 \Pr(3)=4/9,\qquad \Pr(6)=2/45
$$

has precisely those five binomial moments and attains the lower endpoint. For the upper endpoint take any integer $N\ge8$ and assign masses at $0,1,2,4,5,N$ in that order as follows:

$$
 \frac{N-2}{5N},\quad \frac4{3(N-1)},\quad
 \frac{2(N-4)}{3(N-2)},\quad \frac2{3(N-4)},\quad
 \frac{2(N-7)}{15(N-5)},\quad
 \frac{16}{N(N-5)(N-4)(N-2)(N-1)} .
$$

Substitution gives total mass one and the exact five moments, with mass at zero tending to $1/5$.

Four limiting moments alone cannot force a single zero of an abstract nonnegative count. For $N\to\infty$ use the law with masses $2/3-8/N^4,1/3,8/N^4$ at $1,4,N$. Its first three binomial moments tend to $2,2,4/3$, and its fourth tends to $1/3+8/24=2/3$. The escaping tail supplies the missing fourth moment.

For clarity these examples can be realized by a *single sequence* of counts indexed by primes. In the varying laws let the $i$th prime starting at five have an independent count with $N=8+\lfloor\log i\rfloor$. Ignore or reset a finite prefix so the counts do not exceed $p-2$. Each of the first five empirical binomial moments and the zero frequency has variance $O((1+\log M)^{10}/M)$ through $M$ terms. This is summable on $M=l^2$ and the expectations have the stated limits by averaging. Chebyshev and the first Borel–Cantelli lemma give convergence almost surely there, then monotonicity of the sums interpolates between squares. The fixed law is even simpler. This is a sharpness result about the information supplied by moments. It makes no claim that those abstract sequences occur for the arithmetic recurrence.

## A variable lower bound. The fifth moment need not converge

There is a more flexible test for the original sequence. Put $x=E_p$, let brackets denote the prime average through $X$, and define

$$
 u=1-x/4,\qquad v=x(2x-9)/4,
$$

$$
 \begin{aligned}
 A&=\langle(x-1)u^2\rangle=-1+M_1-\tfrac34 M_2+\tfrac38 M_3,\\
 B&=\langle(x-1)uv\rangle=-\tfrac54 M_2+\tfrac{21}8 M_3-3M_4,\\
 C&=\langle(x-1)v^2\rangle=\tfrac{25}4 M_2-\tfrac{69}8 M_3+30 M_5 .
 \end{aligned}
$$

The coefficients follow by forward differences. For every real $t$ and **every** cutoff, the pointwise bound $(1-x)(u+t v)^2\le\mathbf1_{\{0\}}(x)$ gives

$$
 g(X)\ge -A-2t B-t^2 C,\qquad
 C\ge0,\qquad (g(X)+A)C\ge B^2 .
$$

For $C>0$ use $t=-B/C$ to obtain $g(X)\ge B^2/C-A$. If $C=0$, then $B=0$ and $g(X)\ge-A$. The fixed choice $t=1/9$ recovers $P$ above. At $X=5000$ the exact variable bound for the number of good primes is $467292/6815$, implying at least 69. The table contains 82.

**Theorem under the first four limits.** Assume only $M_j(X)\to2^j/j!$ for $1\le j\le4$. Write $c_-=\liminf M_5(X)$ and $c_+=\limsup M_5(X)$ in $[0,\infty]$. Then, with a right side of zero at infinity,

$$
 \limsup g(X)\ \ge\ \frac1{1+30c_-},\qquad
 \liminf g(X)\ \ge\ \frac1{1+30c_+}.
$$

Indeed $A\to0$, $B\to-1$, $C=1+30M_5+o(1)$. Use the variable bound along a subsequence attaining $c_-$ for the first assertion, and eventually bound $M_5$ above by $c_++\varepsilon$ for the second when finite. At $c_-=c_+=4/15$ this gives exactly $1/9$. In particular a bounded subsequence of the fifth moments suffices for infinitude and hence for nonvanishing of the original word in every order, subject to the first four limits.

**Necessary growth if there are finitely many good primes.** Let $m=\pi(X)-2$, and suppose at most $H$ good primes occur in total. Under the same four limits, for all sufficiently large $X$ one must have

$$
 A+H/m>0,\qquad
 (A+H/m)\,M_5\ \ge\ 1/30-o(1).
$$

This follows by replacing $g(X)$ by $H/m$ in the quadratic inequality and using $A+H/m=o(1)$. Thus even some divergent fifth moments suffice. For instance, if along an unbounded subsequence $M_5=o(m)$ and $\limsup A M_5<1/30$ there, finiteness is impossible. This condition proves no unconditional asymptotic estimate for the arithmetic series. The example escaping to infinity above explains why a tail condition matters.

**The escape rate is sharp for abstract counts.** For the three masses at $1,4,N$ above, $g=0$, $A=(N-1)(N-4)^2/(2N^4)\sim1/(2N)$ and $M_5\sim N/15$. Thus $A M_5\to1/30$. This also holds for a single prime-indexed sequence with no zeros. Use the independent construction above with $N_i=8+\lfloor\log i\rfloor$ and reset finitely many counts to 1. The first $m$ expectations of $A$ and $M_5$ average to quantities asymptotic to $1/(2\log m)$ and $(\log m)/15$ respectively. To see this, discard $i\le m/(\log m)^3$, then $N_i/\log m\to1$ uniformly. The variance bound above is summable on squares even after multiplication by $(\log m)^4$. Hence the deviations are eventually at most $(\log m)^{-2}$ on squares, almost surely. Both unnormalized sums are nondecreasing here because the counts are positive. Interpolation gives the two asymptotics at every cutoff. This sharpness example uses no assumption about the actual arithmetic recurrence.
