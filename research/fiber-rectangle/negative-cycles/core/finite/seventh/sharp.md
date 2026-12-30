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
