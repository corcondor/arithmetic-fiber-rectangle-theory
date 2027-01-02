# A criterion using common missing indices

Let $L_j=h_{j,0}$ and

$$
U_p=\{1\le j\le p-2:L_j\equiv0\pmod p\}.
$$

The prime-step multiplier is not part of this set. An index in $U_p$ denotes an ordinary positive integer, so intersections for distinct primes require no residue identification. If $U_p\cap U_q$ is empty for pairs with $\min(p,q)$ arbitrarily large, no $L_j$ vanishes. In fact a zero at $j$ belongs to all $U_p$ for $p>j+1$. This sufficient condition can hold even when both sets in every such pair are nonempty.

## Exact limiting count in growing windows

Fix $k\ge1$ and let $X$ tend to infinity. Choose a $k$-subset of the primes in $(X,2X]$ uniformly, and let $C_k(X,Y)$ be the average size of the common intersection of their $U_p$ restricted to $1\le j\le Y\le X-2$. Then

$$
0\le C_k(X,Y)-\#\{1\le j\le Y:L_j=0\}
\ll_k Y^{k+1}\left(\frac{\log X}{X}\right)^k.
$$

In particular, for any $0< \epsilon< k/(k+1)$ and $Y=X^{k/(k+1)-\epsilon}$ the limit of $C_k$ is the total number of integer zeros, with divergence to infinity if there are infinitely many. The average concerns a known set of primes and uses no model for random divisibility.

For a direct proof, the interval recurrences give

$$
|g_m|\le 192^{m-1}((m-1)!)^3,\qquad
|h_{r,t}|\le 2^{r-1}192^{m-1}((m-1)!)^3m^4,
\qquad m=r+t.
$$

Indeed the inner products at total degree $m$ split into degrees $i$ and $m-i$. The binomial weight is at most $\binom{m-2}{i-1}$, and the remaining integer multiplier has absolute value at most $8m^3$. Substituting the bounds at smaller degrees leaves a sum of inverse binomial squares $\sum_{i=1}^{m-1}\binom{m-2}{i-1}^{-2}\le3$. Thus the convolution costs at most $24m^3\le192(m-1)^3$ for $m\ge2$. This proves the bound on $g$ by induction. For $h$, the base $h_{1,t}=m^4g_m$ is immediate. In the inductive step the same-degree term $h_{r-1,t+1}$ uses half the bound at $r$, and the convolution uses the other half, by induction on $(m,r)$ in lexicographic order.

Consequently $\log|L_j|\le 3j\log j+O(j)$ for $L_j\ne0$. For such a $j\le X-2$, let $a_j$ count the primes in the interval dividing $L_j$. Then $a_j\le \log |L_j|/\log X=O(j)$. Writing $P=\pi(2X)-\pi(X)$, the proportion of prime subsets containing $j$ in the common intersection is $\binom{a_j}k/\binom{P}k\le(a_j/P)^k$. Sum this bound over the nonzero coefficients and use $P\sim X/\log X$. Each actual zero contributes exactly one.

For a wider window, fix $0< c<1/3$, $Y=cX/\log X$, and choose $3c< \eta<1$. The nonzero coefficients have $a_j/P\le3c+o(1)< \eta$ uniformly. For $k=\lceil 2\log X/|\log\eta|\rceil$ the same estimate has error at most $Y\eta^k=o(1)$. Thus the count interpretation again holds with this variable number of primes.
