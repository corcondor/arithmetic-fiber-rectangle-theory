# The fourth and fifth dyadic intervals

Use [the path formula](next.md) and [the segment computation](middle.md). Let $t=v_2(n)\ge3$, $P=2^{2t}$, $B=4P$. Then

$$
 v_2(\mathcal U_n)=
 \begin{cases}
 0 & 3B<n<4B,\\
 -1 & 4B<n<5B .
 \end{cases}
$$

The point is to control the loss of digits from *all* segments in a product. Reducing each segment modulo eight and then multiplying would in general be invalid.

Take $t\ge4$, write $n=NP+r$, $0<r<P$, $12\le N\le19$. Cut a path at the multiples of $2^t$. For a visited multiple $i<n$ set

$$
 D_i=v_2(n-i),\qquad e_i=2t+2-D_i.
$$

A segment ending at $i$ costs at least $e_i$ by (2) in the path formula for lengths $m\le t+3$. For $m\ge t+4$ the first two edges cost at least three together, as proved in Section 1 of the middle interval. Thus the segment costs at least $m+t+1-D_i\ge e_i+3$. The sum of the absolute values of the negative bounds $e_i$ along a path is at most

$$
 H_N=\sum_{h=1}^N\max(0,v_2(h)-2)
 =\begin{cases}1&12\le N\le15,\\3&16\le N\le19.\end{cases}
$$

Indeed only positive differences $n-i$ divisible by $8P$ give a negative bound, and each occurs at most once. A segment with $D_i<2t$ costs at least three. Discarding all paths with such a segment, or any segment of length at least $t+4$, introduces error of valuation at least $3-H_N$. The remaining multiples are $JP+r$, $0\le J\le N$.

For a segment between two such vertices $j=JP+r>i=IP+r$, the internal replacements in Section 2 of the middle interval change it by a quantity of valuation at least $e_i+t-1\ge e_i+3$. This follows from the same factorial bound with the internal excess $R$ set to zero. The sum in (4) there equals $12$ modulo $32$. Since the factor outside has valuation at least $2t-D_i$, (5) has error of valuation at least $e_i+3$ as well. Writing $u=\lfloor4r/P\rfloor$, the binomial reduction modulo eight there therefore replaces the segment by

$$
 \frac{12}{N-I}\binom{4J+u}{4I+u}
$$

with the same error bound. Each model segment still has valuation at least $e_i$. The terminal sum is $5$ modulo eight as before. In a product with any one or more error terms the valuation is consequently at least $3-H_N$.

It follows that $v_2(\mathcal U_n-y_N)\ge3-H_N$, with

$$
 y_J=5+\sum_{I=0}^{J-1}\frac{12}{N-I}\binom{4J+u}{4I+u}y_I .
$$

Here the recurrence is evaluated in the rationals. For each of the four choices $0\le u\le3$, direct evaluation gives $v_2(y_N)=0$ for $12\le N\le15$, and $-1$ for $16\le N\le19$. In both cases this is strictly less than the error bound. This proves the result for $t\ge4$. The [certificate](outer.py) computes these 32 small rational values and checks all 32 indices with $t=3$ by [the integral path recursion](band.py). See [the output](outer.txt).

Combining the first interval in [the fifth note](../fifth/dyadic.md), the [second](middle.md), the [third](next.md) and these two proves the following formula for the original single bracket, with no correction term. For $t\ge3$ and $n<5B$,

$$
 v_2(L_n)=3n-3-t+d_{\lfloor n/B\rfloor},
 \qquad (d_0,d_1,d_2,d_3,d_4)=(0,2,-1,0,-1).
$$

A boundary $n=jB$ cannot occur because its valuation exceeds $t$. The error estimate above is insufficient to continue this table indefinitely.
