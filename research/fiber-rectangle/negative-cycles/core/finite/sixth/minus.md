# The adjacent index, one less than a large multiple of three

Use the notation of the [ternary congruence](ternary.md). This note treats another family on which the simple scalar congruence modulo 3 cannot certify nonvanishing.

**Theorem.** For $n=k3^a-1$ with $k\in\{1,2\}$ and $a\ge2$,

$$
 \frac{S_n}{n+1}\equiv
 \begin{cases}18& k=1,\\9& k=2\end{cases}\pmod{27},
 \qquad v_3(L_n)=v_3((n-1)!)+a+2.
$$

## The fixed equation near $-1$

Let $V=W\partial W$. Since $B=W\partial(W\partial V)=\partial(W^2\partial V-V^2/2)$, we have $B_j=(j+1)\beta_j$ with $\beta=(W^2\partial V-V^2/2)/x$ integral at 3. Put $H=W^3/x^2$ and $D=x\partial$. Define $F$ by

$$
 K F=\beta,\qquad K=1+2H D^2 .
$$

This operator has a triangular inverse over the 3-local integers since $H$ starts in degree one. Put $x=z(1+z^3)$ and $d=1+z^3$ as before. Then

$$
 F\equiv(z\cdot 14+21z^2+15z^3+19z^4+6z^5+24z^6+23z^7+3z^8)/d^3\pmod{27}.
$$

Substitute the fraction for $W$ from the ternary note and multiply the equation by $x^2$ to check this polynomial identity after clearing denominators. In $F(x(z))(1+4z^3)$ the exponents congruent to two modulo three give

$$
 z^2(21+15y+12y^2)/d^2=z^2(12-9d^{-1}+18d^{-2}),\qquad y=z^3.
$$

Both assertions are verified in [minus.py](minus.py). Changing variable in the coefficient residue gives, for $j\ge1$,

$$
 F_{3j-1}\equiv(-1)^{j-1}
 \left(12\binom{4j-2}{j-1}-9\binom{4j-1}{j-1}+18\binom{4j}{j-1}\right)\pmod{27}.
$$

Thus $F_i$ is divisible by three whenever $3\mid i+1$. When $3\mid j$, dividing the three binomials by $\binom{4j}{j}$ gives respectively $3j/(4(4j-1)),1/4,j/(3j+1)$. Hence

$$
 F_{3j-1}\equiv(-1)^j\frac94\binom{4j}{j}\pmod{27}
 \qquad (3\mid j).
$$

In particular $F_i$ is divisible by nine when $9\mid i+1$. At $j=k3^{a-1}$ the binomial is $1$ modulo 3 by $(1+t)^{3^{a-1}}=1+t^{3^{a-1}}$ in the prime field and $\binom{4k}k\equiv1$ for $k=1,2$. This gives the desired residues for $F_n$.

## Controlling the dependence on $n$

For the path values $c_i$ from the ternary note set $d_i=c_i/(i+1)$, and $f=\sum_{i=1}^n d_i x^i$. The actual weight is $i^2(i+1)/(n-i)=-i^2+i^2(n+1)/(n-i)$. Consequently through degree $n$,

$$
 f=F+K^{-1}H\sum_{i=1}^{n-1} 2i^2\frac{n+1}{n-i} d_i x^i.
$$

Every ratio is integral at 3 since $n-i<2\cdot3^a$. The operator $K^{-1}H$ increases degree strictly. For $a\ge3$ let $s=3^a-1$. For every $i<n$ other than $s$, put $t=v_3(n-i)<a$. Then $v_3(i+1)=t$. If $d_i\equiv F_i\pmod{27}$, the summand vanishes modulo 27 because the ratio has valuation $a-t$ and $F_i$ has valuation at least $\min(t,2)$. Induction yields $d_i\equiv F_i\pmod{27}$ through $s$.

For $k=1$ this suffices. For $k=2$ the term at $s$ has valuation at least two. Continued induction gives $d_i\equiv F_i\pmod9$ after $s$, and all terms except $s$ still vanish modulo 27. The exceptional contribution to degree $n$ is zero modulo 27 as well. Indeed in characteristic three $H$ has only exponents congruent to one, so $Hx^s$ has only exponents divisible by three. On this series $D^2$ vanishes and $K^{-1}$ acts as the identity. As $n\equiv2\pmod3$, the coefficient of interest vanishes modulo 3, which suffices with the two existing factors of three.

The two initial cases $a=2$ give $18,9$ by the direct path recursion at $n=8,17$. This completes the proof.

Run `python -B minus.py` with [ternary.py](ternary.py) and [lift.py](lift.py) in the same directory. The [saved log](minus.txt) includes the twelve direct path evaluations for $2\le a\le7$.
