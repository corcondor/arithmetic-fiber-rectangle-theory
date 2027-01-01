# What the simultaneous local data can decide

This note addresses Yuta Shibahara's proposed combination of the marked polynomial, dyadic scales, first variation and 7-adic roots. ChatGPT developed this argument. It is a comparison in the space of symmetric homogeneous polynomials. It is **not** a counterexample to the repeated-bracket conjecture.

**Theorem.** Fix a positive integer $b$, a precision $N\ge1$, and $r\in\{13,29\}$. There are infinitely many depths $m$ with $\nu_2(m)=b$, $m=r+49k$, $\nu_7(k-\kappa_r)\ge N$ at which the actual $V_m(1)$ is nonzero, yet an integer polynomial $\widetilde V_m$ of the same degree and leading coefficient has an exact double root at 1 and satisfies all of the following comparisons:

* Both arise as one-variable specializations of symmetric homogeneous polynomials over $\mathbb Q$ of degree $2m$ in $m+1$ variables after removing the common square factors from the moment. Both obey the equal-weight Euler identity.
* They agree coefficientwise modulo $2^N$, and at each $1\le s\le b$ after $t=1+2^s X$ modulo $2^{m-m/2^s+N}$.
* They agree modulo $3^{\lfloor(m-1)/3\rfloor+N}$ and modulo $7^{q+1+N}$, $q=\lfloor(m-1)/7\rfloor$. In particular they have the same ternary content, the same reductions in [weighted7.md](weighted7.md), and the same [divided polynomial](zoom.md) modulo $7^N$, including the same leading quadratic unit.

This compares finite precision at the indicated scales. It does not preserve the exact integer value, the entire depth recurrence, or the exact scalar valuation formula as a function of $k$.

**Construction.** Impose $m\equiv 2^b\bmod 2^{b+1}$ and $m\equiv r+49(\kappa_r+7^N)\bmod 7^{N+3}$. Use Theorem A of [ray.md](ray.md) to take an unbounded sequence of such $m$ with $3\mid m$ and $V_m(1)\ne0$. Put $c=V_m(1)/(m+1)$. This is an integer because $V'_m(1)=2m c$ is integral and $m+1$ is odd. Set

$$
 \widetilde V_m(t)=V_m(t)-c(1+mt^2).
$$

For the multivariate statement use the symmetric form of the [marked paper](../momenttransfer/Positive_moments.pdf) divided by $D_m\prod_{j=1}^{m+1} t_j^2$, and subtract
$$
 c\sum_{i=1}^{m+1}\prod_{j\ne i}t_j^2.
$$
The specialization is the stated correction, and multiplication back by the common factor restores the original degree $4m+2$. The leading coefficient of $V_m$ is unchanged since $m>1$. Both the value and first derivative of the corrected polynomial vanish at 1.

By [the earlier scalar valuation](../kernel/slopes/README.md), $\nu_7(c)=q+1+N$. Hence the second coefficient changes by $-mc$ of greater valuation than $q-1$, the valuation of $V''_m(1)/2$ in [zoom.md](zoom.md). The root is exactly double. In the divided variation the correction has an additional factor of 7 after subtracting its constant term. At 3, $m+1$ is a unit and Theorem A gives $\nu_3(c)\ge \nu_3((m-1)!)+2$. The excess over $\lfloor(m-1)/3\rfloor$ grows without bound.

For the dyadic comparison use the reversed identity (3) of [tern1.md](tern1.md) over $\mathbb Q_2$. The recursions for $W,K,G,U$ are integral at two, $2\beta$ is integral and $v_2(f)=2b+1$. Here $v_2=\nu_2$. In the exponential an index $i$ of valuation $h$ repeated $l$ times costs at most $l(h-2b)$ in valuation, since $v_2(l!)\le l$. The maximum loss per degree is $2^{-2b-1}$, attained at $h=2b+1,2b+2$. Thus

$$
 \nu_2(c)\ge\nu_2((m-1)!)-1-\left\lfloor(m-1)/2^{2b+1}\right\rfloor.
$$

Since $\nu_2((m-1)!)=m-1-s_2(m-1)$ where $s_2$ counts binary ones, the right side exceeds $m-m/2^b+N$ for all sufficiently large $m$ on this sequence. This proves every comparison at once.

The exact scalar equation, if available at unlimited precision, distinguishes the two examples. Consequently a proof using only the listed polynomial constraints and any fixed extra precision at their scales would miss an essential condition. The modified form has not been shown to arise from any Lie word.
