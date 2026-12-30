# An optimal four-moment rate criterion for good primes

Original idea by Yuta Shibahara. Research developed jointly with AI.

Let $p_i$ be the $i$th prime starting at 5. Write $x_i=E_{p_i}$, $G_m=\#\{i\le m:x_i=0\}$ and

$$
 M_j(m)=\frac1m\sum_{i=1}^m\binom{x_i}j,\qquad
 d_m=\max_{1\le j\le4}\left|M_j(m)-\frac{2^j}{j!}\right|.
$$

Here the argument $m$ counts primes, so $M_j(m)$ means the [preceding note's average](../seventh/sharp.md) at cutoff $X=p_m$. All results apply to arbitrary sequences of nonnegative integers. The implication for the original sequence uses [the prime-step identity](../fifth/scalar.md).

## 1. Statement

**Theorem.** If $0<C<\infty$ and $\limsup m^{1/5}d_m\le C$, then

$$
 \boxed{\displaystyle
 \liminf_{m\to\infty}\frac{G_m}{m^{4/5}}
 \ \ge\ \max\left(0,\frac{10/(48C)^{1/4}-28C}{12}\right).}
 \tag{1}
$$

If $d_m=o(m^{-1/5})$, the ratio on the left tends to infinity by letting $C$ decrease to zero. In particular, to prove infinitely many good primes it suffices to establish

$$
 \limsup_{m\to\infty} m^{1/5} d_m
 < C_* = \left(\frac{625}{48\cdot14^4}\right)^{1/5}
 =0.20231371617878\ldots.
$$

This condition uses the first four binomial moments and their rates. It needs no estimate on the fifth moment. It is a sufficient condition, with no assertion here that the actual arithmetic sequence satisfies it. If it holds, an integer zero of the original $L_{G_n}$ would force every good prime to divide the single positive integer $n(n+1)$, a contradiction.

**Optimality.** For each $C>0$ there is an abstract sequence with $0\le x_i\le p_i-2$, $\limsup m^{1/5}d_m=C$ and equality in (1), with an actual limit on the left. When $C\ge C_*$ the sequence can have no zero at all. Thus the threshold and the exponent are both sharp for this particular moment information. The examples do not claim to satisfy the arithmetic recurrence.

## 2. Two unconditional identities

Put

$$
 R(x)=(x-1)(x-3)(x-4),\qquad S(x)=xR(x).
$$

The key is that $R(0)=-12$ while $R$ is nonnegative on the positive integers. The consecutive roots 3 and 4 allow the sign to change in their intervening real interval. In the binomial basis,

$$
 \begin{aligned}
 B_m&=\sum_{i\le m}R(x_i)
 =m\left(12(M_1-2)-10(M_2-2)+6(M_3-4/3)\right),\\
 T_m&=\sum_{i\le m} S(x_i)
 =m(4M_2-12M_3+24M_4).
 \end{aligned}
$$

Hence $H_m=12G_m+B_m=\sum_{i\le m}\max(R(x_i),0)$. For any blocks partitioning the first $m$ indices, take positive upper bounds $K_I\ge\max_{i\in I}x_i$. Then

$$
 12 G_m+B_m\ \ge\ \sum_I\frac{\sum_{i\in I} S(x_i)}{K_I}.
 \tag{2}
$$

This is a finite check even without rate assumptions. Each block sum is a difference of two $T$ values.

## 3. The cost of a large exceptional value

By hypothesis $|B_m|\le (28C+o(1))m^{4/5}$ and $T_m=8m+o(m)$. Write $D_m=m(M_4-2/3)$, so $|D_m|\le(C+o(1))m^{4/5}$. Taking consecutive differences gives

$$
 \binom{x_i}4=\frac23+D_i-D_{i-1}\le(2C+o(1))i^{4/5}.
$$

Since $24\binom x4\ge(x-3)^4$ for $x\ge4$, this gives $x_i\le (K+o(1)) i^{1/5}$, with $K=(48C)^{1/4}$. For any fixed $\varepsilon>0$, use (2) on singletons beyond a finite prefix, with $K_i=(K+\varepsilon)i^{1/5}$. Partial summation gives

$$
 \sum_{i\le m}i^{-1/5} S(x_i)
 = m^{-1/5}T_m+\sum_{i<m}T_i(i^{-1/5}-(i+1)^{-1/5})
 =(10+o(1))m^{4/5}.
$$

Indeed the main term is $8\sum_{i\le m}i^{-1/5}$ and the $o(i)$ errors contribute $o(m^{4/5})$ by splitting at a fixed large index. It follows that $\liminf H_m/m^{4/5}\ge10/K$. Subtracting the upper bound for $B_m$ proves (1).

More generally let $0<\delta<1/4$. If $T_m/m\to 8$ and $|D_m|\le(C+o(1))m^{4\delta}$, the identical proof gives

$$
 \liminf\frac{12G_m+B_m}{m^{1-\delta}}
 \ge \frac{8}{(1-\delta)(48C)^{1/4}}.
$$

Thus rates $O(m^{-\alpha})$ in the first three moments and $O(m^{-\beta})$ in the fourth, with $0<\beta<1$ and $4\alpha+\beta>1$, suffice. Take $\delta=(1-\beta)/4$.

## 4. Construction attaining the threshold

Fix $C>0$, $K=(48C)^{1/4}$ and set

$$
 c=\min\{C,10/(28K)\},\qquad b=(10/K-28c)/12\ge0.
$$

We construct a sequence with ordinary values $0,1,3,4$ and rare values of order $i^{1/5}$. The desired cumulative counts of $4,3,0$, respectively, are

$$
 F_4(m)=m/3-(5c/3+b)m^{4/5},\quad
 F_3(m)=(3c+2b)m^{4/5},\quad F_0(m)=b m^{4/5}.
$$

Use consecutive blocks of six after a sufficiently long initial string of ones whose length is a multiple of six. In each block ending at $i=6k$, place $\lfloor F_j(i)\rfloor-\lfloor F_j(i-6)\rfloor$ copies of $j$ for $j=4,3,0$ in the first five positions and fill any unused positions with ones. These increments are eventually in $\{1,2\},\{0,1\},\{0,1\}$, respectively, by differentiation. Each cumulative count therefore agrees with $F_j(m)+O(1)$.

For the last position of the block tentatively put 1. If this gives $D_i<-C i^{4/5}$, replace it by $x_i=\lfloor K i^{1/5}\rfloor$. Call this a spike. Start the blocks sufficiently late that spikes exceed 4 and $x_i\le p_i-2$, which follows from $p_i\ge i+4$. A replacement increases $D_i$ by

$$
 \binom{\lfloor K i^{1/5}\rfloor}4
 =2C i^{4/5}+O(i^{3/5}).
$$

In each block the tentative $D_i$ decreases from $D_{i-6}$ by 2 or 3. Thus spikes occur infinitely often. The discrepancy eventually reaches or exceeds its lower barrier $-Ci^{4/5}$, since while it stays below, each spike adds an amount tending to infinity. From then on a crossing overshoots the lower barrier by at most 3 before the replacement, which restores the discrepancy to $Ci^{4/5}+O(i^{3/5})$. Between spikes it decreases and the upper barrier increases. Changes inside the first five sites are bounded. Consequently

$$
 \limsup |D_m|/m^{4/5}=C.
$$

The fourth binomial sum on the spike sites is $m/3+O(m^{4/5})$, by subtracting the count of 4 from the entire fourth sum. For $j=1,2$ the corresponding lower spike sums are $O(m^{(1+j)/5})$ by summing over dyadic intervals, since on a spike $\binom{x_i}j/\binom{x_i}4=O(i^{(j-4)/5})$. For $j=3$ the ratio is $4/(x_i-3)\sim(4/K)i^{-1/5}$. Partial summation as in Section 3 gives a third spike sum of $(5/(3K)+o(1))m^{4/5}$. In particular even the number of spikes is $o(m^{4/5})$.

Now count the three lower moments using the prescribed ordinary counts. Before the spike correction the coefficients of $m^{-1/5}$ in $M_1-2,M_2-2,M_3-4/3$ are respectively

$$
 c,\qquad -c,\qquad -11c/3-2b.
$$

The third coefficient becomes $c$ because $5/(3K)=14c/3+2b$. Hence $\limsup m^{1/5}d_m=C$ and $G_m/m^{4/5}\to b$, as claimed. For $C\ge C_*$, $b=0$ and no zero is used.

[Exact checks](rate.py) verify the polynomial identities and block bounds on the saved prime data. Finite tests neither establish nor refute the asymptotic rate assumption.
