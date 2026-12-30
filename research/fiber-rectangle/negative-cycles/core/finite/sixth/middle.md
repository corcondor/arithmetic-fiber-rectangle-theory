# The middle dyadic band

Use the definitions and equations (1) and (2) in [next.md](next.md), including the integer $L_n$ and the normalization $\mathcal U_n=nL_n/8^{n-1}$.

**Theorem.** For $t=v_2(n)\ge3$ put $B=2^{2t+2}$. If $B<n<2B$, then

$$
 \mathcal U_n\equiv4\pmod8,\qquad v_2(L_n)=3n-1-t .
$$

Together with the neighboring bands this proves $L_n\ne0$ whenever $t\ge3$ and $n<3B$. Congruences between rational quantities below use 2-adic valuation of their difference.

## 1. Retaining only widely separated vertices

Take $t\ge4$. Write $P=2^{2t}=B/4$, $n=NP+r$, $0<r<P$, $4\le N\le7$. Cut descending paths at every visited multiple of $2^t$, including the initial vertex. A segment between successive multiples $j>i$ with $m$ edges costs at least $m+t-D$, where $D=v_2(n-i)\le2t+2$. This follows from the bound one on each edge into a nonmultiple and the last-edge bound $1+t-D$.

For $m\ge3$, at least one of the first two edges costs at least two. Indeed a cost-one first edge requires an odd decrement by Section 2 of the accompanying note, so the second edge starts at an odd vertex $u$. An odd second decrement would require an odd lower binomial index in $\binom{u+1}{d+2}$ with even upper index. An even decrement already has the extra even factor from $\tau$. Thus $m\ge t+4$ gives cost at least three.

For $m\le t+3$ we have $2m<2^t$. By (2) and its carry estimate every such segment has cost at least $2t+2-D\ge0$. The terminal part of a path consists entirely of edges of positive cost. Hence, modulo eight, we need only segments with $D\ge2t$, ending at $i\equiv n\pmod P$. Since the first vertex is $n$, the possible multiples visited are exactly among

$$
 j=JP+r,\qquad J=N,N-1,\ldots,0.
$$

In particular each has valuation $t$ and each segment decrement $d=j-i$ is divisible by $P$.

## 2. Summing all paths across one segment

Let its positive decrements in order be $\delta_1,\ldots,\delta_m$, and set $a_\ell=\delta_1+\cdots+\delta_\ell$. Multiplying the edge factors in Section 1 of [next.md](next.md) and canceling factorials gives

$$
 2^m\frac{i}{n-i}\frac{(j+1)!}{(i-1)!}
 \prod_{\ell=1}^m\frac{\tau_{\delta_\ell+2}}{(\delta_\ell+2)!}
 \prod_{\ell=1}^{m-1}\frac{u_\ell^2(u_\ell+1)}{n-u_\ell},
 \qquad u_\ell=j-a_\ell.
 \tag{3}
$$

Each internal $u=u_\ell$ is a nonmultiple of $2^t$, so $v(u)=v(n-u)$. We can replace its last factor by $-a_\ell(a_\ell-1)$ modulo $2^t$. Indeed adding $u(u+1)$ gives $nu(u+1)/(n-u)$, and $u\equiv-a_\ell\bmod 2^t$.

This replacement is legitimate for the whole term modulo eight even though the prefactor can have a denominator. Each internal factor has valuation at least one and the difference has valuation at least $t$. In (2) the term $R$ is precisely the sum of the internal valuations in excess of one. With $R$ set to zero the lower bound remains $2t+2-D\ge0$, so replacing any factor changes the term by one of valuation at least $t-1\ge3$. We may also include decompositions with internal multiples in the modified expression. Their new factors have valuation at least $t$, and the same bound with $R$ set to zero follows directly by counting factorial powers in (3). These extra terms vanish modulo eight.

Thus we can sum over *all* compositions of $d$ with $1\le m\le t+3$. Put $D_z=z\partial_z$ and form exponential series

$$
 R_1=\tau,\qquad
 R_{m+1}=-\tau\binom{D_z-2m}{2}R_m .
$$

Here the binomial acts on the coefficient of index $q$ by $(q-2m)(q-2m-1)/2$. Appending one decrement to a composition of length $m$ gives the new factor $-a_m(a_m-1)$ from the old final vertex. The exponential products therefore sum (3) to

$$
 \frac{i^2(j+1)}{n-i}\binom ji
 \sum_{m=1}^{t+3}
 \frac{2^{2m-1}(R_m)_{d+2m}}{(d+1)\cdots(d+2m)} .
 \tag{4}
$$

The factor $2^{2m-1}$ comprises $2^m$ in (3) and the $m-1$ factors of two from the binomial operator. Since $2m<2^t$ and $P\mid d$, the denominator in the summand has valuation $v((2m)!)=2m-s(m)\le2m-1$. For every $d\ge256$ divisible by $256$, the finite certificate in Section 4 gives, modulo 32,

$$
 (R_1)_{d+2}=16,\quad (R_2)_{d+4}=20,\quad
 (R_3)_{d+6}=16,\quad (R_4)_{d+8}=0,\quad R_5=0.
$$

The zero series persists for $m\ge5$. The first summand is $16\bmod32$, the second is $20/3\equiv28\bmod32$, and the third has an extra factor of two. The sum is therefore $12\bmod32$. The factor outside has valuation at least $2t-D\ge-2$, so the segment contribution modulo eight is

$$
 \frac{12 i^2(j+1)}{n-i}\binom ji.
 \tag{5}
$$

## 3. Terminal paths and a finite table

At a final multiple $j$ the empty terminal part gives $b_j\equiv3\bmod8$ by Section 4. No terminal path of length at least two can contribute, by the first-two-edge observation above.

For a single terminal edge write $k=d+2$, so $3\le k\le j+1$, $i=j+2-k$. Its contribution including the final factor is

$$
 \frac{2i}{n-i}\binom{j+1}{k}\tau_k b_i .
$$

Here $i$ is a nonmultiple, and the ratio $i/(n-i)$ is a unit. For odd $k$ only $k\equiv1\bmod4$ matters. Indeed for $k\equiv3\bmod4$, $\binom{j+1}{k}$ is divisible by four, by using its factor $(j+1)j/[k(k-1)]$. For $k\equiv1\bmod4$ the ratio is $-1\bmod4$, $\tau_k\equiv3\bmod4$ and $b_i\equiv1\bmod4$. The odd terms give

$$
 2\sum_{\substack{3\le k\le j+1\\ k\ \mathrm{odd}}}\binom{j+1}{k}
 =2(2^j-j-1)\equiv-2\pmod8.
$$

For even $k$ only odd binomial coefficients can contribute. They correspond to the nonempty subsets of the set bits of $j$, since the extra bit zero of $j+1$ must be excluded. This follows by expanding $(1+x)^{j+1}$ modulo two. All such $k$ are divisible by $2^t$, giving $i\equiv2\bmod 2^t$ and $v(\tau_k)=1$. Each contributes four. There are $2^{s(j)}-1$ of them, an odd number. The complete terminal contribution is $3-2+4=5\bmod8$.

Write $i=IP+r$, $j=JP+r$ and $u=\lfloor4r/P\rfloor$. Then $i^2/P\equiv j+1\equiv1\bmod8$. Moreover,

$$
 \binom ji\equiv\binom{4J+u}{4I+u}\pmod8 .
$$

To see this, first remove $r$ using the ratio $\prod_{l=1}^r(JP+l)/(IP+l)$. Factors with $v(l)<2t-2$ equal one modulo eight. The rest give exactly the corresponding product with $P$ replaced by four and $r$ by $u$. Finally $\binom{JP}{IP}\equiv\binom{4J}{4I}\bmod8$ by repeatedly pairing the even factors with those in the smaller factorials. At each step the product of the odd factors up to a multiple of eight is one modulo eight.

The final recurrence for $J=0,\ldots,N$ is thus

$$
 y_J=5+\sum_{I=0}^{J-1}
 \frac{12}{N-I}\binom{4J+u}{4I+u}y_I\pmod8 .
$$

All coefficients are 2-integral since $1\le N-I\le7$. Direct evaluation for $4\le N\le7$, $0\le u\le3$ gives $y_N=4$ in all 16 cases, as recorded in [middle.txt](middle.txt). This proves the theorem for $t\ge4$.

## 4. Why the coefficient certificate is finite

The [script](middle.py) verifies the following identities of integral exponential series. The finite test rests on an elementary observation. Write $S$ for the coefficient shift by one, so $S$ differentiates exponential series. Suppose both inputs to a product have coefficient period $64$ from index 64 on, modulo 32. For $N=1024$, the Leibniz rule for $S^N$ has interior terms with $\binom N j\equiv0\bmod32$ unless $64\mid j$, because $v\binom N j=10-v(j)$ for $0<j<N$. All surviving interior terms use exactly the same shifted inputs $S^{64}f,S^{64}g$. Their total coefficient is $2^N-2\equiv-2\bmod32$. The same two end terms and the same interior sum occur for $S^{2N}$. Hence the product has period $N$ after index $N$. Testing the first $2N$ coefficients against period 64 after index 64 proves the shorter period globally. Indeed the two periods divide one another, and comparison across the boundary follows by reducing the indices modulo $N$ into the second block. The same argument modulo 64 works with input period 8 after index 8, because the surviving interior shifts are then multiples of 32.

Use the candidate for $T\bmod32$ beginning $0,1,31,15$ and continuing by the repeated block $17,17,23,7,1,17,7,7$. For the half-square take these same integer representatives and form the product modulo 64 before dividing by two. The preceding argument verifies its period. The other products verify the defining equation for $T$ modulo 32, which determines the solution recursively, and compute $\tau$, $b$, and $R_1,\ldots,R_5$. Multiplication of a coefficient by its index or by $\binom{j-2m}2$ preserves period 64 modulo 32. These checks prove every residue used above. The same script uses the normalized path recursion in [band.py](band.py) to check all 16 remaining indices $264,280,\ldots,504$ at $t=3$. The terminal-value checks concern all positive indices $j\equiv0\bmod16$ and $i\equiv1\bmod4$. None of the finite tests appeal to a conjectured period.
