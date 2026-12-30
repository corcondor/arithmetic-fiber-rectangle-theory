# How many moments certify a positive proportion of good pairs?

Original idea by Yuta Shibahara. Research developed jointly with AI.

## 1. Conditional theorem and its scope

Take any infinite list of prime pairs $(p_i,q_i)$ with distinct endpoints and put $T_i=E_{p_i}+E_{q_i}$. Because the two summands are nonnegative, $T_i=0$ exactly when both endpoints are good. Assume

$$
 \frac1m\sum_{i\le m}\binom{T_i}{j}\longrightarrow\frac{4^j}{j!}
 \quad(1\le j\le 7).
 \tag{1}
$$

Let $D_m$ be the proportion of pairs with two good endpoints among the first $m$. Then

$$
 \boxed{\frac{13}{3465}\le\liminf D_m\le\limsup D_m\le\frac{77}{2025}.}
 \tag{2}
$$

Both constants are optimal using just (1) and nonnegative integer support. **Seven is minimal** for deriving a positive lower bound from these limiting binomial moments. Even all mixed moments up to total degree six at the independent Poisson targets permit a sequence with no good pair. This optimality concerns moment information alone.

One can take the list of ordinary twins starting at 5 **if this list is infinite**. The existence of infinitely many ordinary twins and (1) on this list for the original series are both unproved here. The [random deformation result](pairs.md) supplies (1) almost surely on the event of no integer zero for the indicated comparison family, conditional on an infinite list. The single-prime averages on all primes alone do not give (1).

## 2. Two polynomial inequalities

For a list of positive roots $R$, define $P_R(x)=\prod_{r\in R}(1-x/r)$. Use

$$
 A=(1,3,4,6,7,10,11),\qquad B=(2,3,5,6,9,10).
$$

For every nonnegative integer $x$,

$$
 P_A(x)\le\mathbf1_{\{0\}}(x)\le P_B(x).
$$

Every consecutive pair of roots gives a nonnegative product on the integers. The extra factor $1-x$ on the left is nonpositive for $x\ge1$. With $c_j=\binom{x}{j}$, forward differences at zero give

$$
 \begin{aligned}
 P_A(x)&=1-c_1+\tfrac{73}{77}c_2-\tfrac{65}{77}c_3+\tfrac{53}{77}c_4
 -\tfrac{113}{231}c_5+\tfrac3{11}c_6-\tfrac1{11}c_7,\\
 P_B(x)&=1-\tfrac{37}{45}c_1+\tfrac{29}{45}c_2-\tfrac7{15}c_3
 +\tfrac8{27}c_4-\tfrac4{27}c_5+\tfrac2{45}c_6 .
 \end{aligned}
$$

Averaging and inserting (1) proves (2). In particular the single condition $\limsup m^{-1}\sum_{i\le m}P_A(T_i)>0$ already implies infinitely many good pairs on an infinite list.

## 3. Exact extremizers

Write $\mathcal L(\binom{x}{j})=4^j/j!$ for the linear functional on polynomials. On distinct nodes $x_i$ the weights integrating degrees through one less than the number of nodes are $\mathcal L(\prod_{k\ne i}(x-x_k)/(x_i-x_k))$ by Lagrange interpolation.

* On $(0,1,3,4,6,7,10,11)$ they are
$$
 (13/3465,\ 308/2025,\ 16/63,\ 64/189,\ 16/225,\ 32/189,\ 8/2835,\ 16/1925).
$$
This gives equality on the left in (2).
* On $(1,2,3,4,6,8,12)$ they are
$$
 (188/1155,\ 0,\ 32/135,\ 1/3,\ 8/45,\ 3/35,\ 1/297).
$$
These weights match all six targets with zero mass at 0.
* On $S=(0,2,3,5,6,9,10)$ they are
$$
 (77/2025,\ 4/21,\ 64/189,\ 8/75,\ 8/27,\ 4/567,\ 4/175).
$$
Adjoin a node $N>10$ to this last set and recompute the weights through degree seven. The new mass is $1280/\prod_{s\in S}(N-s)$, since $\mathcal L(\prod_{s\in S}(x-s))=1280$. Each old weight changes by $O(1/N)$ by its interpolation formula. Hence for all sufficiently large $N$ all masses are positive, and the mass at zero tends to the right endpoint of (2). This proves sharpness as a supremum.

All weights here are rational, so periodic sequences realize the corresponding laws. To obtain an ordered pair $(U,V)$ from a total $T$, split its $T$ items independently into two groups with probability $1/2$ each. Then

$$
 \mathbb E\left[\binom Us\binom Vt\mid T\right]
 =\binom T{s+t}\binom{s+t}s\,2^{-(s+t)}.
$$

Thus through the available total degree the mixed moments equal $2^{s+t}/(s!t!)$. Conversely Vandermonde's identity recovers the total moments from the mixed ones. This proves the claim for mixed moments as well. A finite initial adjustment accommodates any restrictions $U\le p_i-2$, $V\le q_i-2$ for distinct endpoints. These are abstract examples with no requirement of satisfying the arithmetic recursion.

## 4. Inverting the actual finite data

Among $5\le p<p+2\le10000$ there are 204 prime pairs. For these pairs the exact sums of $\binom{T}{j}$, starting at $j=0$, are

$$
 (204,814,1602,2075,1989,1489,875,389).
$$

The sums of $P_A$ and $P_B$ are $23/21$ and $173/27$. The polynomial inequalities alone therefore give between 2 and 6 good pairs. Integrality gives more.

Let $h_i$ be the unknown count at $T=i$, and $b_j=\sum_i\binom ij h_i$ for $0\le j\le d$. Start at the largest $i$ with $\binom id\le b_d$. No larger $i$ can occur. For $i>d$, try each integer from 0 through $\min_{0\le j\le d}\lfloor b_j/\binom ij\rfloor$ as $h_i$ and subtract that column from the residual totals with its multiplicity. At $i=d$ the remaining system is triangular with diagonal 1. Reject any negative entry. This visits every nonnegative integer solution exactly once.

| Observations | Highest order available | Histograms | Possible zero counts |
| --- | ---: | ---: | ---: |
| 1,227 individual primes | 5 | 208 | 137 to 171 |
| 204 pairs | 5 | 1,226 | 0 to 8 |
| 204 pairs | 6 | 15 | 1 to 5 |
| 204 pairs | 7 | 1 | 3 |

In the last row the unique histogram, starting at zero, is $(3,16,27,40,46,26,28,9,4,3,2)$. This determines the count without using the primes' labels. Direct examination gives starts 311, 1289 and 5279. Finite inversion uses the **observed** sums and their integrality. The limiting theorem uses the **proposed limits** (1). Neither calculation gives the other.

[Exact arithmetic verification](joint.py) and [full output](joint.txt).
