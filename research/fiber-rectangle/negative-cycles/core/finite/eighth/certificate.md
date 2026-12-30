# A finite certificate using auxiliary prime powers

Original idea by Yuta Shibahara. Research developed jointly with AI.

This is a proof by finite integer computation for the single unmodified word. It does not assume a distribution for primes or a bound on an uncomputed analytic tail. See [the test](method.md), [the interpolation theorem](lift.md), [the logs](bounds.txt), and [reproduction](README.md).

## 1. Forcing divisors

Write $T=10^{420}$ and suppose that an integer $1\le m\le T$ satisfies $L_m=0$. At every good prime we must have $p\mid m(m+1)$ by [the prime-step recurrence](../fifth/scalar.md). Let $Q$ be the product of these good primes in the table. This alone implies $m(m+1)\ge Q$.

Now consider an auxiliary prime with empty multiplier root set $W_p$ and exactly one initial root $U_p=\{r\}$. All these tests use $p\ge157$. At each such prime there are just two possibilities:

1. $p\mid m(m+1)$.
2. $m=r+pq$ for $q\ge0$ and the analytic function $F$ of [the interpolation theorem](lift.md) vanishes at $q$.

In the second case $F(0)=0\bmod p$. If $F(1)-F(0)$ has valuation one, there is a unique root modulo $p^{B-1}$ of $F/p$, hence a unique candidate $m$ modulo $p^B$. The data use the smallest $B$ with $p^B\ge10^{35}$. We verify the slopes individually. The code can also add a divisor to $Q$ when the slope is zero and $F(0)/p$ is a unit, and omits a test if both are zero. The actual number of branches is reported in [bounds.txt](bounds.txt).

## 2. Computing the residues, with no floating point operations

For $B<p$, the degree $B-1$ truncation of $F$ is exact modulo $p^B$ on $\mathbb Z_p$ by the coefficient bound. At $0,\ldots,B-1$ the Vandermonde determinant is a unit. Hence it suffices to compute these $B$ values. With $\Delta$ denoting forward difference, [bounds.py](bounds.py) uses

$$
 G(x)=\sum_{j=0}^{B-1}\frac{\Delta^j F(0)}p\binom xj
             \equiv F(x)/p\pmod{p^{B-1}} .
$$

The code checks divisibility of $\Delta^jF(0)$ by $p^j$. Starting at $a=0$ modulo 1, the next digit of the root is $-G(a)/p^i$ divided by the unit slope, modulo $p$, when $a$ is the current root modulo $p^i$. Each congruence is checked. The necessary class is $r+pa\bmod p^B$.

[digits.cpp](digits.cpp) produces the nodes from the original series. Put $W=xU$, $D=x\partial_x$, $V=W\partial W$. Then

$$
 U=1+xU G_0,\qquad [x^l]G_0=-\frac{(l+2)(2l+1)}2[x^l]U^2,
 \qquad K=xU^3,\qquad \beta=(W^2\partial V-V^2/2)/x .
$$

Compute in the ring modulo $p^B$ through index $r+(B-1)p$. Series convolution uses integer multiplication with fixed-size digits. For $n$ stored entries and coefficient representatives in $[0,M)$ with $M=p^B$, every raw coefficient is less than $nM^2$. A digit of the limb length of $nM^2$ therefore suffices. For $U^2$ and $UG_0$, when the larger input index first lies in a completed left half, multiply this half by the known prefix of the other series. Assign ties to the first input. Each ordered pair contributes at the unique recursive split separating its larger input index and its output index. The two products involving a constant term of $U^2$ are handled at its own leaf.

In the reversed path recursion at $m=r+pq$ store $p^{\lfloor d/p\rfloor}z_d$ at distance $d$. A jump $i\to d$ carries a factor $p$ for each multiple of $p$ strictly between $i,d$. At an endpoint divisible by $p$, divide by $d/p$ in place of $d$. This accounts for the remaining factor at the endpoint, with a unit denominator since $m<p^2$. Within each block of length $p$ the convolution is triangular. From a completed block to all future blocks use a single convolution followed by the stated scaling. Finally divide the scaled sum by $p^q z_{pq}$, a unit, obtaining $F(q)$. A [separate program](check_digits.py) uses a different scaling with an extra factorial, computes $\beta$ from $B$ with a guard digit, and evaluates the inner sums directly at every node for $p=179$.

## 3. Excluding simultaneous exceptions

Divide the auxiliary primes with a lifted class into eight consecutive groups, with sizes as equal as possible. Suppose that twelve primes in some group all use possibility 2. Their twelve congruences specify exactly one integer in $[0,M')$, where the product $M'$ of their moduli exceeds $T$ since every modulus is at least $10^{35}$ and none is a power of ten. Each subset is tested by [groups.cpp](groups.cpp). A positive representative $y\le T$ must also satisfy $Q\mid y(y+1)$. No subset passes this test.

The recursion stores a class $x\bmod M_0$ at each node, $0\le x<M_0$. For each unused prime it stores the necessary residue $u_i$ of the parameter in $x+M_0 u$ modulo $m_i=p_i^{B_i}$. Selecting index $i$ replaces $x$ by $x+M_0u_i$, $M_0$ by $M_0m_i$, and each later parameter $u_j$ by $(u_j-u_i)/m_i\bmod m_j$. The moduli are pairwise coprime. Increasing index order enumerates each subset exactly once. The caller checks the binomial count of leaves independently.

There are therefore at most eleven exceptions per block. In each block of size $b$, at least $b-11$ distinct primes divide $m(m+1)$. Their product is at least the product of the $b-11$ smallest block members. Multiply these lower bounds over the disjoint groups and by $Q$. [The resulting integer](bounds.txt) exceeds $T(T+1)$, which is impossible. The proof only excludes positive zeros up to $T$. All multiples of the product of the primes in the table still pass the structural residue tests.
