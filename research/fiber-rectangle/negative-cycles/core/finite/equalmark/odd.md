# The second dyadic disk at every odd depth

This supplement to [the first two disks](v2.md) develops Yuta Shibahara's equal-weight question. Argument and code by ChatGPT, unrefereed. Notation and equations (1) and (2) come from that note. A finite calculation below is used in a recurrence proof at all odd depths.

## Theorem

Let $m=2r+1\ge3$. For the parameters in the table one has the coefficientwise congruence

$$
\boxed{V_{2r+1}(1+2X)\equiv
2^{r+h}X^i(1+X)^j(1+X+X^2)^e\pmod {2^{r+h+1}}.}
$$

| Condition | $h$ | $i$ | $j$ | $e$ |
|---|---:|---:|---:|---:|
| $r=1$ | 1 | 0 | 1 | 0 |
| $r=2$ | 2 | 0 | 0 | 0 |
| $r\ge3$ odd | 1 | $(r+1)/2$ | $(r-1)/2$ | 0 |
| $r\equiv0\bmod4$ | 2 | $r/2+1$ | $r/2-1$ | 0 |
| $r\equiv6\bmod8$ | 3 | $r/2+1$ | $r/2+2$ | 0 |
| $r\ge10,\ r\equiv2\bmod8$ | 3 | $r/2+2$ | $r/2-1$ | 1 |

In particular the exact numbers of roots over the algebraic closure of $\mathbb Q_2$ with $v(t-1)>1$ and $v(t-3)>1$, counting multiplicity, are $i$ and $j$ respectively. This follows from the same linear-factor normalization as in [Theorem 2](v2.md). When $i\ge2$ the count alone cannot eliminate a rational double root at $1$.

## Proof

Write $N$ for a fixed odd target and $Y_d$ for the path sum of §3 of [the previous note](v2.md), divided as there by $2^{\lfloor(d-1)/2\rfloor}$, now with $N$ odd. Extend the same recursion to all vertices $d\ge1$, even beyond $N$, using the skipped products in place of binomial coefficients. All operations below are in $(\mathbb Z/32\mathbb Z)[X]$.

**Integrality and finite range.** A start at $d$ has the skipped product $\prod_{j=1}^{d-1}(N-j)$ times $(d^4W_d,(d+2X)^4H_d)^{\mathsf T}$. At least $\lfloor(d-1)/2\rfloor$ factors are even. The normalized start vanishes for $d\ge21$ because the product then includes at least five multiples of four.

For a jump from $d$ to $d+l$ the divisor is $2^a$ with $a$ the count of even numbers in $[d,d+l-1]$. The skipped product uses $N-d-j$ for $1\le j< l$. The following table counts missing factors of two after one factor of two from each even skipped integer.

| | $l$ odd | $l$ even |
|---|---:|---:|
| $d$ odd | 0 | 1 |
| $d$ even | 1 | 0 |

For $d$ even the outer factor $y$ in $K$ is even. For $l$ even the parenthesis inside $K$ is even. These supply the missing divisions, so the normalized jumps are integral. If $l\ge21$ there are at least five additional twos from multiples of four among the skipped factors. Thus only jumps of length at most 20 remain. All the normalized jump matrices, and the starting vectors as functions of $N$, depend only on the respective residues modulo 64. Indeed, the skipped factors can be halved individually when even, and at most one further division by two occurs in $K$. All other factors are integral polynomials or the fixed integral constants and polynomials $W_l,H_l$. This also justifies evaluation at $d=0$ modulo 64.

**Homogeneous recurrence modulo two.** For a vector sequence $Z_d$ with the same jumps and no starts from some index on, the only surviving jumps modulo two are the unit jumps with the same reduction as in §3, and the jump of length two from odd $d$ with matrix equal to the identity. Indeed $W_l,H_l$ vanish modulo two for $l\ge3$, $W_2=-1$, $H_2$ is even, and the skipped factor for $d$ odd, $l=2$ is odd. In that last case $K/2$ reduces to one in both diagonal entries. Grouping unit steps at sufficiently large indices gives

$$
Z_{2a}=\begin{pmatrix}1&0\\1&1\end{pmatrix}Z_{2a-1},\qquad
Z_{2a+1}=\begin{pmatrix}a+1&0\\ X&a+X+1\end{pmatrix} Z_{2a-1}\pmod2.
$$

Hence the first component becomes zero within two pairs. On the remaining component a shift of 64 indices multiplies by $\beta=(X(X+1))^{16}$, since the two successive factors are $X$ and $X+1$.

**Lift without diagonalization.** Put $(DZ)_d=Z_{d+64}-\beta Z_d$. Periodicity of the jump matrices implies that every $D^jY$ satisfies the homogeneous recurrence from vertex 21 on. We claim

$$
(D^jY)_d=0\pmod{2^j}\qquad (d\ge1+30j,\quad 0\le j\le5).
$$

The case $j=0$ is automatic. If $s=1+30j$, divide the tail from $s$ on by $2^j$ and reduce modulo two. The recurrence remains valid from $s+20$ on because all predecessors lie in the tail. By the paired calculation above, after at most ten further indices a shift by 64 multiplies either parity of vertex by $\beta$. This is the next claim. In particular $D^5Y$ vanishes modulo 32 on $d\ge151$.

**Endpoint and certificate.** Take the linear combination of the two components at $d=N$ with coefficients $1+2X,1$. By (1) it equals

$$
P_N=2^{-r}(1+2X)(N+1+2X)V_N(1+2X).
$$

Shifting both target and endpoint by 64 changes only the endpoint in the recurrence modulo 32. We have thus proved $D^5 P=0$ modulo 32 for odd $N\ge151$. The table predicts

$$
P_N\equiv 2^{h+1}\big((N+1)/2+X\big)
X^i(1+X)^j(1+X+X^2)^e \pmod{2^{h+2}} .
$$

Here $h+2\le5$. On each odd residue class modulo 64 past 151 the right-hand side is multiplied by $\beta$ under a step of 64, since $i,j$ both increase by 16. In particular it satisfies the same monic order-five recurrence at the required modulus. The [finite certificate](odd_disk.py) evaluates the normalized path recursion for all 239 odd $3\le N\le479$ and checks these polynomial identities coefficientwise. This range covers every smaller endpoint and at least five consecutive entries in every residue class from 151 onward. The recurrence proves the congruence for all remaining $N$. The factor $(1+2X)((N+1)/2+X)$ has nonzero reduction modulo two, hence preserves minimum coefficient valuation. Cancelling it proves the theorem.

Run Python 3.10 or later with assertions enabled.

~~~sh
python3 -B odd_disk.py | diff -u odd_disk.txt -
~~~

