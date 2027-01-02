# Can one fixed class orbit control all primes?

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

We consider a specific proposal motivated by the [trace formula at 41](orbit41.md). Can one write the whole coefficient sequence of the nonlinear equation as moments of the same 242 shifted singular moduli, with weights allowed to change with $p,r$? We give two obstructions. The first is uniform even in the choice of monic polynomial. The second gives an exact bound in an individual row for the polynomial of discriminant $-32231$.

## 1. A degree formula from the nonlinear equation

Use $K=W^3/x^2=x+O(x^2)$, $D=x\,d/dx$, $f(r)=2r^2(r+1)$ and the [original series](../thirteenth/curvature.md) $U=U_r=\sum u_n(r)x^n$. Put $T=D+f(r)U$, with multiplication understood. Then

$$
U=K\{1-(6r^2+4r)U+(6r+2)TU-2T^2U\}.
$$

**Theorem.** For an indeterminate $r$ and every $n\ge1$,

$$
\deg_r u_n=2n-2,\qquad
[r^{2n-2}]u_n=\frac{(-2)^{n-1}}{2n+1}\binom{3n}{n}. \tag{1}
$$

In fact only the leading term of $K$ is needed, assuming it is independent of $r$.

**Proof.** If $\deg_r u_i\le 2i-2$ up to $n-1$, the coefficient of $x^i$ in $TU$ has degree at most $2i-1$, and in $T^2U$ at most $2i$. At those upper degrees the differential part $D$ cannot contribute, and the multiplier uses only $2r^3$. As $u_0=0$ this gives the next degree bound. To reach $2n-2$ in $u_n$ only $[x]K$ can contribute. Write $P(x)=\sum_{n\ge1}[r^{2n-2}]u_n\,x^n$. Then

$$
P=x(1-6P+12P^2-8P^3)=x(1-2P)^3.
$$

Formal Lagrange inversion gives $[x^n]P=[z^{n-1}](1-2z)^{3n}/n$, which simplifies to (1) and is nonzero. The [finite-difference check](rank.py) tests the formula through 32.

**Consequence.** For any prime $p\ge5$ put $N=\lfloor(p-1)/3\rfloor$. The $N$ columns $r\mapsto u_n(r)$, $1\le n\le N$, are linearly independent on the rows $1\le r\le p-2$ over $\mathbb F_p$. Indeed $3n< p$ and $2n+1< p$ there, so the leading coefficients are units and the degrees are distinct and below $p-2$. This works over extensions as well.

Suppose every row has $u_n(r)=\ell_r(b^n)$ through index $N$ for some common unital algebra over the field, element $b$ and linear forms $\ell_r$ depending on the rows. Each form kills $1$ since $u_0=0$. Thus the algebra has dimension **at least $N+1$**. More specifically, for a common monic polynomial of degree $d\le N$ annihilating $b$, at most $2d-2$ rows can agree even through index $d$. The polynomial relation applied to the moments would give a nonzero polynomial in $r$ of degree $2d-2$. This applies to any choice of $d$ simple nodes, since they give a product algebra, and to repeated roots in a quotient algebra. In particular a common set of 242 nodes fits at most 482 ordinary rows through index 242 if $p>726$. The argument holds for any fixed invertible triangular change of the moments preserving the zero constant term. It does not isolate row 1.

## 2. An obstruction in row 1 for every prime at least 5

Now fix $H(T)=\mathcal H_{-32231}(T+1728)=\sum_{i=0}^{242} H_i T^i$ over $\mathbb Z$ and $b=T\bmod H$ in $\mathbb F_p[T]/(H)$. For any integer sequence $v$ put

$$
D_k(v)=\sum_{i=0}^{242} H_i v_{i+k}.
$$

Matching $v_n=\ell(b^n)$ for $0\le n\le241$ always specifies a unique linear functional on this quotient. Matching through index $242+k$ is equivalent to $D_0=\cdots=D_k=0\bmod p$, by the monic recurrence. This implication does not require distinct roots. It includes weighted sums of the kernels $V/(1-\beta X)$ over roots $\beta$ of $H$ after removing $V$ and reading coefficients in $X$. At $p\ne41$ the two centers $744,1728$ must be kept distinct. Here we fix the shift $1728$.

We test the following two sequences separately.

* Original coefficients $v_n=u_n(r)$, interpreted as coefficients in the new formal argument of $U_r$.
* The actual trajectory with $y=x/288$ and $X=X(y)=1/(J-1728)$. Transport the differential by $U_r(288y)\,dy/y=\widetilde U_r(X)\,dX/X$ and set $v_n=[X^n]\widetilde U_r$. Formal invariance of residues over the rationals gives

$$
v_n=[y^n]U_r(288y)R(y)^n,\qquad
R(y)=\frac yX=\frac{6xA^2}{1-A^2},\qquad x=288y .
$$

Here $A=1+3(1-WW')^2W^2/x-6(1-WW')^2+4(1-WW')^3$ as in the [inverse coordinates](pullback.md). As $1-A^2=6x+O(x^2)$, the scaled denominator after removing $6x$ has constant 1 and integral coefficients. Thus $R=1-720y+\cdots$ is integral. The change is triangular with diagonal $288^n$.

The [integer calculation](obstruction.py) gives the following positive gcds. For both choices and all three rows the first failure at 41 is already at index 242.

| $r$ | Sequence | $\gcd(D_0,D_1)$ | $\gcd(D_0,D_1,D_2)$ |
|---:|---|---:|---:|
|1|original|2|1|
|2|original|40|1|
|3|original|22|1|
|1, 2, 3|trajectory, separately|288|288|

Consequently **no prime $p\ge5$** permits the original first row or any of the three transported rows to agree with this orbit through index 243. In original coordinates no prime permits any of the three rows to agree through index 244. In particular this fixed moment formula cannot reach $n=p,2p$ by matching all the intervening coefficients for the inert primes under discussion.

## 3. Certificate and limits

The [interval calculation](hilbert41.py) certifies the exact integer polynomial before reduction. The [proof of the error bounds](orbit41.md) describes its rounding argument. The recurrence in the first section is used over the integers. To compute the transported coefficients the program visits a range $[a,b)$ with $U_r(288y)R^a$ truncated below $b$. It splits at $c$, truncates on the left, and multiplies by $R^{c-a}$ on the right. Each leaf reads one coefficient. Finally it computes ordinary integer gcds of consecutive residuals. Compare [the saved results](obstruction.txt).

The argument does not exclude a trace formula for **selected** coefficients, varying discriminants, other modular forms or an additional inhomogeneous term. It provides no upper bound for the order of the determinant of the curvature at the target primes.
