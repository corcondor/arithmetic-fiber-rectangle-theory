# The common dyadic unit and its first differing bit

Use the [path expansion](next.md) for the unmodified repeated word. Put $v=v_2$, $s(n)$ equal to the binary digit sum, and $\mathcal U_n=nL_n/8^{n-1}$.

**Theorem.** There is one $\Lambda\in\mathbb Z_2^\times$ such that for $n=k2^t$, $k$ positive and odd, $b=\lfloor\log_2 k\rfloor$, $t\ge7$ and $b\le t+1$,

$$
 v(\mathcal U_n-\Lambda)\ge\min(t+1,t+2-b).
$$

There is equality for $b\ge2$. In particular $\mathcal U_{k2^t}\to\Lambda$ for each fixed odd $k$ and even for varying $k$ with $t-b\to\infty$. One has

$$
 \Lambda\equiv16575331544787352109\pmod{2^{64}} .
$$

## 1. A fixed series

In ordinary series define $\partial=d/dx$ and solve successively

$$
 W=x+W^2\partial W-2xW\partial(W\partial W),\qquad
 C+2\partial(W^3\partial C)=(W\partial)^3W .
$$

Both series start with $x$ and have integer coefficients by triangular recursion. Set $x=z(1-z)$, $\delta=(1-2z)^{-1}d/dz$ and $A(z)=(1-2z)C(z(1-z))$. We claim that

$$
 v(A_j)\ge\lceil(j-1)/5\rceil,\qquad A_j=[z^j]A.
 \tag{1}
$$

First $W(x(z))\equiv z\bmod2$ by substitution. Lift in powers of two with $W_0=z$ and $W=\sum_{r\ge0}2^r W_r(z)$ in this coordinate. We can choose the digits for $r\ge1$ with $\deg W_r\le5r-1$. Indeed the residual $W-x-W^2\delta W+2xW\delta(W\delta W)$ has derivative modulo two at $z$ equal to $I+z^2 d/dz$, its own inverse because $(z^2 d/dz)^2=0$ in characteristic two.

Given all lower digits, the residual modulo $2^{r+1}$ has degree at most $5r-2$. To see this, expand each $\delta=\sum_{j\ge0}2^jz^j d/dz$. For the three factors of $W$ write $i$ for the sum of their digit indices, $l$ for the number of positive indices, and $j$ for the total from the geometric factors. In $W^2\delta W$ the degree is at most $2+5i-2l+j$ with $i+j\le r$. If $i=r$ then $l\ge2$ because all indices are below $r$. For $i<r$ the bound follows directly. In $2xW\delta(W\delta W)$ it is at most $3+5i-2l+j$ with $i+j\le r-1$. The linear terms also satisfy the bound. Dividing the residual by $2^r$ and applying the inverse modulo two increases degree by at most one. This constructs $W_r$.

The same degree count for $(W\delta)^3W$ gives at most $1+5r$ modulo $2^{r+1}$. The term $2\delta(W^3\delta C)$ only needs lower digits of $C$ and has degree at most $2+5(r-1)$ by induction for $r\ge1$. Thus $C$ and then $A$ have degree at most $1+5r$ at that precision, proving (1).

In fact $v(A_j)\ge1+\lfloor\log_2(j-1)\rfloor$ for $j\ge2$. For $j-1\ge21$ use (1), checking the left endpoints $21,32,64,\ldots$. For $2\le j\le21$ direct recursion gives

$$
 3,7,2,4,3,6,4,6,6,7,6,8,8,11,8,10,10,13,11,12 .
$$

Define $\Lambda=\sum_{j\ge1}A_j$ in the 2-adic completion. It is odd since $A_1=1$. This is evaluation **after** collecting like powers of $z$. Interchanging the substitution, infinite summation and evaluation at $z=1$ would require a separate convergence justification. Equation (1) makes the first $5m-4$ terms sufficient modulo $2^m$.

## 2. The static coefficient

Replace every denominator $n-i$ on the descending paths by $-i$. In ordinary powers this replaces $i^2/(n-i)$ by $-i$ in the triangular recursion of [the ordinary series derivation](ternary.md). The resulting normalized sum is $D_n=n!2^{1-n}[x^n]C$. Formal change of variable in the coefficient residue gives

$$
 [x^n]C=\sum_{j=1}^n A_j\binom{2n-j}{n-j}.
$$

For $m=t+s(n)\le2t+2$ we need only $j\le5m-4\le10t+6<2^t$. Indeed $v(n!2^{1-n})=1-s(n)$, so all later terms have valuation at least $t+1$ after scaling. On this range

$$
 n!2^{1-n}\binom{2n-j}{n-j}
 =(2n-1)!!\prod_{l=1}^{j-1}\frac{n-l}{2n-l}.
$$

The odd factorial is one modulo $2^{t+1}$ by multiplying all odd residue classes in each complete block, pairing inverses as in Section 6 of the path expansion. For $j\ge2$ the product is one modulo $2^{t-\lfloor\log_2(j-1)\rfloor}$. The strengthened estimate for $A_j$ supplies the missing digits. This proves

$$
 D_n\equiv\Lambda\pmod{2^{t+1}}.
$$

## 3. Restoring the moving denominators

Call a path high if it visits a second multiple of $2^t$ after its starting point. For a segment from one multiple of $2^q$ to the next visited multiple $i$ with $4\le q\le t$, put $D=v(n-i)$ for moving denominators or $D=v(i)$ for static ones. All internal vertices $u$ have $v(n-u)=v(u)$. For $m\ge q+3$ edges the segment cost is at least $m+q-D\ge2q+3-D$. For $m\le q+2$, (2) in [the path expansion](next.md) applies with $2m<2^q$. It gives cost at least $2v(i)-D+2$. The same calculation works in the static case. In that case one can also bound long segments simply by $m$ since each edge costs at least one.

With $q=t$ static high paths cost at least $t+2$. Moving high paths cost at least $h=t+2-b\ge1$ because $D\le t+b$. If $b=0$ there are no high paths. If $b\ge1$, to attain $h$ requires just one segment, no terminal edges and $i=n-d$ with $d=2^{t+b}$. This gives $v(i)=t$ and zero binary carries in $i+d=n$. The equality analysis in Section 3 of the path expansion uses only these facts, the power-of-two decrement and $t\ge4$. Precisely three paths attain the bound, with decrements

$$
 (2,d-2),\quad(d-2,2),\quad(d-1,1).
$$

The final factor on each path is odd. Thus the sum of moving high paths has valuation **exactly** $h$ for $b\ge1$.

For a nonempty path which is not high, put $q=\max_i v(i)<t$ over its targets. The moving and static weights have the same valuation and their ratio is one modulo $2^{t-q}$, by the factor $-i/(n-i)$ on each edge. We show that their common cost is at least $q+1$. For $q\ge4$ apply the segment bound through the first target attaining $q$, with $D=q$. Later edges cost at least one.

For $q\le3$ every edge costs at least one and an edge to an even target costs at least two. In fact either the decrement is even, making the $\tau$ factor even, or the source is odd and the lower binomial index $i-1$ is odd while the upper one is even. This suffices for $q=0,1$. For $4\mid i$ a single edge $n\to i$ has binomial valuation at least $t-1$, by taking out $(n+1)n/((i-1)(i-2))$. This settles $q=2$ and leaves for $q=3$ only two edges $n\to u\to i$ with $8\mid i$. A cost-one first edge forces $u$ odd and the bits of $u-1$ to be a subset of those of $n+1$, so $u\equiv1\bmod 2^t$. Then $\binom{u+1}{i-1}$ has valuation at least two, since the low three bits of the upper and lower indices are $010$ and $111$, forcing borrows. This proves the required bound.

The sum of differences over paths which are not high therefore vanishes modulo $2^{t+1}$, including the identical empty path. Combining the static coefficient with the high-path comparison proves the theorem, including equality for $b\ge2$ since then $h<t+1$.

## Reproduction

[unit.py](unit.py) calculates the first 316 ordinary coefficients exactly, then uses [band.py](band.py) in exponential coordinates for 15 independent moving-denominator checks. See [unit.txt](unit.txt). The finite checks of the moving sums illustrate the theorem. The bound on the tail and the path comparison prove it for all the stated indices.
