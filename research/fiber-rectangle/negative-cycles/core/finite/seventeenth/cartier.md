# A projection formula for the singular rows and a fifth prime in every layer

Original idea by Yuta Shibahara (corcondor). Research developed jointly by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

Let $L_m=L_m(1)$ be the integer for the original single repeated bracket. Put $Z(X)=\#\{1\le m\le X:L_m=0\}$. We improve the [four-prime exponent](../fourteenth/nineteen.md) from $3/7$ to
$$
 \boxed{\displaystyle Z(X)=O\!\left(X^{3/8}(\log(2X))^{5/8}\right).}
$$
For distinct integer zeros escaping to infinity we also obtain
$$
 \min_{p\in\{11,13,17,19,23\}}\nu_p(m(m+1))\longrightarrow\infty.
$$
The new input is a certificate for **all** layers at 23. Its construction uses a general bound for proving algebraic equations directly on the zero section of a series, derived below. The interpolation and counting argument is recalled in Section 4. These results do not preclude isolated integer zeros.

## 1. An effective criterion for a section, for every prime $p\ge5$

Work in characteristic $p$. For $\tau=0,-1$ put
$$
 D=x\partial_x,\quad W=x+W^2W'-2xW(WW')',\quad K=W^3/x^2,\qquad
 H=K-2K(D+\tau)(D+2\tau+1)H .
$$
$W,H$ have zero constant terms and are uniquely determined by triangular recursion. Write $Y(X)=\sum_{j\ge0}[x^{pj}]H\,X^j$. Given a polynomial $P(X,Y)$ with degrees at most $(h,d)$, let
$$
 B_p(h,d)=\left\lfloor\frac{(p+2)(p+3)(6h+16d)}{12}\right\rfloor .
$$

**Section criterion.** If $[X^j]P(X,Y(X))=0$ for $0\le j\le B_p(h,d)$, then $P(X,Y(X))=0$ identically. This requires neither irreducibility nor a smooth initial value for the proposed $P$.

**Proof.** We use the [Hamiltonian trajectory and local degree argument](../thirteenth/curvature.md). With $s=1/u$, $\partial=d/du=-s^2d/ds$, write $\rho=sa$, $v=sb$, $x=\rho^2$ and $W=-v$. Here $a(0)=1,b(0)=0$, $\partial\rho=v$ and $\partial v=2\rho(1-u\rho)$. On the trajectory the derivation is
$$
 \mathfrak d=-s^2\partial_s+(b+sa)\partial_a+(2a-2a^2+sb)\partial_b.
$$
Giving $s,a,b$ weights $1,2,3$, respectively, this raises weight by at most one. The two polynomials $\mathfrak d^p a,\mathfrak d^p b$ vanish on the branch since $\partial^p=0$. Their degrees are at most $p+2,p+3$, and their Jacobian in $a,b$ at $(0,1,0)$ is the invertible $p$th power of the matrix with rows $(0,1),(-2,0)$. Consequently any polynomial of weighted degree $e$ having finite order $M$ on this branch satisfies
$$
 6M\le (p+2)(p+3)e
$$
by the local degree proof just cited, with its third polynomial replaced by the polynomial in question (and its degree by $e$). Indeed $a=A^2,b=B^3-1$ gives six branches over the algebraic closure, and that proof only requires the invertible Jacobian of the first two equations and finite order of the third on each branch.

Here is the new polynomial of controlled weight. For any $F$ on the trajectory use
$\widehat F=\sum_{i=0}^{p-1}(\partial^i F)\zeta^i/i!$ modulo $\zeta^p$. On polynomial expressions take $\mathfrak d$ before restricting to the branch. Taylor substitution intertwines $\partial$ with differentiation in $\zeta$ on the branch, and is multiplicative. There $D=\rho\partial/(2v)$. Clearing the denominators in the equation for $H$ gives
$$
 \mathcal B H=-v^3,\qquad
 \mathcal B=\rho^4-2v^3(D+\tau)(D+2\tau+1).
$$
The coefficients of $\partial^j$ in $\mathcal B$ are polynomial of weights at most $12-j$ for $j=0,1,2$ since
$$
 v^3D^2=\tfrac14\rho^2v\partial^2+
             \tfrac14(\rho v^2-\rho^2\partial v)\partial.
$$
Taylor-expand these coefficients, use $d/d\zeta$ for $\partial$, and write the resulting matrix on $1,\zeta,\ldots,\zeta^{p-1}$. Its $(i,j)$ entry has weight at most $12+i-j$, so its determinant $\Delta$ has weight at most $12p$.

The determinant is nonzero on the branch. On $\mathbb F_p((s))$ over its constant field $\mathbb F_p((s^p))$ the original operator is invertible: $D$ preserves the order filtration, $K$ has positive order, and the scalar $\rho^4$ is nonzero. After scalar extension the Taylor map identifies this vector space with the truncated $\zeta$-algebra, since the basis $1,u,\ldots,u^{p-1}$ goes to powers of $u+\zeta$. This proves invertibility of the displayed matrix as well. Cramer's rule gives $\Delta[\zeta^i]\widehat H=C_i$ on the branch, with $C_i$ polynomial of weight at most $12p+i$.

To recover the section without calculating a common denominator for every residue, use the identity
$$
 \boxed{Y(x^p)=\left(\frac{\rho}{2v}\right)^p
 [\zeta^{p-1}]\left(\frac{2\widehat v}{\widehat\rho}\widehat H\right).} \tag{1}
$$
Indeed $2\widehat v/\widehat\rho=(\widehat x)'/\widehat x$ with derivative in $\zeta$. For $H=x^j$, $1\le j<p$, the top coefficient in parentheses vanishes because it is a derivative of $\widehat x^j/j$. For $H=1$ that coefficient equals $(\partial x/x)^p$ by factoring $\widehat x/\widehat x(0)$ into linear factors over an algebraic closure and taking the logarithmic derivative. For a factor $1+c\zeta$ its contribution is $c^p$. Series in $x^p$ are constants for $\partial$, proving (1).

Since $\widehat\rho^p=\rho^p$ in the truncated ring, the numerator of (1) after multiplication by $\Delta(2v)^p$ is
$$
 [\zeta^{p-1}]\left(2\widehat v\,\widehat\rho^{p-1}\sum C_i\zeta^i\right).
$$
This has weight at most $4+3(p-1)+12p+p-1=16p$, and the denominator also has weight at most $16p$. Clearing its $d$th power from $P(x^p,Y(x^p))$ gives a polynomial of weight at most $p(6h+16d)$. If the order of $P(X,Y(X))$ in $X$ were finite and equal to $J$, then the order of that polynomial on the branch would be at least $2pJ$ because $x$ has order two in $s$. The local degree bound forces $J\le B_p(h,d)$. This proves the criterion.

## 2. Certificates in characteristic 23

The two [first](section23t0.txt) and [second](section23t1.txt) certificates contain $P$ with $P(0,0)=0$ and $P_Y(0,0)\ne0$. They also include a monic recurrence polynomial $b(T)$ used below. The [verifier](cartier.cpp) checks the hypothesis of the section criterion through the following indices, by computing $H$ in the original $x$-coordinate.

| $\tau$ | $(h,d)$ | $B_{23}(h,d)$ | Last needed degree of $H$ |
|---:|---:|---:|---:|
| 0 | $(78,93)$ | 105950 | 2436850 |
| $-1$ | $(79,93)$ | 106275 | 2444325 |

To get a finite-state recurrence, set
$$
 B(u,z)=P(uz,z)/z,\quad A_1=zP_Y(uz,z),\quad
 A_{n+1}=\mathcal C(A_n B^{p-1}),
$$
where $\mathcal C$ keeps coefficients with both indices divisible by $p$ and divides the indices by $p$. As in [the earlier certificate](../fourteenth/nineteen.md), the diagonal of $A_1/B$ is $Y$. This follows upon factoring $P(X,z)=(z-Y(X))V(X,z)$ with $V$ a unit and expanding the logarithmic derivative after $X=uz$. Since $B^p=B(u^p,z^p)$, the first $k$ positive diagonal coefficients of $A_n/B$ give
$$
 v_n=([x^{jp^n}]H)_{1\le j\le k},\quad n\ge1 .
$$
The basis $u^i z^{i+l}$ with $0\le i\le h$, $-1\le l\le d$ and $i+l\ge0$ contains $A_1$ and is closed under the numerator update. Store these coefficients at $(i,l+1)$: using ordinary convolution with the array of $P^{p-1}$ then selecting both indices divisible by $p$ is exactly this update.

The full polynomial relation $\sum_{i=0}^D b_i A_{1+i}=0$ is checked, with $D=\deg b$. By linearity it is valid under every shift. Put $z_n=v_{n+1}-v_n$. For a chosen stride $R$ the same relation annihilates $d_n=z_{n+R}-z_n$, so all $d_n$ for $n\ge3$ lie in $B_*=\operatorname{span}\{d_3,\ldots,d_{2+D}\}$. Hence $z_{n+jR}\in z_n+B_*$ for all $3\le n\le R+2$ and $j\ge0$.

| $\tau$ | $D$ | $k$ | $R$ | rank of $B_*$ | $(z_{1,1},z_{2,1})$ | Number of projected affine spaces containing 0 at widths $k-2,k-1,k$ |
|---:|---:|---:|---:|---:|---|---|
|0|38|15|2640|12|$(22,18)$|126, 3, 0|
|$-1$|45|17|528|14|$(10,14)$|27, 2, 0|

These are exact ranks and counts by elimination in $\mathbb F_{23}$, recorded in [the output](cartier.txt). In particular the first $k$ entries of $z_n$ never vanish together, for **all** $n\ge1$. No periodicity with period $R$ is being assumed.

## 3. From the states to an all-layer result

Use the [integral exponent representation](../eleventh/layers.md) with $f(m)=2m^2(m+1)$ and $U=K(1+\phi_m(D+f(m)U)U)$, where $\phi_m(v)=(f(m-v)-f(m))/v$. Let $s=\nu_p(f(m))$, $P_*=p^{s+1}$ and
$$
 \delta_j=[x^{jP_*}]U-[x^{jP_*/p}]U\pmod p .
$$
When $s>0$ and $m\equiv\tau\bmod p$, reversing a composition at a length divisible by $p$ identifies these discrepancies with the components of $z_s$, by [the composition argument](../twelfth/joint.md). Explicitly, an intermediate distance $i$ becomes $-i\bmod p$ under reversal, and $\phi_\tau(-i)=-2(i+\tau)(i+2\tau+1)$ for $\tau=0,-1$. At $s=0$ the [ordinary test](../thirteenth/curvature.txt) gives no exceptional residue at 23. Thus the first nonzero discrepancy has index at most 17, strictly smaller than 23, for all layers.

Apply [the interpolation theorem](../fourteenth/nineteen.md) at $p=23$. Every fixed layer is a union of progressions
$$
 m=r+a(b+pT),\quad 1\le r<a,\quad 0\le b<p,\qquad
 a=k'P_*\ \text{or}\ pP_* ,
$$
where $k'$ is the actual first nonzero index. The theorem produces an analytic function of $T$ with the same zeros at nonnegative integer $T$, and coefficient valuation $\nu_p([T^j]F)\ge j/2-3$. For each progression take $0\le T_*<19$ such that $m_*\equiv1\bmod19$, possible because $k'\le17$. The first discrepancy at $(19,1)$ is [5](../twelfth/residues.txt) and $L_1=1$, hence $19\nmid L_{m_*}$ by the prime-step formula. Since $m_*=O(a)$, the [integer growth estimate](../eleventh/layers.md) gives $\nu_p(F(T_*))=O(a\log(2a))$. Factoring out each distinct root in $\mathbb Z_p$ improves the weighted valuation by at least $1/2$ as in the cited theorem. Thus at most $O(a\log(2a))$ zeros occur in the progression.

## 4. Counting

The ordinary classes contribute finitely many zeros. On $p^h\Vert m$ one has $s=2h$, $a=O(p^{2h})$ and $O(p^h)$ progressions. On $p^h\Vert m+1$ one has $s=h$, $a=O(p^h)$ and $O(1)$ progressions. For each fixed prime $p\in\{11,13,17,19,23\}$, the number of integer zeros over the full positive axis with $\nu_p(m(m+1))\le H$ is therefore $O((H+1)p^{3H})$. The first four primes come from [the preceding proof](../fourteenth/nineteen.md). This establishes the necessary growth of all five valuations along any sequence of distinct zeros.

Take $U\ge2$, $H_p=\lfloor(\log_p U)/3\rfloor$. Outside those shallow layers, CRT places the remaining indices in at most $2^5$ progressions of common modulus $\prod p^{H_p+1}\ge U^{5/3}$. Thus
$$
 Z(X)=O(U\log(2U)+X/U^{5/3}+1).
$$
Choosing $U=(X/\log(2X))^{3/8}$ gives the claim. With $b$ of the five primes fixed on the $m+1$ side, one can take $H_p=\lfloor\log_p U\rfloor$ there and obtain exponent $3/(8+2b)$ for $X$ with complementary logarithmic exponent. The [logarithmic bounds at 11](../twelfth/minus.md) and [13](../thirteenth/minus13.md) are stronger on those respective sides.

Combining with [the nonzero digit sections at 11](../sixteenth/structural.md) improves that subfamily to
$$
 O\!\left(X^{3\eta/(6+4\eta)}(\log(2X))^{6/(6+4\eta)}\right),
 \qquad\eta=\log_{11}(10.82115296979635).
$$
Indeed the four other primes give common modulus $Q\ge U^{4/3}$, so the bound on this subfamily is $O(U\log(2U)+(X/U^{4/3})^{\eta/2}+\log(2X))$ by the argument there. This estimate does not bound the omitted digit sections.

## 5. Reproduction

Run from this directory with assertions enabled, C++17 and GMP.

~~~sh
c++ -O3 -march=native -std=c++17 cartier.cpp -lgmpxx -lgmp -o /tmp/cartier17
/tmp/cartier17 > /tmp/cartier17.out
diff -u cartier.txt /tmp/cartier17.out
~~~

Each section file contains $h+1,d+1,D$, then the coefficients of $b$ from low to high, then the rows of $P$ in increasing $X$ and $Y$ order. These are certificates. A way to discover them is to compute short sections, fit $P$ by Hermite–Padé elimination, then take the first linear dependence of the numerator orbit. None of the discovery computations is assumed in verification.

The code computes $W=xF$ from $F=1+xFG$ with $G_i=-(i+2)(2i+1)[x^i]F^2/2$ and then $K=xF^3$. In a recursive interval $[l,r)$ with midpoint $m$, after solving the left half, it adds contributions to the right half whose larger input index is in $[l,m)$. For a product, the other index is below $m$ when the first is on the left, and below $l$ when the second is on the left. This counts pairs once. Products with one input at the output index in $F^2$ are handled explicitly. For the linear equation of $H$ only the left input must be supplied recursively. All polynomial products use exact integer arithmetic. The verifier checks the 32-bit slot bounds for packed convolution, and accumulates Cartier numerators only when the maximum sum fits a signed 32-bit integer. The prior [diagonal routine](../twelfth/states.cpp) is reused. No floating-point estimates enter the proof.
