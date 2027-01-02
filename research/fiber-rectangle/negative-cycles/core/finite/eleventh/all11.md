# Two coefficients suffice on every positive 11-adic layer

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. Unrefereed.

The [local calculation](layers.md) needs an infinite family of tests for the original single bracket. The first coefficient alone fails periodically. This note proves that the first **two** coefficients always work together. All equalities of series below are in characteristic 11.

## 1. Statement

Set $p=11$, $D=x\,d/dx$, $K=W^3/x^2$ with

$$
W=x+W^2 W'-2xW(WW')',\qquad W(0)=0.
$$

For $t\in\{0,-1\}$ put

$$
R_t(i)=-2i(i+t+1),\qquad H_t=K+K R_t(D+t)H_t .
$$

This is triangular since $K=x+O(x^2)$. Write

$$
v_t(a)=\big([x^{11^a}]H_t,[x^{2\cdot11^a}]H_t\big)\quad(a\ge1).
$$

**Theorem.** For every $s\ge1$ one has $v_t(s+1)\ne v_t(s)$. From $a=2$ onward, 10 and 20 are periods for $t=0$ and $t=-1$ respectively. The complete list of cases where the first components at $s$ and $s+1$ agree is

| $t$ | $s$ | second component of $v_t(s+1)-v_t(s)$ |
|---:|---|---:|
|0|$5\bmod 10$|1|
|0|$0\bmod 10$|10|
|$-1$|$16\bmod 20$|8|

For example $v_0(5)=(5,9)$ and $v_0(6)=(5,10)$. The two signs require separate calculations. When $11\mid m$, the relevant $s=2\nu_{11}(m)$ is even. When $11\mid m+1$, one uses $s=\nu_{11}(m+1)$.

For the connection with the reversed recurrence let $f(i)=2i^2(i+1)$. At $m\equiv t$ the polynomial $(f(m-d)-f(m))/d$ reduces to $R_t(t-d)$, including at $d\equiv0$. Reversing a composition of length $n$ divisible by 11 takes each internal distance $d$ to $n-d\equiv-d$. Thus the reversed polynomial at every internal distance equals the forward factor $R_t(t+n-d)$ in the expansion of $H_t$. Jump weights from $K$ are unchanged.

## 2. An algebraic equation proved by a degree bound

Let $X=x^{11}$ and define

$$
Z_t(X)=\sum_{n\ge0}[x^{11n}]H_t(x)\,X^n.
$$

The following are polynomials $P_t(X,z)$. The digit in position $j$ of line $i$ is $[X^i z^j]P_t$, with both indices starting at zero and A representing ten.

For $t=0$ the rows are

~~~text
0600000000000
0553252188900
2011079718310
3866545107129
5280566A675AA
481A019A09667
6244908901258
3500000000051
~~~

For $t=-1$ they are

~~~text
0400000000003
7181A11751750
36A043262326A
02203403522A4
AA2A966945663
62966447194A8
6973036010A79
17423082597A9
0000000000001
~~~

**Claim.** $P_t(X,Z_t)=0$ identically. The equations were found by linear algebra on short truncations. The following independent bound certifies them in all degrees.

Use [the earlier certificate](../seventh/eleven.md) for $W$. Its notation here is $P_*(X,Y)=0$, $Y(0)=0$ and

$$
W=R(x,X,Y)/Q(X,Y),\qquad R=\sum_{i=0}^{10}x^i R_i(X,Y).
$$

The bidegrees in $(X,Y)$ of $P_*$ and of the polynomials $Q,R_i$ are respectively $(5,12)$ and at most $(4,11)$. Here $Q(0,0)\ne0$.

Use the basis $1,x,\ldots,x^{10}$ over the Laurent series field in $X$, where $x^{11}=X$. On component $i$, $D$ acts by $i$. Clearing denominators gives eleven linear equations for the components of $H_t$ through the identity

$$
(x^2 Q^3-R^3 R_t(D+t))H_t=R^3 .
$$

Here $R$ is the numerator of $W$, while $R_t$ is the quadratic polynomial in §1. After substituting $Y=Y(X)$ the matrix is invertible. Multiplication by $x^2Q^3$ is invertible in the Laurent series field, and $K R_t(D+t)$ raises $x$-order by at least one, so $1-K R_t(D+t)$ has an inverse by successive substitution.

Each entry and right-hand side is a polynomial in $(X,Y)$ of bidegree at most $(15,33)$ before substituting $Y(X)$. Indeed the cubic products cost $(12,33)$ and powers up to $x^{40}$ (three factors of degree ten and one basis element) give at most three extra powers of $X$. Cramer's rule writes $Z_t=N(X,Y)/M(X,Y)$ with both bidegrees bounded by $(165,363)$ and $M(X,Y(X))\ne0$.

Form $G(X,Y)=M^{12}P_t(X,N/M)$ of bidegree at most $(8+12\cdot165,12\cdot363)$. Suppose $G(X,Y(X))\ne0$. Take an irreducible factor $J$ of $P_*$ vanishing on this branch. Its degree in $Y$ is positive. By Gauss's lemma it remains irreducible over $\mathbb F_{11}(X)$, and it cannot divide $G$ since the substitution of $Y(X)$ in $G$ gives a nonzero series. Thus the resultant in $Y$ of $J$ and $G$ is nonzero, and its degree in $X$ is at most

$$
B=12(8+12\cdot165)+5\cdot12\cdot363=45636.
$$

By the adjugate of the Sylvester matrix the resultant lies in the polynomial ideal $(J,G)$. Substitution of $Y(X)$ shows its order at zero is at least that of $G(X,Y(X))$. All factors being evaluated here are power series. In particular, that order is at least the order of $P_t(X,Z_t)$, even if $M$ vanishes at the origin.

The exact computation in [all11.py](all11.py) finds $P_t(X,Z_t)\equiv0\bmod X^{B+1}$ by building $K$ through degree $11B=501996$ using [ordinary series multiplication](../sixth/lift.py), and then solving each triangular equation for $H_t$ by divide and conquer. This contradicts the degree bound on a nonzero resultant. Therefore $G(X,Y(X))=0$, proving the claim without assuming irreducibility of the displayed polynomials.

## 3. Exact recurrence of the coefficient vectors

Both polynomials $P=P_t$ have $P(0,0)=0$ and $P_z(0,0)\ne0$. Put

$$
B_0(u,z)=P(uz,z)/z,\qquad A_1(u,z)=zP_z(uz,z).
$$

Here $P_z$ denotes the partial derivative before substitution. For the operator $\mathcal T$ retaining monomials with both exponents divisible by 11 and dividing both by 11, iterate

$$
A_{a+1}=\mathcal T(A_a B_0^{10}).
$$

The diagonal of $A_1/B_0$ equals $Z_t$. Indeed, factor $P(X,z)=(z-Z_t(X))V(X,z)$ with $V$ a unit. The term $z^2 V_z(uz,z)/V(uz,z)$ has no diagonal, and the diagonal of $z\sum_{k\ge0}(Z_t(uz)/z)^k$ comes solely from $k=1$. As $B_0^{11}=B_0(u^{11},z^{11})$, the positive diagonal terms of $A_a/B_0$ of indices one and two give precisely $v_t(a)$.

The [exact output](all11.txt) verifies $A_{12}=A_2$ for $t=0$ and $A_{22}=A_2$ for $t=-1$ as polynomial identities. Comparing adjacent vectors through these two returns proves the theorem. A finite sample of diagonal entries alone would not establish either period.

Run `python3 -B all11.py` from this directory with Python 3.10 or later, using only the standard library. The script rechecks the input certificate for $W$, the bidegrees, both vanishing truncations, the two polynomial identities for the states and every claimed discrepancy.
