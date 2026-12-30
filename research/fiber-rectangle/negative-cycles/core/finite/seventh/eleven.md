# An exact 11-adic obstruction to a common nonzero limit

Use the unmodified repeated bracket and $S_n=L_n/(4^{n-1}(n-1)!)$. The following statements are about this arithmetic normalization.

**Theorem.** For every integer $a\ge2$,

$$
 (S_{11^a},S_{2\cdot11^a})\equiv
 \begin{cases}(10,1)&a\text{ even},\\(5,1)&a\text{ odd}\end{cases}
 \pmod{11}.
$$

In particular, for $k=1,2$ and $n=k11^a$, one has $v_{11}(L_n)=v_{11}((n-1)!)$. More generally, if $11\nmid k$ and $b=\lfloor\log_{11} k\rfloor$, then

$$
 S_{k11^{a+2}}\equiv S_{k11^a}\pmod{11}
 \quad\text{for every }a\ge\max(2,b+1).
$$

**Consequence.** The 11-adic sequence $S_{11^a}$ does not converge. There cannot be nonzero factors $d_{k,a}$ for $k=1,2$ such that both $S_{k11^a}/d_{k,a}$ converge to nonzero 11-adic numbers and $d_{1,a}/d_{2,a}$ converges to a nonzero 11-adic number. Otherwise $S_{11^a}/S_{2\cdot11^a}$ would converge, contradicting the theorem. This excludes any common scalar depending only on $a$, even when multiplied by convergent nonzero corrections depending on $k$. In particular the direct analogue $d_{k,a}=(-1)^k\binom{12q}q$ with $q=k11^{a-1}$ fails. For $k=1,2$ these binomials are units by the base-11 digits, and successive values have ratio

$$
 \frac{\binom{132q}{11q}}{\binom{12q}q}
 =\prod_{\substack{1\le j\le11q\\11\nmid j}} (1+121q/j)
 \equiv1\pmod{11^{a+1}}.
$$

This obstruction allows phase-dependent factors with nonconverging ratio and does not rule out separate subsequence limits.

## 1. Reduction to one fixed series

The path recursion in [the preceding note](../sixth/ternary.md) uses

$$
 W=x+W^2 W'-2xW(WW')',\qquad
 C+2(W^3C')'=(W\partial_x)^3 W .
$$

Both series are uniquely determined in $x\mathbb Z[[x]]$ by induction on the degree. For $n=k11^a$, $0<i<n$ and $a\ge b+1$, the inequality $v_{11}(n-i)\le a+b$ gives

$$
 \frac{i^2}{n-i}=-i-n+\frac{n^2}{n-i}\equiv -i\pmod{11}.
$$

Thus the moving edge denominators are integral at 11 after cancellation, and $S_n\equiv[x^n]C\pmod{11}$. From now on all calculations are over $\mathbb F_{11}$.

## 2. A finite certificate for the algebraic series

Set $X=x^{11}$. The series

$$
 Y(X)=\sum_{j\ge0}[x^{11j}]C(x)\ X^j
$$

is the unique zero with zero constant term of the polynomial $P(X,y)$ given in [eleven.cert](eleven.cert). Its bidegree is $(5,12)$. Here are the complete data for $P$ as a matrix with entry $[X^iy^j]P$ in row $i$ and column $j$, starting at zero.

$$
\begin{pmatrix}
0&3&10&4&0&0&0&0&0&0&0&0&0\\
0&1&6&7&1&6&2&6&0&3&9&6&3\\
0&3&6&4&8&6&5&9&1&0&5&5&8\\
8&9&0&3&6&6&5&9&1&6&8&9&10\\
8&9&5&9&9&8&8&5&4&2&9&8&4\\
4&2&0&0&0&0&0&0&0&0&0&2&1
\end{pmatrix}.
$$

To prove this identification, first define $\widehat Y$ by $P(X,\widehat Y)=0$, $\widehat Y(0)=0$. This is possible and unique since $P_y(0,0)=3$. Each row of the certificate gives one polynomial in $(X,y)$, with strings indexed by the exponent of $X$ and characters within a string indexed by the exponent of $y$. The digit A denotes ten. Put

$$
 Q=Q(x^{11},y),\quad R=\sum_{i=0}^{10}x^i R_i(x^{11},y),\quad
 H=\sum_{i=0}^{10}x^i H_i(x^{11},y).
$$

The following finite identities are verified by [eleven.py](eleven.py), using sparse bivariate polynomial products and exact division. Here $\partial$ means differentiation by $x$ at fixed $y$.

$$
\begin{aligned}
 Q^2(R-xQ)-R^2\partial R+2xR\partial(R\partial R)&\equiv0,\\
 Q^3 H+2\partial(R^3\partial H)-(R\partial)^3R&\equiv0
 \qquad\bmod P(x^{11},y).
\end{aligned}
$$

In addition $Q(0,0)=9$, $R(0,0)=0$ and $H_0(X,y)=yQ(X,y)$. Substitute $y=\widehat Y(x^{11})$. Its derivative and that of $Q$ vanish in characteristic 11. After division by $Q^3,Q^4$, respectively, the equations therefore give $W=R/Q$ and $C=H/Q$ by uniqueness of the triangular solutions. The terms of degree divisible by 11 in $H/Q$ are exactly $H_0/Q$, proving $\widehat Y=Y$. No irreducibility assumption on $P$ is needed. The candidate polynomials were found by interpolation. The divisibility identities prove them in all degrees.

## 3. A two-cycle of the Cartier operator

Let $\operatorname{Diag} f=\sum_{n\ge0}[u^ny^n]f(u,y)\,X^n$. Define

$$
 D(u,y)=P(uy,y)/y,\qquad A_0(u,y)=yP_y(uy,y).
$$

Then $D(0,0)=3$ and $\operatorname{Diag}(A_0/D)=Y$. To see this, factor $P(X,y)=(y-Y(X))V(X,y)$ with $V$ a unit at the origin. In $y^2 P_y(uy,y)/P(uy,y)$ the term $y^2 V_y(uy,y)/V(uy,y)$ has no diagonal monomials. The other term is

$$
 y\sum_{r\ge0}(Y(uy)/y)^r ,
$$

whose diagonal comes solely from $r=1$.

Write $T(\sum f_n X^n)=\sum f_{11n}X^n$ and $\mathcal T(\sum f_{ij}u^iy^j)=\sum f_{11i,11j}u^iy^j$. Define $A_{r+1}=\mathcal T(A_rD^{10})$. The identity $D^{11}=D(u^{11},y^{11})$ gives $T^rY=\operatorname{Diag}(A_r/D)$. Direct polynomial multiplication verifies

$$
 \#\operatorname{supp}(A_0,A_1,A_2,A_3)\ \text{individually}
 =46,48,47,48,\qquad A_3=A_1 .
$$

In particular $T^3Y=TY$. The first two positive coefficients of $TY$ are $(10,1)$ and those of $T^2Y$ are $(5,1)$. They require the inverse of $D$ only in bidegrees at most $(2,2)$. As $[X^k]T^{a-1}Y=[x^{k11^a}]C$, this proves both assertions.

## Reproduction

Run `python -B eleven.py` with Python 3.10 or later, assertions enabled, and [eleven.cert](eleven.cert) in the same directory. Compare the output with [eleven.txt](eleven.txt). The polynomial checks use the Python standard library only. No numerical extrapolation is involved.
