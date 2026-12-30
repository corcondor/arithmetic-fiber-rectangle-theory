# A rank-three curvature test and an effective finite-or-infinite alternative

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

This note concerns the **ordinary** discrepancy at a nonstructural residue. Throughout, $p\ge5$ is prime, $1\le r\le p-2$, and computations are in characteristic $p$. Put $D=x\partial_x$ and
$$
 \begin{aligned}
 W&=x+W^2W'-2xW(WW')', & W(0)&=0, & K&=W^3/x^2,\\
 f(r)&=2r^2(r+1), &
 \phi_r(z)&=(f(r-z)-f(r))/z,\\
 U&=K\{1+\phi_r(D+f(r)U)U\}, &
 \delta_j&=[x^{jp}]U-[x^j]U.
 \end{aligned}
$$
The operator $D+f(r)U$ uses multiplication by $f(r)U$. The equations are triangular. These are the [anchor discrepancies](../twelfth/anchors.md) with layer parameter zero. In a positive valuation layer the compared indices would be different.

**Theorem.** Write $k=\min\{j\ge1:\delta_j\ne0\}$, taking $k=\infty$ for the empty set. Then
$$
 \boxed{\quad k\le B_p=\left\lfloor\frac{5(p+2)(p+3)-6}{12}\right\rfloor
       \quad\text{or}\quad k=\infty .\quad}
 \tag{1}
$$
The infinite case is equivalent to the existence of a nonzero horizontal section of the rank-three system in Section 2 over $\mathbb F_p((s))$. For finite $k$, its curvature determinant starts at
$$
 \boxed{\det\Psi_r=4 f(r)\delta_k\,s^{(2k+1)p}+O\big(s^{(2k+3)p}\big).}
 \tag{2}
$$
In particular the first four discrepancies vanish together exactly when $\det\Psi_r$ has order at least $11p$, including the case of identically zero determinant. The bound (1) is a decision test for each fixed prime. It does not prove a uniform bound of four, or rule out all the simultaneous failures relevant to [the large-prime condition](../twelfth/anchors.md).

**Counterexamples to unrestricted nonvanishing.** At $(p,r)=(5,3)$ and $(7,1)$, direct calculation through $B_p=22,37$, respectively, gives only zeros. Hence **every** discrepancy vanishes at both pairs. The initial integers $L_3=1728$ and $L_1=1$ are units at their respective primes. These examples do not meet the condition $p>10000$ in the anchor argument.

## 1. From the scalar exponent to a spectral determinant

Use $X=x^p$. The ring $\mathbb F_p[[x]]$ is free of rank $p$ over $\mathbb F_p[[X]]$ on the basis $1,x,\ldots,x^{p-1}$. Write $P$ for the [triangular operator](../eighth/method.md)
$$
 P=D+2\partial_x(W^3\partial_xD)=D+2(D+1)KD^2.
$$
We claim an identity with a unit $E_r\in1+X\mathbb F_p[[X]]$:
$$
 \det(r-P)= E_r(X)\, f(r)\sum_{j\ge1}\delta_j X^j.
 \tag{3}
$$

First put $\mathcal R=D-f(r-D)K$. After inverting $X$, conjugation by $x^r$ gives $x^{-r}\mathcal R x^r=D+r-f(-D)K$. Take the adjoint with respect to the nondegenerate pairing selecting the component of the product on $1$ in the above basis. Then $D^*=-D$ and multiplication is self-adjoint. Hence $\det\mathcal R=\det(r-D-Kf(D))$. The latter equals $\det(r-P)$ by moving $D+1$ past the determinant, since $D+1$ commutes with $D$. Explicitly, first use an indeterminate $Z$ instead of $r$ in $Z-D-Kf(D)$, factor out $Z-D$, apply $\det(1-AB)=\det(1-BA)$ and then specialize. This avoids inverting $D+1$.

Set $G=1+\phi_r(D+f(r)U)U$ and $M=f(r)U$. Then
$$
 \mathcal R\circ G = Q\circ(D-M)
$$
where $Q$ is the identity plus terms raising the $x$-order strictly. Indeed in differential operators written with powers of $D$ acting on the right, divide by $D-M$ on the right. The remainder of $D^i\circ H$ is $(D+M)^i H$ for a multiplication operator $H$, by induction using the product rule. The remainder in question is therefore
$$
 (D+M)G-f(r-D-M)U
 =(D+M)\{G-\phi_r(D+M)U\}-M=0.
$$
In the division all derivative coefficients apart from the basic $D$ term are multiples of $x$ since $G=1+O(x)$ and $U,M=O(x)$. This proves the statement about $Q$. The determinants of $Q$ and multiplication by $G$ are both 1 modulo $X$, by triangularity.

Finally $T=D-M$ satisfies
$$
 T^p-T=M-D^{p-1}M-M^p
   = f(r)\sum_{j\ge1}\delta_j X^j .
$$
For the first equality, the iterated product rule gives $T^p(H)=D^p H+H T^p(1)$ and $D^p=D$. The expansion of $T^p(1)$ is a sum over set partitions, each block of size $i$ giving $-D^{i-1}M$. This follows by adjoining one element, either as a singleton or in a differentiated block. Cycling the $p$ labels cancels all partitions except the single block and all singletons. Indeed a translation-invariant partition has its block at zero an additive subgroup. For the second equality use $D^{p-1}$ to discard the terms of degree divisible by $p$. Conjugation by $x$ shifts $T$ by 1, so its monic characteristic polynomial of degree $p$ is $Z^p-Z$ plus a constant. The displayed identity and Cayley–Hamilton give $\det T=T^p-T$ as a scalar since $p$ is odd. This proves (3).

## 2. Hamiltonian coordinates and a rank-three connection

Use the [Newton trajectory](../ninth/curvature.md), writing $\rho$ for its position to distinguish it from $r$. With $s=1/u$, $t=s^2$, $\partial=d/du=-s^2d/ds$, put
$$
 \rho=sa(t),\quad v=sb=\partial\rho,\quad
 \partial v=2\rho(1-u\rho),\qquad x=\rho^2,\quad W(x)=-v.
$$
Here $a=\sum c_n t^n$, $c_0=1$, $b=-s(a+2t a')$, and
$$
 c_n=-n(2n-1)c_{n-1}-\sum_{i=1}^{n-1}c_i c_{n-i}.
 \tag{4}
$$
For verification, comparison of powers in $\partial^2\rho=2\rho(1-u\rho)$ gives (4), and $WW'=1-u\rho$ gives the equation for $W$. We have $\partial_x=(2\rho v)^{-1}\partial$. The basis $1,x,\ldots,x^{p-1}$ remains a basis over $\mathbb F_p((s^p))$ in $\mathbb F_p((s))$, because the leading exponents $2i$ are distinct modulo $p$. Thus (3) is unchanged after this scalar extension.

The key cancellation is
$$
 \boxed{ -4\rho(P-r)=\partial^3+\frac v\rho\partial^2+
                \left(2-\frac{v^2}{\rho^2}\right)\partial+4r\rho .}
 \tag{5}
$$
Indeed the two differential terms before expansion are
$-2\rho^2\partial/v+v^{-1}\partial\{(v^2/\rho)\partial\circ(\rho/v)\partial\}$.
The first derivative coefficient becomes
$2(\partial v)/\rho-v^2/\rho^2-(\partial^2v+2\rho^2)/v$.
Use $\partial^2v=(2-4u\rho)v-2\rho^2$.

For an unknown $F$, put $Y=a\partial F$, $Z=(\partial-s)Y/a$. Equation (5) is equivalent to horizontality for the column $(F,Y,Z)^t$ with
$$
 \nabla=\partial-A,\qquad
 A=\begin{pmatrix}
 0&1/a&0\\0&s&a\\-4rsa&-2&0
 \end{pmatrix},
 \qquad \Psi_r=\nabla^p.
$$
Here $\partial^p=0$ on Laurent series, so $\Psi_r$ is a matrix over $\mathbb F_p((s))$ by the product rule. This is the $p$-curvature in the $u$ coordinate. Its determinant satisfies
$$
 \det_{\mathbb F_p((s))}\Psi_r
  =\det_{\mathbb F_p((s^p))}\nabla
  =(4\rho)^p\det(r-P).
 \tag{6}
$$
To check the first equality take $p$th powers. Restricting scalars multiplies a determinant by the field norm in the sense that the new determinant is the norm of the old one. This follows by elementary row reduction. The norm of any $c$ here is $c^p$ since multiplication by $c$ has $p$th power $c^p$ times the identity on the $p$-dimensional space. For the second equality reorder the three blocks of columns as $Y,Z,F$, an even permutation of blocks. Eliminate the first two using the pivots $-1/a,-a$. Their determinants cancel, and the remaining block is (5). Equations (3) and (6) give (2). A zero determinant is equivalent to a nonzero kernel of $\nabla$ over the field of constants, precisely the asserted horizontal section.

There is only one small eigenvalue. The trace of $\Psi_r$ vanishes because the induced connection on the determinant line is $\partial-s=s^{-1}\partial\circ s$, whose $p$th power is zero. Indeed the $p$-fold product rule on a wedge of three vectors leaves only the action of $\nabla^p$ on one factor at a time, giving the trace. At $s=0$ the matrix is $(-A(0))^p$ and its characteristic polynomial is $Z(Z^2+2)$, since Frobenius permutes the nonzero roots. Thus the characteristic polynomial has a unique root in $s\mathbb F_p[[s]]$ by triangular coefficient lifting. The other two roots are units over an extension. The small root has the same order as the determinant, with leading coefficient divided by 2.

## 3. A finite bound independent of the unknown algebraic branch equation

Work with three polynomial variables $s,a,b$ of weights $1,2,3$. Write
$$
 \mathfrak d=-s^2\partial_s+(b+sa)\partial_a+
                  (2a-2a^2+sb)\partial_b.
$$
On the trajectory this is $\partial$. In particular $K_1=\mathfrak d^p a$ and $K_2=\mathfrak d^p b$ vanish there. They have weighted degrees at most $p+2,p+3$ as each differentiation increases weight by at most one. At $(s,a,b)=(0,1,0)$ their Jacobian in $a,b$ is
$$
 \begin{pmatrix}0&1\\-2&0\end{pmatrix}^{p}.
$$
In fact $s=0$ is invariant, and linearization at a zero of the resulting vector field iterates by matrix multiplication. The matrix is invertible. Thus these two equations select the unique formal branch with the given initial values.

We need one more polynomial. On $\mathbb F_p[\zeta]/(\zeta^p)$, with coefficients extended to polynomials in $s,a,b$, form the matrices of multiplication by
$$
 \widehat H=\sum_{j=0}^{p-1}\frac{\mathfrak d^j H}{j!}\zeta^j.
$$
Let $e=d/d\zeta$. Define $K_3$ as the determinant of the following $3p$ by $3p$ matrix:
$$
 \begin{pmatrix}
 \widehat a\,e&-1&0\\
 0&e-\widehat s&-\widehat a\\
 4r\widehat{sa}&2&e
 \end{pmatrix}.
 \tag{7}
$$
On the trajectory, this is precisely the matrix of $\nabla$ with first row multiplied by $a$, after extending the constant field $\mathbb F_p((s^p))$ to $\mathbb F_p((s))$. Indeed the Taylor map on the first factor of this scalar extension is multiplicative modulo $\zeta^p$, sends $u$ to $u+\zeta$, and intertwines $\partial$ with $e$ since $\partial^p=0$. It gives an isomorphism because $1,u,\ldots,u^{p-1}$ are a basis and their images are triangular with diagonal 1. Therefore on the branch
$$
 K_3=a^p\det\Psi_r.
$$

The weighted degree of $K_3$ is at most $5p$. For the rows and columns in (7) use respective offsets $(3,4,3)$ and $(0,3,2)$. In the block with offsets $R,C$, the entry mapping $\zeta^j$ to $\zeta^i$ has weight at most $R-C+i-j$. This follows from the weight of each coefficient in $\widehat H$ and the shift $-1$ of $e$. Summing over a determinant term cancels all $i-j$ and leaves $(3+4+3-0-3-2)p$.

**Local degree estimate.** Suppose $K_3$ has finite order $m$ on the branch. Then
$$
 6m\le (p+2)(p+3)5p .
 \tag{8}
$$
Here are details of an elementary deformation argument, to avoid assumptions about other components of the zero set. Work over an algebraic closure $k_0$ of $\mathbb F_p$ and substitute $a=A_0^2$, $b=B_0^3-1$. The new polynomials $F_i$ in $x_1=s,x_2=A_0,x_3=B_0$ have ordinary degrees at most $d_1=p+2,d_2=p+3,d_3=5p$. The initial point has six distinct preimages, all with invertible Jacobian in the last two variables for the first two equations. In each completed local ring, solving $F_1=F_2=0$ thus leaves one parameter $s$ and $F_3$ has order $m$ there.

Deform to $F_i+\epsilon x_i^{d_i}$ at all six points. The first two equations can again be solved formally, now in $s,\epsilon$, by lifting each homogeneous degree with the constant Jacobian. The remaining series $H(s,\epsilon)$ reduces at $\epsilon=0$ to $s^m$ times a unit. The local quotient is free of rank $m$ over $k_0[[\epsilon]]$. For an explicit proof, divide any series at $\epsilon=0$ by $H(s,0)$ with remainder of degree below $m$ in $s$, subtract the lifted quotient times $H$ and the remainder, and repeat on the error divided by $\epsilon$. This gives existence and uniqueness of the division by iteration.

The polynomial ring over $k_0[[\epsilon]]$ maps onto the direct sum of these six free quotients. Modulo $\epsilon$ surjectivity follows by independent Taylor interpolation at the six points, since powers of their distinct maximal ideals are pairwise comaximal and powers at least $m$ vanish in the corresponding local quotients. Choose polynomial preimages of a basis modulo $\epsilon$. Their coordinate determinant is a unit, giving surjectivity before reduction. Thus the quotient by the three deformed equations over $k_0((\epsilon))$ has dimension at least $6m$.

For the upper bound put $z=1/\epsilon$. Modulo the polynomials $x_i^{d_i}+z F_i$, each degree filtration piece is spanned over $k_0((\epsilon))$ by the monomials $\prod x_i^{e_i}$ of that piece with all $e_i<d_i$. Indeed for each other monomial $x^e$ choose $i$ with $e_i\ge d_i$ and replace that basis vector by $x^e+z x^e F_i/x_i^{d_i}$, which is in the ideal and stays in the same degree filtration. The determinant of this basis change is a polynomial in $z$ with constant term 1, hence nonzero. This gives dimension at most $d_1d_2d_3$, proving (8). Substituting $m=(2k+1)p$ proves (1).

## 4. A short recurrence independent of $U$

One need only compute the single series $a$ of (4). Let $E=t\partial_t$ and write $F=t^r y$. Set
$$
 aJ=2(E+r)\{ta(E+r)y\}.
$$
Then (5) gives
$$
 t^{-r}a(P-r)t^r y = a E y+(E+r)J.
 \tag{9}
$$
Indeed $\partial=-2s E$ and $Z=(4/a) E(ta E F)$ in Section 2. In particular (9) is triangular with diagonal $0,1,2,\ldots$. Start with $y_0=1$, $J_0=0$. For $n\ge1$ compute
$$
 \begin{aligned}
 J_n&=2(n+r)\sum_{i<n} c_{n-1-i}(i+r)y_i-\sum_{i<n}c_{n-i}J_i,\\
 v_n&=(n+r)J_n+\sum_{i<n}c_{n-i}i y_i,\\
 y_n&=\begin{cases}-v_n/n & p\nmid n,\\0 & p\mid n.\end{cases}
 \end{aligned}
$$
Then the first nonzero $v_{jp}$ is exactly at $j=k$ and equals $f(r)\delta_k$. If there is no such $j$, every discrepancy vanishes.

To prove this, take the determinant of (9) over the constants $\mathbb F_p((t^p))$, in the basis $1,t,\ldots,t^{p-1}$. Column operations replace the first basis element by the series $y$ just computed since its component at 1 is exactly 1. The transformed first column is supported only on the constant basis element, with entry $\sum_{j\ge1}v_{jp}t^{jp}$. Its minor reduces modulo $t^p$ in the coefficient ring to a triangular matrix with determinant $(p-1)!=-1$. But the same determinant is $-a^p\det(r-P)$ by conjugation. Apply (3) and $x^p=t^p a^{2p}$ to obtain the result. This argument identifies the **first** nonzero coefficient only. Later coefficients can differ.

## 5. Reproduction and limits

Run `python3 -B curvature.py` with Python 3.10+ and assertions. The [script](curvature.py) computes the original $U$ and the recurrence (9) separately for all 252 nonstructural pairs at primes from 5 through 43. It also computes 69 rank-three matrices directly by iterating $T\mapsto\partial T-AT$ starting at the identity, checking the trace and the leading term of the determinant. Series products use integer packing with a carry bound checked by the block width. The [output](curvature.txt) records the exceptions and the test at $p=509,r=56$ where $v_{3p}=252$ gives $\delta_3=379$ by (9).

For $p=13,r=5$ the first nonzero discrepancy has $k=3$, $\delta_3=5$, and (2) gives $7s^{91}$ as the first term of the determinant. For $p=5,7$ the two infinite cases certify a complete failure of this particular discrepancy obstruction. They do not give an integer zero of $L_m$. The decision bound grows quadratically in $p$ and does not imply nonvanishing of the original bracket in every degree.
