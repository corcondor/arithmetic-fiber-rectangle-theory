# From the cubic to the first discrepancy and the full curvature test

For Yuta Shibahara's conjecture. AI-assisted proof draft, unrefereed. This calculation starts with the [cubic law](cubic.md) for coefficients of the first variation. It treats all primes $p\ge5$ and all ordinary residues $1\le r\le p-2$. All coefficient projections are rational before reduction. We never reduce a real zeta value modulo a prime.

## 1. A formula at every prime

Use $P_l=l\sum_{n\ge1} B_{n,l}(r)t^n/n$ from the cubic law, and put $f(r)=2r^2(r+1)$. For a series $H$ write $\langle H\rangle_p=\sum_{n=0}^{p-1}[t^n]H$. The first ordinary discrepancy of [Part XIII](../thirteenth/curvature.md) satisfies

$$
\boxed{f(r)\delta_1(p,r)=-2\left\langle P_3/3-P_{p+2}\right\rangle_p\pmod p.} \tag{1}
$$

All terms are $p$-integral in the required degrees. The $P_l$ are the projected first-variation coefficients divided by $R_r(t)$, a unit at zero. Only $P_2,P_3$ are needed to generate all these moments. Equivalently, from the cubic roots $\xi_i$ one takes the constant coefficient of the monic polynomial with roots $\xi_i^p-\xi_i$, working modulo $p,t^p$ as explained below.

For instance at $p=7$ the right side after dividing by $f(r)$ gives $0,5,4,3,6$ at $r=1,\ldots,5$. The zero at $r=1$ is genuine. All the ordinary discrepancies vanish there by Part XIII. Formula (1) tests only the first ordinary discrepancy, and does not apply by division when $r=0,-1$. [Code](cubic.py) and [output](cubic.txt).

## 2. A cyclic determinant

Work on $\mathbb F_p((x))$ with basis $1,x,\ldots,x^{p-1}$ over $\mathbb F_p((X))$, $X=x^p$. Take $D=x\partial_x$, $D_z=D+z$ for an indeterminate $z$, $Y=z^p-z$, $K=W^3/x^2$. Define

$$
M=K^{-1}(r-D_z) f(D_z)^{-1},\qquad
H=\det(I-t M)=
\frac{\det(K f(D_z)-t(r-D_z))}{2K(X)Y^3}.
$$

Indeed the determinant of multiplication by $K$ is $K(x)^p=K(X)$, and the products over all $j\in\mathbb F_p$ of both $z+j$ and $z+j+1$ equal $Y$. Conjugating by multiplication by $x$ shifts $z$ by one. Thus the numerator is a polynomial in $Y$ of degree at most three, since a polynomial invariant under $z\mapsto z+1$ is a polynomial in $Y$. This follows by division into the basis $1,z,\ldots,z^{p-1}$ and comparing highest degrees in the difference. At $t$-degree $n>0$ the numerator has $z$-degree at most $3p-2n$. In particular $H$ is 1 plus a linear combination of $Y^{-1},Y^{-2},Y^{-3}$. Its coefficient of $t^p$ is $1/(2K(X)Y^2)$, by the determinant of $D_z-r$.

For $1\le n< p$ set

$$
S_{n,l}(X)=[z^{-l}]\operatorname{tr}(M^n) \qquad(l\ge1),
$$

using the Laurent expansion at zero. Each entry of $M$ has at worst a double pole there. Its steps from a site $j$ have sizes $i-1$, $i\ge0$, with weights

$$
A_i\frac{r-j-z}{2(j+z)^2(j+z+1)},\qquad A_i=[x^i](x/W)^3.
$$

Each full turn in the index adds a factor $X$, using the signed turn number. A closed walk modulo $p$ has displacement $wp$, and $w\ge0$ since $n< p$ and each downward step is at most one. For any fixed $w$ only finitely many lists of steps contribute, since $\sum i=n+wp$. Thus every $S_{n,l}$ is a power series in $X$.

For one list of steps the starting sites sum the $p$ translates of one rational function in $z$. Its poles are in $\mathbb F_p$, with possible collisions of pole locations. It decays as $O(z^{-2n})$ at infinity, so the sum of all its simple-pole coefficients is zero, by ordinary partial fractions. Hence $S_{n,1}=0$. At winding $w=0$ the sites before reduction have width at most $n-1$. Including the poles from the factors $j+z+1$ increases that width to at most $n< p$. All distinct pole locations stay distinct modulo $p$, so the partial fractions are integral at $p$ and

$$
[X^0]S_{n,l}=B_{n,l}(r)\pmod p. \tag{2}
$$

For positive winding we keep the cyclic trace itself, with no assumption that individual characteristic-zero partial fractions stay integral.

## 3. The two coefficients and the Artin–Schreier substitution

Modulo $t^p$ the logarithm is valid in characteristic $p$ and

$$
\log H=-\sum_{1\le n<p}t^n\operatorname{tr}(M^n)/n.
$$

To extract the negative powers of $Y$ expand at $z=0$, using $z=-Y-Y^p-Y^{p^2}-\cdots$. No pole has order above $2p-2$. For the coefficient of $Y^{-1}$ only $z^{-1}$ and $z^{-p}$ can contribute, and the latter contribution vanishes in characteristic $p$. Hence $\log H$ has no $Y^{-1}$ term by $S_{n,1}=0$. It contains only strictly negative powers of $Y$ because $H-1$ does. Its coefficients at $Y^{-2}$ and $Y^{-3}$ therefore agree with those of $H$. In view of the known term at $t^p$, this proves the exact polynomial identity

$$
H=1+\frac{\mathcal A(X,t)}{Y^2}+\frac{\mathcal B(X,t)}{Y^3},
$$

$$
\begin{aligned}
\mathcal A&=\frac{t^p}{2K(X)}
-\sum_{1\le n<p}\frac{t^n}{n}(S_{n,2}-S_{n,p+1}),\\
\mathcal B&=\sum_{1\le n<p}\frac{t^n}{n}(S_{n,3}-2 S_{n,p+2}).
\end{aligned} \tag{3}
$$

Indeed the first correction in $z^{-l}$ is $(-1)^l Y^{-l}(-l Y^{p-1})$, and subsequent corrections cannot reach these two coefficients.

At $X^0$ and modulo $t^p$, (2) gives $\mathcal A_0=-P_2/2+P_{p+1}$ and $\mathcal B_0=P_3/3-P_{p+2}$. Since $P_l$ starts at degree at least $\lceil l/2\rceil$, these are precisely the linear and constant coefficients of $\prod_i(Y-(\xi_i^p-\xi_i))$. The sum of the transformed roots vanishes by Frobenius. For the other coefficients use the second and third power sums with factors $-1/2,-1/3$, discarding the terms with subscripts at least $2p$. This is a symmetric polynomial computation over the ring of truncated series. It does not require a choice of $p$-adic numbers representing individual roots.

## 4. Vanishing of a whole string

Multiply (3) by $2K(X)Y^3$, take $t=1,z=0$, and use odd $p$. The result is

$$
\det(r-D-K f(D))=-2K(X)\mathcal B(X,1).
$$

The determinant equals $\det(r-P)$ for $P=D+2(D+1)KD^2$ by cycling the factors as in [Part XIII, equation (3)](../thirteenth/curvature.md). That equation gives

$$
-2K(X)\mathcal B(X,1)
= E_r(X) f(r)\sum_{j\ge1}\delta_j(p,r)X^j,\qquad E_r(0)=1.
$$

Here $K(X)=X+O(X^2)$. Comparing first coefficients proves (1). For every $k\ge1$ we have the equivalence

$$
\boxed{\delta_1=\cdots=\delta_k=0
\quad\Longleftrightarrow\quad
[X^j]\mathcal B(X,1)=0\quad (0\le j<k).}
$$

Thus the [many-shift test](logarithms.md) is also a simultaneous trace test. The initial obstruction uses the actual zeta columns via (1). The later ones use winding terms beyond the ordinary closed walks. A proof controlling their common vanishing uniformly over the required primes is still missing.

See the [winding check](wind.py) and its [output](wind.txt) for examples of the triangular comparison.
