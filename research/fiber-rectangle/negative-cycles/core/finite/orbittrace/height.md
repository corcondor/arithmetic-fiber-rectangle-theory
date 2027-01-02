# A charge at every point above infinite time

Yuta Shibahara (corcondor) and AI, 2 January 2027. Unrefereed.
This note uses the [two-weight construction](../theta/extension/uniform/cone/README.md),
[centred determinant](../theta/extension/uniform/poles/README.md), and
[all-component local theorem, pp. 11–17](../branches/branches.pdf).
Here is a direct application of observing several components. The main curve need not contain all pole labels.

## 1. The test

Let $p\ge13$, $k=\overline{\mathbb F}_p$, $r\in\mathbb F_p\setminus\{0,-1\}$ and $f=\lfloor p/6\rfloor$. With $W=x+W^2W'-2xW(WW')'$ on the branch $W(0)=0$, put $D=x\partial_x$, $K_0=W^3/x^2$, $b(z)=2z^2(z+1)$ and $\varphi_r(z)=(b(r-z)-b(r))/z$. Use the triangular equation and the ordinary discrepancies from [Part XIII](../thirteenth/curvature.md)

$$
U=K_0(1+\varphi_r(D+b(r)U)U),\qquad
j(r)=\min\{j\ge1:[x^{jp}]U\ne[x^j]U\}.
$$

Here $U$ inside the operator means multiplication, and the minimum of the empty set is infinity. This $U$ is unrelated to the local pole series below. This calculation is for layer zero.

**Theorem.** If $j(r)< \infty$, then

$$
j(r)\le\frac{p^2-1}{6}-1.
\tag{1}
$$

This subtracts exactly $f$ from the previous integer cutoff. Finiteness is known for $6r+1\ne0$. For $6r+1=0$, on a pole label $h$ let $R_h$ be the residual series defined in [the local test](local.md), and let $N_{2i}$ count labels for which it first has a nonzero term at $q^{2i}$. In that case we have the stronger implication

$$
j(r)<\infty\quad\Longrightarrow\quad
j(r)\le\frac{p^2-1}{6}-1-\sum_{i\ge2}(i-1)N_{2i}.
\tag{2}
$$

The sum ranges over **all** labels. A label where the series is identically zero makes no contribution to the sum. If all labels are detected through degree six, the improvement on (1) is $f+N_6$. No test at finitely many primes proves that hypothesis for all primes.

## 2. Common intersection bound

Put $s=1/u,a=u\rho,b_0=uv$ on the solutions of
$\rho'=v,\ v'=2\rho-2u\rho^2$. Work in the ambient three-space $(s,a,b_0)$.
Introduce the auxiliary derivation $\Delta$ with
$\Delta s=0,\ \Delta l=s,\ \Delta A=B,\ \Delta B=2A-2lA^2$.
Evaluate at $(l,A,B)=(1,a,b_0)$ after differentiation, indicated by brackets. Set

$$
H_1=[\Delta^p A],\quad H_2=[\Delta^p B],\quad
\widetilde A=\sum_{i=0}^{p-1}[\Delta^i A]\epsilon^i/i!,\quad \widetilde l=1+s\epsilon.
$$

Over $\epsilon^p=0$ take $e=d/d\epsilon$ and write

$$
C(z)=\det\begin{pmatrix}
\widetilde A e&-1&0\\
0&e&-\widetilde A\\
4zs\widetilde A&2\widetilde l&e
\end{pmatrix},\qquad H(z)=(C(z)+zC(-1))/s^2.
$$

The determinant has size $3p$. The quotient is polynomial. The constant input of the first column block kills the constant term and $[z^i]C$ is divisible by $s^i$.

For exponents of $(s,a,b_0)$ in that order let

$$
T(d,h)=\{(x,y,z)\ge0:x+2y+3z\le d,\ x-y-z\le-h\}.
$$

The supports of $H_1,H_2,H(z)$ are respectively contained in $T_i=T(d_i,h_i)$ with

$$
d=(p+2,p+3,5p-2),\quad h=(1,1,p+2).
$$

These are the support bounds of the [two-weight proof, §§2–3](../theta/extension/uniform/cone/README.md). Its mixed volume computation gives

$$
V=\frac{d_1d_2d_3}6-
\frac{(d_1+h_1)(d_2+h_2)(d_3+h_3)}{12}
+h_1h_2h_3=\frac{p(p^2+p-5)}3 .
$$

We spell out how to use the bound at several branches, even on **different irreducible components**. Take all reduced horizontal components of $H_1=H_2=0$ other than the zero solution. Over $k(s)$ the solution set is finite by the all-component local theorem. These curves meet the torus since $\rho,v$ are nonzero there. On each projective normalization $X_i$ and point $P$, set

$$
m_P=\min_{M\text{ a lattice monomial of }T_3}\operatorname{ord}_P M,\qquad
d(X_i)=-\sum_P m_P.
$$

For any section $H$ supported in $T_3$ not zero on this component, $\operatorname{ord}_P H-m_P\ge0$ and their sum is $d(X_i)$ by the principal divisor theorem. In particular the choice of $H$ can vary between components.

We have $\sum_i d(X_i)\le V$. Indeed, choose one generic linear combination of all those monomials. At each of the finitely many points outside the smooth open torus locus, including intersections with other components, its order is exactly $m_P$. Each such equality omits a proper linear hyperplane and $k$ is infinite. The combination can also be chosen not to vanish identically on any component. At all the remaining points $m_P=0$. The orders now count isolated torus intersections, with ambient intersection lengths at least the orders on the reduced smooth component by passage to a quotient. Bound their sum by [Martínez and Sombra, Theorem 2.9](https://www.maia.ub.edu/~sombra/publications/Arithmetic_BKK/arith_BKK.pdf#page=9) and mixed volume monotonicity. This avoids any scheme multiplicity assumption on the other components. The base points at infinity are counted through $m_P$, not by inserting non-torus points into a torus theorem.

## 3. What the pole branches cost

On the distinguished component and the pole branches, $\partial_u^p=0$ in the local field and $\partial_u(\rho,v)=(v,2\rho-2u\rho^2)$. For the latter assertion use $u=1/q+t$, with $q$ a series in $t^p$, and the folded Taylor equations. Thus the computation of Part XIII applies on each field. Explicitly $x=\rho^2$ is a $p$-basis since $2\rho v\ne0$. The scalar $W=-v$ satisfies the same differential equation in this coordinate. The identity

$$
4\rho(z-P)=\partial_u^3+\frac v\rho\partial_u^2+
\left(2-\frac{v^2}{\rho^2}\right)\partial_u+4z\rho,
\quad P=D+2(D+1)(W^3/x^2)D^2
$$

uses only those two equations of motion. As a polynomial in $z$ the determinant of $z-P$ equals that of $z-D-K_0 b(D)$ by cycling factors past $z-D$ over the rational function field in $z$. Apply it at $-1$ to the eigenvector $x^{-1}$ of $D$ to get determinant zero. Consequently on every branch being used

$$
H(z)=a^p D_z/s^2,\qquad D_z=(4\rho)^p\det(z-P).
$$

Here the determinant on the right is over the field of $p$th powers. The equality with $C(z)/s^2$ follows by eliminating the two auxiliary columns, or by the Taylor isomorphism of the two-weight proof.

On the main point $(s,a,b_0)=(0,1,0)$, $m_P=0$ since $a^{p+2}$ is allowed. Take $H(r)$ on that component. For finite $j(r)$ the contribution is $(2j(r)+1)p-2$ by the leading term of Part XIII. On each of the $f$ further points the orders of $s,a,b_0$ in the local uniformizer are $p,-2,-3$. Thus

$$
m_P=-(5p-2).
$$

Indeed $a^{(5p-5)/2}b_0$ is allowed and attains the lower bound. On any component other than the main one take $H(1)$ unless we specify another choice below. For this choice the pole determinant has order $p$ by the [centred determinant formula](../theta/extension/uniform/poles/README.md). At any pole on the main component it has order at least $p$ for our $r$. To see this, if the residual order is $2i$ the determinant has order $p(2i-1)$ in $t$, since $w^2D_r$ is a unit times $rqR_h(q)$ and $\operatorname{ord}_t q=p$. It cannot vanish identically on a component where $H(r)$ is nonzero. The contribution is therefore at least

$$
-2p+p-2p+5p-2=2p-2.
$$

Summation yields

$$
(2j(r)+1)p-2+(2p-2)f\le V.
$$

For $p=6f+1$ and $6f+5$ taking the integer part gives (1). For (2), choose $H(r)$ also on every other component having a label with a nonzero residual. It is nonzero on that component and every label of finite order $2i$ costs a further $2p(i-1)$. This proves (2).

The estimate concerns the first ordinary discrepancy, not an upper bound on the last possible zero of the integer bracket.
