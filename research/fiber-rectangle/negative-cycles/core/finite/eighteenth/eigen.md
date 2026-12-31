# The whole discrepancy series is a small eigenvalue of the rank-three curvature

Original idea by Yuta Shibahara (corcondor). Research developed jointly by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

[Part XIII](../thirteenth/curvature.md) gives the first nonzero term of the curvature determinant. Here we identify an eigenvalue itself, with **every** coefficient. The nonzero factor in the resulting determinant formula is a quadratic norm. The formula does not establish that the small eigenvalue has a nonzero term among the first two possible terms.

## 1. An explicit scalar projection of the differential equation

Use $D=x\partial_x$, $W=x+W^2W'-2xW(WW')'$, $W(0)=0$, $K=W^3/x^2$ and $f(r)=2r^2(r+1)$. In operator products a series denotes multiplication, and the rightmost factor acts first. Write $M=f(r)U$ and $T=D+M$. The original equation for $U$ is
$$
 U=KG,\qquad
 G=1-(6r^2+4r)U+(6r+2)(TU)-2(T^2U).
$$
Here $(TU)$ and $(T^2U)$ in parentheses are series. Define
$$
 H=1+\big((6r+2)U-2(TU)\big)D+2UD^2,\quad
 B=r-D-K f(D),\qquad P=D+2(D+1)K D^2.
$$
An operator identity valid before reduction is
$$
 \boxed{\,T H = G D+ U f(r+D),\qquad T H x^{-r}=-Gx^{-r}B\,}. \tag{1}
$$
Indeed the coefficients of $D^3,D^2,D,1$ in the left product are $2U,(6r+2)U,G+(6r^2+4r)U,f(r)U$, respectively. The second identity uses $D x^{-r}=x^{-r}(D-r)$.

For $r+1\ne0$, solutions of $By=0$ and $(r-P)F=0$ are interchanged by
$$
 F=(D+1)y,\qquad y=\frac{F+2K D^2F}{r+1}.
$$
Both identities follow by substitution, using $(r-P)(D+1)=(D+1)B$. Thus $H(x^{-r}y)$ satisfies the first-order equation $T H(x^{-r}y)=0$.

## 2. An exact eigenvalue in positive characteristic

Fix a prime $p\ge5$ and $1\le r\le p-2$. Put $s=1/u$, $\partial=d/du=-s^2d/ds$ and use the [trajectory of Part IX](../ninth/curvature.md)
$$
 \rho=sa(s^2),\qquad v=\partial\rho,\quad \partial v=2\rho(1-u\rho),
 \qquad x=\rho^2,\quad W(x)=-v,\quad h=2v/\rho.
$$
Here $a(0)=1$, $\partial=hD$ and all series are in $\mathbb F_p((s))$. The companion system for $(r-P)F=0$ of Part XIII is $\nabla=\partial-A$, with
$$
 A=\begin{pmatrix}
 0&1/a&0\\0&s&a\\-4rsa&-2&0
 \end{pmatrix},\qquad
 \Psi_r=\nabla^p.
$$
Its three coordinates are $F,Y=a\partial F,Z=(\partial-s)Y/a$. The matrix $\Psi_r$ is the $p$-curvature since $\partial^p=0$ on the coefficient field. Its characteristic polynomial at $s=0$ is $z(z^2+2)$. Thus exactly one root $\lambda_0$ has zero constant term, counting a possible identically zero root. Define
$$
 \delta_j=[x^{jp}]U-[x^j]U\pmod p .
$$

**Theorem.** The eigenvalue with zero constant term is exactly
$$
 \boxed{\lambda_0=-\left(\frac{2v}{\rho}\right)^p f(r)
              \sum_{j\ge1}\delta_j x^{jp}.} \tag{2}
$$

**Proof.** Take the variables $F,Y,Z$ as formal independent jet coordinates and extend $\partial$ by the equation $\partial(F,Y,Z)^t=A(F,Y,Z)^t$. In particular the proof does not assume that there are three solutions in the coefficient field. Equation (1) exhibits a row $\ell$ on these coordinates by $\ell(F,Y,Z)^t=H(x^{-r}y)$. This row is nonzero. Indeed the triples $(y,Dy,D^2y)$ and $(F,DF,D^2F)$ are related by inverse linear transformations after reduction of third derivatives by their respective equations, and the latter triple is related to $(F,Y,Z)$ by an invertible triangular transformation. In the first triple the coefficient of $D^2y$ is $2Ux^{-r}\ne0$.

The row satisfies $\partial\ell+\ell A=-hM\ell$. Equivalently
$$
 \ell(\partial-A)=(\partial+hM)\ell .
$$
Take $p$th powers by iterating this intertwining relation. On scalars $(\partial+w)^p=\partial^{p-1}(w)+w^p$ as multiplication operators, since $\partial^p=0$. For instance, the product rule reduces the identity to the value on $1$; cycling $p$ labels in the set-partition expansion leaves just the single block and all singletons. Therefore
$$
 \ell\Psi_r=\big(\partial^{p-1}(hM)+(hM)^p\big)\ell .
$$
For $p\nmid i$, $hx^i=\partial(x^i)/i$, so $\partial^{p-1}(hx^i)=0$. For $p\mid i$, $x^i$ is a $\partial$-constant and $\partial^{p-1}h=-h^p$ by $\partial+h=x^{-1}\partial x$. Expanding $M$ now gives exactly (2). Its order is positive whenever it is nonzero, proving uniqueness. Each coefficient $\delta_j$ can be recovered by dividing out the prefactor, using the coordinate $x$.

## 3. The other two eigenvalues and a quadratic norm

The trace of $\Psi_r$ is zero by the determinant-line argument in Part XIII. Write its characteristic polynomial as $z^3+qz-d$. All coefficients are $\partial$-constants since $\partial\Psi_r=[A,\Psi_r]$, so they belong to $\mathbb F_p[[s^p]]$. Moreover $A(-s)=-J A(s)J$ for $J=\operatorname{diag}(1,-1,1)$ and substitution of $-s$ for $s$ negates $\partial$ by conjugation. Hence $\Psi_r(-s)=-J\Psi_r(s)J$, so $q$ is even and $d$ odd. Equation (2) also gives odd parity of $\lambda_0$.

The remaining polynomial is $z^2+\lambda_0 z+q+\lambda_0^2$ with discriminant $-4q-3\lambda_0^2$ of constant term $-8$. Consequently there is a unique $R\in1+s^{2p}\mathbb F_p[[s^{2p}]]$ satisfying $8R^2=4q+3\lambda_0^2$. We have the exact formulas
$$
 \lambda_\pm=-\lambda_0/2\ \pm\sqrt{-2}\,R,\qquad
 \boxed{\det\Psi_r=\lambda_0\big(\lambda_0^2/4+2R^2\big).} \tag{3}
$$
The second factor is a unit, the norm of $-\lambda_0/2+R\epsilon$ in the quadratic algebra $\epsilon^2=-2$. The latter splits precisely if $(-2/p)=+1$. This is a quadratic character intrinsic to the two unit eigenvalues. The [auxiliary character of discriminant $-32231$](../fourteenth/characters.md) constrains which primes would divide the displaced indices of a hypothetical zero. It has a different role.

If the first nonzero discrepancy occurs at $k$, (2) and (3) yield the previous leading coefficient $4f(r)\delta_k\,s^{(2k+1)p}$ for the determinant. More precisely, $a(s^2)=1-s^2+O(s^4)$ gives
$$
 \lambda_0=2f(r)\left(\delta_1 s^{3p}+(\delta_2-4\delta_1)s^{5p}\right)
 +O(s^{7p}).
$$
Thus, when $p\nmid L_r$, the [two-discrepancy test](../fourteenth/sampling.md) reads
$$
 p^2\mid L_{2p+r}\quad\Longleftrightarrow\quad
 \lambda_0\equiv0\pmod{s^{7p}} .
$$
In particular splitting of the unit pair alone gives no proof that the small eigenvalue has order below $7p$.

## 4. Reproduction

Run the [script](eigen.py) with assertions enabled and the preceding chapters present.

~~~sh
python3 -B eigen.py | diff -u eigen.txt -
~~~

It computes the curvature matrix by iterating $\partial-A$ on the basis columns and obtains $\lambda_0$ by solving its characteristic equation coefficient by coefficient. Independently it calculates $W,U,\delta_j$ with the original triangular recurrence. It checks (2) through $s^{13p}$ for all 137 pairs $5\le p\le31$, $1\le r\le p-2$. See the [output](eigen.txt). It also checks the parity of the characteristic coefficients. This finite calculation tests the derivation and is separate from the proof for unrestricted primes.

