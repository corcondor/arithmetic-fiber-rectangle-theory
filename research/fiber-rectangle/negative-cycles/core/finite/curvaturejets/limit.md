# Vanishing of the deep differences on the undeformed disk

This note for Yuta Shibahara's conjecture uses the determinant tangent of [the preceding computation](seven.md). Proof developed by ChatGPT, unrefereed.

**Theorem.** For every positive integer $m\equiv1\bmod7$,

$$
\lim_{a\to\infty} D_a(m,1)=0 \quad\text{in }\mathbb Z_7.
$$

Consequently, if $t\in1+7\mathbb Z_7$ is fixed and $t\ne1$, then $v_7(D_a(m,t))=v_7(t-1)$ for all sufficiently large $a$ by the isometry. Convergence at $t=1$ also holds on the two structural families of the question, by Section 5 of [the first-digit proof](../kernel/layers/README.md) and the logarithmic argument in Section 4 below.

## 1. The regular adjoint equation

Keep $x=\chi(z)$ and the notation of the tangent computation. In characteristic zero put $w=W(x)$, $D=w\,d/dx$, $V=Dw$, $g=DV$. The reduction of $w$ is the rational function in that computation. At each precision, all series we call rational have rational representatives modulo that precision with denominators nonzero modulo 7. We work in the 7-adic completion of the localization of $\mathbb Z_7[z]$ inverting all polynomials with nonzero reduction, and use the embedding by expansion at zero into $\varprojlim_n(\mathbb Z/7^n)((z))$. This embedding is injective by clearing denominators. The first-digit proof, Sections 2–4, supplies the representatives of $w,V,g$.

The operator $P=E+2(E+1)K E^2$ becomes

$$
P=2xD^3+4w D^2+(1+V)D.
$$

Indeed $w^3\partial_x E=(w^2-xV)D+xwD^2$ and $2xg=x+w(V-1)$. Let $P^\dagger$ denote the formal adjoint with respect to $dx/w$, so $D^\dagger=-D$. Then

$$
m-P^\dagger=2xD^3+2wD^2+(1-V)D+m-g .
$$

Write $D-A$ for its monic companion, with columns $(b,Db,D^2b)^t$ for scalar solutions $b$. The first two rows of $A$ have a single 1 immediately above the diagonal, and the last row is $(-(m-g),-(1-V),-2w)/(2x)$.

For $t=1$ use $U=KG$, $M=f(m)U$, $\phi_m$ from [the winding cubic](cubic.md). Introduce a formal horizontal symbol $F$ with

$$
D F=\lambda F,\qquad \lambda=(M-m)w/x,\qquad Z=GF.
$$

All calculations can be made by replacing $D$ by $D+\lambda$ on the multiples of $F$. The system gives

$$
(E+m)Z=f(-E)K Z,\qquad
F=Z-\phi_m(E+m)(KZ).
$$

For the second identity apply the equation for $G$ after conjugating $E+m$ by $F$. For the first apply $E+m$ to the second, use $(E+m)F=f(m)KZ$ and the defining polynomial $\phi_m$. The adjoint of $P$ for $dx/x$ is $-E+2E^2 K(1-E)$. To move the factor $1-E$ across $K$, put

$$
Q=\frac{-2E^2(K Z)-Z}{m+1},\qquad b=(w/x)Q .
$$

Here $m+1$ is a unit. The equation for $Z$ gives $(E-1)Q=Z$ and $(E+m)Q=-2E^2(K Z)$. Hence $Q$ solves the adjoint eigenvalue equation for $dx/x$ and $b$ solves that for $dx/w$. Conversely any nonzero solution $b$ gives $Q=(x/w)b$ and $Z=(E-1)Q$ satisfying the first equation for $Z$. The formula for $Q$ shows $Z\ne0$.

## 2. Invertibility on the quotient

First work modulo 7 over $k=\mathbb F_7(z)$ with constants $k^7=\mathbb F_7(z^7)$. Put $\nabla=D-A$, with $m=1$ in this field. We show that it has a rational horizontal line and compute the determinant of the induced operator on its quotient.

The companion determinant on the $21$-dimensional constant-field space, with twist $D\mapsto D+c\,w/x$, is

$$
\det(\nabla+c\,w/x)
=-\frac{\det N|_{b=-c}}{(2x)^7}.
\tag{1}
$$

Here $N$ is the matrix in the winding cubic with $t=r=1$ and twist variable $b$. Elimination of the first two companion rows gives the scalar adjoint operator with determinant divided by $(2x)^7$. Taking its adjoint reverses the twist. The adjoint here is realized by pairing products through the coefficient of $z^6$ in the basis $1,z,\ldots,z^6$ after multiplying by $1/(Dz)$. This pairing is nondegenerate and annihilates total $D$ derivatives. Finally moving $E+1$ around the determinant as in Part XIII gives (1), since the sign of a scalar negative on seven dimensions is negative.

By (3) of [the tangent computation](seven.md) the determinant has a simple zero in $c$ at zero. Thus there is a nonzero rational horizontal vector $v$ and the kernel has dimension one over $k^7$. Its first component is nonzero by the companion equations. On the line $kv$ the twisted operator has determinant

$$
\det(D+c\,w/x)=(w/x)^7(c^7-c),
$$

since $E$ has eigenvalues $0,\ldots,6$ on powers of $x$. Taking the quotient of determinants and setting $c=0$ gives

$$
\det\overline\nabla=-\frac{Z_0(z^7)}{(2w)^7},\qquad
Z_0(z)=2(z+2)(z^2-2z-2)/(z-3)^3,
\tag{2}
$$

where $\overline\nabla$ acts on $k^3/kv$. This is a unit at every finite point outside

$$
S=\{0,1,-1,2,-2,3\}.
$$

In particular the zeros at the two quadratic points cancel the zeros of $w^7$. This unit property uses the full twisted determinant.

## 3. Lifting the line and its residues

In any chart normalized by one component, the equations for a column $v_*$ and a scalar $\ell$ are

$$
(D-A)v_*+\ell v_*=0,\qquad (v_*)_i=1 .
$$

Modulo 7 start with the normalization of the horizontal vector $v$ of Section 2. If it is multiplied by $a$, then $\ell=-Da/a$. At each new digit the linear equation for the column correction modulo the line is $\overline\nabla+\ell$. This is conjugate by multiplication by $a$ to $\overline\nabla$. The determinant is nonzero, so the correction is unique. Lift it to the vector having zero $i$-th component and then solve for the scalar correction. This constructs rational representatives at every precision, with uniqueness on overlaps after the corresponding normalization.

In the chart with first component 1 the solution agrees with the formal one $(b,Db,D^2b)^t/b$. To check the initial reduction, a nonzero horizontal vector $v$ over $k$ gives a Laurent series $Z=(E-1)((x/w)v_1)$ in the notation of Section 1, where $v_1$ denotes the first component. The first equation there forces its initial order in $x$ to be $-1\bmod7$, because $K$ has order one. Thus $F=Z-\phi_1(E+1)(KZ)$ has the same initial term. It follows from the two equations that $(E+1)F=f(1)K Z$. Consequently $Z/F=1+O(x)$ solves the triangular equation for $G$, whose solution is unique. This identifies the reduced chart. At higher digits uniqueness over the Laurent series field follows from the same determinant (2), after extension of the constant field at zero. The expression $F/b$ is recovered from the normalized column by the second formula in Section 1 divided by $b$, using $Z=(E-1)((x/w)b)$ and the derivatives of $b$ up to order three, with the third derivative eliminated by the companion equation. In particular $M$ itself has rational representatives at every precision through

$$
M\,d\log x=m\,d\log x+\ell\,\frac{dz}{Dz}+d\log(F/b)
\tag{3}
$$

in the first chart. Its expansion is regular at zero and $M(0)=0$.

At a finite point outside $S$ use an unramified extension and local uniformizer $\xi$ in the residue disk, with lifts fixed compatibly with Frobenius. Away from the quadratic points $w,V,g,Dz$ are regular at each precision and $Dz$ is a unit, by the first-digit proof. At the quadratic points that proof, Section 4, makes a coordinate change congruent to the identity modulo 7 for which the same assertion holds. In particular $x$ is regular and a unit there. Under such coordinate changes residues are preserved digit by digit. Indeed a change $\xi\mapsto\xi+7R$ changes $d\log\xi$ by an exact differential over characteristic zero and preserves the vanishing of residues of all other Laurent monomial differentials. For each fixed precision, substitution into a differential has only finitely many terms affecting the residue.

Normalize the reduction of the column to be regular with a unit component locally, choosing this component as chart. The scalar $\ell$ is then regular by its own row of the equation. Since $D$ is regular, the quotient linearization preserves the regular lattice. Its determinant is a unit by (2) and the conjugation already noted. Indeed in a local parameter the power series lattice has rank seven over the series in its seventh power. Thus the inverse preserves regularity, and induction gives a regular column and scalar in this chart at every precision. If $b_i$ denotes the normalizing component, formula (3) holds with $b_i$ replacing $b$ and the corresponding new $\ell$. The expression $F/b_i$ is a nonzero element of the completed local Laurent ring with nonzero reduction. This follows either by chart change or by the formula for $F$ in terms of the column.

The first two terms of (3) now have zero residue there. The last has residue equal to the integer order of the reduction of $F/b_i$. Indeed factor off that power of $\xi$ and a regular unit lift. The remaining factor is $1+7R$, with a convergent 7-adic logarithm. Its logarithmic differential has zero residue. Thus the residues of $M\,d\log x$ outside $S$ are ordinary integers, constant on each Frobenius orbit. The residues at nonzero points of $S$ belong to $\mathbb Z_7$ since these points are split.

## 4. From residues to differences

Fix any precision $7^n$. Pull back the differential $M\,d\log x$ to $z$ and choose an integral rational representative regular at the origin. This is possible by clearing the finitely many negative powers at zero, which vanish at that precision, and taking fixed lifts of the reduced pole factors. For the latter operation expand denominators geometrically modulo $7^n$ about products of their lifted factors. After an unramified extension the partial fractions have integral coefficients since distinct reduced poles have unit differences. Residues at conjugate points are equal modulo $7^n$ by Section 3. We may therefore write, modulo $7^n$,

$$
M\,d\log x=\sum_i c_i\,d\log P_i(z)+dR(z)
$$

where $c_i\in\mathbb Z_7$, $P_i(0)=1$ are integral polynomials taking one factor for each Frobenius orbit, and $R$ is regular at zero with coefficients of bounded denominators. In fact the simple terms give the logarithms, and integration of the remaining finite partial fractions and polynomial terms loses only a bounded number of digits for this fixed representative. The differential identity modulo $7^n$ concerns the differentiated series.

Substitution of the integral inverse of $\chi$ preserves these properties. For a unit series $P(x)\in1+x\mathbb Z_7[[x]]$ write $P=\prod_{i\ge1}(1-x^i)^{b_i}$ with $b_i\in\mathbb Z_7$, by successively matching the next coefficient. Then

$$
[x^{7^{a+1}}]E\log P-[x^{7^a}]E\log P=-7^{a+1}b_{7^{a+1}} .
$$

For $E R$ the coefficient at $7^a$ has valuation at least $a-O_n(1)$. Thus the differences in the theorem vanish at any fixed precision for all sufficiently large $a$, proving convergence. For the structural families the given split logarithms and bounded primitive in the first-digit proof apply directly to the same argument.

The convergence statement determines which deformation in the disk has this limiting behavior. It does not decide whether a specified algebraic root of the finite determinant is that deformation.
