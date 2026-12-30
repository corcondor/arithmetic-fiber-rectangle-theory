# The two moment polynomials in the actual depth-three grid

Original idea by Yuta Shibahara. Research developed jointly with AI.

The [four-moment criterion](../eighth/rate.md) uses
$R(T)=(T-1)(T-3)(T-4)$ and $S(T)=T R(T)$. Write $E_R,E_S$ for the smooth projective curves with these right sides and square left side. Work over $\mathbb Q$ unless indicated otherwise.

**Result.** The depth-three curve maps to $E_S$ and to the twist $2Y^2=R(X)$ over $\mathbb Q$. There is **no** nonconstant map to $E_R$ over $\mathbb Q$, although one exists over $\mathbb Q(\sqrt2)$. Both the $S$ character and an $R$-twist character occur with nonzero contributions to $L_3$ in the decomposition over $\mathbb Q(u)$. These identities concern algebraic functions and their coefficients. The argument of the moment polynomials in the prime problem is the nonnegative integer $E_p$. No identification of that integer with the variable $u$ follows here.

## 1. Explicit maps

Use [the grid theorem](grid.md) with $r=3$, $k=4$. Its field proof works over $\mathbb Q$ since all coefficients, square classes and sign changes used there are rational. Thus

$$
 u=\frac{(1+4x)^2}{4x},\qquad z_i^2=u-i,\qquad
 \mathbb Q(x,F_3)=\mathbb Q(u,z_0z_1,z_0z_2,z_0z_3,z_0z_4).
$$

Write $z_{0134}=z_0z_1z_3z_4$ and likewise for other index sets. The three maps, each of degree eight, are

| Target | $X$ | $Y$ |
| --- | --- | --- |
| $Y^2=S(X)$ | $u$ | $z_{0134}$ |
| $2Y^2=R(X)$ | $7-12/u$ | $6z_{0234}/u^2$ |
| $2Y^2=R(X)$ | $7-12/(4-u)$ | $6z_{0124}/(4-u)^2$ |

Indeed $u^4R(7-12/u)=72u(u-2)(u-3)(u-4)$. Reflection $u\mapsto4-u$ gives the last row. Each target field is a quadratic subfield of a degree-sixteen extension of $\mathbb Q(u)$. Multiplying the last two $Y$ coordinates by $\sqrt2$ gives maps to $E_R$ after extending the field.

The branch cross-ratios of $R$ and $S$ are $3/2$ and $9/8$ respectively. Thus
$j(E_R)=21952/9$ and $j(E_S)=1556068/81$. Neither is a CM invariant by algebraic integrality. A further relationship connects $S$ to the consecutive labels. Put $v=u-2$, so that $S(u)=(v^2-1)(v^2-4)$. Then $(X,Y)=(v^2,v z_{0134})$ gives a degree-two map from $E_S$ to $Y^2=X(X-1)(X-4)$ with $j=35152/9$. The consecutive-label quotient with $z_{0123}$ maps isomorphically to the twist $-Y^2=X(X-1)(X-4)$ by $(X,Y)=(2u/(3-u),6z_{0123}/(3-u)^2)$.

## 2. Why the twist matters

Suppose the depth-three curve had a nonconstant rational map over $\mathbb Q$ to $E_R$. The character sums in [Section 4 of the grid proof](grid.md) are defined over $\mathbb Q$. At least one quartic quotient

$$
 W^2=\prod_{i\in I}(u-i),\qquad I\subseteq\{0,1,2,3,4\},\quad |I|=4
$$

would admit a nonconstant map to $E_R$. Both curves have rational points. Translating the image of the origin gives a $\mathbb Q$-isogeny.

All these curves have good reduction at 5. Each monic quartic has four branch points modulo 5 and two points at infinity. At the remaining residue $b$ the right side is $(T^5-T)'|_{T=b}=-1$, a nonzero square. Each quartic thus has eight points over $\mathbb F_5$. The cubic $R$ has three roots and one point at infinity. At 0 and 2 it has nonsquare values 3 and 2 modulo 5, respectively, giving four points in total. This contradicts equality of point counts at a common good prime for isogenous curves. Indeed the isogeny identifies the rational $\ell$-adic Tate modules for $\ell\ne5$ with their Frobenius action after reduction. Equivalently the reduced isogeny intertwines $1-\mathrm{Frob}_5$ on the two sides, so multiplicativity gives equal degrees for these separable maps.

For specialization of isogenies see J. S. Milne, [Modular Functions and Modular Forms, Reduction of Endomorphisms](https://websites.umich.edu/lagarias/678books/Milne-MF.pdf#page=131).

## 3. Contributions in two bases

Over $\mathbb Q(x)$, [the depth-three calculation](grid.txt) has
$F_3=x^{-4}\sum_I c_I(u)z_I$ with $I$ even in $\{0,1,2,3\}$. The three relevant coefficients are

$$
 c_{12}=0,\quad c_{13}=112+144u-128u^2,\quad
 c_{23}=-112-96u+128u^2 .
$$

To separate the characters over $\mathbb Q(u)$, flip $z_4$ alone. This sends $x$ to $1/(16x)$ while keeping all $c_Iz_I$ fixed. The sum and difference projections of the prefactor $x^{-4}$ are

$$
 A_+=\frac{x^{-4}+(16x)^4}{2}\in\mathbb Q(u),\qquad
 A_-=\frac{x^{-4}-(16x)^4}{2}\in z_{04}\mathbb Q(u).
$$

Thus $A_+c_I z_I$ retains character $I$ and $A_-c_I z_I$ has character $I\triangle\{0,4\}$. The coefficient below is $[x^2]$, taken in the original branch with $\sqrt{D_i}(0)=1$.

| $I$ | Full term over $\mathbb Q(x)$ | $A_+$ part | $A_-$ part | Character of the latter |
| --- | ---: | ---: | ---: | --- |
| 12 | 0 | 0 | 0 | 0124 |
| 13 | 247,296 | −630,016 | 877,312 | 0134 |
| 23 | −177,436 | 632,178 | −809,614 | 0234 |

For instance $[x^{-2}]c_{13}z_{13}=-23$ and $[x^{-2}]c_{23}z_{23}=22$, using $u=1/(4x)+2+4x$ and $z_i z_j=1/(4x)+2-(i+j)/2+O(x)$. This gives the two $A_-$ contributions by subtracting $16^4$ times these values from the full terms and halving. Although the two $R$-twist curves are interchanged by reflection, the tested function has zero projection onto 0124 and nonzero projection onto 0234.

The three selected quartic characters contribute $877312-809614=67698$. The other two quartics contribute $-286720+368640=81920$. All remaining characters contribute $-147890$. Their sum is $1728$. These values depend on the indicated projections and local coordinate. In particular the $j$-invariants and the final scalar play different roles.

Run Python 3.10 or later with assertions enabled. [rgrid.py](rgrid.py) checks the maps, both decompositions and the finite-field counts using [grid.py](grid.py). See [rgrid.txt](rgrid.txt).
