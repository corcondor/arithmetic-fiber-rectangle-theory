# A marked three-root family inside the deletion formula

Original idea by Yuta Shibahara. Research developed jointly with AI. Research note, not peer reviewed.

The depth-two deletion has an exact interpretation in the Weierstrass invariants. Its marked roots also give an explicit parametrization of all the nonsingular real well levels of the frozen auxiliary Hamiltonian. We use the sign and normalization of the [grid construction](../ninth/grid.md). All algebraic identities are in characteristic zero.

## 1. The depth-two polynomial detects the square lattice

For a labelled triple $v=(v_0,v_1,v_2)$ of distinct points let
$$
 a=v_1-v_0,\quad b=v_2-v_1,\quad V=ab(a+b),\quad D=a^2+ab+b^2.
$$
Use $Q_{ij}=(v_i-v_j)^2$. The cyclic deletion with seed $Q^2$ gives
$$
 \Phi_2(v) = \sum_{i=0}^2 (Q_{i-1,i}-Q_{i,i+1})Q_{i-1,i+1}^2
 = V(a-b)(2a+b)(a+2b).
$$
The indices here are cyclic. The sum factors by the Vandermonde identity on $a^2,b^2,(a+b)^2$. Translate the roots by their mean $\bar v$ and form
$$
 E_v:\quad Y^2=\prod_i (X-(v_i-\bar v))=X^3+pX+q.
$$
The three roots are $-(2a+b)/3,(a-b)/3,(a+2b)/3$. Hence
$$
 p=-D/3,\qquad 27q=(a-b)(2a+b)(a+2b),\qquad
 \boxed{\Phi_2(v)=27Vq.}
$$
In the standard [Weierstrass convention](https://johncremona.github.io/book/fulltext/chapter3.pdf#page=1),
$$
 c_4=-48p,\quad c_6=-864q,\quad
 \Delta=-16(4p^3+27q^2)=16V^2,\qquad
 j=c_4^3/\Delta.
$$
It follows that
$$
 \boxed{c_6=-32\Phi_2/V,\qquad
 j-1728=\left(\frac{8\Phi_2}{V^2}\right)^2.} \tag{1}
$$

The expression before squaring is invariant under a common affine change of roots and changes sign under an odd permutation. The labelling supplies the sign. For increasing real roots, $\Phi_2=0$ is equivalent to equal spacing. For any distinct complex roots the condition is that one root is the midpoint of the other two. It says $j=1728$, a specific CM locus. Indeed $q=0$ gives the automorphism $(X,Y)\mapsto(-X,\mathrm iY)$ whose square is group inversion. This test does not detect all CM orders.

## 2. Centering the actual grid

For $k=3$ or $4$ let $A_i+x A_i(k-A_i)=i$, $A_i(0)=i$. Use the triple of labels $0,1,2$. On the branch at the origin put
$$
 \rho=1+kx-2xA_1=\sqrt{(1+kx)^2-4x},\qquad
 \tau=x/\rho^2,\qquad y_{i-1}=\rho(A_i-A_1).
$$
Subtract the equation for label 1 to obtain
$$
 y_s-\tau y_s^2=s,\qquad s=-1,0,1,\qquad y_0=0.
$$
Here $\tau=x+O(x^2)$, and the translation and dilation preserve $j$. For the centered triple $(-a,0,b)$ let
$$
 B=\frac{a+b}{2},\quad d=\frac{b-a}{a+b},\quad
 a=B(1-d),\quad b=B(1+d).
$$
The equations $a+\tau a^2=b-\tau b^2=1$ give exactly
$$
 \boxed{B=\frac{1+d^2}{1-d^2},\qquad
 \tau=\frac{d(1-d^2)}{(1+d^2)^2}.} \tag{2}
$$
Conversely (2) gives such a triple for every $-1<d<1$. At the origin $d=\tau+O(\tau^3)$. The analytic branches $a,b\to1$ give $|d|<\sqrt2-1$ until the first fold, since $d\tau/dd=(1-6d^2+d^4)/(1+d^2)^3$. The rest of the interval uses the other root of one quadratic. The full interval describes the real ordered solutions of the **centered** equations. It need not be reached using a single real branch in $x$ of the original grid.

## 3. Matching the frozen family

Put $c=B\sqrt{3+d^2}/3$ and $Z=(y-2Bd/3)/c$. Then
$$
 (y+a)y(y-b)=c^3(Z^3-3Z-2A),
 \qquad
 \boxed{A=\frac{d(9-d^2)}{(3+d^2)^{3/2}}
       =-\frac{\Phi_2(-a,0,b)}{2V D^{3/2}}.} \tag{3}
$$
This identifies the marked cubics with the [frozen energy family](../ninth/trajectory.md). With the notation $b_{\rm f}$ for the scaled velocity, its real equation is $6b_{\rm f}^2=2A+3Z-Z^3$. Thus the map from $Y^2=(y+a)y(y-b)$ uses $Y=\sqrt{-6}\,c^{3/2}b_{\rm f}$ over the complex numbers. For the real bounded motion use $Y^2=-(y+a)y(y-b)$ and $0\le y\le b$. The sign of this real twist matters.

The derivative is $27(1-d^2)/(3+d^2)^{5/2}$, strictly positive on $(-1,1)$, with endpoint limits $A=\pm1$. The correspondence between the centered marked triples and nonsingular well levels is bijective. The auxiliary system with varying time does not stay on a fixed cubic. These formulas identify the curves obtained by freezing its parameter, without asserting any equivalence of time evolutions.

In this parametrization
$$
 \boxed{j(d)=64\frac{(3+d^2)^3}{(1-d^2)^2}
         =j(0)\big(1+3d^2+O(d^4)\big).} \tag{4}
$$
Equivalently $A=\sin(3\arctan(d/\sqrt3))$. The factor 3 in (4) is $A'(0)^2$. In either original coordinate $x$ above the derivative $d'(0)$ with respect to $x$ is one. Consequently $[x^2]j=3j(0)$ while (1) gives $[x^2]j=4([x]\Phi_2)^2$ because $V(0)=2$. A parameter change with derivative $s$ multiplies both second-order increments by $s^2$. This dependence is essential when comparing to the normalized depth-three scalar.

The construction adds infinity to a **three-point face** of the grid. Its double cover is not asserted to be a quotient of the full depth-three coefficient-extraction curve. That curve has different branch characters, as analyzed in [the grid proof](../ninth/grid.md). The parameter $x$ here varies the roots of the elliptic curve. It is not the coordinate $X$ on the elliptic curve itself.

[marks.py](marks.py) checks the displayed identities by integer and rational arithmetic, using the cyclic sum directly. It also checks the two original grid expansions. See [recorded results](marks.txt).
