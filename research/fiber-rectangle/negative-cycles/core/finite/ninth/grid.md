# The quadratic grid and its first elliptic quotient with complex multiplication

Original idea by Yuta Shibahara. Research developed jointly with AI. Research note, not peer reviewed.

## 1. Three coefficients and one cross-ratio

Write $G_r=\mathrm{ad}_{\sigma_3}^{r-1}\sigma_5$ and $L_r=L_{G_r}$ with the sign of [the fourth note](../fourth/intervals.md). Keep the triangular operator and seed of [the seventh note](../seventh/deformation.md) and put $W=x+s x^2+t x^3+O(x^4)$. On degrees 1 to 3 the seed $B=(W\partial_x)^3W$ and the operator $P=D+2\partial_x(W^3\partial_xD)$, $D=x\partial_x$, are

$$
 B=\begin{pmatrix}1\\15s\\40t+50s^2\end{pmatrix},
 \qquad P=\begin{pmatrix}1&0&0\\6&2&0\\24s&32&3\end{pmatrix}.
$$

Reading the degree $r$ term of $4^{r-1}(P-r+1)\cdots(P-1)B$ gives

$$
 L_1=1,\quad L_2=4(15s+6),\quad
 L_3=16(100s^2+984s+80t+192).
$$

The original equation $W=x+W^2W'-2xW(WW')'$ gives $s=-1$ and $t=-10s=10$. This gives $L_2=-36$ and $L_3=1728$. Rescaling the two input Lie generators by $a,b\ne0$ multiplies $L_r$ by $a^{r-1}b$. A quantity invariant under both rescalings is

$$
 \frac{L_1L_3}{L_2^2}=\frac43
 =\frac{(0-2)(1-3)}{(0-3)(1-2)} .
$$

The last expression is an ordered cross-ratio of the four depth-three branch labels below. For $s=-1$ this equality is equivalent to $t=10$. It relates a low-order jet to a particular cross-ratio. The associated Legendre $j$ is $35152/9$.

## 2. The algebraic function before extracting the coefficient

Fix $r\ge1$, put $k=r+1$ and take the original grid from [the selection rule](../fourth/README.md).

$$
 A_i+xA_i(k-A_i)=i,\quad A_i(0)=i,\quad
 D_i=(1+kx)^2-4ix,\qquad
 A_i=\frac{1+kx-\sqrt{D_i}}{2x}.
$$

Here the square roots have constant term one and $A_0=0$. Write

$$
 F_r=P_{G_r}(A_1,\ldots,A_r),\qquad L_r=[x^{r-1}]F_r .
$$

**Theorem.** The smooth projective complex curve $C_r$ with function field $\mathbb C(x,F_r)$ has

$$
 \boxed{\mathbb C(x,F_r)=\mathbb C(x,\sqrt{D_1},\ldots,\sqrt{D_r}),\qquad
 [\mathbb C(x,F_r):\mathbb C(x)]=2^r,\qquad
 g(C_r)=1+2^{r-1}(r-2).}
$$

A nonconstant map from $C_r$ to an elliptic curve with complex multiplication exists **exactly for $r\ge5$**. One can choose a target with $j=1728$ at every such depth. For the unscaled grid with only labels $0,\ldots,r$ and no extra square root for $k$, the corresponding threshold is $r=6$.

The assertion concerns the full algebraic function used to define the coefficient. The extraction $[x^{r-1}]$ returns a rational number and need not retain the geometry of the full function. The theorem gives no prime-counting law and makes no assertion of modularity of $W$.

To see the two base fields, put

$$
 u=\frac{(1+kx)^2}{4x},\quad z_i^2=u-i,\quad
 z_0=\frac{1+kx}{2\sqrt x},\quad z_k=\frac{1-kx}{2\sqrt x}.
$$

For $1\le i\le r$ choose $z_i=\sqrt{D_i}/(2\sqrt x)$. Then $A_i=(z_0-z_i)/\sqrt x$. By homogeneity of degree $2k$,

$$
 x^k F_r=\Phi_r=P_{G_r}(z_0-z_1,\ldots,z_0-z_r)
 =\sum_{\substack{S\subseteq\{0,\ldots,r\}\\ |S|\ {\rm even}}} c_{r,S}(u)z_S,
 \qquad z_S=\prod_{i\in S}z_i .
 \tag{1}
$$

The coefficients are polynomials of degree at most $k-|S|/2$ obtained by replacing $z_i^2$ by $u-i$. The square classes of $u-i$ are independent over $\mathbb C(u)$ by their distinct simple zeros. The products $z_S$ form a basis of the multiquadratic extension, and the products of even size form a basis of its subfield fixed by simultaneous negation.

For $m\ge1$ write $K_m=\mathbb C(u,z_0z_1,\ldots,z_0z_m)$. Thus $[K_m:\mathbb C(u)]=2^m$. The extra generator for the original grid satisfies

$$
 z_0z_k=\frac{1-k^2x^2}{4x},\quad
 k^2x=2u-k-2z_0z_k,\quad
 4x z_0z_i=(1+kx)\sqrt{D_i}.
$$

In particular $\mathbb C(x)=\mathbb C(u,z_0z_k)$ and $\mathbb C(x,\sqrt{D_1},\ldots,\sqrt{D_r})=K_k$. We next prove $\mathbb C(u,\Phi_r)=K_r$.

## 3. Why the single bracket generates the full field

The key coefficient for $r\ge3$ and $1\le j<r$ is

$$
 \boxed{[u^{r-1}]c_{r,\{0,j\}}=(-1)^j\,2^{r+2}(r+1)\binom{r-2}{j-1}.}
 \tag{2}
$$

Moreover $\deg c_{r,\{0,j\}}=r-1$. Reversal of all labels multiplies the grid polynomial by $(-1)^{r-1}$ and replaces $u$ in the square relations by $r-u$ up to a common change $z_i\mapsto \mathrm i z_{r-i}$. Consequently all coefficients $c_{r,\{j,r\}}$ for $1\le j<r$ are nonzero too. These pairs form a connected graph on $0,\ldots,r$. Any sign change fixing (1) must preserve each nonzero basis term, hence has equal signs on every vertex. It acts trivially on $K_r$. Galois correspondence now gives $\mathbb C(u,\Phi_r)=K_r$. For $r=1$ the coefficient of $z_0 z_1$ in $(z_0-z_1)^4$ is $-4(2u-1)$. For $r=2$ the coefficients of $z_0z_1$ and $z_1z_2$ are $-2(8u-19)$ and $-2(8u+3)$. This covers all $r$.

Adjoining $x$ gives the asserted field $K_k$ over $\mathbb C(x)$. The $r$ polynomials $D_i$ have simple roots and pairwise disjoint root sets since $1\le i<k$. At each of the $2r$ finite branch points the ramification index is two. Infinity is unramified. Riemann–Hurwitz gives $2g-2=2^r(r-2)$.

### 3.1. Linearizing the cyclic deletion

For the proof of (2), use an ordered list $v=(v_0,\ldots,v_r)$ of labels. Write $Q_{ab}=(z_a-z_b)^2$. Let $\Phi_1(v)=Q_{v_0v_1}^2$. The original [interval recursion](../fourth/intervals.md), at $p=0$ with the one extra derivative expanded, is the cyclic deletion

$$
 \Phi_r(v)=\sum_{a=0}^r (Q_{v_{a-1},v_a}-Q_{v_a,v_{a+1}})
             \Phi_{r-1}(v\setminus v_a).
 \tag{3}
$$

Neighbors are cyclic and deletion preserves the order of the remaining list. This also proves cyclic invariance and the reversal sign by induction. Replacing the seed by $Q_{v_0v_1}$ gives zero at depth two by cancellation of the three products and hence at every higher depth. Thus for $r\ge2$ we may use $Q^2-4uQ$ as seed.

Use independent signs $s_i^2=1$ at the positions of the list and expand $z_{v_i}=s_i\sqrt u(1-v_i/(2u)+O(u^{-2}))$ at infinity. The squared gap is

$$
 Q_{v_i,v_j}=(2u-v_i-v_j)(1-s_i s_j)+O(1/u).
$$

The new seed has leading part $-4u(v_0+v_1)(1-s_0s_1)$. The common expansion for $r\ge2$ is

$$
 \Phi_r(v)=-4\cdot 2^{r-1}u^r C_r^*(v,s)+O(u^{r-1}),
$$

where $C_1^*=(v_0+v_1)(1-s_0s_1)$ and

$$
 C_r^*=\sum_{a=0}^r s_a(s_{a+1}-s_{a-1}) C_{r-1}^*(v\setminus v_a,s\setminus s_a).
 \tag{4}
$$

Here $s\setminus s_a$ means deletion at position $a$. The coefficient of the constant sign character is zero for $r\ge2$ because each term contains the deleted sign exactly once. The functions $C_r^*$ are linear in the labels. For $r\ge2$ they are invariant under adding a common constant to all labels by the same seed cancellation. The expansion also shows that $\deg c_{r,S}\le r-|S|/2$ for $r\ge2$ by independence of the sign characters at order $u^{r+1}$. In particular (2) is determined by the leading term just computed.

### 3.2. Two endpoint calculations

For $r\ge2$ and $1\le j\le r$ put

$$
 B_{r,j}(v)=\tfrac12[s_0s_j]C_r^*(v,s)=\sum_{\ell=0}^r b_{r,j,\ell}v_\ell .
$$

The bracket here extracts a character in the algebra $s_i^2=1$. The base values are $B_{2,1}=v_1-v_0$ and $B_{2,2}=v_0-v_2$. For $r\ge3$ only deletions at $0$ or $j$ contribute. In the following recursion abbreviate $B_{r-1,h}$ by $B_h$. Arguments list the labels in order.

$$
\begin{aligned}
 B_{r,j}(v)
 &=\mathbf1_{j>1} B_{j-1}(v_1,\ldots,v_r)
   -\mathbf1_{j<r} B_j(v_r,v_1,\ldots,v_{r-1})\\
 &\quad +\mathbf1_{j<r} B_j(v\setminus v_j)
   -\mathbf1_{j>1} B_{j-1}(v\setminus v_j).
\end{aligned}
\tag{5}
$$

The rotated argument uses cyclic invariance. The omitted terms with coinciding positions would use the zero constant character. Write $a_{r,j}=b_{r,j,0}$ and $d_{r,j}=\sum_{\ell=0}^j b_{r,j,\ell}$ and set out-of-range values to zero. Comparing the coefficient of $v_0$ in (5) gives $a_{r,j}=a_{r-1,j}-a_{r-1,j-1}$. Reflection interchanging 0 and $j$ on the cycle gives

$$
 a_{r,j}=(-1)^j\binom{r-1}{j-1},\qquad b_{r,j,j}=(-1)^{r-1}a_{r,j}.
$$

Using the indicator vector of positions $0,\ldots,j$ as input in (5) gives $d_{r,j}=a_{r-1,j}-b_{r-1,j,j}$ for $j<r$. For $j=r$ the sum is zero by translation invariance. Hence for $r\ge3$,

$$
 d_{r,j}=(1-(-1)^r)(-1)^j\binom{r-2}{j-1}.
$$

Pascal's identity yields $d_{r,j}-d_{r,j-1}=a_{r,j}+b_{r,j,j}$, also valid at $r=2$ by direct inspection.

Finally take $v_\ell=\ell$, $j<r$. The first argument in (5) is a uniform shift of the standard list of length $r$. The rotated argument differs from it at index zero by $r$. Deleting $j$ increases all positions starting at $j$ by one. The standard-list values cancel and (5) becomes

$$
\begin{aligned}
 B_{r,j}(0,\ldots,r)
 &=-r a_{r-1,j}+\sum_{\ell=j}^{r-1}
         (b_{r-1,j,\ell}-b_{r-1,j-1,\ell})\\
 &=-r a_{r-1,j}-d_{r-1,j}+b_{r-1,j,j}+d_{r-1,j-1}\\
 &=-(r+1)a_{r-1,j}.
\end{aligned}
$$

The out-of-range $b$ terms are zero. The sign coefficient is twice this value. Multiplication by $-4\cdot2^{r-1}$ proves (2).

## 4. The first CM quotient

We use smooth projective models over $\mathbb C$. For a double cover branched at $a<b<c<d$ let $\lambda=(a-c)(b-d)/((a-d)(b-c))>1$. Its elliptic invariant is

$$
 J(\lambda)=256\,\frac{(\lambda^2-\lambda+1)^3}{\lambda^2(\lambda-1)^2}.
$$

For rational branch points, CM holds exactly for $\lambda=2$ in this ordering. Indeed, writing $\lambda=p/q$ in lowest terms, integrality of

$$
 256\,\frac{(p^2-pq+q^2)^3}{p^2q^2(p-q)^2}
$$

requires $p,q,p-q$ to be powers of two because each is coprime to $p^2-pq+q^2$. Pairwise coprimality then gives $p=2,q=1$. We used the theorem that complex multiplication implies algebraic integrality of $j$. Conversely, at $\lambda=2$ translating the Legendre cubic gives $Y^2=X^3-X$ with automorphism $(X,Y)\mapsto(-X,\mathrm iY)$ and $j=1728$.

Consider the curve with field $K_m$. Its Galois group over $\mathbb C(u)$ has exponent two. If a nonconstant morphism $f$ to any elliptic curve exists, one of the group sums

$$
 f_\chi=\sum_g\chi(g)\,(f\circ g)
$$

is nonconstant, since summing over all characters gives the group order times $f$. The trivial character factors through the projective line, so a nontrivial character works. Its sum descends through the fixed field of $\ker\chi$, of the form

$$
 y^2=\prod_{j\in S}(u-j),\qquad
 \varnothing\ne S\subseteq\{0,\ldots,m\},\qquad |S|\ {\rm even}.
$$

These are all the characters by the square-class basis. Size two gives genus zero. At size four a nonconstant map to a CM elliptic curve requires a CM source, because after translating origins it is an isogeny and the rational endomorphism algebras are isomorphic. Equivalently over $\mathbb C$, isogenous period lattices are commensurable up to a homothety.

Among $0,\ldots,5$ there is no four-element subset with $\lambda=2$. To check this, translate the first point to zero and solve $d=bc/(2b-c)$, where $0<b<c<2b$ and $d>c$. For $d\le6$ the only possibilities are $(b,c,d)=(2,3,6),(3,4,6)$. Indeed $b=1$ is impossible, $b=2,3$ give these cases by substitution, and $b\ge4$ gives $d\ge b(b+1)/(b-1)>6$.

For $m=5$ the remaining possible character has all six labels. Its curve becomes, up to constant scaling and $v=2u-5$,

$$
 Y^2=(v^2-1)(v^2-9)(v^2-25).
$$

The involutions $(v,Y)\mapsto(-v,Y)$ and $(v,Y)\mapsto(-v,-Y)$ give elliptic quotients with branch sets $(1,9,25,\infty)$ and $(0,1,9,25)$ in $v^2$. Their cross-ratios are $3/2$ and $27/25$, respectively. Neither gives CM. Any nonconstant map to an elliptic curve would induce one from one of these two quotients. Apply the same character sums to the group of the two sign changes. The other quotients are rational, including the quotient by the hyperelliptic involution.

This excludes every CM elliptic target for $m\le5$. For $m\ge6$, $K_m$ contains the field of each of the two harmonic quartics with branch sets $(0,2,3,6)$ and $(0,3,4,6)$. The field inclusions induce nonconstant maps. Since $C_r$ has field $K_{r+1}$, the threshold is $r=5$. Before adjoining $x$, $\mathbb C(u,\Phi_r)=K_r$ gives the threshold $r=6$.

## 5. The two coordinate systems at depth five

For $r=5$, $k=6$, in (1) the two characters $S=(2,3),(3,4)$ have

$$
\begin{aligned}
 c_{5,\{2,3\}}&=-96(2u-5)(16u^2-80u-13),\\
 c_{5,\{3,4\}}&=-96(16u^4-160u^3+314u^2+458u-1093).
\end{aligned}
$$

Multiplying $z_i z_j$ by the rational function of $x$ given by $z_0z_6$ gives $z_0z_i z_j z_6$. Thus the harmonic target has $j=1728$ in the $u$-coordinate. The double cover in the $x$-coordinate with field $\mathbb C(x,z_i z_j)$ is a different elliptic curve. In fact

$$
 X=(u-k)/u=T^2,\qquad T=(1-kx)/(1+kx),\qquad
 a=(i-k)/i,\quad b=(j-k)/j .
$$

After rescaling, the source has $V^2=(T^2-a)(T^2-b)$ and maps to $Y^2=X(X-a)(X-b)$ by $(X,Y)=(T^2,TV)$. This has degree two. In either of these cases $a/b=2$. Normalizing the four source branch points to $\pm1,\pm\sqrt 2$ gives cross-ratio $17+12\sqrt2$ and $j=287496=66^3$. The target has cross-ratio two. Both elliptic curves have complex multiplication. Their $j$ values differ.

### Exact contributions in the chosen expansion

Define $M_{r,S}$ as the Laurent coefficient $[x^{r-1}]$ of the individual term $x^{-k}c_{r,S}(u(x))z_S(x)$ of (1), using the prescribed branch at $x=0$. With $c_{r,S}(u)=\sum_d c_d u^d$ and $a=|S|/2$ one obtains

$$
 M_{r,S}=[x^{3r+1}]\sum_d
 \frac{c_d\,x^{k-a-d}(1+kx)^{2d}}{4^{a+d}}
 \sqrt{\prod_{j\in S}D_j(x)} .
$$

This follows by multiplying each term in $F_r$ by $x^{2k}$, so no negative powers are needed. The square root in this display has constant term one.

| $r$ | $S$ | $M_{r,S}$ | $L_r$ after summing all terms |
| ---: | --- | ---: | ---: |
| 3 | $(0,1,2,3)$ | 81,920 | 1,728 |
| 5 | $(2,3)$ | 1,935,402,480 | 35,500,032 |
| 5 | $(3,4)$ | −32,175,457,296 | 35,500,032 |
| 6 | $(0,2,3,6)$ | 767,699,989,483,648 | 4,090,576,896 |
| 6 | $(0,3,4,6)$ | 645,404,871,593,568 | 4,090,576,896 |

These are exact contributions in a specified basis and coordinate. The individual Laurent poles cancel in the total. A coefficient of an algebraic function need not be a period of the elliptic curve, nor does the presence of CM force CM behavior of the sequence of prime tests.

[grid.py](grid.py) uses integer square-class multiplication, exact interpolation through the degree bound of (1), and rational coefficient extraction. The total through depth six is checked against a separate integer interval recurrence. Formula (2) is tested using the original grid through depth six and the linearized deletion through depth 64. Run Python 3.10 or later with assertions enabled and compare with [grid.txt](grid.txt).

### Standard facts used

* G. Megyesi, [The $j$-invariant of an elliptic curve](https://personalpages.manchester.ac.uk/staff/gabor.megyesi/teaching/math32062/j-inv.pdf), Legendre formula.
* A. V. Sutherland, [MIT 18.783, Lecture 21, The Hilbert class polynomial](https://math.mit.edu/classes/18.783/2015/LectureNotes21.pdf), integrality of CM invariants.
