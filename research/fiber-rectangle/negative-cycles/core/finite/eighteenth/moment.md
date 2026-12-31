# The full grid never vanishes identically, and a signed moment for its first coefficient

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. Unrefereed.

Set $G_r=\operatorname{ad}_{\sigma_3}^{r-1}\sigma_5$. Use the [grid and selection rule](../fourth/README.md)
$$
 A_i+x A_i(r+1-A_i)=i,\quad A_i(0)=i,\qquad
 F_r(x)=P_{G_r}(A_1,\ldots,A_r),\quad L_r=[x^{r-1}]F_r(x).
$$
Here $L_r$ is $L_r(1)$ in the [ODE deformation](../sixteenth/norms.md). The variable $x$ belongs to the **grid**, not to that deformation.

**Theorem.** At every depth $r\ge2$, $F_r$ is a nonzero formal series and its order $d_r$ satisfies
$$
 r-1\le d_r\le r2^r-2r-1,\qquad d_r\equiv r-1\pmod2 .
$$
The same statements hold after reduction modulo **any prime $p>r+1$**. At $r=1$ we have $F_1=A_1^4$ and $L_1=1$. The single-word conjecture is precisely $d_r=r-1$ in characteristic zero. The theorem still allows the first coefficient to vanish. It makes no claim that a later coefficient detects the same physical correction.

## 1. A different branch of the square roots

On a list $s=(a,b,\ldots,c,d)$ of at least three indices, define $H(s)$ by the [interval recursion](../fourth/intervals.md) written on a single path:
$$
\begin{aligned}
 H(s)&=(Q_{cd}-Q_{ad})H(s\setminus d)
       +(Q_{ad}-Q_{ab})H(s\setminus a)\\
 &\quad+\sum_{i\ {\rm internal}}(Q_{i^-i}-Q_{ii^+})H(s\setminus i).
\end{aligned}
$$
Here $i^\pm$ are the neighbors in the list. On two indices set $H(i,j)=Q_{ij}^2$. For $Q_{ij}=(Y_i-Y_j)^2$ and $Y_0=0$, $H(0,\ldots,r)=P_{G_r}(Y_1,\ldots,Y_r)$. Indeed the internal terms differentiate one path edge by $D_A$, and the two endpoint terms combine $-A([C,U])+[C,A(U)]$ in the interval formula. This is homogeneous of degree $r+1$ in the $Q$ entries. Reflection of the list multiplies the result by $(-1)^{r-1}$ by induction, since each displayed difference changes sign.

Put $Y_i-\lambda Y_i^2=i$ with $Y_i(0)=i$. Then $A_i(x)=Y_i(x/(1+(r+1)x)^2)/(1+(r+1)x)$, so the two grids give identical orders and leading coefficients. Take $\lambda=1/(4u)$ and
$$
 J_r(u)=P_{G_r}\big((\sqrt u-\sqrt{u-i})_{i=1}^r\big)
       =(2\sqrt u)^{-2r-2}P_{G_r}(Y_1,\ldots,Y_r).
$$
Thus the principal series has order $r+1+d_r$ in $1/u$, provisionally allowing infinity. The lower bound follows from the [interval cancellation](../fourth/intervals.md), an integer identity, and
$$
 J_r(u)=\frac{L_r}{16^r u^{2r}}+O(u^{-2r-1}).
$$
Moreover $J_r(r-u)=J_r(u)$: each squared difference becomes minus the reflected squared difference, giving $(-1)^{r+1}(-1)^{r-1}=1$. This identity is also formal at infinity by expanding every radical as $\sqrt{u}\sqrt{1-i/u}$. Thus the order at infinity, if finite, is even.

In characteristic zero or $p>r+1$, the $r+1$ polynomials $u-i$ have independent square classes in the rational function field, by their distinct simple zeros. Hence all separate changes of signs are automorphisms in the multiquadratic extension. Change only the sign for $i=1$. More generally, on any sign pattern $\epsilon_i$, write $\sigma_{ij}=1$ if the signs differ, 0 otherwise. Divide each $Q$ by $4u$. The resulting entries are
$$
 q_{ij}=\frac{(\epsilon_i\sqrt{u-i}-\epsilon_j\sqrt{u-j})^2}{4u}
       =\sigma_{ij}\left(1-\frac{i+j}{2u}\right)+O(u^{-2}).
$$
For $r\ge2$ the seed $q_{ij}^2$ may be replaced by $q_{ij}^2-q_{ij}$, since the seed $q_{ij}$ itself gives zero on every triple by direct substitution, and the recurrence is linear in the seed. The new seed starts with $-(i+j)\sigma_{ij}/(2u)$. Consequently every branch is $O(u^r)$, with coefficient of $u^r$ given by $-2\cdot4^r$ times the recurrence using $Q=\sigma$ and seed $(i+j)\sigma_{ij}$.

With the single flip at 1, this last recurrence is $-2$ for $r=2$ and $-(r+1)$ for all $r\ge3$. Here are the details. On a list with just the first sign different, the recurrence subtracts the list omitting its last index from the list omitting its second index. Thus with $n$ edges it is the $(n-1)$st forward difference of the list of seed values from the first index to each later one. For an equally spaced tail this vanishes when $n\ge3$. On $(0,1,k,k+1,\ldots,r)$ with only 1 negative and $k\le r-1$, the recurrence retains the list omitting $k$ and subtracts the list omitting 0. The latter has value zero while $k\le r-2$. On the last four indices $(0,1,r-1,r)$ we get $-r-1$ from the two triples, with values $-r$ and 1. The case $r=2$ is a direct triple evaluation.

This leading coefficient of the flipped branch is a unit in each stated characteristic, so the original branch is nonzero. Take the product of the $2^r$ branches with $\epsilon_0=1$. Simultaneous reversal of all signs fixes every $Q$, so this product is invariant under every sign change. It is a nonzero polynomial in $u$, since its factors are integral over the polynomial ring. Its order at infinity is at most zero, while it is at least $r+1+d_r-r(2^r-1)$. This proves the upper bound.


## 2. A signed moment and a limit of sign arguments

Use complex principal square roots. The function $J_r$ is holomorphic off $[0,r]$ because to the left of zero all signs change together. It is bounded at every branch point. Set $\rho_r(t)=-\operatorname{Im}J_r(t+i0)/\pi$. Reflection gives $\rho_r(r-t)=-\rho_r(t)$. Shrinking the Cauchy contour around the cut and expanding at infinity gives
$$
 J_r(u)=\int_0^r\frac{\rho_r(t)}{u-t}\,dt,\qquad
 \int_0^r t^k\rho_r(t)\,dt=
 \begin{cases}
 0 & 0\le k<2r-1,\\
 L_r/16^r & k=2r-1 .
 \end{cases}
$$
If the continuous density had exactly $2r-1$ sign changes, the monic polynomial with these roots times the density would have fixed sign and nonzero integral, proving $L_r\ne0$. This strategy does not apply uniformly. At $r=4$, the imaginary parts on the upper rim at $t=1/5,1/2,1,7/5,9/5$ belong respectively to
$$
 [1,2],\ [-5,-4],\ [183,184],\ [-65,-64],\ [104,105].
$$
Reflection gives at least nine sign changes, exceeding the minimum seven, although $L_4=144000$. For exact enclosures at $t=n/10$ multiply each radical by $\sqrt{10}\cdot10^{12}$ and bound its nonzero real or imaginary part by consecutive integers via integer square root. Apply the interval recursion in integer boxes and undo the tenth power of this scaling. The [script](moment.py) also checks the series by Catalan coefficients through depth ten and the flipped variation through fourteen. Run with standard Python 3 and assertions enabled:

~~~sh
python3 -B moment.py | diff -u moment.txt -
~~~

## 3. Semicircle averages of order $r-1$

Each gap has a positive representation
$$
 Q_{ij}(u)=\frac{2}{\pi}\int_i^j\frac{\sqrt{(t-i)(j-t)}}{u-t}\,dt
 =\frac{(j-i)^2}{4}\,\mathbb E\frac{1}{u-X_{ij}},
$$
by its boundary jump and decay at infinity. Here $X_{ij}=i+(j-i)B$, $B\sim\operatorname{Beta}(3/2,3/2)$. Expand the interval recursion as $\sum_\Gamma c_\Gamma\prod_{e\in\Gamma}Q_e$ over multisets of $r+1$ gaps. For each occurrence $e=(i,j)$ take an independent $X_e$. Independently take $S$ uniform on the simplex $\sum S_e=1,\ S_e\ge0$. Define a signed measure
$$
 \nu_r=\sum_\Gamma c_\Gamma\left(\prod_{(i,j)\in\Gamma}(j-i)^2\right)
 \operatorname{Law}\left(\sum_{e\in\Gamma}S_e X_e\right).
$$
For real $u>r$ multiply the Laplace integrals of $1/(u-X_e)$ and use the sum of their integration variables and the proportions as new coordinates. The Jacobian is the $r$th power of the sum. Its integral produces the factor $r!$ giving normalized simplex measure. Thus
$$
 J_r(u)=4^{-r-1}\int_0^r\frac{d\nu_r(t)}{(u-t)^{r+1}} .
$$
Comparing powers of $u^{-1}$ gives zero moments through degree $r-2$ and
$$
 \boxed{L_r=4^{r-1}\binom{2r-1}{r-1}
 \int_0^r (t-r/2)^{r-1}\,d\nu_r(t).}
$$
The centering uses the lower vanishing moments. These auxiliary probability laws arise from the square-root grid; they do not describe particle positions in the tunneling model. Cancellation among the signed terms remains possible.


## 4. Exact radius and all finite branch points of the grid

**Corollary.** Over $\mathbb C$, the germ $F_r(x)$ has radius of convergence exactly $1/(r+1)$. All $2r$ points
$$
 x=\frac{\exp(\pm i\theta_j)}{r+1},\qquad
 \cos\theta_j=\frac{2j}{r+1}-1,\qquad 1\le j\le r,\quad 0<\theta_j<\pi
$$
are genuine branch points. In particular $\limsup_{n\to\infty}|[x^n]F_r|^{1/n}=r+1$ at every fixed $r$. This concerns the tail in the grid variable and does not imply nonvanishing at the single index $n=r-1$.

To see that any one radical can be detected, take $r\ge3$ and flip only index $j$, $1\le j\le r-1$. In the first variation of Section 1 let $V(a,b)$ be the value with $Q=\sigma$ and seed $(i+k)\sigma_{ik}$ on the list
$$
 (0,\ldots,a-1,\ \underline{j},\ r-b+1,\ldots,r),
 \qquad 1\le a\le j,\quad 1\le b\le r-j .
$$
The underlined position is the sole negative sign. The triple value is $V(1,1)=-r$. On the boundary $V(1,2)=-r-1$ and $V(2,1)=r+1$ when defined. For $b\ge3$, $V(1,b)=V(1,b-1)$ by the endpoint calculation in Section 1. Its reverse gives $V(a,1)=-V(a-1,1)$ for $a\ge3$. For $a,b\ge2$ only the two neighbors of the flipped coordinate contribute, so
$$
 V(a,b)=-V(a-1,b)+V(a,b-1).
$$
Pascal's rule now yields
$$
 V(j,r-j)=(-1)^j(r+1)\binom{r-2}{j-1}.
$$
Hence the flipped branch grows like a nonzero multiple of $u^r$, in contrast with the decaying original branch. For $r=2$ use Section 1 directly.

For $1\le j\le r$ write
$$
 \Delta_j=(1+(r+1)x)^2-4jx,\qquad
 A_j=\frac{1+(r+1)x-\sqrt{\Delta_j}}{2x}.
$$
The square roots are taken with value 1 at zero. Their simple roots are the displayed points and are distinct. The apparent singularity at zero is removable on the original branch. For $u=(1+(r+1)x)^2/(4x)$ we have
$$
 F_r(x)=x^{-r-1}J_r(u)
$$
by homogeneity. Continuing around just one of the two roots of $\Delta_j$ flips the corresponding radical of $J_r$. For $j=1,\ldots,r-1$ the continued germ therefore has a pole of order $2r+1$ at zero. For $j=r$, the same conclusion about **change of germ** follows by reflecting the grid of $J_r$ in $u=r/2$ if the flip at index 0 is known to change the germ. We justify this endpoint separately below.


Suppose the flip at 0 fixed $J_r$. Commuting it with the flip at 1 would give the same branch when flipping $\{0,1\}$ as when flipping $\{1\}$. In the former pattern there is only one transition. For such a pattern with two constant runs the first variation vanishes whenever both runs have at least two entries. Indeed, if the left run has at least two entries its contribution is the list omitting the first entry minus the list omitting the last entry of that run. On the right, if its length is at least two, the contribution is the list omitting the first entry of that run minus the list omitting the last entry. The seed, the sum of the two endpoint labels, is additive in the left and right labels. On expanding the recurrence each order of left and right operations therefore gives zero, since there must be a difference in each variable. Thus for $r\ge3$ the two branches have different coefficients of $u^r$. When $r=2$ the two first variations are $1$ and $-2$, respectively. This rules out invariance at 0, and by reflection at $r$. For $r=1$, $F_1=A_1^4$ changes under its only radical flip because the other solution has a pole at zero. All stated points are thus branch points. The radius and coefficient limit superior follow from holomorphy in the open disk and the Cauchy–Hadamard formula.

