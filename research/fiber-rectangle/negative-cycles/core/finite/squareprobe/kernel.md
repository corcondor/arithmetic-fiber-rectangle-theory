# Which positive T-join probes survive the single bracket?

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
Shibahara proposed the use of Hamming distance and shared triangles, and
asked whether one could carry a positive measure through the specified
motivic cut to settle the equal-weight conjecture. We give a positive
averaging formula, prove cancellation of signs in this formula for **every**
depth, and exhibit a transverse measurement that always survives.

## 1. Setting and input from the mixed-moment paper

Let $m\ge2$, $k=m+1$, $d=2m+1$, $h=2d$ and
$G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ in the conventions of
[the mixed-moment paper](../momenttransfer/Positive_moments.pdf).
The $X_i$ are the centered internal coordinates of its standard model.
For a uniform permutation $\pi$ of $N$ labels and independent mean-one
exponentials $U_t$ they can be written
$$
 X_{\pi(i)}=\sum_{t=i}^{N-1}U_t/t-\sum_{t=1}^{i-1}U_t/(N-t).
$$
We use only $X_1,\ldots,X_k$. For finite $N>k$ their law has full support
on $\mathbb R^k$. Indeed the ordered gaps have positive densities, every
ordering occurs, and projection of the zero-sum hyperplane onto the
first $k$ coordinates is surjective. Thus the expectation of any
nonzero polynomial square in these coordinates is strictly positive.

Write $\Lambda f=\Pi_m\mathbb E f(X)$, where $\Pi_m$ first takes order
$N^{-m}$ in the prescribed motivic expansion, then pairs weight $3m+2$,
depth $m$ with $G_m$. This is a linear functional on polynomials of
degree $h$ with rational coefficients. We extend it to real polynomial
parameters by linearity **after** extraction. It is not an operation on
arbitrary real numbers. We use the [specified lift](../momenttransfer/centered.md)
and assume no injectivity of the period map.

Use $D_m=2^{2m+1}m^2(m-1)!$, $\sigma=(-1)^{m+1}$,
$C_m=(2m-3)!!$ and $a_m=L_m/4^{m-1}$. Equations (8) and the all-label
divisibility in the mixed-moment paper give
$$
 Q_m(c)=\frac{\Lambda(c\cdot X)^h}{h!}
    =\sigma D_m \left(\prod_{i=1}^k c_i^2\right)\mathcal P_m(c),
 \qquad \mathcal P_m(\mathbf1)=a_m.                             \tag{1}
$$
Here $\mathcal P_m$ is symmetric homogeneous of degree $2m$,
$P_m(t)=\mathcal P_m(t,1^m)=\sigma V_m(t)$, and
$\mathcal P_m(1,0^m)=C_m$. In particular
$$
 \Lambda X^\alpha=0\quad\text{if }|\alpha|=h
                 \text{ and any }\alpha_i<2.                    \tag{2}
$$
Zeros among the arguments of $\mathcal P_m$ always refer to the
polynomial **after** removing the square factors. $Q_m$ itself vanishes
on these faces. We write $1^j$ for $j$ equal entries.

For clarity about the finite graph, an edge $e=ij$ reads $w_iw_j$.
The product over $A$ is $\prod_{i\in\partial A}w_i$. For the one-row
deletion contrast $\Delta n(w)=b\prod_i w_i$, the unscaled difference
of any column probe is $b2^h$ times its full Walsh coefficient.
Every $T$-join with $\partial A=[h]$ gives the same character.
The inclusion-minimal such sets are the odd forests. The ones of
minimum cardinality on the complete row graph are the perfect matchings.
See [Odd forests and brackets](../hamming/Odd_forests_and_brackets.pdf).
This distinction is relevant even at four rows, where a three-edge
star is minimal and a two-edge matching is minimum.

## 2. A positive kernel with the exact equal-weight average

For $u\in\mathbb R^k$ define the degree-$d$ polynomial in the coordinates
$$
        F_u(X)=X_1\cdots X_k (u\cdot X)^m,\qquad
        W_m(u)=\frac{\sigma}{(2m)!\,D_m}\Lambda(F_u^2).
$$
The following identity answers one version of the transfer question:
$$
 \boxed{\displaystyle
    \frac{L_m}{4^{m-1}}
      =\int_{[0,1]^k}W_m(t)\prod_{i=1}^k(1-t_i)\,dt_i .}          \tag{3}
$$
More generally the integral with $W_m(c_1t_1,\ldots,c_kt_k)$ is
$\mathcal P_m(c)$. This is $2^{-k}$ times an expectation for independent
$\mathrm{Beta}(1,2)$ variables. There is no missing $2^k$.

Indeed apply $\partial_1^2\cdots\partial_k^2$ to (1). The left side
becomes $\Lambda(F_c^2)/(2m)!$. It follows that
$$
     W_m(c)=\partial_1^2\cdots\partial_k^2
            \left(\prod_i c_i^2\,\mathcal P_m(c)\right).
$$
Integration in each argument reverses this operation since
$\int_0^1 t^j(1-t)\,dt=1/((j+1)(j+2))$. The integrals here act on a fixed
polynomial, so no limit is exchanged with an integral of remainders.

**Where the T-join is used.** Put $X_i$ twice each, and $u\cdot X$ a
further $2m$ times, in a list $\ell_1,\ldots,\ell_h$. Take the full Walsh
coefficient of $\mathbb E\exp(z\sum_i w_i\ell_i)$. Independently summing
each sign gives
$$
      \mathbb E\left[\prod_{i=1}^k\sinh^2(zX_i)\,
                            \sinh^{2m}(z\,u\cdot X)\right].
$$
The $z^h$ coefficient is precisely $\mathbb E F_u^2$. It is strictly
positive for finite $N>k$ and $u\ne0$. This construction uses linear
probes of the standard positions. The [signed-table realization](spin.md)
implements its cut using several columns and a matching of the rows. It does not identify this experiment
with adding a single antipodal pair to a spin table. In the latter
experiment the corresponding two-label cut is zero for $m\ge2$.
If row signs are prescribed, their product multiplies the full
coefficient and can be restored as an overall sign.

## 3. A strict opposite sign on the two-coordinate face

We prove the following all-depth inequality:
$$
 \boxed{\displaystyle
 \mathcal P_m(1,1,0^{m-1})
 \ \le\ \frac{C_{m-1}}m(8m-8-4^m)<0 .}                          \tag{4}
$$
Since $\mathcal P_m(1,0^m)=C_m>0$, **both signs occur** for the projected
moment with strictly positive marks. The same is true of $W_m$ by (3):
the first axis has positive values while the integral on the two-coordinate
face is negative. Continuity moves both signs to open subsets of the
positive orthant. Homogeneity puts such subsets inside every box
$\prod_i(0,c_i)$ with $c_i>0$. In particular no constant sign, even one
depending on $m$, can turn (3) into an integral of a one-sign function.
This conclusion concerns the stated kernel and projection. Other integral
representations are not excluded.

### 3.1. Conventions for the recursion

Use [the half-bracket](../adjacent/reflection.md), with $e(x,q)=p^x v^{2q}$,
$$
 \partial^2 e(x,q)=x^2e(x,q+1),\qquad
 [e(x,q),e(y,r)]=(xr-yq)e(x+y,q+r+1).
$$
Regard $G_1(U)=\partial^4U$, $A(U)=\partial^2 U$ and iterate
$$
 G_{n+1}=G'_n\big[[A,U]\big]-\partial^2[G_n,U]+[G_n,A].
$$
Let $\mathcal F_n$ denote the scalar from
$[z_1\cdots z_n]G_n(\sum_i z_i e(x_i,q_i))$ with its final basis symbol
suppressed. This symbol is $e(\sum x_i,2n+\sum q_i)$. If $x_i=q_i=0$, the corresponding input is central and killed by
every positive derivative. Thus at $q_i=0$ for all $i$, $\prod x_i$
divides $\mathcal F_n$. Relation (8) of the mixed-moment paper reads
$$
 (\textstyle\sum c_i)\mathcal P_m(c)
       =\frac{1}{m!}\sum_i
         \frac{\mathcal F_m((c_j,0)_{j\ne i})}{\prod_{j\ne i}c_j}.       \tag{5}
$$
There are $m-1$ brackets inside $G_m$, so the symbol used there equals
$2^{m-1}\mathcal F_m$ in the present convention. This accounts for the
constant in (5).

### 3.2. Letting all but two frequencies tend to zero

With $j$ distinguished labels let $B_n$ be the coefficient obtained from
$\mathcal F_n$ by filling the remaining $n-j$ slots with $(\lambda,0)$,
dividing by $(n-j)!\lambda^{n-j}$, and evaluating at $\lambda=0$.
Set it to zero for $j>n$. For no distinguished labels the answer is zero
by homogeneity. For one label $(x,q)$ the answer is $C_n x^{2n+2}$.
One can see this directly: in the step $n\to n+1$ an external small label
contributes $x^2(2n+q)$ and the merger with a small label contributes
$-x^2(q+1)$ with the exponent of the active label increased by two.
The induction starts at $x^4$ and the net multiplier is $(2n-1)x^2$.

For two labels $(1,q),(1,r)$ the result depends only on $S=q+r$. Write
it as $B_n(S)$. Then $B_1(S)=0$ and
$$
 \begin{aligned}
    B_{n+1}(S)&=u_n+(8n+4S)B_n(S)-(S+2)B_n(S+2),\\
    u_n&=C_n(12n+2-8\cdot4^n).                                    \tag{6}
 \end{aligned}
$$
Here is a derivation including all surviving terms. In the last two
terms of the recursion an external label $(x,q)$ and the remaining
symbol $e(y,b)$ give
$$
     x^2\{y(q+1)-xb\}-(x+y)^2(yq-xb).
$$
An ordered merger in the first term, with $(x,q)$ in $A$ and $(z,r)$ in
$U$, gives $x^2(xr-z(q+1))$ and replaces those labels by $(x+z,q+r+2)$.
The factorial in $B_n$ cancels the number of choices of a small label.
A small external frequency thus gives $4(2n+S)B_n(S)$. The two mergers
with a small $U$ give $-(S+2)B_n(S+2)$. A small frequency in $A$ contributes
zero in the limit by its square factor (when both are small the merged
frequency supplies a further factor). The two choices of an external
active label contribute a total $(12n+2)C_n$, since with the first
external the multiplier is $1-3q+3(2n+r)$. Merging the two active labels
in both orders gives $-2C_n2^{2n+2}$. This proves (6), including the
independence from $q-r$.

In (5) a deleted active label gives $(m-1)!C_m$ and there are two choices.
Deleting a small label gives $(m-2)!B_m(0)$ with $m-1$ choices. Hence
$$
             \mathcal P_m(1,1,0^{m-1})=\frac{2C_m+B_m(0)}{2m}.     \tag{7}
$$

### 3.3. Why the signs cannot cancel in (6)

Use $z=(S+2)/2$ and the rising basis
$z^{\overline j}=z(z+1)\cdots(z+j-1)$, with constant term for $j=0$.
If $B_n(S)=\sum_{j=0}^{n-2} b_{n,j}z^{\overline j}$, then
$$
 b_{n+1,j}=u_n\mathbf1_{j=0}+8(n-1-j)b_{n,j}+6 b_{n,j-1},           \tag{8}
$$
where missing entries are zero. Indeed $z(z+1)^{\overline j}=
z^{\overline{j+1}}$ and $z z^{\overline j}=z^{\overline{j+1}}-jz^{\overline j}$.
All entries on their support are strictly negative, by induction from
$u_n<0$ and the nonnegative multipliers on the support. At $S=0$ the
basis values are $j!$, so $B_m(0)\le u_{m-1}$. Substitute this and
$C_m=(2m-3)C_{m-1}$ in (7) to obtain (4). For $m=2,3,4,5$ the left side
of (4) is $-4,-58,-2241/2,-144858/5$.

For example the intermediate value theorem now guarantees an exact
cancellation at some strictly positive unequal choice of marks at **each**
depth: take a short perturbation of the two endpoints to interior points
with the same signs and join them along a segment with rational endpoints.
The segment can be chosen to keep the first coordinate larger than the
third. Some real algebraic parameter on it is a root. This conclusion
does not decide what happens at the equal mark.
