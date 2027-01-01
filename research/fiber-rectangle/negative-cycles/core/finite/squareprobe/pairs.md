# How many variable column pairs detect the single bracket?

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
This answers a version of Shibahara's positivity question using only the
antipodal pairs already present in the original spin model.

## 1. A sharp threshold

Use $h=4m+2$ rows, $k=m+1$, $m\ge2$ and the standard parity background.
Choose $b$ independently variable pairs of opposite columns
$(w^{(i)},-w^{(i)})$. Use an odd number $N$ of columns, adding the all-minus
column and padding by opposite constant pairs as in [spin.md](spin.md).
Partition the rows into $b$ disjoint nonempty sets $B_i$ of even sizes
$\alpha_i$. At variable pair $i$, observe the product of the triangle
characters on a matching of $B_i$, or any edge set with boundary $B_i$.
With $d=h/2$ the sign-corrected response is
$$
   R_\alpha(N)=(-1)^d\,\mathbb E_w
       \left[\Gamma_N(T)\prod_{i=1}^b\prod_{j\in B_i}w_j^{(i)}\right].
$$
Thus we take one Walsh coefficient of the tunnelling amplitude. The
restriction on the boundary sets matters. They use each row once **across**
the pairs. Taking all rows in **each** pair experiments with a different
Taylor degree. We use the order $h+m$, weight $3m+2$, depth $m$
single-bracket cut $\mathscr D_m$ defined in [spin.md, §1](spin.md).

**Theorem.** Every $R_\alpha(N)$ above is strictly positive for finite $N$.
For fixed $m,b$, **there exists a partition** with
$\mathscr D_m R_\alpha\ne0$ if and only if
$$
               \boxed{\lceil(m+1)/2\rceil\le b\le m+1 .}         \tag{1}
$$
For $m\ge3$ one can obtain a strictly positive cut at **every**
$b$ in the interval except possibly $b=k$. The constructions at $b=k$
have sign $(-1)^{m+1}$. We do not assert that every partition in the
interval works. In particular $(8,2)$ at $m=2$ fails while $(6,4)$ works.

Example: at $m=3,h=14$ only **two** variable pairs are needed.
Take five matching edges on ten rows at one column and two matching
edges on the other four rows at the second column. The coefficient is
$$
              \mathscr D_3 R_{(10,4)}=1\,471\,492\,915\,200 .
$$
This is the value on the specified cut, not the physical value of a gap.
The proof of nonvanishing uses no nonvanishing assumption at the equal mark.

## 2. From the physical pairs to a two-coordinate evaluation

Use the independent-column Walsh average of
[Odd forests and brackets, pp. 7–9](../hamming/Odd_forests_and_brackets.pdf#page=7).
Equivalently write the exponential path integral as in [spin.md, §3](spin.md).
For $U_i=X_{2i-1}-X_{2i}$ the average is
$$
 R_\alpha(N)=\mathbb E_{s,X}\left[e^{B_0}
      \prod_{i=1}^b\sinh^{\alpha_i}(\varepsilon U_i)
                      \cosh^{h-\alpha_i}(\varepsilon U_i)\right]>0 .
$$
Here $\varepsilon=1/N$, $B_0$ is the exponent from the fixed background,
and $s$ is a balanced row spin. The spin sign is $\prod s_i=(-1)^d$.
There are $h$ hyperbolic sines in all. Exactly as in
[spin.md, §4](spin.md), only degree $h$ can reach depth $m$ at this order:
$$
           \mathscr D_m R_\alpha
                  =\Lambda\left(\prod_i U_i^{\alpha_i}\right).   \tag{2}
$$
A surviving monomial must use exactly $k$ labels, each at least twice.
Each pair supplies one or two such labels, proving the necessary bounds.
In fact at least $k-b$ parts must have size at least four.

For $b=k$ choose $(2m+2,2,\ldots,2)$. There are $2^k$ choices of a
single label in each pair. By the [corner moment](weights.md),
$$
   \mathscr D_m R_\alpha=2^k\sigma D_m (2m+2)!\,2^m C_m\ne0,
   \quad C_m=(2m-3)!!,\quad \sigma=(-1)^{m+1}.
$$

Suppose now that $b<k$, $j=k-b$, $l=2b-k$. For $m\ge3$ take
$$
        \alpha=(2m+4,\underbrace{4,\ldots,4}_{j-1},
                              \underbrace{2,\ldots,2}_l).
$$
Exactly $j$ pairs have size at least four. All of them must supply both
labels. A pair of size four gives $6X_u^2X_v^2$, and a pair of size two
gives two choices of a square. In the large pair keep the whole power
of the difference: terms with a missing label or a singleton disappear.
Extracting the other $k-2$ squares in [kernel.md, (1)](kernel.md) gives
$$
   \mathscr D_m R_\alpha=
   2^l6^{j-1}\sigma D_m (2m+4)!\,2^{k-2}
                   \mathcal P_m(1,-1,0^{k-2}).                  \tag{3}
$$
The crucial value is
$$
 \boxed{\displaystyle
 \mathcal P_m(1,-1,0^{k-2})
   =\frac{(4m-1)C_m}{m(2m+1)}
     \left(2+(-1)^{m-1}\frac{4^{m-1}}{\binom{2m-2}{m-1}}\right).} \tag{4}
$$
The ratio $4^n/\binom{2n}{n}$ starts at 2 for $n=1$ and increases by a
factor $(2n+2)/(2n+1)$. Thus $\sigma$ times (4) is strictly positive
for every $m\ge3$, proving the assertion in that range.

For $m=2$ the right side of (4) vanishes. Instead use $(6,4)$.
Directly $\mathcal P_2(1,-1,z)=z^4-10z^2$ by (3) of
[weights.md](weights.md), or by §4 below. Exactly one pair splits, i.e.
supplies both labels. Its two marks are $1,-1$. The other pair supplies
one label, in two ways. In (3) of the same note the exponents contributed
by that other pair correspond to the coefficients of $z^2$ and $z^4$
respectively, after removing $z^2$. Hence the cut is
$$
    2(-10+1)\sigma D_2\,6!\,4!=39\,813\,120>0 .
$$

## 3. Exact evaluation at opposite marks, with a variable generator

In fact write $F_{m,a}$ as in [weights.md](weights.md) with $a\ge1$,
and use $\mathcal P_{m,a}=\mathcal P_{F_{m,a}}$. Put
$C_i=\prod_{u=0}^{i-2}(a+2u)$, $D_i=2i+2a$ and $b_i=2i+a-1$
**in this section**, so $D_i$ now denotes a degree. The result is
$$
 \boxed{\displaystyle
 \frac{m\mathcal P_{m,a}(1,-1,0^{k-2})}{C_m}=
  \left(4-\frac{6}{2m+a}\right)
  \left[1+(-1)^{m-1}\prod_{u=1}^{m-2}\frac{2u+2}{2u+a}\right].}   \tag{5}
$$
This includes an exact cancellation for generator $\sigma_7$ at every
even depth ($a=2$). At $m\ge3$ these are the only zeros in this family:
for odd $m$ both terms in the bracket are positive and for even $m$ all
factors are greater than 1, equal to 1, or less than 1 according to $a$.
For $a=1$ the product is $4^{m-1}/(2\binom{2m-2}{m-1})$ and (4) follows.

**Derivation.** Use the small-frequency reduction of
[kernel.md, §3.2](kernel.md), keeping inputs $(x,q),(1,r)$.
Let $B_i(x;q,r)$ be the polarization scalar after dividing the other
$i-2$ small labels out by $(i-2)!\lambda^{i-2}$ and setting them to zero,
and let $B_1=0$. The one-label value is $C_i x^{D_i}$ by the same
external-label and merger computation. Deleting one label in formula
(3) of [weights.md](weights.md) gives
$$
    m x(x+1)\mathcal P_{m,a}(x,1,0^{k-2})
         = B_m(x;0,0)+x C_m(1+x^{D_m-1}).                       \tag{6}
$$
The two-label scalar satisfies, with $S=q+r$,
$$
 \begin{aligned}
 B_{i+1}(x;q,r)={}&(x+1)^2(b_i+S)B_i(x;q,r)\\
    &-x^2(q+1)B_i(x;q+2,r)-(r+1)B_i(x;q,r+2)\\
    &+C_i \sum_{(u,v,s,t)}\bigg[
       \{u^2(v(s+1)-u(b_i+t))\\
    &\hspace{32mm} -(u+v)^2(vs-u(b_i+t))\}v^{D_i}\\
    &\hspace{16mm}+u^2(ut-v(s+1))(u+v)^{D_i}\bigg],
 \end{aligned}                                                   \tag{7}
$$
where the two tuples are $(x,1,q,r),(1,x,r,q)$. The first line accounts
for a small external label, the second for a merger with a small label,
and the rest for an external distinguished label or a merger of the two
distinguished labels. At $x=-1$ the terms in the sum cancel since $D_i$
is even. Inductively $B_i(-1;q,r)=0$ for all $q,r$. Differentiating (7)
at $-1$ therefore gives a polynomial $T_i(S)=B'_i(-1;q,r)$, depending
only on $S$:
$$
 T_1=0,\qquad
 T_{i+1}(S)=C_i\{U_i+(D_i-2)S\}-(S+2)T_i(S+2),
 \quad U_i=(D_i-3)b_i+D_i-1 .                                    \tag{8}
$$
Differentiating (6) yields
$m\mathcal P_{m,a}(1,-1,0^{k-2})=(D_m-1)C_m-T_m(0)$.

Set $n=m-1$, $\beta=a/2$, $\nu=n+\beta$, $L=2(2\nu-1)$, $K=U_n-nL$,
and denote the Euler beta integral by $\mathrm B$. Iterating (8), the
inhomogeneous term at the $j$-th step is
$U_{n-j}+2j(D_{n-j}-2)=K+(n-j)L$. Also
$2^j j!C_{n-j}/C_{n+1}=\tfrac12\mathrm B(j+1,n-j-1+\beta)$.
Consequently
$$
 \frac{T_{n+1}(0)}{C_{n+1}}
  =\frac12\int_0^1 (1-u)^{\beta-1}
    \sum_{j=0}^{n-1}(-u)^j(1-u)^{n-1-j}\{K+(n-j)L\}\,du .
$$
The inner sum is
$(U_n+Lu)(1-u)^n-(K+Lu)(-u)^n$, by the finite geometric series
and its first derivative. Integration gives
$$
  \frac12\left\{\frac{U_n+L/(\nu+1)}{\nu}
       -(-1)^n\left(K+\frac{L(n+1)}{\nu+1}\right)
                      \mathrm B(n+1,\beta)\right\}.
$$
Subtract this from $D_{n+1}-1$. The nonalternating part is
$4-3/(\nu+1)$ and the alternating part is this same factor times
$(-1)^n\beta\nu\mathrm B(n+1,\beta)$. The latter beta factor without
the sign is $\prod_{u=1}^{n-1}(2u+2)/(2u+a)$, proving (5).

## 4. Depth two for all these generators

The reduction at $m=2$ has
$2(x+y+z)\mathcal P_{2,a}(x,y,z)=\phi(x,y)+\phi(x,z)+\phi(y,z)$, where
$b=a+1$, $p=2a+2$, and
$$
 \phi(x,y)=(2b+1)(xy^p+yx^p)+b(x^{p+1}+y^{p+1})-(x+y)^{p+1}.
$$
Expand the two terms in (7) with $i=1,q=r=0$ and divide by $xy$
to obtain this expression. In $\mathcal P_{2,a}(1,-1,z)$ the coefficients
of $z^2,z^p$ are $-\binom{p+1}3$ and $a$, respectively. Therefore
$(p+2,4)$ gives a nonzero cut for every such generator. The
[direct grid check](grid_check.py) tests the original weights at depths
two through five without using (8).
