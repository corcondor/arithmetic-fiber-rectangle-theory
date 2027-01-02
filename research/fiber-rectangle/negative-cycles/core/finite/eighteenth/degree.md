# The original bracket generates the full square-root extension

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. Unrefereed.

Use the definitions of the [square-root grid and moment](moment.md). In characteristic zero or $p>r+1$, let $K$ denote the ground field and $\Delta_j=(1+(r+1)x)^2-4jx$. Then for all $r\ge1$,

$$
\boxed{K(x,F_r(x))=K(x,\sqrt{\Delta_1},\ldots,\sqrt{\Delta_r}),
\qquad [K(x,F_r):K(x)]=2^r .}
$$

For $r\ge3$ we also have $d_r\le 2^r(r-1)-r-1$, improving the elementary upper bound. The possible equality $d_r=r-1$ over $\mathbb Q$ is still open in general.

## 1. Complete support of the first variation

Take the homogeneous recurrence of [Section 1](moment.md) on the list $0,\ldots,r$, with $Q=\sigma$ the indicator that the two signs differ, and seed $(i+j)\sigma_{ij}$. Denote its value by $V$. For $r\ge3$ we claim that $V$ is supported exactly on the $r-1$ patterns with a single flipped **interior** sign, up to global reversal of all signs. Its values there are

$$
(-1)^j(r+1)\binom{r-2}{j-1},\qquad 1\le j\le r-1,
$$

by [Section 4](moment.md), and are nonzero in the stated characteristics.

Count changes of sign between consecutive entries of any list, calling this number $c$. An internal deletion with nonzero coefficient preserves $c$, since precisely one adjacent edge changes sign. For odd $c$ an endpoint deletion can have nonzero coefficient only when the deleted edge does not change sign, so it too preserves $c$. For even $c$ an endpoint deletion with nonzero coefficient lowers $c$ by one. Thus a list with $c\ge3$ cannot reach a nonzero seed, which needs $c=1$. Constant lists give zero immediately.

For $c=1$ the two-run rule of [Section 4](moment.md) gives zero if both runs have size at least two. With one singleton, a forward difference of order $r-1\ge2$ is applied to an arithmetic progression, again giving zero.

It remains to consider $c=2$, with middle run of size at least two. More generally consider lists

$$
(0,\ldots,a-1,\ \underline{j,\ldots,j+b-1},\ r-d+1,\ldots,r)
$$

with disjoint increasing runs, $a,d\ge1$, $b\ge2$, and just the underlined run negative. We show the variation is zero by induction on list length.

* Deleting the last index in the first run or the first in the last run as an **internal** operation gives a shorter list of the same type.
* Deleting the first or last entry in the middle run contributes with opposite signs. For $b>2$ these are shorter lists of the same type. For $b=2$ the two resulting singleton values agree by the calculation of $V(a,d)$ in Section 4. Its value is independent of the position of the singleton, including $V(1,1)=-r$.
* Removing an outer endpoint only contributes when the corresponding outer run is a singleton. For the new two-run list use the $c=1$ rule. When both outer runs were singletons and $b>2$, the remaining middle labels are equally spaced, so the result is zero. When both were singletons and $b=2$, the two endpoint contributions are opposite multiples of the same first difference of the middle labels and cancel.

These are all possibilities. The last two bullets include the shortest list $a=d=1,b=2$, starting the induction. This proves the claim.

## 2. The stabilizer and order

The $r$ quadratic polynomials $\Delta_j$ have simple, pairwise disjoint root sets over the algebraic closure: their discriminants are $16j(j-r-1)\ne0$, and differences are nonzero multiples of $x$, which is not a root. Hence their square classes are independent and the extension has group $(\mathbb Z/2)^r$ acting by sign changes on coordinates $1,\ldots,r$. At $x=0$ the first variation is a common nonzero scalar multiple of the coefficient of $x^{-2r-1}$ of the corresponding branch, by the relation to $J_r$ in [Section 4](moment.md). A group element fixing the grid expression would preserve this function on **every** sign pattern, because the group is abelian.

For $r\ge4$ the support is the set of coordinate vectors $e_1,\ldots,e_{r-1}$. A nonzero translation preserving this set would have to be $e_i+e_j$ with $i\ne j$, yet it sends any third coordinate vector to a vector of weight three. For $r=3$ interchanging the two positions fails because their values are $-4$ and $4$. For $r=2$ the support has size three, with values $1,-2,1$ for the three singleton flips modulo global sign. A nonzero translation has even orbits, ruling it out. For $r=1$ the radical flip introduces a pole. The stabilizer is therefore trivial, proving the field equality.

Finally the polynomial norm of $J_r$ over $K(u)$ used in [Section 1](moment.md) now has $r-1$ branches with pole order $r$, and the other $2^r-r$ nonprincipal branches with pole order at most $r-1$. Thus

$$
r+1+d_r\le r(r-1)+(2^r-r)(r-1)=2^r(r-1)
$$

for $r\ge3$. The norm is nonzero by the single-flip computation.

A direct [check of every sign pattern through depth nine](degree.py) uses the same recurrence with integer coefficients. Run it with assertions enabled and compare [the output](degree.txt).
