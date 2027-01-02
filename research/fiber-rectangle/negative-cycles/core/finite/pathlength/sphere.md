# Three local circles and the one-end computation

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
A supplement to [the two shuffle tests](open.md).
This was an intermediate bound. The later [marked partition
formula](ordinary.md) works at every weight and depth without a
finite check. This route is independent of the square substitution.

Let $A_w$ have [the usual meaning](theorem.md) and fix $w\ge2$.
All that follows also works with the smaller field using just ordinary
paths on punctured projective lines. Write $X,Y,Z=-X-Y$ for the
residues at $0,1,\infty$ of
$$
             X\,dz/z+Y\,dz/(z-1).
$$
For each puncture $j$ choose an algebraic tangent and a path from
that tangent to a common ordinary algebraic base point. Denote the
transport by $g_j$ with the later letter on the left. Write $T_j$
for its homogeneous degree-$w$ part with individual coefficients
taken in the additive quotient $\mathbb C/A_w$. This quotient
is a vector space over $A_w$, not a ring.

The lower coefficients through degree $w-1$ lie in $A_w$ by the
local-loop conjugation used in [§2 of the one-end proof](open.md).
This applies at all three punctures by permuting them. Consequently
$T_j$ is unaffected by changing the ending point, path or algebraic
tangent. For tangent changes, powers of the logarithm of a nonzero
algebraic number, including changes of branch by $\tau=2\pi i$, are
already in $A_w$. Permute the punctures by $1/z$, $1-z$ and
$z/(z-1)$ respectively. We obtain
$$
 T_\infty=T_0(Z,Y),\qquad T_1=T_0(Y,X),\qquad
 T_0(X,Y)=T_0(X,Z).
$$

Only terms with at least nine $Y$'s can occur in $T_0$. This follows
from the one-end proof for words ending in $Y$. Shuffle with a
single $X$ to remove trailing $X$'s in succession. The products
lie in $A_w$, and all occurrences of the target word on inserting
$X$ among the trailing $X$'s have the same sign. Pure powers are
known logarithms. Substituting $X=-Y-Z$ into the last displayed
symmetry shows that $T_0(-Y-Z,Y)$ in the independent letters $Y,Z$
has at least nine copies **of each**. Thus in weights at most 17
all three classes vanish.

For a bound independent of weight choose the three arcs so the
positively oriented local circles generate the usual sphere relation.
The three holonomies, in some order, have product one. At residue
$P$ the holonomy is $g_j\exp(\tau P)g_j^{-1}$. Its nonconstant part
is $g_j(\exp(\tau P)-1)g_j^{-1}$. Hence through weight $w$ it uses
only the known shorter transports. In weight $w+1$ its only unknown
class is $\tau[T_j,P]$. Take that degree in the product and divide
by $\tau$ to find
$$
                 [T_0,X]+[T_1,Y]+[T_\infty,Z]=0 .
$$
Here division by $\tau$ is permitted in the specified scalar field.
The first and third brackets have at least nine $Y$'s. Thus each part
of $T_1$ with fewer than eight $Y$'s commutes with $Y$. A homogeneous
polynomial commuting with a single letter has only a pure power of
that letter. Indeed the equality $PY=YP$ forces every nonzero word
in $P$ to start with $Y$, and cancellation gives the same condition
one length shorter. The pure powers here also have class zero.

The transport between tangents $0$ and $1$ has class $T_0-T_1$ in
degree $w$ by concatenation. In particular every ordinary MZV of
depth at most seven at **any** weight lies in $A_w$ by this route.
The argument with nine copies of each letter gives every MZV of
weight at most 17 without regard to depth. The later all-weight
construction also avoids the use of $\tau^{-1}$ for the open version.
