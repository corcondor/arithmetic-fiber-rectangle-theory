# Computing R(0), R'(0) and R(-1) by local linear equations

**Yuta Shibahara (corcondor) × AI**, 2 January 2027. Unrefereed.
The variable called $m$ can be any 2-adic integer here. This does
not change the original problem at positive integer depth.
The derivation uses the generation rule for the specific bracket,
not a model fitted to its leading digits.

## 1. The branch

Use the equations and residue of [the radius proof, §1](../binaryresidue/radius.md)
and the [inverse series](../binaryresidue/inverse.md):
$$
 \begin{aligned}
 D&=x\partial_x,\quad K=W^3/x^2,\quad f=2m^2(m+1),\quad U_m=K G_m,\\
 G_m&=1-2\big((3m^2+2m)-(3m+1)(D+fU_m)+(D+fU_m)^2\big)U_m,\\
 R(m)&=\operatorname{Res} U_m\,d\log x .
 \end{aligned}
$$
Powers of the operator act by composition. This $U_m$ is a Laurent
series; $G_m$ in these equations is the auxiliary factor, not the
Lie word. We work in the ring of Laurent series with integral
2-adic coefficients, bounded below in exponent modulo each fixed
power of two. We take the residue on the **odd** branch at $x=0$.

To justify the branch, put $u=W$, $\partial_x W=v(u)$,
$x=u(1-u a(u))$. Then with $\delta=u\partial_u$,
$$
 v^{-1}=1-u(2+\delta)a,\qquad
 T=v(v+\delta v),\qquad a=v-2T+2u aT.
$$
The coefficients at index $n$ of $a,v$ have valuation at least
$3n/4$ by the inverse proof. The two restricted series are both
1 modulo 2. In the original residue coordinate $x=y(1-y)$,
$W\equiv 1-y\bmod2$ and $W$ is regular at $y=0$ on this sheet.
Indeed the unique solution of $u(1-u a(u))=y(1-y)$ reducing
to $1-y$ lifts one bit at a time, since the derivative is a unit
modulo two. It agrees with the original solution: in the variable
$z=1-y$ the same lift reduces to $z$ and is the small formal
solution at $z=0$ (the lifts are polynomials modulo fixed precision).
Thus $\omega=W|_{y=0}$ is the odd root of $\omega a(\omega)=1$.
Locally $x=y+\cdots$, so the residue is $[x^0]U_m$ in this coordinate,
by lifting the substitution for formal residues through characteristic zero at each precision. It
would be wrong to use $W=x+O(x^2)$ at this step.

Put $t=1/W$, $Q=t^3$, $V=WW'$. Then
$$
 t_0=1/\omega,\qquad V_0=1,\qquad V_n=\frac{t_{n-1}}{2n-1}\ (n>0),
 \qquad t'=-QV .
$$
These follow from $V-2xV'=1-xt$. The coefficients are integral by
the branch construction. To start at $H$ bits truncate $a$ before
$\lceil4H/3\rceil$ and use ordinary unit-derivative Newton iteration
from 1. At index $j$ of $Q$, allowing for the division by $n$ at
each step through $j$, at least $H-\nu_2(j!)$ bits remain.

## 2. Green pairing at zero

Put $A=Q+2\partial_x^2$. At $m=0$ and after one differentiation in
$m$ the equations become
$$
 A U_0=x^{-2},\qquad
 A(\partial_m U_m|_0)=x^{-2}(6D-4)U_0 .                         \tag{1}
$$
Here $f(0)=f'(0)=0$. The operator is invertible by successive
approximation from multiplication by $Q^{-1}$, and self-adjoint
for the coefficient pairing $\langle F,G\rangle=\operatorname{Res}
FG\,dx$. Let $F_i=A^{-1} x^{-i-1}$ for $i=0,1$. Write
$$
 F_i=P_i+Z_i,\qquad
 P_i=\sum_{n\ge0}p_{i,n}x^{-n-1},\qquad Z_i\in\mathbb Z_2[[x]] .
$$
Polar parts are well defined modulo every fixed precision and
$\partial^2$ preserves both polar and regular parts. Thus
$$
 \sum_{j\ge0}Q_jp_{i,n+j}+2n(n-1)p_{i,n-2}=\mathbf1_{n=i}
 \quad(n\ge0),                                                   \tag{2}
$$
where negative subscripts are zero. Solutions in the completed
polar module are unique by the same contraction. Define
$w(n)=\lfloor n/2\rfloor+\nu_2(n!)$. We have
$$
 \nu_2(p_{i,n})\ge w(n).
$$
Indeed multiplication by a regular integral power series followed
by polar projection only lowers the index, and the derivative term
has the exact cost $w(n)-w(n-2)=\nu_2(2n(n-1))$.
Also $\nu_2(p_{i,n})\ge n-i$ since every increase by two costs
at least two bits. The latter estimate permits a simple truncation
in the independent elimination [germ.py](germ.py).

Write $C_i=[QP_i]_{\ge0}$. Since $A Z_i=-C_i$,
self-adjointness and regularity give
$$
 [x^j] Z_i=-\operatorname{Res}P_j C_i\,dx
          =-\sum_{n,k\ge0}p_{j,n}Q_{n+k+1}p_{i,k},\quad j=0,1. \tag{3}
$$
In particular $R(0)=[x^0]Z_1$. Higher regular coefficients follow
by $2j(j-1)[x^j] Z_i=-[x^{j-2}](C_i+QZ_i)$ for $j\ge2$.
Writing $f_j=[x^j]Z_0$ and $g_j=[x^j]Z_1$, we obtain
$$
 \begin{split}
 R'(0)&=\operatorname{Res}F_0\,x^{-2}(6D-4)F_1\,dx\\
 &=2f_0g_1-4f_1g_0+
 \sum_{n\ge0}\big((6n+8)p_{0,n}g_{n+2}
                 -(6n+10)p_{1,n}f_{n+2}\big).                   \tag{4}
 \end{split}
$$
Only one polar and one regular factor, or two low regular
coefficients, can occur. This avoids differentiating the original
moving exponential to thousands of binary places.

## 3. Why the computed precisions suffice

For a target of $H$ bits for both values take
$B=H+\operatorname{bitlength}(H)+6$, and let $M$ be the first
index with $w(M)\ge B$. Compute $Q$ starting at $B+4$ bits. In
[blockjet.py](blockjet.py) the truncation length is
$$
 N=\min\{B+4,\ \lceil 2(B+2\operatorname{bitlength}(M+1)+6)/3\rceil+3\}.
$$
For (2) an omitted $Q_j$ only multiplies a polar entry of weight
at least $B$. For (3), $w(n)+w(k)\ge B$ whenever $n+k+1\ge N$:
use $w(n)\ge n-1$ for the first cutoff, and
$w(n)\ge 3n/2-1/2-\operatorname{bitlength}(M+1)$ for the second,
with $0\le n,k\le M$ (larger indices are trivial). An error in
$Q_j$ has valuation at least $B+4-\nu_2(j!)$. In (2) this suffices
by $w(n+j)\ge\nu_2(j!)$, and in (3) by
$w(n)+w(k)\ge n+k-2$. The program checks (2) with these
representatives of $Q$, both initial rows and the weight bounds.
Two tail equations just past $M$ hold because the derivative costs
give weights $w(M+1),w(M+2)\ge B$. By uniqueness the polar entries
are correct modulo $2^B$.

In the forward recurrence for $Z_i$ the coefficient at $j$ is
needed only to precision $B-w(j)$. To see the same for $C_i$ at
index $l$ use $Q_{k+l+1}p_{i,k}$: if $w(k)+w(l)\ge B$ it is
negligible, and otherwise the preceding bounds apply. Errors in
$QZ_i$ are also harmless since $w$ is nondecreasing. Division at
$j$ loses exactly the increment of $w$ in the guaranteed precision.
If $I$ is the first index with $w(I)\ge H$, compute through $I+1$.
For $n<I$ the script checks $w(n)+B-w(n+2)\ge H$. Terms with
$n\ge I$ in (4) are unnecessary. Thus every term in (4) is known
to the required precision.

For clarity, the fast solution of (2) starts two columns from
indices $M,M-1$ with respective seeds $2^{w(j)}$. It runs (2)
backwards from $n=M$ to 2 before inverting the two by two matrix
of remaining right sides for $n=0,1$. In scaled coordinates
$p_n/2^{w(n)}$, each descending step at $n\ge2$ is integral,
and the terms with $j>0$ vanish modulo two as $w(n+1)>w(n)$
**except when $n$ is even and $n+1$ is odd**. In that case equal
weights allow just one extra term, from the odd coordinate into the
even one. Thus the parity change of basis is triangular in the two
parities with unit diagonal. The final inversion and the equations
are checked explicitly, so correctness does not depend on an
unchecked assumption about a pivot.

## 4. The other branch in the depth parameter

At $m=-1$ set $H_-=xU_{-1}$, $B_-=Q+2\partial_x^2+
(2/x)\partial_x$. Then
$$
 B_-H_-=x^{-1},\qquad R(-1)=[x^1]H_- .
$$
Here $f(-1)=0$ and the differential term in $G_{-1}$ is
$-2(D+1)^2 U_{-1}$. There is a unique polar vector
$P=\sum_{n\ge0}p_nx^{-n-1}$ with $p_0=1$ satisfying
$$
 \sum_{j\ge0}Q_jp_{n+j}+2(n-1)^2p_{n-2}=0\qquad(n\ge1).        \tag{5}
$$
Indeed in indices $n\ge1$ the triangular convolution with $Q$ is
invertible and the perturbation is even. Start with $p_0=1$
and use contraction on all higher entries; increasing an index by
two costs at least one bit. Hence $v(p_n)\ge\lceil n/2\rceil$.
The polar part of $H_-$ is $dP$ for some $d$, since positive powers
can contribute only to the first polar equation.

Define
$$
 \kappa=\sum_{j\ge0}Q_jp_j,\qquad
 S=\sum_{i,j\ge0}p_i p_j Q_{i+j}.
$$
Both are odd. For $Z=H_--dP$ we have
$xB_- Z=1-d\kappa-dx[QP]_{\ge0}$. Its constant term yields
$2R(-1)=1-d\kappa$. Also $xB_-=xQ+2\partial_x x\partial_x$
is self-adjoint, and $xB_-P$ is regular. Taking the residue against
$P$ gives $0=1-d\kappa-d(S-\kappa)=1-dS$. Therefore
$$
 \boxed{R(-1)=\frac{S-\kappa}{2S}.}                              \tag{6}
$$
For $H$ bits here put $B=H+1$, keep through $M=2B$, and start
the $Q$ calculation at $2B+4$ bits. At $0\le j\le 2B$ an error
in $Q_j$ is killed in (5) and in $S,\kappa$ modulo $2^B$, since
$2B+4-\nu_2(j!)+\lceil j/2\rceil\ge B$. All omitted terms vanish
by the bound for $p_n$. The fast search for $p_n$ in
[oddgerm.py](oddgerm.py) can use more internal digits; its result
is certified by checking all of (5) through $M+2$, the weights and
the normalization. Uniqueness proves it gives the right vector
modulo $2^B$ irrespective of the internal method.

## 5. The computation

The kernel in [blockjet.py](blockjet.py) solves triangular products
by splitting a range in half, solving the earlier half, passing its
contribution by ordinary convolution and then solving the later half.
For an unknown-by-unknown product with delay zero, the terms involving
the current unknown and a constant are included at the leaf. Every
other term is sent at the split separating its latest input index
from its output index. If the block starts at $L>0$ its length is at
most $L$, so two newly computed indices in that block cannot both
contribute to an output within the block. The descending solve uses
the same decomposition in reversed order with one known factor
and delay two.

For coefficient modulus $2^h$ and at most $s$ products per output,
packing the masked coefficients at byte intervals of at least
$2h+\operatorname{bitlength}(s)$ bits prevents any carry between
coefficients of the product. Unpacking therefore gives the exact
truncated convolution. At a target of order $H$ bits, there are
$O(\log H)$ levels, with total input length $O(H)$ coefficients
per level and $O(H)$ bits per coefficient. This counts a **block
convolution algorithm**. It assumes no improved bound on Fourier
circuits. With quasi-linear integer multiplication and fast division
the bit cost is $\widetilde O(H^2)$, including the initial lift, the
linear number of modular divisions and the individual pairings.
This is an algorithmic bound in the precision of the two constants;
it is not the cost of evaluating $L_m$ at arbitrary depth.
