# A Lax equation, walks and the adjacent-interchange identity

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara initiated the connection between arithmetic
rectangles, changes in order, quantum mechanics and binary digits
after addition. The following use of a formal spectral parameter
and the resulting walk formula were derived by AI.

## 1. A product of two shorter tests

We use the bit $h$ of [the word recurrence](unbalanced.md).
Letters $X,Y$ correspond to $0,1$, in order from the latest
integration to the earliest. A word is admissible if it starts
with $X$ and ends with $Y$.

**Interchange theorem.** Let $U$ start with $X$, let $V$ end with
$Y$, set $w=|U|+|V|+2$ and $i=|U|+1$. Then
$$
 \boxed{h(UXYV)+h(UYXV)=
             \binom wi\, h(UY)\,h(XV)\quad\bmod2.}             \tag{1}
$$
In particular the two pieces on the right are admissible, and
$w=i+(w-i)$ must be a binary sum with no carry for any change
to be visible. The two smaller tests must *both* succeed.

For example take $XXXYYY$ and $XXYXYY$ at weight 6.
the index $i=3$ has even binomial and both bits are 1.
Moving the leftmost $Y$ one further step gives $XYXXYY$.
Here $i=2$, and $h(XY)=h(XXYY)=1$, so the new bit is zero.
A classification of all possible weights and depths follows
in [the digit criterion](support.md).

## 2. Formal transport

Work over $\mathbb F_2$ in the divided-power variable $t$.
Coefficients are polynomials in the noncommuting $X,Y$.
Add a **central** Laurent variable $z$. Use $E,F,A$ of (1)
in [the word note](unbalanced.md), and introduce
$$
     P=FXF^{-1},\qquad B=AYA.
$$
We have $A^2=1,\ PA=AP$ and
$$
 \begin{aligned}
 F'&=(Y+B)F,& A'&=P A,\\
 P'&=[Y+B,P],& B'&=[P,B].
 \end{aligned}
$$
Indeed $Y+B$ commutes with $A$. The equation for $A$ follows
by differentiating $A=FEF^{-1}$ and using $E'=XE$.
Define
$$
 L=P+(1+z)B+(1+z^{-1})Y,\quad M=Y+z B,\quad
 L_0=X+(z+z^{-1})Y .
$$
A direct expansion gives a Lax equation
$$
                 L'=[M,L],\qquad L(0,z)=L_0 .                \tag{2}
$$
There is no division by any factorial here. Solve the linear
equation $T'=M T,\ T(0,z)=1$, so $LT=T L_0$ by uniqueness.
In particular $T(t,1)=F$ and $T(t,0)=\sum_k Y^k t^{[k]}$.
Every coefficient of $T$ is a polynomial in $z$.

The following factorization is useful because one side has only
nonpositive powers:
$$
             A\, T(t,z^{-1}) =
                   T(t,z)\sum_{m\ge0}L_0^m t^{[m]} .           \tag{3}
$$
In fact both sides have constant value 1 at $t=0$ and derivative
equal to left multiplication by $P+B+z^{-1}Y=M+L$. On the left
use $A B=Y A$ and $A Y=B A$.

This use of a Lax equation and splitting by powers of a spectral
parameter uses the [factorization approach to
integrable equations](https://arxiv.org/abs/nlin/0209057). All identities here are proved in the
divided-power algebra. We make no inference of complete integrability,
isospectral quantum dynamics or a solution of the spin Hamiltonian.

## 3. A graph for any word

Denote the positive Laurent part by $[\,]_{>0}$, put
$\lambda=z+z^{-1}$, and let $y_i$ be the number of $Y$ in
the first $i$ letters of a fixed admissible word $W$ of length
$w$. For $i\preceq w$ (all 1 bits of $i$ occur in $w$), let
$T_i$ be the polynomial multiplying this prefix in divided
degree $i$ of $T$. Homogeneity follows from the equations.
The constant-in-$z$ term of $T_i$ vanishes for $i>0$ since
the prefix starts with $X$. Hence (3) gives
$$
        T_0=1,\qquad
        T_i=\left[\sum_{k\prec i} T_k\lambda^{y_i-y_k}
                                                 \right]_{>0}. \tag{4}
$$
Here $\prec$ means a strict submask. The allowed indices
in the sum are exactly the odd binomial coefficients.
Finally $h(W)=T_w(1)$.

One description of (4) uses walks on the integers. Choose a
strict chain of submasks from 0 to $w$. At each $Y$ move
one step up or down and stay put at each $X$. At the end of
each nonempty block of the chain require strictly positive height.
Equation (4) counts these choices modulo 2. The walk may go below
zero between checkpoints.

For the interchange theorem we need an equivalent directed graph
with **positive increments only**. Its vertices are
$$
         (i,j),\qquad i\preceq w,\qquad 0\le j\le y_i.
$$
Draw an edge from $(k,l)$ to $(i,j)$ precisely when
$k\prec i$ and $j-l$ is a positive power of two, including 1.
Then
$$
         h(W)=\#\{\text{paths }(0,0)\to(w,|W|_Y)\}\pmod2 .      \tag{5}
$$

## 4. Proof that the graphs give the same bit

For $m\ge1$ one has
$$
 \begin{aligned}
 [\lambda^m]_{>0}&=z\lambda^{m-1}
          +\sum_{2\le q\le m}\lambda^{m-q},\\
 [z\lambda^m]_{>0}&=z\lambda^m+\lambda^{m-1}
          +\sum_{2\le q\le m}z\lambda^{m-q},
 \end{aligned}                                                \tag{6}
$$
where the sums run over powers of two. The recurrence for the
first line is multiplication by $\lambda$ and deletion of the
new constant $[z^1]\lambda^{m-1}$. The constant part of every
positive power of $\lambda$ is zero. For $m\ge2$ this deleted
coefficient is 1 exactly when $m$ is a power of two, by the
binary binomial rule. This proves the first line by induction.
For the second, multiply the first by $z$ and use $z^2=1+z\lambda$.
At $m=0$ the outputs are 0 and $z$.

After any step of (4), write each contribution as
$z^{j\bmod 2}\lambda^{y_i-j}$, tracking the total $j$ subtracted
from the exponent. Initially $j=0$. Formula (6) gives exactly
the edges in (5), plus an increment zero allowed when $j$
is odd. Evaluating at 1 keeps just $j=y_w$. These statements
count contributions linearly, even if intermediate polynomials
cancel.

To remove the extra edges, let $D$ sum a vector over **strict**
submasks. In characteristic two $D^2=0$, since any nonempty
proper interval count between comparable distinct masks is
$2^l-2$ for some $l\ge1$. Let $P_j$ project onto the masks
with $y_i\ge j$. With the extra edges, write $a_j(i)$ for the
counts to level $j$. At level 0 only the initial vertex occurs.
For $j>0$,
$$
 a_j=P_j D\!\sum_{q\le j}a_{j-q}+(j\bmod 2)D a_j ,
$$
again over powers of two. The last $P_j$ can be dropped there
since $D$ preserves the upper set on which $a_j$ is supported.
After applying $D$ the extra term disappears. Thus $D a_j$
is the same with and without extra edges, by induction on $j$.
At the terminal level $j=y_w$ only the full mask $w$ is allowed
because $W$ ends in $Y$. There $D a_j=0$ and the actual counts
agree. This proves (5).

## 5. Cutting a path at the changed vertex

The adjacent interchange in (1) changes just $y_i$. The word
$UYXV$ has one additional allowed vertex $(i,|U|_Y+1)$ if
$i\preceq w$. Otherwise the two graphs agree. The extra paths
factor uniquely at that vertex. The part before it is the graph
of the prefix $UY$. For the part after it, subtract the mask $i$
and the number of $Y$ already read. The masks above $i$ form
the submask set of $w-i$, and the remaining word is $XV$.
The number of added paths therefore has the asserted product
parity. $\square$

[Full support theorem](support.md) · [Verification](walks.py)
· [Output](walks.txt)
