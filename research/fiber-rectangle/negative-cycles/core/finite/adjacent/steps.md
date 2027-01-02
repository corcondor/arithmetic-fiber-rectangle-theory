# Two consecutive depth equations and a displaced mark

Yuta Shibahara posed the nonvanishing problem and proposed distinguishing the Lie recursion from the equal-weight comparison by using depth and weight together. ChatGPT derived the statements and proofs here. Unrefereed.

Use the half-bracket convention, $a_i=L_i/4^{i-1}$, $P_i(c)=(-1)^{i+1}V_i(c)$ and
$g_i(c,b)=i a_i+(c-1)(c+i)H_i(c,b)$ of [trace reciprocity](reflection.md), §§1–2. In particular $P_i(1)=a_i$ and $(i+1)P_i'(1)=2i a_i$. A double root means multiplicity **at least** two. This note does not prove its impossibility.

## 1. A constraint on the full polynomial

Write $\mathcal P_m$ for the symmetric normalized marked polynomial of [the previous comparison](../equalmark/obstruction.md), with sign chosen so that $\mathcal P_m(c,1,\ldots,1)=P_m(c)$. It is homogeneous of degree $2m$ in $m+1$ variables. Put $C=\sum c_j$. Equation (8) of [the mixed-moment paper](../momenttransfer/Positive_moments.pdf) gives

$$
C\mathcal P_m=\text{const.}\sum_i
\frac{\mathcal F_m(\mathbf c_{\widehat i})}{\prod_{j\ne i}c_j},
\qquad
\boxed{\partial_{c_1}\cdots\partial_{c_{m+1}}(C\mathcal P_m)=0.}
$$

Each summand is independent of one variable. The coefficient of any full-support monomial of $C\mathcal P_m$ is zero.

For $m\ge2$ **no nonzero symmetric homogeneous correction of degree $2m$ and individual degrees at most two** preserves this identity. Its two possible coefficient types have exponent patterns $(0,2^m)$ and $(1,1,2^{m-1})$, where superscripts denote repetitions. After multiplication by $C$, the coefficient at $(1,1,3,2^{m-2})$ is the second coefficient alone. Once it vanishes, the coefficient at $(1,2^m)$ is the first one. This excludes in particular the actual symmetric correction in the previous note. It does not cover lifts with larger individual degrees.

## 2. The missing coefficient in the depth equation

Put

$$
D_i(b)=2i^2a_i-H_i(2,b),\quad p_i=P_i(2),\quad
Z_i=\frac{H_i(2,0)-H_i(2,-2)}{2},\quad d_i=D_i(3).
$$

Here $Z_i\in\mathbb Z$ by integral polynomial differences. It can be computed independently of $a_{i+1}$. In the notation $e(c,q)=p^c v^{2q}$,

$$
2(i+2)Z_i=\left.G_i'(p)[p^2(v^4-1)]\right|_{p=v=1}.
$$

The direction vanishes upon evaluation. The bracket before evaluation can still detect it. The physical mark has $q=0$ whereas $[A,p]=-e(2,2)$, with $A=\partial^2p$. In the recursion,
$[G_i,A]-\partial^2[G_i,p]$ contributes $(2i(i+1)^2-i)a_i$. Consequently

$$
a_{i+1}=(2i(i+1)^2-i)a_i-g_i(2,0)=(i+2)D_i(0).
$$

Physical extraction gives $H_i(2,-2)=2p_i-a_i$. Reciprocity gives $H_i(2,3)=H_i(-i-1,0)$. Thus

$$
\boxed{D_i(0)=(2i^2+1)a_i-2p_i-2Z_i=\frac{a_{i+1}}{i+2}.} \tag{1}
$$

At $i=2$ one has $(a_2,p_2,Z_2)=(-9,-24,-30)$, so $a_3=4(-81+48+60)=108$ and $L_3=1728$. Dropping the correction gives $-132$ for $a_3$.

At a hypothetical zero $a_m=0$ the two equations are

$$
2(p_{m-1}+Z_{m-1})=(2(m-1)^2+1)a_{m-1},\qquad
2(p_m+Z_m)=-a_{m+1}/(m+2). \tag{2}
$$

Subtract the rightmost side of (1) from the middle. Holding all other rows and both independently evaluated corrections fixed, the replacement $P_m\mapsto P_m-u(1+mc^2)$, $u=a_m/(m+1)\ne0$, changes these residuals at $m-1,m$ by

$$
u,\qquad (1+7m-2m^2(m+1))u.
$$

Both are nonzero for $m\ge2$. If the corrections are free, the residuals can be repaired by adding half of each defect to the respective correction. In particular this test alone does not contradict (2) for the unmodified sequence.

## 3. The top two offset coefficients

There is additional rigidity even away from the physical line. For $i\ge5$ define
$R_i(c)=(c-1)(c+i)\prod_{j=1}^{i-2}(c+j)$, using the same formula at $i=4$. Then

$$
\deg_b g_i=i-2,\qquad
[b^{i-2}]g_i=-(9i-12)(i-1)!\,R_i(c),\qquad
[b^{i-2}]D_i=\frac{(9i-12)(i-1)!\,i!}{2}. \tag{3}
$$

In particular if $a_i=0$, then $c=1$ is a root of $g_i(c,b)$ for every $b$, **simple over $\mathbb Q(b)$**. At most $i-2$ specializations of $b$ make it multiple. The physical equal mark $b=0$ would be one of them by (6) of [trace reciprocity](reflection.md).

For a proof use the [offset tower](../equalmark/weighted3.md), §1, before substituting its distinguished series. Write $T=y\partial_y$ and denote $T$ by a prime on functions. Let $F_i(u)$ and $K_{i,b}(u)[w]$ be the pure and marked output after removing their powers of the auxiliary variable. For $u=y,w=y^c$ the coefficient of $y^{c+i-1}$ in $K_{i,b}$ is $g_i$. Set

$$
\begin{aligned}
X(u)&=u'u''-2uu''',\\
B_b w&=(b-2)wu'''-2uw'''-(b-1)u'w''+u''w',\\
M_b&=2uT^3+(4+b)u'T^2+(1+2b)u''T,\\
E_b(w)&=(2-b)wT^3+(4-2b)w'T^2+w''T.
\end{aligned}
$$

By expanding the Ihara bracket, suppressing $u$ in the operators,

$$
K_{i+1,b}[w]=(D_u K_{i,b}[X(u)])[w]+K_{i,b}[B_b w]+M_b K_{i,b}[w]+E_b(w)F_i .
$$

The first term differentiates only the dependence on $u$. The next term differentiates the marked input along the flow. The two initial expressions are $F_1=T^4u,K_{1,b}[w]=T^4w$. The degree in $b$ is at most $i-1$.

Write $U_i=[b^{i-1}]g_i$ and let $J_i$ denote the corresponding top coefficient after varying $u=y$ by $+y^2$, taking the coefficient at frequency $c+i$. Define

$$
\mathcal T_i f=(1-c^2)f(c+1)+(c+i-1)(c+i+1)f(c).
$$

Taking top coefficients in the displayed recurrence yields, with $d=c+i-1$,

$$
\begin{aligned}
U_{i+1}&=\mathcal T_i U_i-(1+2c)\mathbf{1}_{i=1},\\
J_{i+1}&=\mathcal T_{i+1}J_i+(8-2c^2)U_i(c+2)
+2d(d+4)U_i(c)-128(1+c)\mathbf{1}_{i=1}.
\end{aligned}
$$

In the second line the extra terms come from $u=y^2$ in the $b$ coefficients of $B_b,M_b$, and from $T^4(y^2)=16y^2$ in the last term at $i=1$. Starting at $U_1=c^4,J_1=0$ gives $U_4=0,J_4=216R_5$. Direct substitution proves $\mathcal T_i R_i=i R_{i+1}$. Therefore $U_i=0$ and $J_i=9i! R_{i+1}$ for $i\ge4$.

Put $N_i=[b^{i-2}]g_i$. Since $X(y)=-y^2$, the same computation one coefficient lower for $i\ge4$ gives
$N_{i+1}=\mathcal T_iN_i-J_i$. Direct expansion gives

$$
N_4=6(c-1)^2(c+1)(c+2)(c+4)^2(c^2+3c+6).
$$

Alternatively [separation.py](separation.py) verifies this identity at 14 points, sufficient since the four-input term has ten derivatives and three brackets, hence degree at most 13 in $c$ even at varying offset $2(c-1)+b$ (in a bracket only one input carries the mark). Substitution gives $N_5=-792R_5$ and induction proves (3).

## 4. Propagation in characteristic seven

Write $\nu=\nu_7$, with $\nu(0)=+\infty$. The finite computations in [steps.py](steps.py) give [this transcript](steps.txt). The argument extending them to every depth follows.

Work over $\mathbb F_7[c,b]$ and set $q=2(c-1)+b$. Use the variables $X_i^\epsilon$ and output rows indexed by $i\bmod7$ and $\epsilon=0,1$. A variable has symbol indices $(i+\epsilon(c-1),2i-2+\epsilon q)$, an output has $(i+\epsilon(c-1),2i+\epsilon q)$. In products add indices of labels and marks, discarding two marks. Form the derivation $\mathcal D X=[\partial^2 X,X]$ and the matrix
$M Y=[Y,\partial^2 X]-\partial^2[Y,X]$ by these label rules, with the bracket of [§1 of the trace proof](reflection.md). The output starts at $\partial^4X$ and evolves by $\mathcal D+M$. This is the two-parameter version of [the seven-step proof](../equalmark/weighted7.md), §3.

At the point $X_1^0=X_1^1=1$ and all other entries zero, the row at depth $i$ has only its residue $i$ and gives $(a_i,g_i)$. By Leibniz in characteristic seven,
$(\mathcal D+M)^7-\mathcal D^7$ is a polynomial matrix. Its entries have degree seven and total index equal to output minus input, hence at that point it preserves the residue and is triangular in the mark. The derivation $\mathcal D^7$ there has possible nonzero entries only at the two variables of residue one, of values say $\gamma,\delta$. It acts on the two outputs there by $i\gamma,(i-1)\gamma+\delta$, respectively, by their bidegrees. This proves, in each fixed residue class,

$$
a_{i+7}=\lambda a_i,\qquad g_{i+7}=A g_i+B a_i .
$$

These identities hold over the polynomial ring. Substitute the factorization by $(c-1)(c+i)$, which is unchanged by $i\mapsto i+7$. If any $a_i$ in this class is nonzero, the cross coefficient $iA+B-i\lambda$ is divisible by that product. Otherwise ignore the cross term. **Cancel before setting $c=2$**, including in residue 5. Thus $h_i(b)=H_i(2,b)\bmod7$ satisfies

$$
h_{i+7}=A(2,b)h_i+J(b)a_i. \tag{4}
$$

The certificate uses the previous [integer tower](../equalmark/weighted3.py). At depth $i$ interpolation in $b$ needs just $i$ nodes by the bracket count. For a seed $r$ with $a_r\ne0$ in the residue field, determine $\lambda=a_{r+7}/a_r$ and use

$$
A(2,b)=\frac{h_{r+14}-\lambda h_{r+7}}{h_{r+7}-\lambda h_r},
\qquad J=(h_{r+7}-A(2,b)h_r)/a_r .
$$

The denominators used here are nonzero. At $r=6$ one uses $A(2,b)=h_{13}/h_6$ and ignores $J$. Both $J$ and the scalar multiplier at this last seed are set to zero as representatives, since the scalar vanishes identically on that progression. The strings below give coefficients in increasing powers of $b$.

| $r$ | $a_r$ | $h_r$ | $\lambda$ | $A(2,b)$ | $J$ |
|---:|---:|---|---:|---|---|
|1|1|5|0|606011|20306|
|2|5|65|6|635446|0000623|
|3|3|354|6|363011|5533364|
|4|3|053|3|63466|2441213|
|5|2|5333|6|052653|64301|
|6|0|4003|0|052653|0|
|7|3|00046|0|06666|0|

The table implies the following **exact orders at the origin modulo seven**. Here $j\ge0$.

| $i$ | $\operatorname{ord}_{b=0}\overline{D_i}$ |
|---|---:|
| $12+7j$ | $1$ |
| $6+7j$ | $j$ |
| $7$ | $3$ |
| $14+7j$ | $j+4$ |
| all others | $0$ |

Indeed the zero scalar seeds $6,8,14$ have orders $0,0,4$ in $h$ and multipliers of orders $1,0,1$. At $i=5+7j$ the constant of $h_{i+7}$ is $6a_i$, so the constant of $D_{i+7}$ is zero. The linear coefficient of $h_{i+7}$ is $5h_i(0)+4a_i$, nonzero at $i=5$ and then equal to $(5+4)a_i$ since $h_i(0)=a_i$ for $i\ge12$ in this class. For the remaining constants use the displayed table or the first seven orbits of the transcript.

In particular for **every** $m=13+7j$ the incoming equation has a unique simple zero $\xi_m$ of $D_{m-1}$ in $7\mathbb Z_7$ and

$$
\nu(D_{m-1}(b))=\nu(b-\xi_m)\quad (b\in7\mathbb Z_7),
\qquad \nu(\xi_m)=\nu(a_m)-\nu(m+1). \tag{5}
$$

The linear coefficient is a unit, so lifting is unique and every divided difference on that disk is a unit. A double physical root at depth $m$ would give an exactly **simple** root of this different, incoming polynomial at the origin. Formula (5) alone allows $\xi_m=0$.

## 5. Ranks on all possible central rows

The possible depths after reducing the scalar modulo seven and removing the directly nonzero first twelve are

$$
m=r+7j,\qquad r=13,14,15,\quad j\ge0.
$$

For every such $m$ the following three matrices are invertible over $\mathbb Z_7$:

$$
\mathcal B_m=\begin{pmatrix}p_{m-1}&d_{m-1}\\p_m&d_m\end{pmatrix},\quad
[V_i(c)]_{i=m-1,m,m+1;\ c=2,3,6},\quad
[a_{i-1},a_i,a_{i+1},p_i]_{i=m-1}^{m+2}. \tag{6}
$$

In addition $Z_m$ is a unit whenever $7\mid a_m$, including the initial depths 6 and 8. At every depth $i\ge1$, $D_i(0)$ and $D_i(3)$ cannot both vanish modulo seven. In particular the substitution of the physical direction for the bracket direction fails already modulo seven at every possible central zero.

Here is a finite certificate for (6). Evaluate (4) at $0,-2,3$, keeping $a_i$ as a fourth coordinate. Recover $p_i=(a_i+h_i(-2))/2$ and $Z_i=(h_i(0)-h_i(-2))/2$. For each starting center take the joint state of the six consecutive rows $m-2,\ldots,m+3$. Advance them simultaneously by (4). For the middle determinant of (6) track instead the three simultaneous rows of $W_i(x)=V_i(1+x)$ at $x=0,1,2,5$ under [the previous polynomial recursion](../equalmark/weighted7.md). Both joint states return to their initial values after six steps. The strings list the determinants in **time** order $j=0,\ldots,5$.

| $r$ | $\det\mathcal B$ | size three | size four | $p_{m-1}:p_m$ | $d_{m-1}:d_m$ |
|---|---|---|---|---|---|
|13|451326|222222|513264|$3:1$|$1:1$|
|14|326451|231546|264513|$1:1$|$-1:1$|
|15|513264|635635|513264|$1:0$|$1:1$|

The checks of the two single-row assertions iterate the four-coordinate state from each seed until the first repeated state, keeping every transient. All computations are in prime fields or over the integers. This is a recurrence certificate, not a period inferred from a list of values.

## 6. The exact scale of simultaneous cancellation

For every $n\ge1$,

$$
\boxed{\min\{\nu(a_{7n-1}),\nu(a_{7n+1})\}=n.} \tag{7}
$$

More precisely, write $n=7k+r$, $0\le r<7$. The left side neighbor has valuation exactly $n$ unless $r=0,2$, and the right side neighbor has valuation exactly $n$ unless $r=4$. In the exceptions the valuation is strictly larger, possibly infinite. This is a consequence of the earlier [slope theorem](../kernel/slopes/README.md) and [integral exponential](../kernel/residual.md). We include the leading units, as they also control the simultaneous mark correction.

Set $u=(-1)^{n+k}r!$ and use the arrays

$$
l=(0,32,7,43,2,3,20),\qquad h=(25,19,36,25,28,30,41).
$$

Then, modulo seven,

$$
\frac{a_{7n-1}}{7^n}\equiv-u\,l_r(2r)^k,\qquad
\frac{a_{7n+1}}{7^n}\equiv2u\,h_r6^k. \tag{8}
$$

For the right neighbor, apply (2) of §3 of the slope theorem at $1+7r+49k$. The normalized scalar $T_i=a_i/((i-1)!(i+1))$ satisfies $7^k k!\,s(i)^{-k}T_i\equiv h_r$ there, with $s(i)\equiv6$. Removing successive multiples of seven in $(7n)!$ gives $(7n)!/(7^n7^k k!)\equiv(-1)^{n+k}r!$ by the product of the six nonzero residues. On the left, if $r>0$, use $7r-1+49k$, with $s(i)\equiv2r$. Now $(7n-2)!/(7^{n-1}7^k k!)\equiv(-1)^{n-1+k}(r-1)!$, since $5!\equiv1$. Multiplication by $7n$ gives (8). At $r=0$, integrality of $T_{7n-1}$ gives valuation at least $n-1+\nu((n-1)!)+1+\nu(n)>n$ for $a_{7n-1}$. This proves (7)–(8).

Put $f_i=2(p_i+Z_i)$. A consequence **for the new correction** is

$$
\boxed{\min_{i=m-1,m}\nu(f_i)=
\begin{cases}
n & m=7n,\ n\ge7,\\
0 & m\ge13,\ m\equiv \pm1\bmod7 .
\end{cases}} \tag{9}
$$

For $m=7n$ and $n\ge15$ the same integrality gives $\nu(a_m)\ge n-1+\nu((n-1)!)\ge n+1$. By (1),

$$
7^{-n}(f_{m-1},f_m)\equiv 7^{-n}(3a_{m-1},-a_{m+1}/2)\pmod7 .
$$

Apply (7). For $7\le n<15$ use the eight integer computations in [separation.py](separation.py). For $m\equiv-1$ use $D_{m-1}(0)\equiv0$ and $a_{m-1}$ a unit with $2(m-1)^2+1\equiv2$. For $m\equiv1$ use $p_m\equiv0$ and $Z_m$ a unit. This proves (9).

Equivalently, express the column $(Z_{m-1},Z_m)^{\mathsf T}$ in the basis $\mathcal B_m$, with coordinates $(x_m,y_m)$. The minimum of $\nu(x_m+1),\nu(y_m)$ is the right side of (9) because the basis and its inverse are integral. Even arbitrarily deep cancellation cannot be exact in **both** rows of $p+Z$ in those ranges.

## 7. Why the central equation survives

The equal-weight question is about $a_m$, not simultaneous vanishing of $p_i+Z_i$. In fact (7) and (9) are consistent with (2). In the middle family $m=7n$ the first nonzero pair after division by $7^n$ comes entirely from the neighbors for $n\ge15$. The value of $a_m$ is invisible at that precision.

A stronger limitation can be proved for the data **restricted to (1), (6), (8), (9)**. Take $m=7n,\ n\ge15$, with $a_m\ne0$, and make the comparison over $\mathbb Z_7$ with $u=a_m/(m+1)$. Replace $P_m$ by $P_m-u(1+mc^2)$ and recompute $a_m,p_m$. Change $Z_{m-1},Z_m$ by half the respective residuals in §2. Set the new $D_i(0)$ to the new $a_{i+1}/(i+2)$ on those two rows, holding $d_i$ fixed. This preserves both identities (1) exactly and all three ranks (6), since the changes vanish modulo seven. The neighbor values in (8) about this center do not change. The changes in $p+Z$ are divisible by $7^{n+1}$, so (9) remains exact. Such centers exist, for example $m=7^h(1+7)$, $h\ge2$, by [the scalar unit criterion](../kernel/residual.md). This altered data set has a double central root. It fails §1 for the indicated symmetric lift and is **not** a solution of the full Lie recursion. The stronger [two-row criterion](repair.md) determines exactly when the reflected polynomial data can also be retained in a specified class.

The unresolved step is to exclude (2) for the actual, independently generated $Z_{m-1},Z_m$ over characteristic zero. No result here proves all-depth nonvanishing.
