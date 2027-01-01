# Six times k vertices. The signs of the Hamilton cycles

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.

[Zaslavsky, §6](https://people.math.binghamton.edu/zaslav/Tpapers/npc.pdf)
asks when both signs of Hamilton cycles occur. On the family
below we get an exact law, including the probability of **equal
numbers** of the two signs. This latter event is different from
balance of a signed graph. The graph is specified, the edge signs
are independent fair bits. Equivalently the switching class is
uniform, with no further identification by graph isomorphisms.

## 1. Triangulation and Hamilton cycles

For $k\ge2$ put $k$ quadrilateral sectors around nonadjacent
vertices $b,d$, with boundaries $b z_i d z_{i+1}$, indices
taken modulo $k$. Inside each add adjacent $x_i,y_i$, both
joined to $z_i,z_{i+1}$, with $x_i$ joined also to $b$ and
$y_i$ to $d$. The sectors are glued along the paths $b z_i d$.
This simple triangulation $T$ has $3k+2$ vertices and no
separating triangles (the listed six triangles per sector are
all triangles). Degrees are $2k$ at $b,d$, six at each $z_i$
and four at $x_i,y_i$. Its plane dual is simple, cubic, bipartite,
3-connected and has $6k$ vertices. Here $z_0,z_1$ remain distinct
for $k=2$.

Tours are unordered partitions of $T$ into two induced trees.
Indeed their two sides induce trees by planar duality and the
edge count, and conversely the duals of crossing edges form a
connected 2-factor. Use side bit 1 for $b$.

* If $d$ has bit 0, give $z_i$ arbitrary bit $u_i$. Then
  $x_i=(1-u_i)(1-u_{i+1})$, $y_i=1-u_i u_{i+1}$. Different
  bits force the choices by avoiding monochromatic triangles.
  Equal bits force the first choice adjacent to a same-bit pole
  by triangles, the other by avoiding a monochromatic quadrangle
  through that pole. Both sides are connected to their respective
  poles, and the monochromatic edges number $|V(T)|-2$, by one
  per triangle counted twice.
* If $d$ has bit 1, at most one $z_i$ has bit 1 by the quadrangle
  through the poles. Such a $z_i$ would force $x_i=y_i=0$
  and a monochromatic triangle with $z_{i+1}$. Thus all $z_i$
  have bit 0. Each pair $x_i,y_i$ is mixed or both 1.
  Exactly one pair must be both 1 to give a unique path from
  $b$ to $d$. Conversely these choices give two trees, the
  other tree connecting the $z_i$ along the remaining sectors.

Consequently $H=(k+2)2^{k-1}$. This count does not require
Barnette's conjecture.

## 2. Extremal paired states

Take $b z_0 x_0$ as outer triangle in [the paired-state
construction](pairs.md). The black faces are
$b z_i x_i,\ d z_i y_i,\ x_i y_i z_{i+1}$. In a cover every
nonroot must have degree two. The first type with $i>0$ forces
$z_i x_i$. The second at zero forces $d y_0$, and the third
at zero forces $y_0 z_1$. Now $z_1$ is full, forcing $d y_1$.
This fills $d$ and forces $z_i y_i$ for $i\ge2$. The third
type for every $i>0$ must use $x_i y_i$ since the two ends
still need one incidence each and have no other available faces.
The unique cover is a pentagon and $k-2$ triangles. Thus
$c=k-1$. There are only $2^{k-1}$ pairs. The state lower bound
forces all their second states to be distinct forest states.
The support bound is sharp at **every** order, though the
injection into tours need not be onto.

## 3. All signing classes and the quadratic sum

Represent a signing by the parities $\eta_v$ of the negative
edges around primal faces (vertices of $T$). They are uniform
subject to zero sum, since the boundaries of all but one face
form a binary cycle basis. A tour sign is $(-1)^{\sum_{v\in A}
\eta_v}$ on either side $A$. Take the following $3k+1$ independent
fair bits, with indices on the $k$-cycle.
$$
 p_i=\eta_{x_i},\quad \delta_i=p_i+\eta_{y_i},\quad
 v_i=\eta_{z_i}+p_i+p_{i-1},\quad B=\eta_b .
$$
All bit formulas are modulo two. In particular
$\eta_d=B+\sum(v_i+\delta_i)$. For the signed sum $S$
of the $H$ tours let $S=S_1+S_2$ in the order of §1. Put
$s_i=(-1)^{p_i}$. Then
$$
\begin{aligned}
 S_1&=(-1)^{B+\sum\delta_i}
 \sum_{u\in\mathbb F_2^k}(-1)^{\sum_i(v_i u_i+\delta_i u_i u_{i+1})},\\
 S_2&=(-1)^{\sum(v_i+\delta_i)}
       \sum_j(-1)^{\delta_j}
       \prod_{i\ne j}s_i(1+(-1)^{\delta_i}).                 \tag{1}
\end{aligned}
$$
The first equality is obtained by collecting the terms in
$u_i$ from the two adjacent sectors. The second chooses the unique
sector $j$ joining the poles. In particular one must retain
$\sum s_j$ when all $\delta_i=0$.

Let $r$ be the binary rank of the polar matrix of the quadratic
part, the adjacency matrix of the cycle edges with $\delta_i=1$
(adding parallel edges modulo two). Conditional on $\delta$,
$S_1$ is nonzero with probability $2^{r-k}$, then has magnitude
$2^{k-r/2}$ and fair sign from $B$. To see this, square the sum
and shift one input by $w$. The inner sum is zero unless $w$
is in the radical. On the radical the quadratic expression is
linear. The resulting sum is zero unless the linear functional
from $v$ agrees there, in which case the square is $2^{2k-r}$.

Here is the complete prescription for $S_2$.

1. If $|\delta|\ge2$, $S_2=0$.
2. If $|\delta|=1$, $r=2$ and $S_2$ has magnitude $2^{k-1}$
   with independent fair sign from the remaining $p_i$.
   Thus $\Pr(S=0\mid\delta)=2^{1-k}$.
3. At $\delta=0$ put $j=\sum p_i$ as an integer. Then
   $S_2=(-1)^{\sum v_i+j}(k-2j)2^{k-1}$. If $v\ne0$,
   $S_1=0$. If $v=0$, $S_1=(-1)^B2^k$. Average with
   $\Pr(j=l)=2^{-k}\binom kl$.

This proves that there are exactly **two** single-sign classes,
the trivial one and the class with face parities $\deg(v)/2-1$.
The latter has common sign $(-1)^{k-1}$. Indeed equality
$|S|=H$ requires $\delta=0$, $v=0$, all $p_i$ equal, and the
correct choice of $B$. Otherwise $|S|\le k2^{k-1}$, attained
when $\delta=0$, all $p_i$ equal and $v\ne0$. The smallest
nonzero minority proportion is therefore $1/(k+2)$. This tends
to zero, whereas the [cube gluings](../../../hamilton/cube_flux.pdf)
have a bound of one third.

## 4. An exact probability and its exponential rate

Put $a_\pm=(1\pm\sqrt{33})/4$. Define $E_k=0$ for odd $k$,
and for even $k$ put
$$
 E_k=2^{-3k}\left((2^k-1)\binom{k}{k/2}+\binom{k}{k/2-1}\right).
$$
Then
$$
\begin{aligned}
 \Pr(S\ne0)
 &=\frac{a_+^k+a_-^k-1-(-1)^k+2^{-\gcd(k,2)}}{2^k}\\
 &\qquad+\frac{1+k-(1+6k)2^{-k}}{2^k}-E_k\\
 &\sim \left(\frac{1+\sqrt{33}}{8}\right)^k .               \tag{2}
\end{aligned}
$$
For the first line average $2^{r-k}$ over the defect strings.
For the complete cycle, the radical is 2-periodic and has
dimension $\gcd(k,2)$. Otherwise it is one-dimensional on
each path of odd order and zero on paths of even order, by the
neighbor equations at successive vertices. Isolated vertices
count as paths. If there are $l>0$ missing edges, mark one of
them. The clockwise gaps are a composition into $l$ positive
parts, with factor $1/2$ for each odd part. Divide the $k$
starting positions by the $l$ choices of mark. Thus their total
weight is
$$
 -k[z^k]\log\left(1-\frac{z/2+z^2}{1-z^2}\right)
       =a_+^k+a_-^k-1-(-1)^k.
$$
At exactly one defect replace $2^{2-k}$ by $1-2^{1-k}$.
At zero defects replace $2^{-k}$ by $1$, then subtract the
null outcomes from §3. These consist of $v\ne0$ and $j=k/2$,
or $v=0$ and $j=k/2\pm1$ with opposite signs. This is precisely
the correction $E_k$. It matters already at $k=2$.

For example $k=3$ gives $\Pr(S=0)=11/32$ and $k=6$ gives
$138747/262144$. [The program](rings.py) checks every class
through $k=6$ by direct Hamilton walks in the dual and an
integer Walsh transform, and compares the complete histogram
with (1) and the zero cell with (2). [Results](rings.txt).
