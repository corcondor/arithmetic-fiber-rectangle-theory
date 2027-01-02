# The full layer with exactly one factor of 13

Original idea by Yuta Shibahara. Research developed jointly with AI.

Let $L_m$ be the integer for the single bracket, $S_m=L_m/(4^{m-1}(m-1)!)$, $p=13$, $h=p^2=169$, $P=p^3=2197$, and $\nu=\nu_{13}$ with $\nu(0)=+\infty$. Use [the reversed recurrence](method.md) and [the general proof](lift.md).

**Theorem.** Write $m=p k+Pq$, $1\le k< h$, $p\nmid k$, $q\ge0$. This is exactly the set $\nu(m)=1$, with all quotient sizes allowed. Let

$$
\mathcal H=\{18,47,90,96,108,157,162\}.
$$

For each $k\in\mathcal H$ there is a unique root $\alpha_k\in\mathbb Z_{13}$ of the normalized interpolation below. Then

$$
\nu(L_m)=\nu((m-1)!)-q-\nu(q!)+
\begin{cases}
0& k\notin\mathcal H,\\
1+\nu(q-\alpha_k)& k\in\mathcal H.
\end{cases}
$$

So 149 of the 156 progressions are free of zeros and each of the other seven contains at most one integer zero. The existence of each 13-adic root is proved. Whether any of them is a nonnegative ordinary integer remains open.

## One calculation for the whole layer

Here $f(i)=2i^2(i+1)$, $D=x\partial_x$, $K=W^3/x^2$, $\beta_i=[x^i]B/(i+1)$, $\beta=\sum_{i\ge1}\beta_i x^i$. These coefficients are integral at $p$ since, with $V=W\partial_x W$, one has $B=\partial_x(W^2\partial_x V-V^2/2)$. Put

$$
R(i)=-2i(i+1),\quad
C=(1-K R(D))^{-1}\beta,\quad H=(1-K R(D))^{-1}K.
$$

The inverses exist by triangularity. Let $w=f(m)/h\bmod p=2k^2\bmod p$, a unit. At every internal vertex $i$ with $P\nmid m-i$, the following rule holds in $\mathbb F_p$ after cancelling common factors:

$$
\frac{f(i)}{m-i}\equiv R(i)+
\begin{cases}
0& h\nmid m-i,\\
w/((m-i)/h)& h\mid m-i.
\end{cases}
$$

Indeed $(f(i)-f(m))/(m-i)$ is polynomial and reduces to $R(i)$ since $p\mid m$. The valuation of $f(m)$ is two.

Write $z_0(m)=1$ and

$$
z_d(m)=\frac{f(m-d)}{d}\sum_{i=0}^{d-1} [x^{d-i}]K\,z_i(m),\qquad
c_P(m)=\sum_{i=0}^{P-1} [x^{P-i}]K\,z_i(m).
$$

For this last identity one can always take $m\ge P+pk$ in the same progression. Expand each internal vertex into its $R$ term and its possible extra term. In forward order between consecutive uses of the extra term, the starting index is a multiple of $p$. Translation by it leaves $R$ unchanged modulo $p$. Thus the sum of all intervening paths of positive length $d$ using $R$ internally and no endpoint factors is $[x^d]H$. Both external endpoints of the length $P$ calculation are multiples of $p$ as well. Put $H_l=[x^{lh}]H$. The calculation reduces to compositions of $p$ with each part $d$ weighted by $H_d$ and each proper partial sum $u$ in forward order weighted by $w/(p-u)=-w/u$.

To sum these compositions, set

$$
Z(t)=\exp\left(-w\sum_{l=1}^{p-1}H_l t^l/l\right)
$$

using arbitrary integral lifts. The equation $t Z'=-w(\sum_{l< p,\ l\ge1} H_l t^l)Z$ gives precisely the factors $-w/u$ through $u=p-1$. At degree $p$ only the term with factorial $p!$ can survive after multiplication by $p$ and reduction. Wilson's formula gives $p[t^p]Z\equiv w H_1$. Hence

$$
c_P(m)\equiv\sum_{l=1}^p H_l[t^{p-l}]Z
\equiv H_p-H_1\pmod p .
$$

The computed list $H_1,\ldots,H_p$ is

$$
(2,5,8,1,12,2,7,6,11,4,6,8,6).
$$

In particular $w c_P=8k^2\bmod13$ is a unit throughout the layer. This is the required hypothesis for [the interpolation](lift.md).

## Seeds and slopes

For $r=pk$ write $k=j+pb$ with $1\le j< p$ and $0\le b< p$. The same expansion, now starting from the seed $\beta$, gives $S_r/(r+1)\equiv d_b$ with

$$
d_l=[x^{pj+lh}]C+w\sum_{i<l,\ i\ge0}\frac{H_{l-i}}{b-i}d_i,
\qquad 0\le l\le b .
$$

The $C$ term sums paths with no extra term. Otherwise fix the final use of an extra term at $pj+ih$. This gives the sum. All these calculations use only the two fixed series through degree 2197 in the field. The only cases $d_b=0$ are exactly $\mathcal H$ above.

Define $F(q)=\sum_{d=0}^{m-1}z_d(m)\beta_{m-d}/z_{qP}(m)$ for integers $q\ge0$. By the general result its series coefficients $[X^i]F(X)$ belong to $p^i\mathbb Z_p$. Also $p^q q! z_{qP}(m)$ is a unit and $p\nmid m+1$. Consequently

$$
\nu(L_m)=\nu((m-1)!)-q-\nu(q!)+\nu(F(q)).
$$

For $k\notin\mathcal H$, $F(q)$ is always a unit. In the exceptional cases the following are exact finite reductions. The slope is $(F(1)-F(0))/p\bmod p$.

| $k$ | $F(0)\bmod13^3$ | $F(1)\bmod13^2$ | slope | $\alpha_k\bmod13^5$ |
| ---: | ---: | ---: | ---: | ---: |
|18|676|39|3|83187|
|47|611|0|5|72502|
|90|1833|78|8|56625|
|96|1339|91|8|214427|
|108|2028|52|4|30043|
|157|195|130|8|136074|
|162|1703|91|6|237174|

In these seven cases $F/p$ reduces to an affine polynomial of nonzero slope. Every root modulo $p^j$ lifts uniquely to a root modulo $p^{j+1}$ by solving a linear equation with the same slope. For all $x,y\in\mathbb Z_p$ with $x\ne y$, the divided difference of $F/p$ is a unit since it reduces to this slope. Taking $y=\alpha_k$ now proves the valuation formula, including the possibility of an actual zero.

## Reproducing the certificate

Run `python3 -B thirteen.py` in this directory. See [source](thirteen.py) and [output](thirteen.txt). The script computes $F(0),\ldots,F(5)$ modulo $13^6$ for the seven exceptional cases. The degree-five truncation of $F$ gives the same values modulo $13^6$ everywhere. Its forward-difference interpolation on $0,\ldots,5$ has only unit denominators, so solving a digit at a time gives the displayed root precision. The case $q=0$ is cross-checked by the ordinary forward path recursion. At $q=1$ a separate forward computation evaluates $pS_m$, carrying one extra digit through the sole division by $p$ at $i=r$.

The reverse computation stores $p^u u! z_d$ at distance $d$ with $u=\lfloor d/P\rfloor$. For a jump $i\to d$ the intermediate factor is the product of $p j$ over $i< jP< d$. When $d=jP$ the remaining $pj$ cancels in $f(m-d)/d$ to leave $f(m-d)/h$. All operations are integral at 13. At a split of the index range the intermediate factor separates into a factor depending on $i$ and one depending on $d$, which permits ordinary convolution. Three guard digits suffice in forming $\beta$ because the largest index plus one is below $13^4$.
