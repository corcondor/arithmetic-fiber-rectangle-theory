# Dyadic families in the repeated cut

Use the integer recurrence of the fourth note, specialized to $b=5$. Write $L_n=h_{n,0}$, $v=v_2$ and $s(j)$ for the binary digit sum. For an exponential series $T$ denote its coefficient of $z^j/j!$ by $T_j$.

**Proposition.** We have $v(L_n)=3n-3-v(n)$ on the following two families.

* $n<2^{2t+2}$ with $t=v(n)$.
* $n=2^a-1$ or $3\cdot 2^a-1$, $a\ge2$.

These families concern the repeated Lie word itself.

## The triangular operator

Set $D=t\partial_t$, $G(t)=\sum_{j\ge1}g_j t^j/(4^{j-1}(j-1)!)$ and
$A_r(t)=\sum_{j\ge r} h_{r,j-r}t^j/(4^{j-1}(j-r)!)$. Symmetrization of the recurrence for $g$ and direct coefficient extraction give

$$
 (D-1)G=(DG)(D^2G)-2G D^3G,\qquad A_1=D^4G,\qquad
 A_{r+1}=(P-r)A_r,\quad P=D+2D^2(GD)-(D^2G)D .
$$

Use $x=G(t)$ and $W(x)=DG(t)$. This change of variable has linear coefficient one. In these coordinates $D=W\partial_x$ and

$$
 \frac xW=1-WW'+2x(WW')',\qquad
 P=D_x+2\partial_x(W^3\partial_xD_x),\qquad D_x=x\partial_x.
$$

The second identity follows by collecting the coefficients of the first three derivatives using the first identity. Set $T(z)=2W(z/2)$ and $B(z)=2A_1(t(z/2))=(T\partial_z)^3T$. Then

$$
 T=z+T^2T'/2-T D_z(TT'),\qquad D_z=z\partial_z.
$$

Work in exponential series with integral coefficients. The operation $T^2/2$ preserves integrality for zero constant term, by pairing terms and using the even central binomial coefficient. It respects congruences modulo four since $(T+4R)^2/2-T^2/2=4TR+8R^2$. The recurrence determines each nonconstant coefficient from earlier ones.

## A congruence for every edge coefficient

Put $U=\cos z+\sin z$ and $V=U'$. In exponential series modulo four,

$$
 T\equiv U-1,\qquad T^3/2\equiv -(U-1)^2+z(U-1).
$$

Indeed $U^2=1+\sin(2z)$, $UV=\cos(2z)$, $\sin(2z)/2\equiv z$ and $\cos(2z)\equiv1$. Substituting $U-1$ in the recurrence for $T$ gives

$$
 z+V-1+zV-z(U-1)U
 \equiv V-1+2z\cos z\equiv U-1.
$$

Here $z\sin(2z)\equiv0$ and $2z\cos z\equiv2\sin z$. The second identity follows by multiplying $(U-1)^2/2=1-U+\sin(2z)/2$ by $U-1$. In particular $T_j$ is odd for $j\ge1$. If $R_j$ is odd for all $j\ge1$, the coefficient $(T\partial_z R)_n$ is odd for $n\ge1$ by the binomial sum $2^n-1$. Hence all $B_n$ with $n\ge1$ are odd.

Writing $\tau_j=(T^3/2)_j$, for $j\ge3$ we obtain $\tau_j\equiv2U_j+jU_{j-1}\pmod4$. Thus for $d\ge1$

$$
 v(\tau_{d+2})=
 \begin{cases}
 0&d\text{ odd},\\
 1&d\equiv2\pmod4,\\
 \text{at least }2&4\mid d.
 \end{cases}
$$

## Paths to the leading coefficient

In exponential coordinates $2A(t(z/2))$ the triangular matrix of $P$ has diagonal $j$ and for $1\le i<j$ the entry

$$
 C_{j,i}=2i\binom{j+1}{i-1}\tau_{j-i+2}.
$$

Fix $n$ and let $w_n=1$ and $w_i=\sum_{j>i}w_j C_{j,i}/(n-i)$ for $i<n$. This is the left eigenvector of the truncation through $n$. As $A_n$ starts at degree $n$, the recursion gives

$$
 n!2^{1-n} L_n/4^{n-1}=(n-1)!\sum_{i=1}^n w_i B_i.
$$

It suffices to prove the sum on the right is a dyadic unit. Its empty path gives the odd integer $B_n$. A nonempty path starts at $n$ and descends through positive indices, with multiplier $C_{j,i}/(n-i)$ at each step $j\to i$, and $B_i$ at its endpoint. The valuation of the edge is

$$
 c(j,i)=1+v(i)-v(n-i)+s(i-1)+s(d+2)-s(j+1)+v(\tau_{d+2}),\qquad d=j-i .
$$

Here $v\binom{j+1}{i-1}=s(i-1)+s(d+2)-s(j+1)$ is nonnegative.

## Large powers of two dividing the index

Let $t=v(n)$ and $n<2^{2t+2}$. For $t\le3$ it suffices to check $n\le255$ by the integer recurrence. Suppose $t\ge4$. Break each path at the multiples of $2^t$. Each edge into a nonmultiple costs at least one, since $v(n-i)=v(i)$. Consider a segment from $j$ to a smaller multiple $i$ with $m$ edges and no intermediate multiple. Its last edge costs at least $1+t-(2t+1)=-t$. Hence $m\ge t+2$ suffices.

Suppose $m\le t+1$, and let the successive positive increments in descending order be $\delta_\ell$, of sum $d=j-i$. Add the displayed edge costs. Each internal index $u$ has $s(u-1)-s(u+1)=v(u)+v(u+1)-2\ge-1$. At the ends use $s(i-1)=s(i)+v(i)-1$ and $s(j+1)=s(j)+1$. Since $s(j)\le s(i)+s(d)$ the cost is at least

$$
 2t-v(n-i)-1+s(d+2m)-s(d)
 + \underbrace{\sum_\ell s(\delta_\ell+2)-s(d+2m)}_{C}
 +\sum_\ell v(\tau_{\delta_\ell+2}).
$$

Here $2m<2^t$, so $s(d+2m)-s(d)=s(2m)\ge1$. The carry count $C$ is nonnegative. The last two terms sum to at least two. Indeed if $o$ of the increments are odd, at least $o/2$ carries occur in bit zero and every even increment contributes at least one through $\tau$. This suffices for $m\ge3$ because $o$ is even. For $m=2$ and both odd, the carry from bit zero forces a second carry in bit one since $4\mid d+4$. For $m=1$ use $4\mid d$. Thus the cost is at least one even at $v(n-i)=2t+1$. Every nonempty path has positive cost.

## Large powers of two dividing the next index

Rearrange the edge cost as

$$
 c(j,i)=s(i+1)-s(j+1)
 +J(d)+2v(i)+v(i+1)-v(n-i),\qquad
 J(d)=s(d+2)-1+v(\tau_{d+2}).
$$

Always $J(d)\ge1$. For odd $d$, $d+2$ is odd and greater than one. For even $d$, the extra factor from $\tau$ suffices. If $4\mid d$ then $J(d)\ge3$. For even $d$, $J(d)=1$ exactly when $d+2$ is a power of two at least four.

If $n=2^a-1$ then $v(n-i)=v(i+1)$ for every $0<i<n$. Every nonempty path has positive cost after telescoping the digit sums.

Let $S=2^a$ and $n=3S-1$, $a\ge2$. For $i<n$, the difference $v(i+1)-v(n-i)$ is zero except at $i=S-1$ where it is $-1$ and $i=2S-1$ where it is $+1$. The telescoped digit sum is at least $-1$, so paths of length three or greater cost at least one. A one-edge path could have zero or negative cost only if $i+1$ is a power of two. If $i+1=S$ or $2S$, use $4\mid d$. If $i+1<S$ and $i+1\ge4$, again $4\mid d$. For $i+1=2$ use $d+2=3S$, which gives $J(d)=2$.

For two edges, a tie requires a final digit sum one, a visit to $S-1$, and both targets odd with $J(d)=1$ for each edge. The visit to $S-1$ cannot be first since $4\mid 2S$. Thus the endpoint is $S-1$. The two even decrements must satisfy $d_1+d_2=2S$ and both $d_i+2$ are powers of two at least four. The only possibilities are $2$ and $2S-2$ in either order, since $2S+4$ has two binary digits set. In both cases the intermediate target is odd and its successor differs from $S$ and $2S$. Both paths have cost exactly zero, so their two dyadic units sum to zero modulo two. All other nonempty paths have positive cost.

This proves the proposition from the empty path in both families.
