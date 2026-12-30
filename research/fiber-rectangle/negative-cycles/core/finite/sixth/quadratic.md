# Two separated binary scales

This extends the path estimates and the stabilization theorem in [next.md](next.md). Use the same notation $v,s,T,\tau,b,\mathcal U_n$ and the same equation numbers as there.

**Theorem.** Fix a nonnegative integer $M$ and a positive odd integer $J$. Then

$$
 \mathcal U_{M4^a+J2^a}\quad\text{converges in }\mathbb Q_2
 \qquad(a\to\infty).
$$

In particular, for $0\le M<20$, the valuation of this limit is $d_{\lfloor M/4\rfloor}$, where $(d_0,d_1,d_2,d_3,d_4)=(0,2,-1,0,-1)$ by [the five intervals](outer.md). Convergence alone leaves open the valuation and possible vanishing for larger $M$.

## Bounding the path lengths

Fix $n=M4^a+J2^a$, so $v(n)=a$. Let $C\ge3$ be a constant with $n<2^{2a+C}$ for all $a$. Break each descending path at every multiple of $2^a$, as for (2). Edges into nonmultiples each cost at least one. For a segment of $m$ edges between two successive visited multiples $j>i$, put $D=v(n-i)\le2a+C$. The individual edge bound gives total cost at least $m+a-D$. In particular $m\ge a+2$ gives cost at least $2a+2-D$. For smaller $m$, use (2) with $t=a$, valid since $2m<2^a$ for all large $a$. In that formula $C$ denoted the binary carry count. Here call the count $C_{\rm bin}$. The same estimate gives cost at least

$$
 2a+2-D .
$$

A negative segment requires $2^{2a+3}\mid n-i$. The number of such endpoints is bounded by $2^C$, and each costs at worst $-C$. The total of all negative contributions is therefore at least $-H$, with $H=C2^C$, independently of $a$.

Fix an absolute precision $2^k$, $k\ge1$. In any path of cost less than $k$, each segment and the terminal part have cost less than $k+H$. Every visited multiple $i<n$ thus satisfies $D\ge2a+3-k-H$. Hence the list of visited multiples is selected from a fixed finite list

$$
 i=n-h2^{2a-L},\qquad L=k+H,\qquad 0\le h<2^{C+L}.
$$

For all large $a$ a candidate is positive precisely when $M2^L-h\ge0$, and it has valuation $a$. Each segment also satisfies $m<k+H+a+C$ by the individual edge bound. This implies $2m<2^a$ for large $a$. Thus (2) applies throughout. The carry count $C_{\rm bin}$ plus the sum of $\tau$ valuations is at least $m/2$, since odd increments force at least one carry per pair and each even increment contributes at least one to the valuation sum. Equation (2) gives cost at least $m/2-C$, so $m<2(k+H+C)$. The terminal part, consisting only of edges into nonmultiples, has fewer than $k+H$ edges. The entire length is now bounded independently of $a$.

## Finitely many patterns

For a segment between successive multiples, (2) bounds $C_{\rm bin}$ for every retained path. The increments $\delta_\ell+2$ sum to $d+2m$, where $d=j-i$ is a fixed multiple of $2^{2a-L}$. Thus the total digit sum of the increments is bounded. As in Section 5 of [next.md](next.md), no input bit can lie deep in the gap between the low bits of $2m$ and the high bits of $d$. It would force an unbounded number of binary carries through the zero output bits. Each shifted increment thus has the form $A2^{2a-L'}+c$ with nonnegative $A,c$ in fixed finite lists, for some sufficiently large fixed $L'$.

For a nonempty terminal part from its last multiple $j$ to its final vertex $i$, let $m$ now denote the length of that part and $u$ run over its internal vertices. Summing (1) gives

$$
 2-m+s(i-1)-s(j+1)
 +\sum_\ell \left(s(\delta_\ell+2)+v(\tau_{\delta_\ell+2})\right)
 +\sum_u\left(v(u)+v(u+1)-1\right).
$$

All targets are nonmultiples, so $v(u)=v(n-u)$ there, and likewise at $i$. The digit sum $s(j+1)$ is bounded because $j=(M2^L-h)2^{2a-L}+J2^a$. Hence $s(i-1)+\sum_\ell s(\delta_\ell+2)$ is bounded. The inputs $i-1,\delta_1+2,\ldots,\delta_m+2$ sum to $j+2m-1$, which has three separated bit ranges at heights $0,a,2a$. Applying the same bounded-carry argument in both gaps gives a fixed finite list of forms

$$
 A2^{2a-L'}+B2^{a-L'}+c,\qquad A,B,c\ge0.
$$

Enlarge $L'$ if necessary. All positivity and ordering tests stabilize for these expressions. The rule that internal vertices be nonmultiples of $2^a$ also stabilizes, as can be seen by reducing their expressions modulo $2^a$. Thus the relevant paths lie in finitely many patterns for all large $a$. The lists may be enlarged to include paths of cost at least $k$.

## Contributions of the patterns

Along a fixed pattern every factorial argument is a sum of two separated nonnegative powers-of-two blocks with a fixed signed offset. The odd parts of these factorials converge 2-adically. To extend Section 6 of [next.md](next.md) to two blocks, observe that for $y>0$ and $v(x)\ge q+\lfloor\log_2 y\rfloor$ one has

$$
 O(x+y)\equiv O(x)O(y)\pmod{2^q},\qquad O(m)=m!/2^{v(m!)}.
$$

Indeed for $1\le u\le y$ the odd parts of $x+u$ and $u$ are congruent modulo $2^q$. The fixed offset is handled as in the one-block argument. If a factorial argument is a difference of partial sums, use the suffix of the path instead. Each vertex is $1+(i-1)$ plus the decrements that remain before the endpoint $i$, so only the bounded offset can be negative.

For each segment, after removing the factors $\tau_{\delta_\ell+2}$, formula (2) gives an eventually constant valuation or one tending to positive infinity. Indeed $2v(i)-D$ is constant because $D=2a-L+v(h)$ at the endpoint. The digit sums and carry counts stabilize by the preceding pattern description. The internal terms $v(u)+v(u+1)-1$ either stabilize or tend to infinity. For the terminal part the same conclusion follows from its displayed cost with the $\tau$ valuations omitted. All remaining odd factors converge by the factorial argument and the analogous elementary fact for the odd part of each index. Finally $\tau_{\delta_\ell+2}$ and the final $b_i$ converge by the eventual power-of-two periodicity of Section 4 of [next.md](next.md). This includes a path with no terminal edges.

Each of the finitely many patterns thus contributes a convergent 2-adic sequence. All other paths vanish at the prescribed precision. As the precision was arbitrary, this proves the theorem.
