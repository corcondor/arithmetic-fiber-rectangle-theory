# Another dyadic band and stabilization of the normalized coefficient

Write $v=v_2$ for the 2-adic valuation, $v(0)=+\infty$, and $s(j)$ for the number of ones in the binary expansion of $j$. In the repeated Lie cut with $b=5$, let $L_n=h_{n,0}$ be the integer coefficient of the fourth note and put

$$
 \mathcal U_n=\frac{nL_n}{8^{n-1}}.
$$

**Theorem 1.** If $t=v(n)\ge1$, $B=2^{2t+2}$ and $2B<n<3B$, then

$$
 v(\mathcal U_n)=-1,\qquad v(L_n)=3n-4-t.
$$

**Theorem 2.** For every fixed positive odd integer $M$, the sequence $\mathcal U_{M2^a-1}$ has a limit in $\mathbb Q_2$ as $a\to\infty$. Equivalently its terms agree to any prescribed absolute 2-adic precision once $a$ is sufficiently large. The limit may depend on $M$. This assertion alone does not prove that the limit is nonzero.

Both statements concern the single repeated Lie word. All sums used to define its coefficients at finite $n$ are rational.

## 1. Setup

For convenience the underlying integer recurrence can be written

$$
\begin{aligned}
 g_1&=1,\qquad
 g_m=-2m\sum_{i+j=m,\ i,j>0}\binom{m-2}{i-1}g_i g_j
             (ij+2(i-j)^2),\\
 h_{1,p}&=(p+1)^4g_{p+1},\\
 h_{r+1,p}&=h_{r,p+1}+4\sum_{a=0}^p\binom pa i(2m^2-l^2)h_{r,a}g_l,
 \quad i=r+a,\quad m=r+p+1,\quad l=m-i .
\end{aligned}
$$

Here is a derivation of the path expression used below. Set $D=t\partial_t$, $G=\sum_{m\ge1}g_m t^m/(4^{m-1}(m-1)!)$ and $A_r=\sum_{m\ge r} h_{r,m-r}t^m/(4^{m-1}(m-r)!)$. Coefficient extraction gives

$$
 (D-1)G=(DG)(D^2G)-2G D^3G,\qquad
 A_1=D^4G,\qquad A_{r+1}=(P-r)A_r,\qquad
 P=D+2D^2(GD)-(D^2G)D .
$$

For the first formula, symmetrizing $i^2(j-2i)$ gives $-(i+j)(ij+2(i-j)^2)/2$. With $x=G(t)$, $W(x)=DG(t)$ and $D_x=x\partial_x$, the chain rule gives

$$
 D=W\partial_x,\qquad x/W=1-WW'+2x(WW')',
 \qquad P=D_x+2\partial_x(W^3\partial_xD_x).
$$

Let $z=2x$, $D_z=z\partial_z$ and write $T_j$ for the coefficient of $z^j/j!$ in an exponential series $T$. Define

$$
 \begin{aligned}
 T(z)&=2W(z/2)=z+T^2 T'/2-TD_z(TT'),\\
 \tau&=T^3/2,\qquad b=(T\partial_z)^3 T.
 \end{aligned}
$$

In the exponential coordinates $2A_r(t(z/2))$, $t(x)=G^{-1}(x)$, the operator $P$ has diagonal entries $j$ and lower triangular entries

$$
 C_{ji}=2i\binom{j+1}{i-1}\tau_{j-i+2},\qquad 1\le i<j .
$$

Indeed apply the displayed differential operator to a monomial and rescale. At fixed $n$ the left eigenvector of its truncation through $n$ is given by $w_n=1$ and $w_i=\sum_{j>i} w_j C_{ji}/(n-i)$. Apply it to $A_n=(P-n+1)\cdots(P-1)A_1$. Since $A_n$ starts in degree $n$ and $G=t+O(t^2)$, cancellation of $(n-1)!$ gives

$$
 \mathcal U_n=\sum_{i=1}^n w_i b_i .
$$

This is a sum over paths descending from $n$ through positive integers, including the empty path. Each edge $j\to i$ contributes $C_{ji}/(n-i)$, the final vertex $i$ contributes $b_i$.

## 2. Edge valuations

All coefficients above in $T,\tau,b$ are integral. In exponential coordinates, division by two in $T^2/2$ is integral by pairing and the even central binomial coefficient, since $T_0=0$. Also this operation respects congruences modulo $2^k$ for $k\ge1$. The recursion determines each coefficient of $T$ from earlier ones.

Write $U=\cos z+\sin z$, $V=U'$. We claim

$$
 T\equiv U-1\pmod8.
$$

Use $U^2=1+\sin(2z)$, $UV=\cos(2z)$, and the exponential-series congruences

$$
 \sin(2z)/2\equiv z-4z^3/3!,\qquad
 \cos(2z)\equiv1-4z^2/2!\pmod8 .
$$

The expressions with factorial denominators are basis elements of the integral exponential-series ring. Substituting $U-1$ on the right of the equation for $T$ gives

$$
\begin{aligned}
 z+V-1+4z^2/2!+(z-4z^3/3!)V-z(U-1)U
 &\equiv V-1+2z\cos z-4(z^3/3!)V\\
 &\equiv V-1+2\sin z=U-1\pmod8 .
\end{aligned}
$$

In the first line use $z\sin(2z)\equiv 4z^2/2!$. In the second compare coefficients using $\binom j3$ even for even $j$, and $\binom j3\equiv(j-1)/2\pmod2$ for odd $j$. The recursion now proves the claim.

Thus $T_j$ is odd for $j\ge1$. If $R_j$ is odd for $j\ge1$ then $(T\partial_z R)_j$ is odd for $j\ge1$ by the binomial sum $2^j-1$. Every final factor $b_i$ is therefore odd. Also

$$
 \tau\equiv-(U-1)^2+(z-4z^3/3!)(U-1)\pmod8 .
$$

For $j\ge4$ this gives $\tau_j\equiv 2U_j+j U_{j-1}-4\binom j3 U_{j-3}\pmod8$. Checking $j=3$ separately gives the convenient rule

$$
 \min(v(\tau_{d+2}),3)=\min(v(d),3)\qquad(d\ge1).
$$

At fixed $n$ the cost of an edge $j\to i$ means its valuation. For $d=j-i$ the factorial identity $v(k!)=k-s(k)$ gives

$$
 c(j,i)=1+v(i)-v(n-i)+s(i-1)+s(d+2)-s(j+1)+v(\tau_{d+2}).
 \tag{1}
$$

## 3. The band $2B<n<3B$

First take $t=v(n)\ge4$. Break each path at the multiples of $2^t$. An edge into a nonmultiple costs at least one, since $v(i)=v(n-i)$ there. This includes the entire terminal part after the final multiple.

Consider a segment from one multiple $j$ to the next visited multiple $i$, with no internal multiple. Write $m$ for its number of edges, $\delta_\ell$ for its positive decrements, $d=\sum\delta_\ell=j-i$ and $D=v(n-i)$. Then $D\le 2t+3$. Each edge except the last costs at least one, and the last costs at least $1+t-D$. Thus $m\ge t+3$ gives a strictly positive cost if $D\le2t+2$ and at least zero otherwise.

For $m\le t+2$, we have $2m<2^t$. Define three nonnegative integers

$$
 \begin{aligned}
 K&=s(i)+s(d)-s(j),\\
 C&=\sum_\ell s(\delta_\ell+2)-s(d+2m),\\
 R&=\sum_{\text{internal }u}\big(v(u)+v(u+1)-1\big).
 \end{aligned}
$$

Here $K$ and $C$ count binary carries, with a carry of two counted twice. Summing (1), using $s(j+1)=s(j)+1$, $s(i-1)=s(i)+v(i)-1$, $s(u-1)-s(u+1)=v(u)+v(u+1)-2$ and $s(d+2m)=s(d)+s(2m)$, gives the exact segment cost

$$
 2v(i)-D-1+K+R+s(2m)+C+\sum_\ell v(\tau_{\delta_\ell+2}).
 \tag{2}
$$

The last two terms sum to at least two. For one edge this follows from $2^t\mid d$. For two edges that are both odd decrements, there is a carry in bit zero and at least one in bit one since $4\mid d+4$. For two even decrements both $\tau$ factors contribute. For $m\ge3$ there are an even number $o$ of odd decrements. They force at least $o/2$ carries in bit zero, and the $m-o$ even decrements contribute at least $m-o$.

Consequently every segment costs at least $2t+2-D$, with the additional $K$ in (2) for the short segments. Only the endpoint $n-B$ can have cost zero as a lower bound and only $n-2B$ can have cost $-1$ as a lower bound, with $B=2^{2t+2}$. A path of cost $-1$ would have to end at $n-2B$ and pass no other multiple except possibly $n-B$. But the first segment into $n-B$ has $K=s(n-B)+s(B)-s(n)=1$, since $2B<n<3B$. Long segments into $n-B$ already cost at least one. Thus every path of cost $-1$ consists of a single segment with $d=2B$.

In that segment $v(i)=t$, $D=2t+3$ and $K=0$. Attaining cost $-1$ requires $R=0$, $s(2m)=1$ and $C+\sum v(\tau)=2$. One edge is excluded by $8\mid d$. If $m$ is a power of two at least four, the bounds above are strict except possibly when four increments are odd. Four odd increments give two carries in bit zero and another in bit one. Thus only $m=2$ remains.

* With two even decrements both $\tau$ contributions must have valuation one and $C=0$. Their shifted decrements are positive multiples of four summing without carries to $d+4$, hence they are $4,d$ in either order. The two paths have decrements $(2,d-2)$ and $(d-2,2)$. Both have $R=0$.
* With two odd decrements, $C=2$ forces both shifted decrements to have exactly two binary digits set, since $s(d+4)=2$ and each odd shifted decrement exceeds one. Thus they are $d+1$ and $3$. At the internal odd vertex $u$, the condition $R=0$ is $u\equiv1\pmod4$, so the first decrement is $3\bmod4$. Only $(d-1,1)$ works.

The three paths have cost $-1$, every other path has higher cost, and the three units left after multiplication by two sum to an odd number. This proves the theorem for $t\ge4$. The accompanying exact modular computation in [band.py](band.py) checks all 28 cases $t=1,2,3$. It uses the triangular matrix from Section 1. Starting at $n$, the minimum path cost $m_i$ to each $i$ is computed by the descending recursion

$$
 m_n=0,\qquad m_i=\min_{j>i}(m_j+c(j,i)).
$$

Replacing $w_i$ by $2^{-m_i}w_i$ makes every transition 2-integral. The implementation takes the odd part of each factorial and each denominator before modular inversion. It retains twelve bits of every odd part, with an explicit check that all the computed $\tau$ values have enough precision. Thus a nonzero final residue gives an exact valuation. No extrapolation is used.

## 4. Periodicity of the coefficients at fixed precision

We first show that for every $k\ge1$ the sequences of coefficients $T_j,\tau_j,b_j$ are eventually periodic modulo $2^k$ with periods that are powers of two. It suffices to represent each series modulo $2^k$ by a finite sum of $P(z)e^{d z}$, with $d$ a nonnegative integer and $P\in\mathbb Z[1/2][z]$. Indeed, after clearing a fixed power of two from the denominators, each term in an exponential coefficient is a falling factorial in $j$ times $d^{j-l}$ for a fixed $l$. At fixed precision the latter vanishes eventually for even $d$, and has power-of-two period for odd $d$ by Euler's theorem.

Write $\Phi(T)=z+T^2 T'/2-TD_z(TT')$. For two integral exponential series with zero constant term, differing by $2^k Z$ and both congruent to $E=e^z-1$ modulo two, the difference of their images under $\Phi$ is

$$
 2^k \mathcal M Z\pmod{2^{k+1}},\qquad
 \mathcal M=(E+z)(1+\partial_z).
$$

In taking the linearization, the only quadratic term with a denominator two contains $Z^2/2$, which is integral. To check the formula, work modulo two, where $E^2=0$, $E'=E''=1+E$, $EE'=E$, and $E^2/2\equiv E+z$ by its exponential coefficients. The four linear terms are

$$
 EZ+(E+z) Z'+zZ(EE')'+zE(EZ)''
 =(E+z)(Z+Z').
$$

Here $E^2/2$ means first computing the half in the integral exponential series. With $R=E+z$ one has $R^2=0$, $R'=E$ modulo two. Thus

$$
 \mathcal M^2=zE(1+\partial_z),\qquad \mathcal M^3=0.
$$

Since $\Phi(E)\equiv E\equiv T\bmod2$, each three further iterations of $\Phi$ improve the agreement with $T$ by at least one bit. Starting at $E$, the iterations stay in the claimed class of exponential polynomials. This proves the assertion for $T$. The operations forming $\tau$ and $b$ both preserve the class and preserve congruences, proving the other two assertions.

## 5. Finitely many path patterns at fixed precision

Fix $M$ and an absolute precision $2^k$ with $k\ge1$. Put $n=M2^a-1$, $Q=v((M-1)!)$. For a path of length $l$ write its endpoints after the successive steps as $i_1,\ldots,i_l$, $I=i_l+1$, its positive decrements as $d_j$, and $p_j=d_j+2$. Set $J(d)=s(d+2)-1+v(\tau_{d+2})$. Using $s(i-1)=s(i+1)+v(i)+v(i+1)-2$ in (1), its cost is

$$
 s(I)-s(M)+\sum_{j=1}^l J(d_j)
 +\sum_{j=1}^l\big(2v(i_j)+v(i_j+1)-v(n-i_j)\big).
 \tag{3}
$$

Always $J(d)\ge1$, by the extra factor of two when $d$ is even and the digit sum of an odd integer greater than one otherwise. The last sum is at least $-Q$. Indeed $v(i+1)=v(n-i)$ unless $2^a\mid n-i$. The exceptional indices are $i+1=(M-h)2^a$ with distinct $1\le h<M$, and each costs at worst $-v(h)$ in this sum.

Hence any path of cost less than $k$ has length at most $k-2+s(M)+Q$ and

$$
 s(I)+\sum_j s(p_j)\le k-1+s(M)+Q+l .
$$

Moreover $I+\sum_j p_j=M2^a+2l$. These constraints imply a finite list of patterns independent of $a$ for all sufficiently large $a$. Here are details. Choose a fixed $H$ larger than the displayed bound for every allowed length. Then choose $b_0$ with $2^{b_0}>2l$ for all such lengths. Adding the integers $I,p_1,\ldots,p_l$ creates fewer than $H$ binary carries. A nonzero input bit in any position $b_0\le b<a-H$ forces a carry in that position and every position through $a-1$, since all those output bits are zero. This is impossible. Each input therefore has the form

$$
 A2^{a-H}+c,\qquad 0\le c<2^{b_0}.
$$

For large $a$ the sum of all low parts is smaller than $2^{a-H}$, so the low parts sum to $2l$ and the high parts to $M2^H$. There are finitely many choices of the nonnegative integers $A,c$. The conditions $p_j\ge3$ and $I\ge2$ hold eventually or fail eventually for each choice. Conversely the sum and these inequalities specify a valid path uniquely. We may include all these finitely many patterns in the sum, even if some have cost at least $k$. All other paths vanish to the prescribed precision. The empty path contributes $b_n$.

## 6. Stabilization of each pattern

For each pattern every vertex, decrement, and argument of a factorial in an edge factor has the form $A2^{a-H}+c$ with fixed integers $A\ge0,c$. The offset $c$ may now be negative. Whenever these arguments are positive, the odd parts of such integers converge 2-adically. The same holds for the odd parts of their factorials. Indeed, if $O(N)=N!/2^{v(N!)}$, then

$$
 O(2N)=O(N)\prod_{\substack{1\le j\le 2N\\ j\ \mathrm{odd}}}j .
$$

For $K\ge3$ the product of all odd residues modulo $2^K$ is one modulo $2^K$. Pair inverses, leaving the four self-inverse residues $\pm1,\ \pm1+2^{K-1}$, whose product is one. Thus $O(A2^b)$ stabilizes modulo $2^K$ as $b$ grows. A fixed signed offset changes only finitely many odd factors or their inverses. This proves the factorial assertion, including a constant zero factorial. It also proves convergence of the odd parts of the binomial coefficients.

To account for the powers of two, first remove the explicit factors $\tau_{p_j}$ and $b_{i_l}$ from the product. Its remaining valuation is (3) with each $v(\tau_{p_j})$ deleted. Now $s(I),s(p_j)$ are eventually constant because their offsets in Section 5 are nonnegative. The terms $v(i_j+1)-v(n-i_j)$ are eventually constant too. The two arguments add to $M2^a$, so either both have fixed opposite nonzero offsets or both scale as powers of two times constants. Each $v(i_j)$ is eventually constant or tends to infinity. Consequently the remaining product converges 2-adically. The removed factors themselves converge by the eventual power-of-two periodicity in Section 4. This proves convergence for each pattern. It also handles the empty path by the same periodicity.

At every absolute precision only finitely many patterns are required for all large $a$, and their contributions converge. Completeness of $\mathbb Q_2$ proves Theorem 2.
