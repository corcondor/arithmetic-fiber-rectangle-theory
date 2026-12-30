# Simultaneous control of all layers at 11, 13 and 17

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Write $L_m$ for the integer from the [interval recurrence](../fourth/intervals.md) for the **single** word $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$. Write $Z(X)=\#\{1\le m\le X:L_m=0\}$. We prove

$$
 \boxed{Z(X)=O\big(\sqrt{X\log(2X)}\big).}
 \tag{1}
$$

More precisely, zeros away from $m\equiv0,-1$ for **at least one** of $11,13,17$ form a finite set. In the remaining eight sign classes write $b$ for the number of primes dividing $m+1$. In each class,
$$
 Z_{\rm class}(X)=O\left(X^{3/(6+2b)}
       (\log(2X))^{(3+2b)/(6+2b)}\right).
 \tag{2}
$$
On the whole side $11\mid m+1$ the [special calculation](minus.md) gives a stronger logarithmic bound. No hypothesis about good primes, and no probabilistic assumption about the root digits, enter (1). Neither (1) nor (2) excludes a single integer zero.

## 1. Which coefficients have to be tested?

Put $D=x\,d/dx$ and use the formal series
$$
 W=x+W^2W'-2xW(WW')',\quad W(0)=0,\qquad K=W^3/x^2.
$$
For $f(m)=2m^2(m+1)$ and $\phi_m(y)=(f(m-y)-f(m))/y$, define
$$
 U=K\big(1+\phi_m(D+f(m)U)U\big).
$$
Here $U$ in the operator acts by multiplication. Put $s=\nu_p(f(m))$ and define $k$ to be the least positive $j$ with
$$
 \delta_j=[x^{jp^{s+1}}]U-[x^{jp^s}]U\ne0\bmod p.
$$
The [interpolation lemma](../eleventh/layers.md) applies when $1\le k\le(p-1)/2$. For $s=0$ all the required $k$ are at most three, by the direct [coefficient test](residues.py) and [table](residues.txt).

For $s>0$ put $t=m\bmod p$ in $\{0,-1\}$. Work over $\mathbb F_p$. Reversing the compositions of a multiple of $p$ replaces $\phi_t(u)$ at each internal partial sum with $\phi_t(-u)=-2(u+t)(u+2t+1)$. Consequently for computing $\delta_j$ we may use
$$
 H_t=K-2K(D+t)(D+2t+1)H_t,\qquad
 v_t(a)_j=[x^{jp^a}]H_t\quad (a\ge1).
$$
The discrepancy is $v_t(s+1)_j-v_t(s)_j$. The case $p=11$ was covered by the [previous proof](../eleventh/all11.md). We prove all the following periods from $a=2$ on. They need not be minimal. Counts in the last column list numbers of occurrences of $k=1,2,\ldots$ at $s=1,\ldots,\text{period}+1$. Including $s=1$ separately covers the initial transient. We allow all $s$ here even though only even $s$ occur for $t=0$.

| $p$ | $t$ | degree of state relation | period | counts up to the last nonempty entry |
|---:|---:|---:|---:|---|
| 13 | 0 | 9 | 84 | 80, 5 |
| 13 | −1 | 9 | 546 | 505, 37, 5 |
| 17 | 0 | 15 | 83504 | 78593, 4610, 288, 12, 2 |
| 17 | −1 | 25 | 751536 | 707329, 41587, 2478, 133, 10 |

Thus **the first five components suffice simultaneously for all three primes, in every layer**. Five cannot be replaced by four in the raw table, in particular on the $17\mid m+1$ side.

## 2. Exact algebraic certificates with no long truncation test

The inputs are [13, 0](p13t0.txt), [13, −1](p13t1.txt), [17, 0](p17t0.txt), [17, −1](p17t1.txt). Put $X=x^p$ and let $Y$ denote an independent variable. Each file gives polynomials $P,Q,R_0,\ldots,R_{p-1},S_0,\ldots,S_{p-1}$ over $\mathbb F_p$ in $(X,Y)$. Put $R=\sum_i x^i R_i$, $S=\sum_i x^i S_i$. The bidegrees of $P$ are $(22,32)$ or $(35,43)$, respectively. The other inputs have the same bounds with the second degree decreased by one.

The discovery step fitted a relation on the series $\sum_{j\ge0}[x^{pj}]H_t X^j$, then solved simultaneous linear equations for a common denominator of all sections of $W,H_t$ in the powers of that series. The following finite **polynomial identities** certify the result independently of those fits.

We check $P(0,0)=0$, $P_Y(0,0)Q(0,0)\ne0$, $R(0,0)=S(0,0)=0$ after setting $X=x^p$, and $[x]R(x,0)=Q(0,0)$. In $\mathbb F_p[x,Y]$ the following polynomials are divisible by $P(x^p,Y)$:
$$
 \begin{aligned}
 &S_0(x^p,Y)-Y Q(x^p,Y),\\
 &Q^2(R-xQ)-R\{RR'-2x(RR')'\},\\
 &x^2Q^3 S-R^3\{Q-2(D+t)(D+2t+1)S\}.
 \end{aligned}
 \tag{3}
$$
The simple root gives the unique formal branch $Y=Y(X)$ with zero constant. After substitution, differentiation kills $X$ and $Y(X)$ because $X=x^p$. Thus $R/Q=W$ by the second equation and triangular uniqueness. By the third equation $S/Q=H_t$. The first one identifies $Y(X)$ with the section of $H_t$ of degrees divisible by $p$. This step avoids a resultant bound that would grow rapidly with $p$.

## 3. From finitely many polynomial operations to every layer

Use $B(u,z)=P(uz,z)/z$, $A_1(u,z)=zP_Y(uz,z)$ and let $\mathcal T$ divide both exponents by $p$ when both are divisible, discarding other terms. As in the [diagonal proof](../eleventh/all11.md), the diagonal of $A_1/B$ is $Y$. Explicitly, factor $P(X,z)=(z-Y(X))V(X,z)$ locally with $V$ a unit. In $z^2P_Y(uz,z)/P(uz,z)$ the contribution from $z^2 V_Y/V$ has no diagonal. In the geometric expansion of $z^2/(z-Y(uz))$, only the first power of $Y(uz)$ contributes. Since $B^p=B(u^p,z^p)$, successive states are
$$
 A_{a+1}=\mathcal T(A_a B^{p-1}).
$$
Their quotients by $B$ have diagonal coefficients $v_t(a)_j$.

For a compact exact implementation use the basis $u^i z^{i+l}$ for $0\le i\le \deg_X P$ and $-1\le l\le\deg_Y P$ with $i+l\ge0$. The bounds are preserved because the second index of $B$ ranges from $-1$ to $\deg_Y P-1$ and we divide by $p$ after multiplication. With column index $j=l+1$, the transition from $(i,j)$ to $(u,v)$ multiplies by the coefficient of $X^{pu-i}Y^{pv-j}$ in $P^{p-1}$. The term with pair $(0,0)$ in this array would have negative $z$-degree and stays zero.

The [verifier](states.cpp) checks $\sum_{i=0}^d b_i A_{i+1}=0$ as a whole polynomial, with $b_d=1$. Put $b(T)=\sum b_i T^i$. For each tabulated period $M$ it then checks
$$
 T^{M+1}\equiv T\pmod{b(T)}.
$$
By linearity $A_{M+2}=A_2$, proving the period. The same monic relation computes the needed diagonal coefficients through the full period, and the verifier checks a nonzero difference on every step. No inference about a period is made from repeated short coefficient vectors.

Each input header gives $p,t$, the numbers of rows and columns of $P$, $M,d$. The next line contains $b_i$ starting with $b_0$. Each remaining line is one polynomial in the order stated above, with rows in increasing $X$-degree and characters in increasing $Y$-degree. A through G mean 10 through 16. Products in the verifier use ordinary integer convolution with bounds checked before accumulation. In long division each coefficient receives at most $36\cdot44$ corrections bounded by $16^2$ each. Intermediate signed 32-bit arithmetic suffices. See the [exact output](states.txt).

## 4. The simultaneous count

Fix $p=11,13,17$. At $s=0$ or any fixed positive layer, write $a=k p^{s+1}$. The interpolation lemma partitions the layer into progressions
$$
 m=r+a(b+pT),\qquad 1\le r<a,\quad 0\le b<p,\quad T\ge0
$$
on each of which zeros are zeros of an analytic series $F(T)$ satisfying $\nu_p([T^j]F)\ge j/2-1$. In the earlier argument a sample at $m\equiv1\bmod5$ proved that $F$ was not identically zero. The new $k=5$ makes that particular sample unsuitable in some layers. Use **19** instead. At $p'=19$ and $m\equiv1$ the first discrepancy is 5 by [direct calculation](residues.txt). The unit test, or the argument of [the short-residue lemma](anchors.md) with $r=k=1$ and $\theta=19/36$, gives $19\nmid L_m$ there. Explicitly, all terms of positive index in the interpolation sum have valuation at least $1-\theta-\theta/19>0$, and the constant term reduces to $1/2$. The factorial contributions cancel.

Since $19\nmid ap$, some $0\le T_*<19$ gives this residue. Its index is $O(a)$. From the previous [integer growth estimate](../eleventh/layers.md) and the valuation formula we obtain $\nu_p(F(T_*))=O(a\log(2a))$. Division by $T-u$ for each distinct root $u$ raises the weighted lower bound by $1/2$. Thus every progression has $O(a\log(2a))$ possible integer zeros. This is uniform in the layer.

The classes $s=0$ contribute finitely many zeros. On the side $p\mid m$ put $h=\nu_p(m)$, so $s=2h$ and there are $O(p^h)$ progressions because $p^h\mid r$. On the side $p\mid m+1$ put $h=\nu_p(m+1)$, so $s=h$ and there are $O(1)$ progressions. Hence on a given side the number of zeros with $1\le h\le H$ is
$$
 O\big((H+1)p^{cH}\big),\qquad
 c=3\ (p\mid m),\qquad c=1\ (p\mid m+1).
$$
Take a fixed sign class. For $Y\ge 2$ set $H_p=\lfloor(\log_p Y)/c_p\rfloor$. The union of the shallow layers at the three primes contributes $O(Y\log(2Y))$. Every remaining index in this sign class belongs to **one** simultaneous progression modulo $\prod_p p^{H_p+1}\ge Y^\rho$, where $\rho=\sum_p1/c_p=1+2b/3$. The Chinese remainder theorem bounds these by $X/Y^\rho+1$. Take $Y=(X/\log(2X))^{1/(1+\rho)}$ for large $X$. This proves (2), whose worst exponent is $1/2$.

In particular any unbounded sequence of distinct zero indices would satisfy $\min_{p\in\{11,13,17\}}\nu_p(m(m+1))\to\infty$. This necessary condition does not imply that such a sequence exists. It also does not preclude any single zero.

## 5. Combining the digit test and the other primes

One can improve (2) on the part of the $11\mid m$ side detected by the [digit test](plus.md). Write $\eta=\log_{11}(1330)/3<1$. The count of surviving sections at height $h$ is $O(11^{\eta h})$. For each section there are at most 22 progressions and at most 17 integer zeros per progression. For these zeros the cost exponent at 11 is therefore $\eta$ instead of 3. Keeping the worst cost 3 at each of 13 and 17 in the proof above gives
$$
 Z_{\rm surviving}(X)
 = O\big(X^\gamma (\log(2X))^{1-\gamma}\big),\qquad
 \gamma=(1+1/\eta+2/3)^{-1}<3/8 .
$$
In particular this part contributes $O(X^{3/8})$. The estimate leaves the vanishing digit sections untreated by this refinement. They are included in (1). The index family $m=11^h+k11^{2h+1}q$, with $h\ge7$, $k=2$ for $5\mid h$ and $k=1$ otherwise, is zero-free. Indeed it has $b=1,c=e=0$ in that test. The term $a_0$ there is just $[x^{11^h}]C$ modulo 11, since the normalized Artin–Hasse product contributes only terms of degree divisible by $11^{2h}$. This is 5 or 10 by the [earlier 11-adic calculation](../seventh/eleven.md).

## 6. Reproduction and correction

Run the commands in [reproduce.sh](reproduce.sh). The [test](residues.py) also independently checks the corrected tail rule of the [earlier interpolation proof](../eighth/lift.md). A path tail may be longer than the step size if it jumps over a multiple without visiting it. In the eight small tests the former shorter sum differs from the direct answer every time. The corrected sum agrees exactly both with the unsplit recurrence and with integer intervals. The earlier direct numerical recurrence already included these paths.
