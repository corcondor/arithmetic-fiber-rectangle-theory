# Exact equal-weight valuations and the size of the exceptions near zero

Yuta Shibahara proposed testing the equal-weight point simultaneously at two and seven. ChatGPT derived the following independent test at three and its intersection with the two prescribed local conditions. Unrefereed. This note concerns the original scalar $S_m=L_m/(4^{m-1}(m-1)!)$. No change in the weight $t$ is allowed here.

## 1. Statements

Write $m=3^a d$ with $3\nmid d$, $d\ge1$, and $v=\nu_3$. The [sixth paper](../sixth/lift.md) gave $v(S_m)=2+v\binom{4d}d$ for $a\ge v\binom{4d}d+3+\max(3,\lfloor\log_3 d\rfloor)$. The method of a moving exponent for [the disc at minus one](../hamming/rays.md) gives a sharper range at zero.

**Theorem A.** For every $a\ge11$,

$$
 4d\le 3^{a+1}\quad\Longrightarrow\quad
 v(S_m)=2+v\binom{4d}{d},\qquad V_m(1)\ne0.
$$

This permits arbitrary carries, even if the carry count grows linearly in $a$. For example $d=3^{a-1}-1$ has $a-1$ carries in $d+3d$.

**Theorem B.** Choose an integer precision $P\ge a+4$ with $700P+100<3^{a-2}$. For any integer $1\le D<3^{P-a-3}$,

$$
 \#\{1\le d\le D:3\nmid d,\ L_{3^a d}=0\}
 \ \le\ 2\left\lfloor\frac{4D}{3^{a+1}}\right\rfloor .
$$

More precisely the upper bound counts a superset of the undecided cases, with an explicit congruence below. One may take $P=2a+4$ for all $a\ge11$. The theorem is strongest when applied with larger $P$. Neither result excludes zeros on the entire progression $3\mid m$.

## 2. A Laurent representative

Use the notation and integral lifts in [tern1.md](tern1.md) and [tern02.md](tern02.md), now writing $d_z=1+z^3$, $w=1+z$, $h_z=1+4z^3$. Write $U,G,\beta,R_m,r_m,I$ as there on the disc $m\equiv0\bmod3$. With $f=2m^2(m+1)$ put

$$
 \begin{aligned}
 B&=\beta G h_z/d_z,\qquad
 \theta=-3+2m(m+1)r_m,\qquad A=m\theta,\\
 E&=B\exp\left(fI+m\log(w^3/d_z)\right).
 \end{aligned}
$$

Since $x=z d_z$ the coefficient residue in (3) of the first ternary note becomes

$$
 S_m/(m+1)=[z^m]\, w^A E . \tag{1}
$$

All exponents are expanded at $z=0$. Here $I$ is the primitive after removal of the $w^{-1}$ term. In particular the factor $w^{fr_m}$ from that term combines with $w^{-3m}$ from $d_z^{-m}$.

We need two reductions at the base parameter $m=0$:
$$
 r_0\equiv6\pmod9,\qquad
 \sum_{i<0}[w^i]B|_{m=0}\equiv18\pmod{27}.
$$
They follow by substitution in [ray.py](ray.py) with [explicit coefficients](ray.txt). The dependence on $m$ is integral and 1-Lipschitz on this disc. Indeed lifting the equation in powers of $m$ uses the invertible linearization at zero modulo 3, whose inverse is given in tern02.md. It lifts over the complete ring by successive corrections modulo powers of 3. The formal series in $m$ so obtained has integral coefficients and converges on $3\mathbb Z_3$. In particular $v(r_m)=1$ at the depths under consideration. Hence $v(A)=a+1$ and $v(A-m)=a$.

For clarity, the precision bound for $E$ is explicit. A block of index $j$ in the Laurent expansions for $B,R_m$ has valuation at least $j$ and height (maximum absolute exponent) at most $300j+65,300j+8$ respectively. Indeed $G$ has height at most $300j+22$ directly from the formula in [tern1.md](tern1.md), since at most three copies of $U$ of height at most $300j+2$ and two applications of $D$ occur. The bounds for $\beta$ and $h_z/d_z$ are $100j+37$ and $6+2j$ from [the previous height estimates](../hamming/rays.md). Multiplying adds the heights with the digit indices summing to $j$. Integration with the exceptional exponent removed gives blocks for $I$ of height at most $300j+9$ and valuation at least $j-\lfloor\log_3(300j+9)\rfloor\ge j/2-6$. The last bound holds at $j=0,1,2$ directly and then by geometric growth. In the logarithm, use $d_z/w^3=1-3z/w^2$. Block $j\ge1$ has height at most $2j$ and valuation at least $j/2$.

In a term of exponential degree $n$ and total block index $J$ including $B$, the valuation is thus at least $n(a-6.5)+J/2$ using $v(n!)\le n/2$. Its height is at most $300J+9n+65$. For $a\ge11$ we need only $J<2P$ and $n<P$ modulo $3^P$. So $E$ has an integral Laurent representative of height at most $700P+100$. Also $E|_{w=1}=0$ and $E\equiv B|_{m=0}\bmod27$.

## 3. Binomial extraction

Put $Q=\binom{A-1}{m}$. A term $w^{-\ell}$ of the chosen Laurent representative in (1) has coefficient $\binom{A-\ell}{m}$. For $\ell\ge1$ this equals $Q$ times
$$
 \prod_{i=1}^{\ell-1}\frac{A-m-i}{A-i},
$$
and for $\ell\le0$ it equals $Q$ times
$$
 \frac A{A-m}\prod_{i=1}^{-\ell}\frac{A+i}{A-m+i}.
$$
These are rational identities even when $Q=0$ because the displayed denominators do not vanish. Indeed $0<i<3^{a-2}$ so $v(i)\le a-3$. Each individual factor indexed by $i$ is 1 modulo 27. The separate ratio $A/(A-m)=\theta/(\theta-1)$ is integral and divisible by 3. The negative and nonnegative coefficient sums are $18,-18$ modulo 27, respectively. It follows that for some $u\equiv18\bmod27$,

$$
 S_m/(m+1)\equiv u Q\pmod{3^P}. \tag{2}
$$

For $s\in\mathbb Z_3$, a count of the factors divisible by $3^j$ in the numerator and denominator yields

$$
 v\binom{s-1}{d}
 =\sum_{j\ge1}\mathbf1_{\{(s-1\bmod3^j)<(d\bmod3^j)\}},
$$
using least nonnegative residues and allowing infinite valuation. The common shift by $a$ in $(A,m)$ cancels in this formula: for $j\le a$ the lower residue is zero, and for $j>a$ the upper residue has $a$ trailing digits 2. Therefore
$$
 v(Q)=v\binom{\theta d-1}{d}.
$$
Whenever this value is $<P-2$, (2) gives the exact valuation $v(S_m)=2+v(Q)$.

As $\theta\equiv-3\bmod 3^{a+1}$, the first $a+1$ tests for $\theta d-1$ and $-3d-1$ agree. Under $4d\le3^{a+1}$, their common residue modulo $3^{a+1}$ is $3^{a+1}-3d-1\ge d$. Here equality $4d=3^{a+1}$ is impossible. All subsequent tests vanish. Thus $v(Q)=v\binom{-3d-1}d=v\binom{4d}d\le a$. Taking $P=2a+4$ proves Theorem A. The height condition holds at $a=11$ since $18300<19683$, and persists by geometric growth.

## 4. Counting the remaining cases

Suppose $v(Q)\ge P-2$, and put $N=P-a-3\ge1$. If the residue of $\theta d-1$ modulo $3^{P-2}$ were at least $d$, the tests from $P-2$ on would vanish because $d<3^N$. This is impossible. Thus there is an integer $1\le i\le d$ with $\theta d\equiv i\pmod{3^{P-2}}$. It follows that

$$
 J=\frac{3d+i}{3^{a+1}}\in\mathbb Z,\qquad
 1\le J\le\frac{4D}{3^{a+1}},\qquad
 J\equiv H_a(d)=2d^2(1+3^a d)\frac{r_{3^a d}}3\pmod{3^N}. \tag{3}
$$

On each of the two unit classes modulo 3 this map preserves 3-adic distances. Indeed $H_a$ is $2(r_0/3)d^2$ plus a function with differences divisible by $3^{a-1}(d-e)$ at $d,e$, by the integral dependence in §2. Within one class $d+e$ is a unit. Consequently each $J$ admits at most one $d$ per unit class in the range $1\le d\le D<3^N$. In fact $J\equiv1\bmod3$ is necessary as $r_0/3\equiv2\bmod3$. Counting without this last refinement proves Theorem B.

## 5. Prescribing simultaneous binary and 7-adic digits

Let $M$ be any positive integer prime to 3, for instance $M=2^b7^c$. In every residue class $b_0$ modulo $M$, Theorem A gives infinitely many nonzero equal-weight values. Indeed for any large $a$, choose $1\le d\le \lfloor3^{a+1}/4\rfloor$ in the class $3^{-a}b_0\bmod M$ with $3\nmid d$. Among each $3M$ consecutive integers there are precisely two such choices. Different $a$ give different depths. This also follows qualitatively from the fixed-cofactor theorem in [the sixth paper](../sixth/lift.md). The quantitative scope of Theorem B is stronger.

For example fix $M$ and take a sufficiently large real $X$. Set $P=\lceil 2\log_3 X\rceil+5$ and choose the least $a\ge11$ with $3^{a-2}>700P+100$. Then $3^a$ is between positive absolute multiples of $\log X$. For $D=\lfloor X/3^a\rfloor$ the hypotheses of B hold as $X$ grows. Therefore in **each** prescribed residue class at least

$$
 2\left\lfloor\frac{D}{3M}\right\rfloor
 -2\left\lfloor\frac{4D}{3^{a+1}}\right\rfloor
 \ \gg\ \frac{X}{M\log X}
$$

depths up to $X$ are certified nonzero by (2). The threshold here can depend on $M$. This is a count within one chosen valuation layer. It gives no bound of this size on the number of zeros outside the layer.

In particular, choose any number of binary digits, and independently impose $m\equiv0$ or $-1$ to any 7-adic precision, or $m\equiv r+49\kappa_r$ to any finite precision for either $r=13,29$ of [the earlier classification](../kernel/slopes/README.md). The Chinese remainder theorem applies. Thus nonzero examples occur with arbitrarily many initial digits of either putative isolated zero even after choosing the binary digits. This does not determine if the 7-adic limit itself is a nonnegative integer.

One can prescribe **exactly** $v_7(k-\kappa_r)=j$ for any $j\ge1$ by taking $m\equiv r+49(\kappa_r+7^j)\bmod 7^{j+3}$. For every resulting certified depth the two roots found in [zoom.md, §7](zoom.md) are simple with $v_7(t-1)=1+(\nu_7(r+1)+j)/2$. Both roots can therefore approach $1$ arbitrarily closely with any fixed finite binary prefix of the depth. The 7-adic count on the open disk cannot by itself distinguish these arbitrarily close simple pairs from an exact double root.
