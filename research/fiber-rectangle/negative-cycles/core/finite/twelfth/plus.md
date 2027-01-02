# Digit sections on the side 11 divides m

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. Unrefereed.

Use the same integer $L_m$ as in [the previous proof](../eleventh/layers.md). We bound the number of zeros uniformly in infinitely deep layers subject to a digit condition. The condition is essential to this proof and its failure can be detected by a finite automaton.

## 1. The statement

Let $p=11$, $h=\nu_p(m)\ge7$, $d=p^{2h}$, $P=pd$. Write

$$
m=b p^h+cd+eP+kPq,\qquad
1\le b<p^h,\quad p\nmid b,\quad 0\le c<p,\quad 0\le e<k,\quad q\ge0,
$$

where $k=1$ unless $5\mid h$, when $k=2$. Let $C$ be the [fixed series from the seventh calculation](../seventh/eleven.md) over $\mathbb F_p$ satisfying $C+2(W^3 C')'=(W\partial_x)^3 W$. Define the digit section

$$
V_b(T)=\sum_{i\ge0}[x^{b p^h+i d}]C\ T^i.
$$

**Theorem.** If $V_b\ne0$ as a series, then in the entire progression with fixed $h,b,c,e$ there are at most **17** integer zeros as $q$ ranges over all nonnegative integers. Where $k=1$ the bound can be reduced to **12**. A sufficient certificate of no zeros will also be given. For $X\ge2$, the total number of zeros through $X$ with $h\ge7$ and $V_b\ne0$ is

$$
O\left(X^{\log_{11}(1330)/6}\right).
$$

The test $V_b\ne0$ is decidable by reading $h$ base-11 digits of $b$, including leading zeros. For example at $h=10$ the test succeeds for $20\,656\,173\,847$ of the $23\,579\,476\,910$ choices. There are 2846 nonzero projective states and one absorbing zero state. The proportion of zero states tends to one as $h$ tends to infinity. This is an obstruction to extending this particular reduction to all progressions. The theorem makes no claim that any integer $L_m$ is zero.

## 2. A fixed residual series

Use $W,K,\beta,G,U,N_i$ from [the earlier exponential factorization](../eleventh/layers.md). In particular $f(m)=2m^2(m+1)$, $N_i(m)=f(m)[x^i]U(m)$, and all $G,U$ coefficients are integral polynomials in $m$. Put

$$
r=b p^h+cd+eP,\qquad a=kP,\qquad w=2b^2\bmod p .
$$

At $m\equiv0\pmod p$ reversal of compositions in that proof gives

$$
[x^{jd}]U(m)\equiv H_j=[x^{jd}]H,\qquad H=K-2K D(D+1)H,\quad D=x\partial_x.
$$

Also $[x^n]\beta G(m)\equiv[x^n]C$ whenever $p\mid n$. Indeed reversal sends the interior factor $\phi_0(n-i)$ to $-2i(i+1)$ at each forward index $i$. Hence the corresponding forward series solves $C_0=\beta-2K D(D+1)C_0$, with $(D+1)C_0=C$ by applying $D+1$. The coefficient of $x^n$ is unchanged by $D+1$ at multiples of $p$.

Define the following integral Artin–Hasse product at $m=r$, with $A(x)=\exp(\sum_{j\ge0}x^{p^j}/p^j)$ and $N_{i/p}=0$ for $p\nmid i$:

$$
C_*(x)=\prod_{i\in I} A(x^i)^{(N_i(r)-N_{i/p}(r))/i},\qquad
I=\{i\ge1:P\nmid i\}\cup\{jP:1\le j<k\}.
$$

All exponents are integral at $p$. For $P\nmid i$ this follows from $d\mid f(r)$, and at $i=P$ when $k=2$ it follows from $H_p=H_1$ modulo $p$. The product is well-defined coefficientwise. It differs from the previous proof by including **all** indices not divisible by $P$. Consequently if $h_i=[x^i]D\log C_*$, telescoping gives $h_i=N_i(r)$ whenever $P\nmid i$ or $i< a$. Every $h_i$ is divisible by $d$ and $h_{jP}=N_{jd}(r)$ at $k\le j< p$.

Define $B(x)=\beta G(r) C_*(x)$ and

$$
A_b(t)=\sum_{j\ge0} a_j t^j,\qquad a_j=[x^{b p^h+c d+jP}]B(x).
$$

Here $A_b$ also depends on the fixed layer and on $c,e$. We first show

$$
V_b\ne0\quad\Longrightarrow\quad
\text{some }a_j\text{ with }0\le j\le5\text{ is a unit}.
\tag{1}
$$

## 3. The finite test for (1)

Modulo $p$, $C_*$ involves only powers of $T=x^d$. To see this, group indices $i=j p^u$ for a fixed $p\nmid j$ and $0\le u\le2h$. In characteristic $p$ the $p^{2h-u}$ part of each exponent moves $x^{jp^u}$ to $T^j$. This uses $A(x)^{p^v}\equiv A(x^{p^v})$ and continuity in the exponent. The remaining exponents telescope to $N_{jd}(r)/(jd)$, reducing to $w H_j/j$. The extra factor at $P$ when present contributes a series in $T^p$. Hence the logarithmic Euler derivative in $T$ of the reduced product is $w\sum_{i\ge1} H_{i/p^{\nu_p(i)}} T^i$ by the defining formula for $A$. Define $E(T)=\sum E_i T^i$ by

$$
E_0=1,\qquad E_i=0\quad(i>0,\ p\mid i),\qquad
iE_i=w\sum_{j=1}^i H_{j/p^{\nu_p(j)}} E_{i-j}\quad(p\nmid i).
$$

This is the unique normalization of the reduced product obtained by multiplying by a unit series in $T^p$ to remove its positive coefficients at multiples of $p$. Such multiplication leaves the Euler derivative of its logarithm unchanged. Thus $a_0,\ldots,a_5$ modulo $p$ are related by an invertible lower triangular transformation to

$$
[T^{c+jp}]\,V_b(T) E(T)\qquad(0\le j\le5).
$$

Their first nonzero position is the same. In particular this is a calculation with just 66 coefficients.

**Automaton certificate.** The [script](plus.py) uses the bivariate diagonal $A_0/B_0$ for the section of $C$ at multiples of $p$, proved in [the seventh note](../seventh/eleven.md). An input digit $v$ acts on a numerator by multiplying by $B_0^{10}$, retaining the monomials with both exponents congruent to $v$ and replacing the exponents $i,j$ by $(i-v)/11,(j-v)/11$. This gives the coefficient section $[T^{11n+v}]$ by the Frobenius identity for the denominator. The degrees fit in one fixed rectangle, as checked from the degrees of $B_0^{10}$. The output is the numerator constant divided by $B_0(0,0)$.

The script changes basis to the space observed by all digit words and then restricts to the span reachable from the initial numerator. It checks the intertwining identities for every digit and both boundary vectors by integer matrix arithmetic modulo 11. All residues of matrix entries are at most 10 and the dimensions are less than 200, so the dot products used here fit within signed 32-bit arithmetic. The resulting dimension is 13. Read $h-1$ zero digits first, then the $h$ digits of $b$ from least significant to most significant. The result represents exactly $V_b$. The two possible starts after the initial zeros alternate, as verified by vector equality. Take all nonzero first digits from either start, normalize states up to a nonzero scalar and close under all digits. The resulting 2847 states include zero. For every one of the other 2846 states, all five nonzero values of $w=2b^2$, all five phases of $H$ and all eleven $c$, at least one of the six displayed entries is nonzero. This proves (1), including the fact that no nonzero state in the list represents the zero series. The phases of $H$ follow from [the earlier polynomial](../eleventh/all11.md) with section exponent $2h$. The test also checks $H_{3p}-H_3\ne0$ in the $k=2$ phase.

## 4. From one unit to a bound on the number of roots

With $m=r+a q$ let

$$
\sigma(q)=\frac{N_a(m)-h_a}{kd},\qquad
R(x,q)=\beta G(m) C_*(x)
\exp\left(\sum_{i\ge1,\ i\ne a}\frac{N_i(m)-h_i}{i}x^i\right).
$$

The reduction of $\sigma$ is the nonzero constant $w(H_{kp}-H_k)/k$. As in the [earlier proof](../eleventh/layers.md), interpolate by

$$
F(q)=\sum_{l\ge0} p^l q_{\underline l}\sigma(q)^{-l}[x^{r+al}]R(x,q).
$$

At integer $q\ge0$ its zeros coincide exactly with $L_m=0$ by the exponential factorization. The series converges as a restricted power series in $q$. Here and below valuations of such series are the infimum of the valuations of the coefficients.

Indeed the residual logarithm coefficients below $a$ are integral multiples of $p$ since $N_i(m)-N_i(r)$ is divisible coefficientwise by $p^{3h+1}$. The latter follows from $m-r=kp^{2h+1}q$, $p^h\mid r$ and the factor $f(m)$ in $N_i(m)$. Above $a$ their valuations are at least $2h-\nu_p(i)$. By the proof of the earlier bound for exponential coefficients,

$$
\nu_p([x^n]R)\ge -\theta n/a,\qquad
\theta=\begin{cases}11/20&k=1,\\11/15&k=2.\end{cases}
$$

In detail, for $i>a$ one has $(\nu_p(i)-2h+1/10)a/i\le\theta$ by separating $\nu_p(i)\le2h$, $\nu_p(i)=2h+1$, and higher valuations. This absorbs the factorial denominators. Term $l$ has valuation greater than $(1-\theta)l-\theta$, hence is integral and tends to zero. In particular the tails from $l=13$ for $k=1$, or $l=18$ for $k=2$, vanish modulo $p^6$ or $p^5$ respectively.

For the finitely many remaining terms we may freeze $G,\sigma,N_i$ at $q=0$ modulo the same powers. Indeed $i\le r+17a<36P$ implies $\nu_p(i)\le2h+2$, so the difference of the logarithms is divisible by $p^{h-1}$ through the needed degree. Exponentiating that difference preserves this divisibility after subtracting one. The corresponding changes of $G$ and $\sigma$ are divisible by $p^{2h+1}$ and $p^{h+1}$ respectively. The preceding valuation bound for the frozen exponential, including the prefactor $p^l$, is nonnegative even when lower coefficients are used. Thus $h\ge7$ suffices.

At $q=0$ only powers of $t=x^P$ remain in the residual logarithm. Write

$$
D_*(t)=\exp\left(\sum_{j\ge k+1}\gamma_j t^j\right),\qquad
\gamma_j=\frac{N_{jP}(r)-h_{jP}}{jP},\qquad
\nu_p(\gamma_j)\ge-1-\nu_p(j).
$$

The coefficient multiplying $q_{\underline l}$ in the frozen polynomial is

$$
p^l\sigma(0)^{-l}[t^{e+kl}]A_b(t)D_*(t).
\tag{2}
$$

**Step one.** For $k=1$, some coefficient (2) with $l\le5$ has valuation at most five. Otherwise all $[t^l]A_bD_*$ for $l\le5$ would be multiples of $p^{6-l}$. Multiplying by $D_*^{-1}$, whose coefficients through degree five have valuations at least minus their degree, would imply $p\mid a_j$ for all $j\le5$, contradicting (1).

**Step two.** For $k=2$ use a formal element $\pi$ with $\pi^3=p$, valuing $\pi$ at one. Through degree 14 in $y$ the expansion $D_*(\pi y)$ is integral and reduces modulo $\pi$ to

$$
\sum_{j=0}^{4}\frac{\delta^j y^{3j}}{j!},\quad
\delta=p\gamma_3\bmod p=w(H_{3p}-H_3)/3\ne0 .
$$

This follows because $i-3-3\nu_p(i)>0$ for $4\le i\le14$ and the factorials through $4!$ are units. Let $M=\min_j(3\nu_p(a_j)+j)\le5$ by (1), with valuation infinity for zero. The reduction of $\pi^{-M}A_b(\pi y)$ has the form $y^u(\alpha+\eta y^3)$, where $u=M\bmod3\in\{0,1,2\}$, and the two coefficients are not both zero. Among $j=1,2,3,4$ there are two choices with $n=u+3j\equiv e\pmod2$. At least one gives a nonzero coefficient in the reduced product, since $\alpha+j\eta/\delta$ cannot vanish at both. Thus for such an $n=e+2l\le14$,

$$
\nu_p\big(p^l[t^n]A_b D_*\big)=l+(M-n)/3=(l+M-e)/3\le4.
$$

The falling factorials are monic, so in either case a nonzero reduction modulo the specified prime power persists on conversion to ordinary powers. Thus some coefficient at degree at most 12 or 17 has valuation strictly smaller than all coefficients above that bound. The usual root bound follows directly: if the largest index of minimal valuation is $j$, division by $q-a$ at an integral root decreases that index by one. This follows by taking coefficient $i$ of the quotient as $\sum_{n>i}[q^n]F\, a^{n-i-1}$. It proves the asserted uniform bounds. For $k=1$ a unit at $a_0$ rules out every zero because the terms $l\ge1$ then vanish modulo $p$ (at $l=1$ the lower bound is strictly greater than $-1/10$, and $D_*$ starts at degree two). For $k=2$ and $e=0$ the same conclusion holds: (2) vanishes modulo $p$ for $l=1,2$ since $D_*$ starts at degree three, and $l\ge3$ follows from the tail bound. This gives the promised sufficient test for no zeros.

## 5. Counting the progressions and locating the obstruction

From every nonzero state at least one word of length three reaches zero, as checked by tracing predecessors of zero. There are $1331$ possible continuations of that length. Thus the number of length-$h$ digit strings surviving is $O(1330^{h/3})$, counting the first digit and the final one or two digits separately. In particular the surviving fraction is $O((1330/1331)^{h/3})$.

Put $\alpha=\log_{11}(1330)/3$. If $p^h\le\sqrt X$, the number of surviving $b$ is $O((p^h)^\alpha)$ and each has at most 22 progressions, each with at most 17 zeros. Summing gives $O(X^{\alpha/2})$. If $p^h>\sqrt X$, then $b\le X/p^h< p^h$ and $m=bp^h$. Only the first $1+\lfloor\log_p(X/p^h)\rfloor$ digits of $b$ may be nonzero. Survival to the end requires survival of this prefix, giving $O((X/p^h)^\alpha)$ choices when $p^h\le X$. This geometric sum has the same bound.

When $V_b=0$, all the coefficients $a_j$ vanish modulo 11. The proof cannot then use (1). This failure does not make $L_m$ vanish: it means this method needs a higher-precision analysis of the missing digit sections. In particular the improved exponent only applies to the explicitly specified subfamily.

## Reproduction

Run `python3 -B plus.py` with Python 3.10+ and NumPy, alongside [minus.py](minus.py). The [output](plus.txt) gives the counts and checks for 782650 tests ($2846\cdot5\cdot5\cdot11$). Inputs are the exact polynomial identities for [the seed](../seventh/eleven.py) and [the block series](../eleventh/all11.py). No statistical assumption on the distribution of digits is used.
