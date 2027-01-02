# Forcing a double-logarithmic number of consecutive discrepancies

For Yuta Shibahara's single-bracket conjecture. AI-assisted research draft, unrefereed. This strengthens the shifted test in [the simultaneous power argument](../theta/extension/uniform/power/README.md). Its necessary conditions leave open even a single integer zero.

## 1. Main result

Use $L_m=L_m(1)=L_{G_m}$, $f(u)=2u^2(u+1)$ and $U_i(u)=[x^i]U(u)$ from [Part XI, equations (1) and (2)](../eleventh/layers.md). For a prime $p\ge5$ and positive integer $u$ put

$$
s_p(u)=\nu_p f(u),\qquad
\delta^{[s]}_j(p,u)=U_{jp^{s+1}}(u)-U_{jp^s}(u)\pmod p .
$$

Layer zero gives the ordinary discrepancies of [the curvature formula](../thirteenth/curvature.md). All logarithms are natural. Write $\Lambda(n)=\operatorname{lcm}(1,\ldots,n)$.

**Theorem.** Fix $0< c<1/3$ and $0< \alpha<1$. For any sufficiently large hypothetical zero $L_m=0$, put

$$
R=\left\lfloor c\frac{\log m}{\log\log m}\right\rfloor,\quad
k=\max\{n\ge1:\Lambda(n)\le R^\alpha\},\quad
A=\Lambda(k),\quad X=R/A .
$$

Then $k\asymp_\alpha\log\log m$ and $X=(\log m)^{1-\alpha+o(1)}$. There are $X+O(1)$ integers $1\le u\le R$ with $u\equiv m\pmod A$. For all but $o(X)$ of them there is a divisor

$$
H_u\mid m-u,\qquad H_u\ge m^{1-3c-o(1)}
$$

such that all the $H_u$ are pairwise coprime and every prime $p\mid H_u$ satisfies

$$
p>X,\qquad s=s_p(m)=s_p(u),\qquad
\delta^{[s]}_1(p,u)=\cdots=\delta^{[s]}_k(p,u)=0.
\tag{1}
$$

Moreover $s\le 2\log(R+1)/\log X$. Thus the layer numbers are bounded in terms of $\alpha$ as $m$ grows.

**Ordinary layers.** If $0< \alpha<1/3$, for at least

$$
\left(\frac{1-3\alpha}{1-\alpha}-o(1)\right)X
$$

of the shifts every prime in $H_u$ has $s=0$. For each such prime put $r_p=u\bmod p$ in $[1,p-2]$. With $z$ denoting the local parameter called $s$ in the curvature formula,

$$
\operatorname{ord}_{z=0}\det\Psi_{r_p}\ge(2k+3)p,\qquad
p^{A-\lfloor A/(k+1)\rfloor}\mid L_{r_p+Ap}.
\tag{2}
$$

In particular the same hypothetical zero forces (2) at $(\log m)^{1-\alpha+o(1)}$ or more distinct primes. For example $\alpha=1/4$ gives at least $(1/3-o(1))X$ ordinary shifts. The exponent on $p$ equals $(\log m)^{\alpha+o(1)}$.

The previous test with only primes larger than $R$ allowed up to $\pi(R)$ discarded shifts. Here the small-prime cutoff is the length $X$ of the progression in the shift variable. This changes the guaranteed order of the number of forced consecutive differences from $\log\log\log m$ to $\log\log m$. The errors are uniform in $m$ for fixed $c,\alpha$.

## 2. A finite divisibility estimate, including the two isolated 7-adic branches

Take arbitrary integers $1\le R< m$ and $k\ge1$ with $A=\Lambda(k)$, $X=R/A\ge 3k+1$, and assume $L_m=0$. Write $a_{>X}=\prod_{p>X}p^{\nu_p(a)}$ for positive integers $a$. Put

$$
\mathcal U=\{1\le u\le R:\ u\equiv m\bmod A,\quad L_u\ne0\}.
$$

For $u\in\mathcal U$ define $H_u$ by retaining the full powers of just those primes $p>X$ in $m-u$ for which, with $s=s_p(u)$, we have $\nu_p(m-u)\ge s+1$ and all first $k$ discrepancies in (1) vanish. The valuation requirement ensures $s_p(m)=s$ by $f(m)\equiv f(u)\bmod p^{s+1}$. We claim that, after discarding at most $\pi(X)$ rows,

$$
\boxed{\quad
\frac{m-u}{H_u}\ \bigg|
A\Lambda(\lfloor X\rfloor)\,f(u)\,\Lambda(R+1)^2\, |L_u|_{>X}.
\quad} \tag{3}
$$

For either of the [two 7-adic isometries](../kernel/roots/README.md), suppose $\kappa_r=x\in\mathbb Z_{\ge0}$, $r=13,29$, $m=r+49x$. This hypothesis gives $L_m=0$. As soon as $49\mid A$, every row under consideration is $u=r+49t$ with $0\le t< x$. No smaller anchor in this progression is zero, by injectivity of the isometry. Put $q_u=\lfloor (u-1)/7\rfloor$, $w_u=\nu_7(u+1)$ and $\mathcal R(u,1)=L_u/L_u(0)$, the exact normalized determinant value. For $X\ge7$ the last factor in (3) divides the explicit integer

$$
\frac{L_u(0)\,|\mathcal R(u,1)|}
{7^{q_u+w_u+1+\nu_7(x-t)}} .
\tag{4}
$$

Indeed the exponent is exactly $\nu_7(L_u)$ by the isometry. This gives a finite necessary condition involving the hypothesized integer root and smaller samples of the same determinant. It applies separately to either root, even if a zero exists on the other branch. For the two unbounded families $7\mid m$ and $49\mid m+1$, (3) still applies as stated. If $m$ is the least positive zero, all proper anchors are nonzero regardless of family.

### Proof of (3)

For each prime $p\le X$, discard one row maximizing $\nu_p(m-u)$ in the original set $\mathcal U$ if it is nonempty. On a surviving row the entire $p$-part divides a difference $v-u=A j$ with $0<|j|< X$. Thus the product of the small prime powers divides $A\Lambda(\lfloor X\rfloor)$. For any $p>X$, $p\nmid A$ since $X>k$. It cannot divide two differences $m-u$ on distinct rows, since then it would divide such a $j$. This proves pairwise coprimality.

Take $p>X$ dividing $m-u$ but omitted from $H_u$. Write $e=\nu_p(m-u)$ and $s=s_p(u)$. For $p\le R+1$ we show

$$
e\le \nu_p(L_u)+s+2. \tag{5}
$$

If $e\le s+2$ this is immediate. Otherwise $s_p(m)=s$ and some first discrepancy $j\le k$ in that layer is nonzero. We have $p>3j+1$ and $j\mid A$. Consequently $m-u$ is divisible by $a p$ for $a=jp^{s+1}$. Both indices lie on the same [Part XI progression (3)](../eleventh/layers.md),

$$
n=r_0+a(b+pT_n),\quad 1\le r_0<a,\quad 0\le b<p,\quad n=u,m.
$$

The residue $r_0=0$ is impossible since then $p^{s+1}\mid u$ and $s_p(u)>s$. In the interpolating series $F$ of Part XI the coefficient of degree $i\ge1$ has integer valuation at least $\lceil i/2-1\rceil\ge0$ if nonzero. Thus $F(T_m)=0$ gives

$$
\nu_p(F(T_u))\ge\nu_p(T_m-T_u)=e-s-2 .
$$

Writing $q=b+pT_u$, the same interpolation gives

$$
\nu_p(F(T_u))
=\nu_p(L_u)-\nu_p((u-1)!)-\nu_p(u+1)+q+\nu_p(q!)
\le\nu_p(L_u).
$$

Indeed $u-1\ge pq$ and $\nu_p((pq)!)=q+\nu_p(q!)$. This proves (5).

For $p>R+1$, $s=0$ and $u\le p-2$. The [ordinary interpolation at offset zero](../theta/extension/moments/README.md) gives the sharper estimate $e\le\nu_p(L_u)$. In detail $m=u+j p q$, where $j\le k$ is the first nonzero discrepancy and $q$ is a positive integer. The integral interpolant $F_0$ is constant modulo $p$ coefficientwise, with

$$
F_0(q)=0,\qquad F_0(0)=\frac{L_u}{4^{u-1}(u-1)!(u+1)}.
$$

So $F_0(0)\in p q\mathbb Z_p$ and the denominator is a unit. This step also works when $p\mid L_u$. Combining the sharper estimate with (5), $\prod p^{s_p(u)}\mid f(u)$ for any subset of primes, and $\prod_{p\le R+1}p\mid\Lambda(R+1)$ proves (3).

## 3. How many shifts have only ordinary obstructions?

Here are elementary prime estimates sufficient for the argument. Let $\psi(n)=\log\Lambda(n)$. Every prime power in $(n,2n]$ contributes one factor of its prime to $\binom{2n}n$, by the factorial valuation formula. Conversely each prime valuation in that binomial is bounded by the number of powers of that prime up to $2n$, since every floor difference is at most one. Hence

$$
\psi(2n)-\psi(n)\le\log\binom{2n}n\le 2n\log2,\qquad
\psi(2n)\ge\log\binom{2n}n\ge 2n\log2-\log(2n+1).
$$

Summing the first bound at powers of two and using monotonicity gives $\psi(n)\asymp n$. Also $\pi(X)\le\sqrt X+2\psi(\lfloor X\rfloor)/\log X=o(X)$. Thus for the choice in Section 1 we have $k\asymp_\alpha\log R$ and $A\le R^\alpha<(k+1)A$. This proves the claimed scales. To obtain the sharper $k\sim\alpha\log\log m$ one may additionally use the classical prime number theorem in the form $\psi(n)\sim n$, as in the preceding power argument. That sharper equivalence is optional.

The [interval bound](../cusp/README.md) shows that the excluded anchors $L_u=0$ number $O((\log(2R))^9\log\log(3R))=o(X)$. This input can be omitted on the two isolated branches by (4). The right hand side of (3) has logarithm at most $O(R)+3R\log R=(3c+o(1))\log m$, by the integer height estimate of [the preceding power argument](../theta/extension/uniform/power/README.md). This proves the lower bound for $H_u$. Since $p>X>2$, a positive $s_p(u)$ can come from only one of $u,u+1$, so $s_p(u)\le2\log(R+1)/\log X$.

To count wholly ordinary rows, take **all** the $M=X+O(1)$ shifts, before the exclusions, and let $n=u$ or $n=u+1$. Each list is an arithmetic progression of length $M$ and step $A$. For each prime $k< p\le X$, at least $\lfloor M/p\rfloor$ entries in that list are divisible by $p$. Hence

$$
\sum_n\sum_{p\le X}\nu_p(n)\log p
\ge M\sum_{k<p\le X}\frac{\log p}{p}-\sum_{p\le X}\log p
\ge(1-o(1))X\log X .
$$

Indeed for $N=\lfloor X\rfloor$,

$$
\log N-1\le\frac{\log(N!)}N\le\sum_{p\le X}\frac{\log p}{p-1}.
$$

Replacing $p-1$ by $p$ costs $O(1)$ since $\sum_{n\ge2}(\log n)/(n(n-1))< \infty$. Discarding the primes up to $k$ costs $O((\log(2k))^2)=o(\log X)$ and $\sum_{p\le X}\log p=O(X)$.

The logarithm of the product of the list is at most $M\log(R+1)$. Each entry with a prime divisor $>X$ spends at least $\log X$ of the remaining logarithm. The number of such entries is at most

$$
\left(\frac{\log(R+1)}{\log X}-1+o(1)\right)X
=\left(\frac{\alpha}{1-\alpha}+o(1)\right)X.
$$

Exclude the union for both lists. At least $((1-3\alpha)/(1-\alpha)-o(1))X$ good rows remain, and on them all $p>X$ have $s_p(u)=0$. No independence assumption on the factorization of adjacent integers is needed.

## 4. Sample integers for every layer

Take any prime in (1) and let $P=p^{s+1}$, $u_0$ the least nonnegative residue of $u$ modulo $P$. We have $1\le u_0< P$, because $P\mid u$ would give $s_p(u)>s$. Put $n=u_0+AP$. Then $s_p(n)=s$ and, since $U_i$ has integral polynomial coefficients in its argument, the same $k$ discrepancies vanish. We have

$$
\nu_p(L_n)\ \ge\ \nu_p((n-1)!)+\nu_p(n+1)
-\left\lfloor\frac{pA}{(p-1)(k+1)}\right\rfloor.
\tag{6}
$$

If $A< p$, replace the final floor by $\lfloor A/(k+1)\rfloor$. For $\alpha<1/3$ we have $A< X$ eventually. At $s=0$ the factorial then has valuation $A$ and $p\nmid n+1$. This gives the divisibility in (2). The curvature order follows immediately from the first nonzero term in [Part XIII](../thirteenth/curvature.md), with infinite order allowed.

For completeness, in the notation of Part XI write $N_i=f(n)U_i(n)$ and $E(z)=\exp(\sum_{a\ge0}z^{p^a}/p^a)$, the integral Artin–Hasse exponential. In the factorization

$$
\frac{L_n}{4^{n-1}(n-1)!(n+1)}
=[x^n]\beta G(n)\exp\left(\sum_{i\ge1} N_i x^i/i\right)
$$

remove the integral product

$$
\prod_{P\nmid i} E(x^i)^{(N_i-N_{i/p})/i},\qquad
N_{i/p}=0\ \text{if }p\nmid i.
$$

The exponents are integral since $\nu_p(i)\le s$. Telescoping in the logarithm leaves $\exp(\sum_{j\ge1} R_j x^{Pj})$ with

$$
R_j=\frac{N_{Pj}-N_{p^s j^\circ}}{Pj},\qquad j^\circ=j/p^{\nu_p(j)}.
$$

For $j\le k$ these are integral by the discrepancy hypothesis. Otherwise $\nu_p R_j\ge-1-\nu_p(j)$. Put $\eta=1/(p-1)$. By $\nu_p(e!)\le e\eta$, each factor $R_j^e/e!$ with $e>0$ has loss per unit of $je$ at most

$$
\max\left\{\eta,\frac{1+\eta}{k+1},\frac{2+\eta}{p}\right\}
=\frac{1+\eta}{k+1},
$$

using $p>3k+1$ and the decrease of $(1+a+\eta)/p^a$ for $a\ge1$. The total $\sum je$ is at most $A$, since $n<(A+1)P$. This proves (6). If $A< p$, all relevant multiplicities are below $p$ and only $j\ge k+1$ can cost a digit, giving the stronger bound.

These tests require many simultaneous failures at distinct primes. They do not bound the supply of such primes. In particular, they leave the nonnegative integrality of either $\kappa_r$ and the two structural 7-adic families open.
