# The first missing integral coefficient and the exact local radius

Original idea by Yuta Shibahara. Research developed jointly with AI.

## 1. The obstruction measured by the prime table

Use the [velocity coordinate](../sixth/next.md) of the original ODE:

$$
 G(t)=\sum_{n\ge1}\frac{g_n}{4^{n-1}(n-1)!}t^n,\qquad
 x=G(t),\quad W(x)=tG'(t),\qquad t(x)=G^{-1}(x).
$$

Write

$$
 H(x)=\frac{x}{W(x)}=1+\sum_{n\ge1}h_nx^n,\qquad
 T(x)=\frac{t(x)}x=\exp\left(\sum_{n\ge1}\frac{h_n}{n}x^n\right).
$$

Here $h_n$ denotes a reciprocal coefficient and is unrelated to the double-indexed integers used for the bracket. The exponential identity follows by logarithmic differentiation. By [the ODE](borel.md), the $h_n$ are integers and $h_1=1$, $h_2=-9$.

Let $p\ge5$ be prime. Define $\delta_j=h_{pj}-h_j\bmod p$. The second column of [the prime tables](../eighth/README.md) has the interpretation

$$
 \boxed{\gamma_p=g_{p+1}\bmod p=4\delta_1
       =-2[x^{p+1}]W^2-4\bmod p.}
 \tag{1}
$$

This controls the first possible failure of integrality of the formal inverse parameter. It is distinct from $E_p$, which uses both initial and multiplier roots in the single-bracket problem.

More generally suppose the first nonzero $\delta_j$ occurs at $k\le(p-1)/2$. Put $a=kp$ and $\epsilon=\delta_k/k\in\mathbb F_p^\times$. Then $T$ and $G(t)/t$ have their first nonintegral coefficient at index $a$. For every $\ell\ge1$,

$$
 \begin{aligned}
 p^\ell\ell!\,[x^{a\ell}]T(x)&\equiv\epsilon^\ell\pmod p,\\
 p^\ell\ell!\,[t^{a\ell+1}]G(t)&\equiv(-\epsilon)^\ell\pmod p.
 \end{aligned}
 \tag{2}
$$

Both coefficients have valuation $-\ell-\nu_p(\ell!)$. In particular

$$
 \boxed{\displaystyle
 \nu_p(g_{kp\ell+1})=(k-1)\ell+\nu_p((k\ell)!)-\nu_p(\ell!).
 }
 \tag{3}
$$

The exact $p$-adic radii of $T,t(x),G(t)$ coincide and equal

$$
 \boxed{p^{-1/(k(p-1))}} .
 \tag{4}
$$

The absolute value here is normalized by $|p|_p=p^{-1}$. This result concerns the coordinate change. The complex divergence of the velocity series is treated [separately](borel.md).

## 2. The first denominator

For any unit $V(x)\in1+x\mathbb Z_p[[x]]$ define $q_n(V)=[x^n]xV'/V$. One always has

$$
 q_{pj}(V)\equiv q_j(V)\pmod p.
 \tag{5}
$$

To see this, successively remove the first remaining coefficient to write $V=\prod_{i\ge1}(1-u_i x^i)^{-1}$ with $u_i\in\mathbb Z_p$. Logarithmic differentiation gives $q_n(V)=\sum_{i\mid n}i u_i^{n/i}$. Terms with $p\mid i$ vanish and $u_i^{pm}\equiv u_i^m$.

Proceed by induction on $n\le a$. Assume the coefficients of $T$ below $n$ are integral at $p$, and let $V$ be the truncation below $n$. Then

$$
 n[x^n]T=h_n-q_n(V).
$$

At $p\nmid n$ this implies integrality. At $n=pj\le a$ the right hand side reduces to $\delta_j$ by (5), because $j<n$ and hence $q_j(V)=h_j$. All these multiples of $p$ have valuation one. Thus the first failure occurs at $n=a$ and $p[x^a]T\equiv\epsilon$. Even without the hypothesis on $k$, $p[x^p]T\equiv\delta_1$ always holds.

The coefficients of $t(x)$ through degree $p$ are integral. Coefficient comparison in the inverse relation shows the same for $G$ through degree $p$, and $p[t^{p+1}]G\equiv-p[x^p]T$. Since $4^p\equiv4$ and $(p-1)!\equiv-1$ modulo $p$, the left side equals $-g_{p+1}/4$ in the field. This proves the first identity of (1). The [reciprocal coefficient formula](borel.md) proves the second one.

## 3. Why a single bad index determines infinitely many valuations

Now take $V$ to be the truncation of $T$ below $a$. Then

$$
 T=V\exp\left(\sum_{n\ge a}\frac{e_n}{n}x^n\right),\qquad
 e_n=h_n-q_n(V)\in\mathbb Z_p,\quad e_a\equiv\delta_k\pmod p.
$$

For $n\ge a$ one has $\nu_p(n)\le n/a$, with equality only at $n=a$. Indeed the assertion is immediate for valuation 0 or 1. For valuation $b\ge2$, $n/a\ge p^{b-1}/k>b$, using $2k<p$ for $b=2$ and induction thereafter.

For every integer $u$, the prefactor $V^u$ is integral at $p$. A term of degree $m$ in $T^u$ with exponential multiplicities $j_n$ has $\sum n j_n\le m$, and $J=\sum j_n\le L=\lfloor m/a\rfloor$. Its denominator has valuation at most

$$
 \sum j_n\nu_p(n)+\sum\nu_p(j_n!)\le L+\nu_p(L!)
$$

since the first sum is integral and at most $m/a$, and $\prod j_n!$ divides $J!$. For $m=a\ell$ equality in the first bound is possible only for the term with $j_a=\ell$ and all other $j_n=0$. Therefore

$$
 p^\ell\ell!\,[x^{a\ell}]T(x)^u\equiv(u\epsilon)^\ell\pmod p .
$$

Take $u=1$ for the first congruence in (2). For the second, formal inversion gives

$$
 [t^{m+1}]G(t)=\frac1{m+1}[x^m]T(x)^{-(m+1)}.
$$

Indeed take the formal residue of $G'(t)t^{-m-1}\,dt$ and substitute $t=xT(x)$. Invariance follows on monomials by differentiation for every exponent except $-1$, and from $dt/t=dx/x+dT/T$ for that exponent. At $m=a\ell$ the factor $m+1$ is 1 in the field. This proves (2), and (3) follows from $\nu_p((kp\ell)!)=k\ell+\nu_p((k\ell)!)$.

For arbitrary $m$ the valuations of the coefficients of $T$ and $G(t)/t$ are at least $-L-\nu_p(L!)-\nu_p(m+1)$. Counting multiples of powers of $p$ gives $\nu_p(L!)=L/(p-1)+O(\log(L+2))$, while $\nu_p(m+1)=O(\log(m+2))$. The resulting lower bound on the coefficient valuation divided by $m$ approaches $-1/(k(p-1))$ and is attained in the limit along $m=a\ell$. This proves (4).

## 4. A finite-field operator interpretation

Over $K=\mathbb F_p((x^p))$ the Laurent series field $F=\mathbb F_p((x))$ has basis $1,x,\ldots,x^{p-1}$. Let $\mathscr D=W\,d/dx$ after reduction modulo $p$. There is an exact identity

$$
 \mathscr D^p=\Phi_p\mathscr D,\qquad
 \Phi_p=\frac{\sum_{j\ge0}h_{pj}x^{pj}}{H(x)^p},
 \qquad h_0=1 .
 \tag{6}
$$

Indeed $\mathscr D^p$ is a derivation by the binomial formula and is $K$-linear. A derivation of $F$ over $K$ is determined by its value on $x$, so $\mathscr D^p=\Phi_p\mathscr D$ for some $\Phi_p\in F$. Commuting with $\mathscr D$ implies $\Phi_p\in K$. The first $p$ operator powers from the identity through $\mathscr D^{p-1}$ are independent over $K$. The change from ordinary derivative powers is triangular over $F$ with nonzero diagonal $W^j$, and the ordinary powers up to order $p-1$ are independent even over $F$ by testing on the basis monomials in increasing order. Consequently the characteristic polynomial is $Y^p-\Phi_pY$.

The matrix of $\mathscr D$ is $M\operatorname{diag}(0,1,\ldots,p-1)$ where $M$ represents multiplication by $W/x$. Its coefficient of $Y$ in the characteristic polynomial is $-\det(M)(M^{-1})_{00}$ by the principal minor formula and $(p-1)!=-1$ in the field. Since $M^p$ is scalar, $\det(M)=(W/x)^p$ by injectivity of the Frobenius map. The zeroth component of $M^{-1}(1)$ selects precisely the terms of $H$ whose indices are multiples of $p$. This proves (6).

Thus $\Phi_p-1=H^{-p}\sum_{j\ge1}\delta_jx^{pj}$. The integer $a$ used above is exactly the first degree of the discrepancy between the $p$-th power of the velocity derivation and the Euler-type law $\mathscr D^p=\mathscr D$, measured in their ratio. In particular the first possible coefficient of $\Phi_p-1$ is $\gamma_p/4$. All identities here refer to one formal vector field. No elliptic curve, invariant differential of a specified elliptic curve, or complex multiplication law is assumed.

## 5. An exact check through 25,000

Of the 2,760 primes between 5 and 25,000, exactly 2,758 have $k=1$. The other two have $k=2$.

| $p$ | $a$ | $h_{2p}\bmod p$ | $\delta_2$ | $\epsilon$ | $g_{2p+1}/p\bmod p$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 61 | 122 | 35 | 44 | 22 | 28 |
| 2713 | 5426 | 1663 | 1672 | 836 | 378 |

For these two primes, (3) gives the infinite family $\nu_p(g_{2p\ell+1})=\ell+\nu_p((2\ell)!)-\nu_p(\ell!)$. The radius of the parameter is $p^{-1/(2(p-1))}$ there and $p^{-1/(p-1)}$ for the remaining primes in this range. No assertion of exhaustiveness beyond 25,000 follows.

[Data](uniformizer.txt) contain $p,\gamma_p,k,h_{pk}\bmod p,\delta_k,\epsilon$ in that order. The [C++ program](uniformizer.cpp) uses (1) of [the large-order note](borel.md) to obtain $H$ successively from $W/x$ and ordinary series inversion to update $W/x$ from $H$. All products within a dot product are less than $25000^2<2^{31}$, summed in 64 bits over at most 50,000 terms. The product after reducing a dot product is below $50001\cdot100000\cdot25000\cdot12501<2^{63}$.

For both exceptions there is a separate direct calculation of $g_{2p+1}$ modulo $p^2$ by [the original recurrence](../sixth/next.md) with Pascal coefficients. Formula (2) predicts $g_{2p+1}/p=-16\delta_2\bmod p$, using $(2p)!/p^2\equiv2$ and $4^{2p}\equiv16$. The direct computation verifies it. Its reduced factors are below $p^2$, and products of two such factors fit in 64 bits over this range.

Run [the checks](uniformizer.py) from this directory using Python 3.10 or later with a C++17 compiler. Both modes compare $\gamma_p$ against the 1,227 values computed separately through 10,000 by the sixth to eighth notes. They check the entire table for prime coverage and internal consistency. The first recomputes the coefficients through 10,000, including both exceptional primes. The second recomputes all 2,760 rows.

~~~sh
python3 -B uniformizer.py
python3 -B uniformizer.py full
~~~

The extension beyond 10,000 concerns the velocity parameter only. The two sets entering $E_p$ have not been recomputed on that extension.

## 6. Reading the obstruction from the Newton trajectory

To separate the two parameters write $y=u^{-2}$, $a(y)=ur=\sum c_n y^n$ as in [the real trajectory](trajectory.md). Keep $t(x)=G^{-1}(x)$ as in Section 1. There is an equality of logarithmic differentials
$$
 \frac{dt}{t}=H(x)\frac{dx}{x}=\frac{dx}{W}=-2r\,du
         =a(y)\frac{dy}{y},\qquad x=ya(y)^2 .
$$
The coefficient recurrence on this side is
$$
 c_0=1,\qquad c_n=-n(2n-1)c_{n-1}-\sum_{i=1}^{n-1}c_i c_{n-i}.
$$
We have $t(x(y))/y=a(y)^2 T(x(y))$ and its logarithmic derivative multiplied by $y$ is $a(y)-1$. The two unit series have the same first coefficient which fails to be integral, and the same value there after multiplying by $p$ and reducing modulo $p$. Indeed $a^2$ has integral coefficients and constant term one, and the substitution $x=y+O(y^2)$ is integral with integral inverse. At each degree the difference between corresponding coefficients is therefore an integral combination of the earlier ones. Applying Section 2 in both coordinates proves
$$
 \boxed{\gamma_p=4(c_p+1)\bmod p,\qquad
 \delta_k=c_{kp}-c_k\bmod p}
$$
for the first obstruction $k$ in the stated range. This does not assert equality of all later discrepancies. With $\gamma_p=0$ the next test is $c_{2p}-5$.

[An independent recurrence](second.cpp) verifies these identities over all 2,760 primes. The two exceptions have $c_{122}=49\bmod61$ and $c_{5426}=1677\bmod2713$. It uses a reversed copy of the coefficient vector for the inner product, with the central term counted once, and does not construct $W$, $H$ or the original $g$ sequence. Each unsigned magnitude in a product of two residues is below $25000^2$ and the full unreduced sum is bounded by $50000\cdot25000^2+50000\cdot100000\cdot25000<2^{63}$. See [the output](second.txt) and [the full run](reproduce.sh).
