# Large operator powers near a simple zero of the Newton trajectory

Yuta Shibahara's signed-graph research project. AI-assisted derivation. Unrefereed.

This local result applies, in particular, at the simple zero in the [interval certificate](Certificate.md). The index below counts **powers of the operator at fixed complex time**, not evaluations $L_n$ at the original formal endpoint. The distinction matters for using this result.

## 1. Statement

Let $\rho''=2\rho(1-u\rho)$ and suppose $\rho(u_*)=0$, $u_*\ne0$, $v_*=\rho'(u_*)\ne0$. Near this zero use a branch of
$$
 w=(4\rho)^{1/3},\qquad T=\int_{u_*}^u w\,du.
$$
For $x=\rho^2,\ W=-\rho'$, write
$$
 P=D+2\partial_x W^3\partial_xD,\quad D=x\partial_x,\qquad B=(W\partial_x)^3W.
$$
Put $M_n=27^n(3/4)_n^2(5/4)_n$ with rising factorials. On any sufficiently small punctured sector with compatible branches,
$$
 \boxed{\quad
 \frac{T^{3n+7/4} w^2 P^n B}{M_n}=C_*+O(1/n),\qquad C_*\ne0 .
 \quad}
$$
The error is uniform in the sector after decreasing its radius. In particular the powers are simultaneously nonzero there for all sufficiently large $n$.

The series
$$
 H(T,z)=\sum_{n\ge0} (P^nB)(T)\,\frac{z^{3n}}{(3n)!}
$$
has radius $|T|$ at every fixed such $T$. At the three points $z=\omega T$, $\omega^3=1$, its radial growth satisfies
$$
 \lim_{a\uparrow 1}(1-a^3)^{7/4} H(T,a\omega T)=
 \frac{C_*\Gamma(7/4)\Gamma(1/3)\Gamma(2/3)}
 {w^2 T^{7/4}\Gamma(3/4)^2\Gamma(5/4)} .
$$

## 2. Local coordinate and conjugation

Substitution of $\partial_x=(2\rho\rho')^{-1}\partial_u$ and the differential equation gives the [time-coordinate formula](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/thirteenth/curvature.md)
$$
 -4\rho P=\partial_u^3+\frac{\rho'}\rho\partial_u^2+
 \left(2-\frac{(\rho')^2}{\rho^2}\right)\partial_u,\qquad
 B=\frac1{4\rho}\partial_u\left(-1-\frac{u\rho'}\rho\right).
$$
Indeed $W\partial_x=-(2\rho)^{-1}\partial_u$ and $(W\partial_x)W=1-u\rho$. With $\tau=u-u_*$, the differential equation forces $\rho''(u_*)=0$. Thus
$$
 \rho=v_*\tau(1+O(\tau^2)),\qquad
 T=\tfrac34(4v_*)^{1/3}\tau^{4/3}(1+O(\tau^2)),\qquad
 B=\frac{u_*}{4v_*}\tau^{-3}(1+O(\tau^2)).
$$
All the parenthesized factors are analytic in $\tau$. The analytic inverse function theorem in $Z=T^{3/4}$ gives
$$
 w=c\,T^{1/4}(1+O(Z^2)),\qquad
 w^2 B=T^{-7/4}(C_*+O(Z^2))
$$
where the factors are analytic in $Z$, with $cC_*\ne0$. This defines $C_*$ without ambiguity once branches are chosen.

Use $\partial=\partial_T$ and $h=(\partial w)/w$. Then
$$
 -P=\partial^3+6h\partial^2+
 \left(\partial h-4h^2+2/w^2\right)\partial.
$$
Conjugating by $w^2$ replaces $\partial$ by $\partial-2h$. Write $E=T\partial$. Direct multiplication yields
$$
 -w^2Pw^{-2}=T^{-3}\left(E(E-1)(E-2)+A(Z)E+D_0(Z)\right),
$$
$$
 A=T^2(-16h^2-5\partial h+2/w^2),\qquad
 D_0=T^3(24h^3-2\partial^2h-2h\partial h-4h/w^2).
$$
Since $Th=1/4+O(Z^2)$ and $T^2/w^2=O(Z^2)$ these are analytic in $Z$ with $A=1/4+O(Z^2)$ and $D_0=-1/2+O(Z^2)$. In particular the polynomial independent of $Z$ in the parentheses factors as $(E-1/2)^2(E-2)$.

## 3. A uniform bound for all Puiseux coefficients

Set
$$
 w^2 P^n B=M_n T^{-3n-7/4}\sum_{j\ge0}c_{n,j}Z^j,\qquad
 \beta_{n,j}=-3n-\tfrac74+\tfrac{3j}4.
$$
Each of these expansions is convergent since it is obtained by finitely many differentiations of analytic factors. Let $A_\ell,D_\ell$ denote the coefficients of $A,D_0$ for $\ell\ge2$. Then
$$
 \begin{aligned}
 c_{n+1,j}&=r_{n,j}c_{n,j}
 -\frac{1}{\lambda_n}\sum_{\ell=2}^{j}
 (A_\ell\beta_{n,j-\ell}+D_\ell)c_{n,j-\ell},\\
 \lambda_n&=M_{n+1}/M_n=27(n+3/4)^2(n+5/4),\\
 r_{n,j}&=\left(1-\frac{j}{4n+3}\right)^2
          \left(1-\frac{j}{4n+5}\right).
 \end{aligned}
$$
Thus $c_{n,0}=C_*$ and $c_{n,1}=0$. By analyticity, there are constants $K\ge1,R\ge1$ such that $|c_{0,j}|\le K R^j$ and
$$
 \frac{|A_\ell\beta_{n,j-\ell}+D_\ell|}{\lambda_n}\le
 \frac{K R^\ell}{(n+1)^2}\left(1+\frac{j}{n+1}\right).
$$

A diagonal bound uniform for large $j$ is needed before taking the limit. Define
$$
 b_{n,j}=\begin{cases}
 (1+j/(n+1))^3,&n<j,\\
 1,&n\ge j,
 \end{cases}\qquad B_{n,j}=\prod_{k=0}^{n-1}b_{k,j}.
$$
Then $|r_{n,j}|\le b_{n,j}$ and $1+j/(n+1)\le2b_{n,j}$. The factors are increasing in $j$ in the weak sense and
$$
 1\le B_{n,j}\le \binom{2j}{j}^3\le64^j .
$$
Divide the recurrence by $(2R)^jB_{n+1,j}$ and take a supremum over $j$. Using $B_{n,j-\ell}\le B_{n,j}$ and $\sum_{\ell\ge2}2^{-\ell}\le1$, the supremum grows by a factor at most $1+2K/(n+1)^2$ per step. Its initial value is finite. Hence for some $K_1$,
$$
 |c_{n,j}|\le K_1 H_0^j,\qquad H_0=128R .
$$

## 4. Convergence with a rate

When $j\ge2$ and $n\ge\max(6,j)$,
$$
 0\le r_{n,j}\le(1-2/(4n+5))^3
 \le\exp(-6/(4n+5))\le\exp\big(-6/(5(n+1))\big).
$$
The uniform bound from Section 3 shows that the sum of the other terms in the recurrence has absolute value at most $K_2 H_0^j/(n+1)^2$ in this range, since $R/H_0<1$. Start iterating at $k_0=\max(6,j)$. The diagonal product from $k$ up to $n-1$ is at most $((k+1)/(n+1))^{6/5}$ for $k_0\le k\le n$, by integral comparison. Thus for $n\ge k_0$,
$$
 |c_{n,j}|\le H_0^j\left[
 K_1\left(\frac{k_0+1}{n+1}\right)^{6/5}
 +\frac{K_2}{(n+1)^{6/5}}
 \sum_{k=k_0}^{n-1}\frac{(k+2)^{6/5}}{(k+1)^2}\right]
 \le \frac{K_3 H_0^j(j+1)^{6/5}}{n+1}.
$$
By enlarging $K_3$ the last estimate also holds for $n<k_0$ directly from Section 3. The sum of the terms of positive degree is therefore $O(1/n)$ on $|Z|\le1/(2H_0)$, proving the claimed uniform estimate.

Finally, $(3n)!=27^n(1/3)_n(2/3)_n n!$ and Stirling's formula give
$$
 M_n/(3n)!\ \sim\
 \frac{\Gamma(1/3)\Gamma(2/3)}
 {\Gamma(3/4)^2\Gamma(5/4)}n^{3/4}.
$$
The radius follows from the root test. For radial growth use
$(1-y)^{7/4}\sum_{n\ge1}n^{3/4}y^n\to\Gamma(7/4)$ as $y\uparrow1$, by the Riemann sum with mesh $-\log y$. An $o(n^{3/4})$ error contributes zero after multiplication by $(1-y)^{7/4}$, by bounding the tail by an arbitrarily small multiple of the positive sum. This proves the three radial limits.

These conclusions apply to the local initial-value series $H$. A continuation or connection theorem would be needed to transfer them to the bracket coefficient at the original endpoint. In particular, the estimates do not establish any claimed oscillation frequency for the integer sequence.


## 5. The monic polynomial used for the single bracket

The same uniform asymptotic holds for the actual monic product $A_{n+1}=\prod_{j=1}^n(P-j)B$:
$$
 \frac{T^{3n+7/4}w^2 A_{n+1}}{M_n}=C_*+O(1/n).
$$
To see this, expand the product using elementary symmetric functions. The term multiplying $P^{n-k}B$ has absolute value
$e_k(1,\ldots,n)\le n^{2k}/k!$. Also,
$$
 \frac{M_{n-k}}{M_n}\le
 \left(\frac49\right)^{3k}
 \left(\frac{(n-k)!}{n!}\right)^3
 \le\left(\frac{4e}{9n}\right)^{3k}
$$
since $\lambda_j\ge(9/4)^3(j+1)^3$ and the geometric mean of the largest $k$ integers in $1,\ldots,n$ is at least $(n!)^{1/n}\ge n/e$. The normalized lower powers from Section 4 are uniformly bounded by a constant $C$ including at index zero. Thus, after normalization, the sum of terms with $k\ge1$ is bounded by
$$
 C\left(\exp\left(\frac{(4e/9)^3 |T|^3}{n}\right)-1\right)=O(1/n).
$$
This determines the local growth of the function whose coefficient is sought. The arithmetic quantity $4^n[x^{n+1}]A_{n+1}$ uses the formal branch at $u=+\infty$, while the local estimate just proved uses the different branch at $u_*$. Nonzero values on this sector do not imply nonzero leading coefficients on the formal branch.

