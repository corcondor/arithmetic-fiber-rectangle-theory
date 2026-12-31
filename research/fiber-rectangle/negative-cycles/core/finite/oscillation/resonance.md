# Two-sided oscillation forced by a complex branch

This unrefereed AI-assisted argument continues [the branch estimates](branch.md) for Yuta Shibahara's single-bracket conjecture. All constants $q_*=-\kappa_*+i\omega_*$, $C_*$, $\mathcal M$ refer to that note's progressive path. Put
$$
 \lambda_m=m^{1/3},\qquad D_m=m^{3/4}e^{\kappa_*\lambda_m}R_m,\qquad
 b_*=\frac{C_*}{\pi\sqrt3\,\mathcal M(7/4)}.
$$

**Theorem.** With no frequency ansatz or upper envelope assumption,
$$
 \boxed{\limsup_{m\to\infty} D_m\ \ge |b_*|,\qquad
        \liminf_{m\to\infty} D_m\ \le -|b_*|.}
$$
Both strict signs occur infinitely often for the original integers $L_m$. Also
$$
 \limsup_{m\to\infty}|D_m|\ge \frac\pi2|b_*|,\qquad
 |b_*|=\frac{|u_*|\,|\rho'(u_*)|^{1/4}}{\pi\sqrt2\,\Gamma(3/4)}>0 .
$$
This does not count sign changes from below on a fixed dyadic interval. It permits infinite limsups and individual integer zeros.

**Conditional mean statement.** If either $D_m$ is bounded above or $D_m$ is bounded below, then
$$
 \lim_{X\to\infty}\frac1{\log X}\sum_{m\le X}\frac{D_m}m=0,\qquad
 \lim_{X\to\infty}\frac1{\log X}\sum_{m\le X}
 \frac{D_m}{m} e^{-i\omega_*\lambda_m}=b_*.
 \tag{1}
$$
Thus for a bounded normalized sequence the selected frequency has a nonzero logarithmic mean coefficient. This allows infinitely many other frequencies.

## 1. Analytic continuation on the real axis

The [real-axis test](real_ray.py) uses 320 steps from zero to $-11/10$ with the same initial balls and cube-root test as [the certificate](Certificate.md). The root is positive throughout because the solution is real, starts positive and does not vanish on these steps. The [output](real_ray.txt) gives $q_-=Q(-11/10)<-1.73<-\kappa_*$. Thus $q$ is a valid local coordinate all along the real ray $q>q_-$ and $w^2 B$ continues there. The new test and progressive.py use the enclosure $Q(0)=1.0320321794267\pm4\cdot10^{-14}$ from action.txt. Run the original certificate checks first.

Write $f_m=y_m/K_m$ as defined in [the branch estimates](branch.md). On a complex neighborhood of each fixed real $q>q_-$ we have
$$
 f_m(z)=e^{-\lambda_m z}(1+\epsilon_m(z)),\qquad
 |\epsilon_m(z)|\le C/\lambda_m.
 \tag{2}
$$
Indeed use Section 3 of the branch estimates with a fixed real starting point larger than both $q$ and $Q(6)$. The real backward path and a final short straight approach to any point of a sufficiently small disk are progressive, with uniform angular margin and bounded coefficients. The system estimate of Section 4 then gives (2) even on that disk. It includes the finite small indices by enlarging $C$. The functions are real on the real axis.

## 2. A Landau argument for the perturbed exponentials

Let $A_m\ge0$ and $\sigma=\limsup_m\lambda_m^{-1}\log A_m$ be finite, with $\log 0=-\infty$. If $\sigma>q_-$ then the germ $\sum A_m f_m$ on the real ray $q>\sigma$ cannot continue holomorphically across $\sigma$. The series converges normally near every point of that ray by (2).

Suppose there were continuation. Take real $q$ just above $\sigma$ and a fixed radius $r>0$ so the continued function and (2) are controlled on the disks of radius $r$ about all such $q$. For $\lambda_m\ge H(k+1)$ with $H$ sufficiently large, Cauchy's estimates and Leibniz's formula give
$$
 \left|\frac{(-1)^k f_m^{(k)}(q)}{e^{-\lambda_m q}\lambda_m^k}-1\right|
 \le \frac{C}{\lambda_m}\sum_{j=0}^k
 \frac{k!}{(k-j)!}(r\lambda_m)^{-j}\le \tfrac12.
$$
The remaining $O((k+1)^3)$ indices satisfy $A_m\le C e^{C\lambda_m}$. Their total absolute weighted derivative contribution is at most $C_0 C_1^k k!$ by (2) and Cauchy's estimate. Their pure moments $\sum A_m e^{-\lambda_m q}\lambda_m^k$ obey the same type of bound since $(k+1)^k\le e^{k+1} k!$. The total derivative has this bound by the hypothesized continuation. The large-index derivatives all have the indicated sign, so
$$
 \sum_m A_m e^{-\lambda_m q}\lambda_m^k\le C_2 C_3^k k!.
$$
Let $q\downarrow\sigma$ by monotone convergence. Multiplication by $s^k/k!$ and summation for small $s>0$ give convergence of $\sum A_m e^{-(\sigma-s)\lambda_m}$, contradicting the limsup. This proves the assertion.

## 3. From one-sided control to a mass bound

We prove (1) assuming $D_m$ is bounded above. Negating the coefficients and the function gives the other case. Define
$$
 A_m=K_m w_{\rm seq}(m) R_m,\qquad A_m=A_m^+-A_m^-,\qquad A_m^\pm\ge0
$$
using positive and negative parts. The normalization in Section 5 of the branch estimates gives
$$
 A_m e^{\kappa_*\lambda_m}
 =\left(\frac{\pi}{\sqrt3}+o(1)\right)m^{-5/12}D_m .
$$
The initial real germ has $w^2B=\sum A_m f_m$. The positive part defines a holomorphic germ near every real $q>-\kappa_*$ by (2). The negative part consequently admits continuation along this ray as the positive part minus $w^2 B$. Its exponential limsup is bounded above by the forward estimate in the sign-interval note. Section 2 forces that limsup to be at most $-\kappa_*$, including the case of limsup $-\infty$. Thus both sums converge normally near all such $q$.

Put $\beta=7/4$. At $q=-\kappa_*+t$ with $t>0$ small, $w^2 B$ stays bounded and the positive part is $O(t^{-\beta})$ by summing $m^{-5/12}e^{-t\lambda_m}$. Hence the negative part is also $O(t^{-\beta})$. For large $m$ the real factor $1+\epsilon_m$ in (2) is at least $1/2$, uniformly near $-\kappa_*$. Taking $t=X^{-1/3}$, for $m\in[X,2X]$ one has $e^{-t\lambda_m}\ge e^{-2^{1/3}}$. Consequently
$$
 \sup_{X\ge1}\sum_{X\le m\le2X}\frac{|D_m|}{m}<\infty.
 \tag{3}
$$
Indeed $m^{-5/12}=m^{\beta/3}/m$. This averaged bound suffices in place of a two-sided pointwise envelope.

## 4. The two logarithmic projections

For the real endpoint $q=-\kappa_*+t$, (2), (3) and boundedness of $w^2 B$ give
$$
 \frac\pi{\sqrt3}\sum_m \frac{D_m}{m} K_0(t\lambda_m)\to0,\qquad
 K_0(r)=r^\beta e^{-r}.
$$
For the complex path use $t=|q-q_*|$, $\alpha=\lim_{t\downarrow0}(q-q_*)/t$ and the turning profile $Y$ of [Section 6](branch.md). The expansion of $w^2B$ continues by normal convergence as there, since (3) gives $|D_m|\le Cm$ and the exponential margin on every compact piece is strict. Its endpoint asymptotic now gives
$$
 \frac\pi{\sqrt3}\sum_m\frac{D_m}{m} e^{-i\omega_*\lambda_m}K_1(t\lambda_m)
 \to \alpha^{-\beta}C_*,\qquad K_1(r)=r^\beta Y(\alpha r).
$$
In both limits one can first restrict $r=t\lambda_m$ to a compact interval in $(0,\infty)$. There the asymptotic factors converge uniformly and (3) bounds absolute mass. Outside that interval the kernels and their approximants are bounded by $C r^\beta e^{-cr}$ by (2) or the turning estimate. Summing on dyadic $r$ shells using (3) makes both tails uniformly small.

For either kernel $K$, write $Z_m=D_m$ or $Z_m=D_m e^{-i\omega_*\lambda_m}$ respectively. Integrate the corresponding expression in $dt/t$ from $X^{-1/3}$ to one. With $I_K=\int_0^\infty K(r)\,dr/r$, this replaces the sum by
$$
 I_K\sum_{m\le X}\frac{Z_m}{m}+O(1)
$$
before the factor $\pi/\sqrt3$. Indeed the upper tail from $r=\lambda_m$ costs a summable $O(e^{-c'\lambda_m})$ per unit of mass. For $m\le X$ the missing lower integral is $O((m/X)^{\beta/3})$, and for $m>X$ the surplus integral is $O(e^{-c'(m/X)^{1/3}})$. Both total errors are bounded by (3). The limits on the right integrate to their value times $(\log X)/3$ plus $o(\log X)$. Since $I_{K_0}=\Gamma(\beta)$ and $I_{K_1}=\alpha^{-\beta}\mathcal M(\beta)$, this proves (1).

## 5. Consequences for the signs

If $\limsup D_m$ is finite or $-\infty$, then (1) holds. For any constant $H$ strictly above this limsup, $H-D_m$ is eventually nonnegative and has logarithmic mean $H$. Its logarithmic coefficient at $\omega_*$ is $-b_*$, so $|b_*|\le H$ by the triangle inequality. This excludes limsup $-\infty$ and proves the positive-side claim. Otherwise the limsup is $+\infty$ and the claim is automatic. Negating gives the negative side.

When $\limsup|D_m|$ is finite, rotate the second limit in (1) by $e^{-i\arg b_*}$ and take the real part. The logarithmic mean of $|\cos(\omega_*\lambda_m+\arg b_*)|$ is $2/\pi$, giving $|b_*|\le(2/\pi)\limsup |D_m|$. The elementary logarithmic means used here follow by replacing the sum of $F(m^{1/3})/m$ by its integral, with bounded error for any bounded Lipschitz periodic $F$. On each unit interval the error is $O(m^{-5/3})$. Substitution $r=x^{1/3}$ reduces the integral mean to the ordinary period mean by integration of the bounded primitive of the centered function.

Finally $|C_*|=|u_*|(4|\rho'(u_*)|)^{1/4}(3/4)^{7/4}$ by the local expansion. Substituting the gamma product and using $\Gamma(1/4)\Gamma(3/4)=\pi\sqrt2$ gives the stated value of $|b_*|$.
