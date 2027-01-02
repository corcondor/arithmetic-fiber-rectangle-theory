# The selected frequency in smoothed and dyadic averages

A consequence of [the progressive-path argument](branch.md) for Yuta Shibahara's single-bracket problem. AI-assisted proof draft, unrefereed.

## Statement

Adopt the action $q_*=-\kappa_*+i\omega_*$ and the branches fixed in [the progressive-path argument](branch.md). Write $\lambda_m=m^{1/3}$, $\beta=7/4$ and $R_m=L_m/L_m(0)$. Suppose only that

$$
|R_m|=O(m^{-3/4} e^{-\kappa_*\lambda_m}). \tag{H}
$$

Define

$$
b_m=m^{3/4}e^{\kappa_*\lambda_m-i\omega_*\lambda_m}R_m,
\qquad b_+=\frac{C_*}{\pi\sqrt3\,\mathcal M(\beta)}\ne0,
$$

where $C_*=\lim_{T\to0}T^\beta w^2 B$ on the final segment and $\mathcal M$ is the Mellin transform in §6 of that argument. Then for every $0< a< b< \infty$,

$$
\boxed{\displaystyle \lim_{N\to\infty}
\frac{1}{(b-a)N}\sum_{aN\le m<bN} b_m=b_+.} \tag{1}
$$

In particular the unweighted average on $[N,2N)$ detects the frequency $\omega_*$ after normalization and demodulation. The reflected statement has $-\omega_*$ and $\overline{b_+}$. No finite-frequency expansion is assumed.

The hypothesis (H) is the matching upper bound, which remains open. The unconditional lower bound from the progressive path is insufficient by itself for the weak convergence proof below.

## From the turning profile to a convolution

Put $f(u)=b_m$ on $[\lambda_m,\lambda_{m+1})$ and $f=0$ on $(0,1)$. By (H), $f\in L^\infty(0,\infty)$. Write $t=|T|$ and $\alpha=\lim_{t\downarrow0}T/t$ on the final segment of the progressive path. Then $|\arg\alpha|< \pi/3$.

Use the normally convergent identity in §5 of [the branch argument](branch.md) and the turning profile $Y$ of §6. Recall that $K_m w_{\rm seq}(m)\sim(\pi/\sqrt3)m^{1/3}$. Multiplying the identity by $t^\beta$ gives

$$
\alpha^{-\beta} C_*=
\frac{\pi}{\sqrt3}\lim_{t\downarrow0}
t^\beta\sum_{m\ge1}m^{-5/12}b_m\,Y(\alpha t\lambda_m).
\tag{2}
$$

Indeed, on every compact subinterval of $0< t\lambda_m< \infty$ the scaled eigenfunctions are uniformly approximated by that profile. The upper and lower tails are negligible uniformly as the subinterval expands, by the bound $C\min(1,(t\lambda_m)^{1/4})e^{-ct\lambda_m}$ for both the scaled eigenfunctions and the limit. For example, the part with $t\lambda_m< \epsilon$ costs $O(\epsilon^{\beta+1/4})$ after normalization, by summing the corresponding powers. The upper tail decays exponentially in the cutoff by integral comparison.

Let $r_m=t\lambda_m$. On the compact interval just used we have

$$
t^\beta m^{-5/12}=3r_m^{\beta-1}(r_{m+1}-r_m)(1+O(m^{-1})).
$$

The bounded multiplier is constant on each step for the function $f(r/t)$, so no regularity in $m$ of the numbers $b_m$ is required. By the continuity of $Y$ and the same tail estimates, (2) becomes

$$
\lim_{t\downarrow0}\int_0^\infty f(r/t)r^{\beta-1}Y(\alpha r)\,dr
=\frac{\alpha^{-\beta} C_*}{\pi\sqrt3}.
\tag{3}
$$

## A Wiener-type argument

Set $F(x)=f(e^x)$ and $K(v)=e^{\beta v}Y(\alpha e^v)$. This use of $F$ is local to the present note. By (3), with $x=-\log t$,

$$
\int_{\mathbb R}F(x+v)K(v)\,dv\ \longrightarrow\
b_+\int_{\mathbb R} K(v)\,dv.
$$

For the Fourier convention $\widehat K(\tau)=\int e^{-i\tau v}K(v)\,dv$ one has

$$
\widehat K(\tau)=\alpha^{-\beta+i\tau}\mathcal M(\beta-i\tau),\qquad
\mathcal M(s)=\frac{3^s}{2\pi\sqrt3}
\Gamma\left(\frac{s+1/2}3\right)^2
\Gamma\left(\frac{s+2}3\right).
$$

This follows by integrating the absolutely convergent double integral of §6 in $r$, since $\Re\alpha>0$. The complex powers use $|\arg\alpha|< \pi/3$. All gamma arguments have positive real part and the gamma function has no zeros. Thus $\widehat K$ has no real zeros.

Here are details that justify distributional division without a global estimate on $1/\widehat K$. First, $K$ is a Schwartz function. In the representation of $Y(\alpha r)$, put $P=(a+b+1/(ab))/3\ge1$. Each Euler derivative in $r$ introduces a fixed polynomial in $\alpha rP$ under the integral, absorbed by reducing the exponential decay rate from $\Re\alpha$ to $\Re\alpha/2$. Thus absolute values of those derivatives are bounded by a constant times $Y((\Re\alpha)r/2)$. The latter is $O_\sigma(r^{-\sigma})$ at zero for every $\sigma>0$, by bounding $r^{1+\sigma}\exp(-c rP)$ by $C_\sigma P^{-1-\sigma}$ and using the convergent Mellin integral at $\sigma$. At infinity the bound is exponentially decreasing, since $P\ge1$. Choosing $0< \sigma< \beta$ proves exponential decay of every derivative of $K$ at both ends.

Every sequence $x_j\to\infty$ has a subsequence for which $F(x_j+\cdot)$ tends weak-star in $L^\infty(\mathbb R)$ to some $G$. This uses boundedness and separability of the predual $L^1$. For each fixed real $h$ the test $K(v-h)$ belongs to $L^1$, so (3) with $x=x_j+h$ yields

$$
((G-b_+)*\check K)(h)=0,\qquad \check K(v)=K(-v).
$$

Taking Fourier transforms as tempered distributions gives $\widehat{G-b_+}\,\widehat{\check K}=0$. For each smooth compactly supported test function $\phi$, the quotient $\phi/\widehat{\check K}$ is again smooth and compactly supported. Testing against this quotient gives $\langle\widehat{G-b_+},\phi\rangle=0$. Hence $G=b_+$ almost everywhere. All subsequential limits agree, proving

$$
\lim_{x\to\infty}\int_{\mathbb R}F(x+v)\psi(v)\,dv
=b_+\int_{\mathbb R}\psi(v)\,dv
\qquad(\psi\in L^1(\mathbb R)).
$$

Finally choose $x=(\log N)/3$ and $\psi(v)=3e^{3v}\mathbf 1_{[\,(\log a)/3,\,(\log b)/3\,]}(v)$. The change $y=Ne^{3v}$ gives $3e^{3v}dv=dy/N$ and $F(x+v)=b_{\lfloor y\rfloor}$ for $y\ge1$. Boundary rounding costs $O(1/N)$. This proves (1).

## Consequences and limitations

A finite trigonometric expansion under (H) must have the coefficient $b_+$ at $+\omega_*$ and its conjugate at $-\omega_*$. Indeed the mean of $e^{i\mu m^{1/3}}$ over $[aN,bN)$ tends to zero for every fixed $\mu\ne0$, by comparison to the integral and one integration by parts after $u=x^{1/3}$. The result also supplies a positive lower bound on the fraction of substantial samples on every fixed proportional interval under (H). If $|b_m|\le B_0$ eventually, the asymptotic lower fraction of indices with $|b_m|\ge |b_+|/2$ is at least $|b_+|/(2B_0)$ by the triangle inequality. Other frequencies or isolated vanishing samples remain compatible with these conclusions.
