# A branch-dependent lower bound and a conditional frequency theorem

This unrefereed proof draft concerns Yuta Shibahara's single-bracket problem. It uses the normalization and summation on pages 2–5 of [the sign-interval note](Bracket_sign_intervals.pdf). The present argument is AI-assisted. Its numerical inputs concern one fixed trajectory and an integration path. It uses no numerical fit to the integers.

## 1. Results

Use $R_m=L_m/L_m(0)$, $\lambda=m^{1/3}$, $q=Q(u)$ from the note, and the branch selected by the progressive path in Section 2 below. Denote its endpoint by $q_*=-\kappa_*+i\omega_*$, with

$$
|q_*-(-1.6080289004+6.2606584930i)|<10^{-9}.
$$

**Theorem A.** The original coefficients satisfy

$$
\boxed{\limsup_{m\to\infty} m^{3/4}e^{\kappa_*m^{1/3}}|R_m|>0.}
$$

The limsup may be infinite. In particular uniform decay with exponential constant strictly greater than $\kappa_*$ is impossible, even with an arbitrary fixed polynomial prefactor. At $\kappa_*$ one cannot have $R_m=o(m^{-3/4} e^{-\kappa_*m^{1/3}})$. The inequality refers to the exact integral, not to a rounded decimal value.

**Theorem B.** Suppose one has a finite-frequency expansion with this sharp envelope,

$$
R_m=m^{-3/4} e^{-\kappa_*\lambda}
\left(\sum_{j=1}^k b_j e^{i\nu_j\lambda}+o(1)\right),
$$

with distinct real frequencies and nonzero constants. Then $+\omega_*$ and $-\omega_*$ both occur, and the coefficient of $+\omega_*$ is determined in Section 6. A single cosine at $2\pi$ with this envelope is excluded.

Theorem A is unconditional given the cited summation and the fixed path certificate. Theorem B does **not** assume which frequencies occur, but it does require the stated asymptotic form. Neither theorem establishes a matching upper envelope or excludes further branches or individual integer zeros.

## 2. A progressive path

Write $w=(4\rho)^{1/3}$, positive initially, with $dq=w\,du$. The [additional certificate](progressive.py) uses the same initial balls and local Taylor enclosures as [the original certificate](Certificate.md). Its path starts at $u=6$ and goes through $3i$ and $-3+2i$ towards $c=-4.12676114638+1.34707087480i$. Near $c$ it changes direction to reach the single simple zero $u_*$ in the disk $|u-c|<10^{-10}$. This specifies the continuation independently of the earlier straight path to $c$. We need no identification of different sheets by comparing rounded values.

On this path (with direction towards the zero) there is a fixed $\delta>0$ such that

$$
|\arg(-dq)|\le\pi/3-\delta.
$$

To reproduce the check, put the program in the same folder as zero_path.py and run Python 3 with python-flint 0.9.0 and assertions enabled. The original orbit.py and action.py supply the real initial enclosures and the real normalization of $Q(0)$. See [output](progressive.txt).

The code first goes from zero to 6 on the positive ray to initialize. In each subsequent Taylor step of increment $h$ it checks $\Re(-wh)>0.56|wh|$ at the starting point, and $|\rho_{\rm step}/\rho_{\rm start}-1|<1/6$ throughout. The change in argument of $w$ is at most $\arcsin(1/6)/3$. Its sum with $\arccos(0.56)$ is less than $\pi/3$. The additional check on the disk of radius two in the step variable permits the same integration of the cube root as in the original certificate.

At the final computed point $u_e$, $14\cdot10^{-10}<|u_e-c|< D=2\cdot10^{-9}$ and $\Re(w(u_e)(u_e-c))>0.70|w(u_e)(u_e-c)|$. The disk checks at $c$ give Rouché's inequalities for the two radii $10^{-10}$ and $D$. By the Cauchy bound in the original certificate, on the larger disk

$$
|\rho'(u)-\rho'(c)|\le \frac4R((1-D/R)^{-2}-1)< |\rho'(c)|/1000,\qquad R=1/28.
$$

Integrating from $u_*$ shows that $\rho(u)/((u-u_*)\rho'(c))$ differs from one by less than $1/1000$. On the last straight segment from $u_e$ to $u_*$, the angular bound is thus $\arccos(0.70)+\arcsin(1/14)+2\arcsin(1/1000)/3< \pi/3$. The final integral is enclosed by the same disk estimate as in the original certificate. These strict bounds imply $\Re(q-q_*)\ge c_0|q-q_*|$ on the path, with $c_0>0$.

## 3. Uniform comparison on the positive real axis

Write $g_m$ for the normalized eigenfunction on page 4 of the note, $y_m=w^2 g_m$, $D_q=d/dq$ and $h=D_q\log w$. The conjugation of [the local calculation](Local_powers.md) gives

$$
\begin{gathered}
y_m'''+(q/3+a)y_m'+(m+1/3+b)y_m=0,\\
a=-16h^2-5h'+2/w^2-q/3,\qquad
b=24h^3-2h''-2hh'-4h/w^2-1/3.
\end{gathered}
$$

Primes here denote $q$ derivatives. On $q\ge q_0=Q(6)>0$ these functions are real and smooth. The differentiated expansion at positive infinity gives

$$
w^2=6q^{-1}(1+O(q^{-3})),\quad x=(27/2)q^{-3}(1+O(q^{-3})),\quad
a=O(q^{-2}),\quad a'=O(q^{-3}),\quad b=O(q^{-3}).
$$

Indeed $q=\tfrac32 4^{1/3}u^{2/3}(1+O(u^{-2}))$ with differentiated expansions and no additive constant by normalization.

Compare $y_m$ with the positive solution of the equation with $a=b=0$,

$$
H_m(q)=6(27/4)^m\frac{(2m)!}{(3m)!}
\int_0^\infty r^{3m}\exp(-r^3-qr)\,dr.
$$

The equation follows by integration by parts. For each fixed $m$, the Laplace normalization gives $g_m\sim (2m)! x^m/2^m$. Hence $v=y_m/H_m=1+O_m(q^{-3})$ as $q\to\infty$, with termwise differentiable asymptotics. The derivatives follow by integrating a finite Taylor expansion near zero in each Laplace integral, the rest being exponentially small for fixed $m$.

Let $p=\mathbb E r$, $\mu_2=\mathbb E r^2$ in the probability distribution proportional to the integrand of $H_m(q)$. Then $H_m'/H_m=-p$, $H_m''/H_m=\mu_2$. The potential $U=r^3+qr-3m\log r$ has $U''\ge c\lambda$. Integration by parts and comparison on two independent copies give, for $f=r,r^2$,

$$
c\lambda\operatorname{Cov}(f,r)\le \operatorname{Cov}(f,U')=\mathbb E f'.
$$

In particular $-p'=\mu_2-p^2=O(\lambda^{-1})$ and $-\mu_2'=\operatorname{Cov}(r^2,r)\le Cp/\lambda$. Also $3\mathbb E r^3+qp=3m+1$, so $p\le C\lambda$ by Jensen and $\mathbb E r^3\le p^3+Cp/\lambda$ by the two covariance bounds. Consequently, uniformly for large $m$ on this ray,

$$
p\asymp\frac{m}{\lambda^2+q},\qquad
k=3\mu_2+q/3+a\asymp\lambda^2+q,\qquad
|k'|\le C,\qquad pk\asymp m .
$$

For the lower estimate on $k$, use $\mu_2\ge p^2$ if $q\le\lambda^2$ and the $q/3$ term otherwise.

With $z=v'$ the exact equation is

$$
z''-3pz'+kz=(ap-b)v=:F .
$$

The real quadratic expression $E=z'^2+kz^2-2\eta pzz'$ is comparable to $z'^2+kz^2$ for fixed sufficiently small $\eta>0$. Its derivative is

$$
E'=(6-2\eta)pz'^2+(k'+2\eta pk)z^2
-(6\eta p^2+2\eta p')zz'+2F(z'-\eta pz).
$$

Here $p^2\le Ck$. Integration by parts gives $q\mu_2+3\mathbb E r^4=(3m+2)p$. For $q\ge\lambda^2$ this yields $\mu_2\le Cp^2$, and for $q\le\lambda^2$ the earlier bound $\mu_2=p^2+O(\lambda^{-1})$ suffices. Thus $|p'|\le Cp^2\le Cp\sqrt{k}$ on the whole ray. Absorb the mixed term by the quadratic inequality, first taking $\eta$ small and then $m$ large. This gives $E'\ge c p E-C |F|\sqrt E$.

Integrate backwards from infinity, where $E\to0$ by the differentiated asymptotics. The estimate for $\sqrt E$ holds also across zeros by continuity on each component where $E>0$. Since $|F|\le Cp(1+q)^{-2}|v|$,

$$
\sqrt{E(q)}\le C\int_q^\infty e^{-c\int_q^t p(s)ds}|F(t)|dt
\le C(1+q)^{-2}\|v\|_\infty.
$$

The supremum is finite for each $m$. Dividing by $\sqrt{k}$ and integrating $z$ gives $\|v-1\|_\infty\le C\lambda^{-1}\|v\|_\infty$. This proves a uniform relative comparison for all large $m$ and controls the first two derivatives of $v$.

For $0\le q\le q_0$, the same moment estimates for $H_m$ give $p=\lambda+O(\lambda^{-1})$ from $3\mathbb E r^3+qp=3m+1$ and the bound on $\mathbb E r^3-p^3$. Thus, with $K_m=H_m(0)=2(27/4)^m(2m)!\,\Gamma(m+1/3)/(3m)!$,

$$
\frac{(y_m,y_m'/\lambda,y_m''/\lambda^2)(q_0)}{K_m}
=e^{-\lambda q_0}\left((1,-1,1)+O(\lambda^{-1})\right).
$$

## 4. Propagation to the turning region

Set $T=q-q_*$ and $Y_m=(y_m,y_m'/\lambda,y_m''/\lambda^2)/K_m$. The system has constant principal matrix $\lambda A$ with $A$ the companion matrix for $f'''+f=0$. Its eigenvalues are $-1,e^{\pm i\pi/3}$. The progressive path gives

$$
\|e^{\lambda A(q-q')}\|\le C e^{-\lambda\Re(q-q')}
$$

whenever $q'$ precedes $q$. Indeed $-1$ maximizes $\Re(\mu\,dq)$ over the three roots along each segment. On any compact initial portion of the path the remaining matrix is $O(1/\lambda)$. Near $q_*$ its norm is

$$
O(1/(\lambda |T|^2)+1/(\lambda^2|T|^3))
$$

by the conjugated local equation in [Local_powers.md](Local_powers.md). The integral of this bound down to $T$ is $O(1/(\lambda |T|)+1/(\lambda^2|T|^2))$ because locally $T$ is a nonzero constant times $(u-u_*)^{4/3}(1+O((u-u_*)^2))$ along the final segment. Variation of constants, weighted by $e^{\lambda\Re q}$, and Gronwall therefore give

$$
Y_m=e^{-\lambda q}\big((1,-1,1)+O(\lambda^{-1}+(\lambda |T|)^{-1})\big)
\qquad (\lambda |T|\ge1).
$$

This is a uniform statement on the designated path. It excludes both rotated modes as leading terms for this normalized eigenfunction away from the turning region.

For $\lambda |T|\le1$ set $G_m=y_m e^{\lambda q_*}/K_m$. Its Euler vector $(G_m,T G_m',T^2G_m'')$ is bounded at $\lambda|T|=1$. Its differential equation with operator $T\partial_T$ has constant residue of spectrum $1/2,1/2,2$ since the indicial polynomial is $(E-1/2)^2(E-2)$. The remainder has norm $O(|T|^{3/2}+\lambda^3|T|^3)$ by the same local formula. In the variable $-\log |T|$ the equation has the negative of that residue and an integrable error of uniformly bounded integral. Indeed $d\arg T/d\log |T|=O(|T|^{3/2})$ along the final line. The constant semigroup is $O(e^{-s/4})$ for $s\ge0$, including the possible Jordan factor, so weighted Gronwall gives $|G_m|\le C(\lambda |T|)^{1/4}$ in this range. For any finitely many small $m$ the same estimate holds near zero by the local exponents, enlarging the constants.

In summary, along the final segment near zero, writing $t=|T|$,

$$
|G_m|\le C\min(1,(\lambda t)^{1/4})e^{-c\lambda t}.
\tag{1}
$$

## 5. Proof of Theorem A

Write $a_m=w_{\rm seq}(m)R_m$ with $w_{\rm seq}(m)=\sqrt\pi(m+1)\Gamma(m)/(4\Gamma(m+1/2))$ as on page 2 of the note. Stirling's formula gives

$$
K_m w_{\rm seq}(m)\sim (\pi/\sqrt3)m^{1/3}.
$$

Assume first the envelope $R_m=O(m^{-3/4}e^{-\kappa_*\lambda})$. The summation from the initial real germ now continues along the progressive path up to every point before its endpoint:

$$
w^2 B=\sum_{m\ge1}a_m y_m
=\sum_{m\ge1}a_m K_m e^{-\lambda q_*}G_m .
\tag{2}
$$

For clarity, on the real part $q\ge q_0$ use Section 3 and $H_m(q)\le H_m(q_0)$. On each compact piece of the polygon use Section 4 and $\Re(q-q_*)>0$. A small disk about a point on either part preserves a strict exponential margin, since the scaled system on that disk has norm $O(\lambda)$ and hence loses at most $e^{C\lambda\cdot\mathrm{radius}}$. The derivative estimates on the real piece follow from Section 3 and the moment bounds. This supplies normal convergence and the analytic identity on successive sheets. No series at the endpoint is assumed.

If the limsup in Theorem A were zero, $a_m K_m e^{-\lambda q_*}=o(m^{-5/12})$. Then (1) and (2) force $w^2B=o(t^{-7/4})$ by

$$
\sum_{m\ge1}m^{-5/12}e^{-ctm^{1/3}}=O(t^{-7/4})
$$

using an integral comparison. But near the simple zero, $w^2B=T^{-7/4}(C_*+o(1))$ with $C_*\ne0$ as in the local calculation. This contradiction proves Theorem A. Use the branch $|\arg T|< \pi/3$ for this definition of $C_*$.

## 6. The turning profile and proof of Theorem B

Let $\alpha=\lim_{t\downarrow0}T/t$ on the final segment, with $|\arg\alpha|< \pi/3$. Uniformly on compact subintervals of $0< r< \infty$, the scaled functions $G_m$ evaluated at $t=r/\lambda$ converge to $Y(\alpha r)$, where

$$
Y(z)=\frac{z}{2\pi\sqrt3}\int_0^\infty\int_0^\infty
(ab)^{-1/2}\exp\left[-\frac z3\left(a+b+\frac1{ab}\right)\right]\frac{da\,db}{ab}.
\tag{3}
$$

Here is a justification, including the normalization. With $E=z\partial_z$, the limiting equation is

$$
((E-1/2)^2(E-2)+z^3)Y=0.
$$

Indeed $z=\lambda T$ on the scaled path tends in $C^1$ on compact intervals to $\alpha r$. The Euler system has uniformly converging matrices there by Section 4 and the local expansions. Bounded initial vectors at $r=1$ give subsequential convergence by continuous dependence. Every limit on the ray has vector $(Y,Y',Y'')=e^{-z}((1,-1,1)+O(1/|z|))$ at infinity, by Section 4. Uniqueness follows because the difference is $o(e^{-\Re z})$ in vector norm, and propagation from larger to smaller $r$ on this ray costs at most $Ce^{\Re(z_{\rm start}-z_{\rm end})}$ on $r\ge1$ by the same weighted argument, since the lower coefficients are integrable at infinity. Sending the start to infinity proves uniqueness.

To identify (3), its Mellin transform for real $s>0$ is

$$
\mathcal M(s)=\int_0^\infty r^{s-1}Y(r)\,dr
=\frac{3^s}{2\pi\sqrt3}\Gamma\left(\frac{s+1/2}{3}\right)^2
\Gamma\left(\frac{s+2}{3}\right).
$$

Use the variables $(ra/3,rb/3,r/(3ab))$, whose logarithmic Jacobian has absolute determinant three. The absolute convergence extends to $\Re s>0$. The recurrence $\mathcal M(s+3)=(s+1/2)^2(s+2)\mathcal M(s)$ gives the limiting equation by Mellin uniqueness. Integration by parts is justified directly inside the $r$ integral for the kernel in (3), since each Euler derivative adds only a polynomial in $r(a+b+1/(ab))$. The equation extends to $\Re z>0$.

The phase $(a+b+1/(ab))/3$ has its unique minimum one at $(1,1)$, with positive Hessian of determinant $1/3$. The vector asymptotic $e^z(Y,Y',Y'')\to(1,-1,1)$ follows by Gaussian rescaling at that minimum on every fixed ray $|\arg z|< \pi/2$. Explicitly, outside any fixed small neighborhood the phase exceeds $1+\epsilon$ since its sublevel sets are compact. The tails are exponentially smaller by integrability at fixed positive parameter, including the two differentiated integrals. Inside, scale both displacements by $|z|^{-1/2}$ and use a Gaussian majorant from the Hessian. The resulting two-dimensional Gaussian integral contributes $2\pi\sqrt3/z$ before the prefactor. This limiting vector is sufficient for the uniqueness argument. It proves the asserted convergence.

With $\beta=7/4$, the envelope and the compact convergence now give under the hypothesis of Theorem B

$$
t^\beta w^2B
=\frac{\pi}{\sqrt3}\sum_j b_j t^\beta
\sum_{m\ge1}m^{-5/12}e^{i(\nu_j-\omega_*)m^{1/3}}
Y(\alpha t m^{1/3})+o(1).
$$

To justify this, first restrict $t m^{1/3}$ to any compact subinterval of $(0,\infty)$. The omitted lower and upper tails are uniformly negligible as that subinterval exhausts the ray by (1), which also bounds the limiting profile there. Only the exactly resonant frequency survives. In fact on a compact interval in $r=t m^{1/3}$ the grid spacing is $O(t^3)$ and

$$
t^\beta m^{-5/12}=3r^{\beta-1}(r_{m+1}-r_m)(1+O(m^{-1})).
$$

Even with the oscillatory exponential $e^{i(\nu_j-\omega_*)r/t}$ the Riemann sum error tends to zero because its derivative costs $O(t^{-1})$. Integration by parts kills each nonzero frequency difference. The resonant integral equals $3\alpha^{-\beta}\mathcal M(\beta)$ by (3), integrating in $r$ with the complex parameter whose real part is positive.

Since the left side tends to $\alpha^{-\beta}C_*$, the frequency $\omega_*$ must occur with

$$
\boxed{ b_{+}=\frac{C_*}{\pi\sqrt3\,\mathcal M(7/4)}\ne0. }
$$

Applying the same argument on the conjugate path gives $b_- =\overline{b_+}$. This completes Theorem B.

## 7. What still requires proof

A matching upper bound would have to control all obstructions between the original summation germ and a full region in the action plane. A progressive path only controls transport to one obstruction. In particular an asymptotic with slower exponential decay, other contributions of equal order, and rare integer zeros are all consistent with Theorem A. Even a complete oscillatory asymptotic would require an additional separation argument to rule out exact arithmetic cancellation.
