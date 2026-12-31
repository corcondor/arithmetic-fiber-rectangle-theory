# Audit of the growth bound and the lower bound on each scale

This note checks the analytic argument on pages 2–6 of *Long intervals of one sign for a single iterated Ihara bracket* and the supplement on local powers. This is an AI-assisted internal check. The existence of an accessible simple zero of the auxiliary trajectory is a separate input. No finite search of the sequence is used.

**Verdict.** The estimates on these pages survive the checks below. The monodromy step admits a sharpening to two laps. The lower bound concerns a maximum on each multiplicative interval and does not exclude an individual zero.

## 1. Normalization and transformed operator

The starting identity is the defining deformation formula in [Part XVI, §1](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/sixteenth/norms.md). It gives the bracket recursion directly over the rationals, avoiding reliance on a finite-field calculation in [Part VIII](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/eighth/method.md). Modulo $x^{m+1}$, the factors $P-j$ annihilate the first $m-1$ normalized triangular eigenvectors and multiply the last by $(m-1)!$. At deformation parameter zero the unique chain to degree $m$ has factors $2j^2(j+2)$ for $1\le j<m$, before the prefactor $4^{m-1}$. This yields the stated $L_m(0)$ and $a_m=w(m)R_m$ by duplication. In particular

$$
 \frac{|L_m|}{8^m(m!)^3}=\frac{\binom{2m}{m}}{4m\,4^m}|a_m|.
$$

For [Part XII, (1)–(3)](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/twelfth/arch.md), put $A_0=W/x$. Then $WW'=x(D+2)A_0^2/2$ gives $A_0=1-(x/2)A_0(D+2)(2D+1)A_0^2$. Transforming $(x/2)(D+2)(2D+1)$ on $x^j$ gives $(s^2/2)+I(s\,\cdot)$ acting on the transformed monomial. This gives (1) by differentiation.

For $\mathcal P=E+4(E+1)I^2(E^2+\alpha_3*E^2)$, the nonconvolution part of the second summand acting on $s^j$ has coefficient

$$
 \frac{j^2(j+4)}{2(j+1)(j+2)}
 =\frac j2+\frac12+\frac{3}{2(j+1)}-\frac4{j+2}
$$

in degree $j+2$. For the convolution part integrate $p(s,v)(v^2h''+vh')$ twice by parts. At $v=0$ the powers of $v$ cancel the boundary contributions. At $v=s$ one has $p=p_v=0$ since $k=I^2\alpha_3=O(s^3)$. The remaining kernel is $v^2p_{vv}+3vp_v+p$. This verifies (2) including the diagonal term $s^2/2$.

## 2. Characteristic equation and growth

In $\mathcal T\mathcal P=X\partial_s\mathcal T$, differentiating the upper limit produces the same term $X(s)U(s,s)h(s)$ as integration by parts on the other side. The lower term vanishes by $X(0)=0$. The equation for $J=(1+v^2)U$ has coefficient $X'(v)-v^2/2-X(v)\partial_v\log(1+v^2)=1/2$. Along the flow $\phi_\lambda$, differentiating $\lambda J(\phi_\lambda(s),\phi_\lambda(v))$ therefore gives twice the transformed source. This yields (4) of Part XII. The iteration on a small bidisk is a contraction because the inner path length is $O(\text{radius})$. At step $i$ the integration variable is $\phi_{d_{i-1}}(v_{i-1})$, which accounts for exactly the derivative in (7).

For absolute estimates in (1), one can work on the union of a disk of radius $1/2$ and a truncated open sector of slightly larger angle than needed, still below $\pi/2$. This keeps zero interior. Each convolution costs $4\pi/A$ in the weighted norm. A factor $v^j$, $0\le j\le2$, under any of these straight convolutions can be bounded in absolute value by $|s|^j$ before division by $|1+s^2|$. The resulting ratios are bounded uniformly in the truncation radius. Thus the solution near zero and its sector extension coincide by uniqueness.

On the sloped segment with direction $\psi=3\theta/2$, all intermediate $v$ have arguments between $0$ and $\theta$. Since $0\le\arg(1+cv^2)\le2\theta$ for $0\le c\le1$, every transformed tangent has argument in $[-\psi,\psi]$. Tilting the slope to any $\psi'\in[\psi,\pi/2)$ preserves positive real tangent by $\psi'-3\theta>-\pi/2$. Thus (6) of Part XII holds throughout the deformation, including the zero flow by continuity. The path length is $O(1+|s|)$.

The ratio in (7) has modulus

$$
 \left|\frac{1+(1-d_{i-1}^2)v^2}{1+(1-d_i^2)v^2}\right|\le C_\theta
$$

because $d_i\le d_{i-1}$. The Jacobian of $(\lambda_i)\mapsto(d_i)$ on the cube interior is $\prod_i d_{i-1}$, exactly paid for by $|\phi'_{d_{i-1}}|\le C_\theta d_{i-1}$. The exponential costs use the disjoint original subarcs, each with derivative bounded by $C_\theta$ even though the maps differ. The remaining scalar majorant is symmetric separately in the $v$ variables and in the $d$ variables. With $H=1+|s|$, the latter cost per variable is

$$
 \int_0^1(1+\min(H,(1-d^2)^{-1/2}))^3\,dd=O(H).
$$

This justifies both factorials in the estimate before summation. For the final substitution near $z=1$, choose $\theta>\max(\pi/4,\varphi/2)$ below $\pi/3$, leaving angular slack for $\arg z$. On the Cauchy circle the radial cost is $\exp(O(m^{1/3}))$, as is the cost of the bound near $1$.

## 3. Inverse series and the choice of a common base disk

The scalar factor $z(s)^m/\sqrt{1+s^2}$ solves the homogeneous transport equation including the diagonal term. For $s\ne0$ the radial derivative of $\log|z(s)|$ with respect to $\log|s|$ is $2\Re(1+s^2)^{-1}$. It is positive both on the stated smaller sector and on $|s|<1/2$. There the kernel after substitution $v=ts$ is regular at $s=0$. Along rays for $|s|\ge1$ its prefactor in absolute value, before the $z$ ratio, is at most

$$
 C\frac{(1+|s|)^3}{|s|(1+|s|)(1+|v|)}e^{C|s-v|}
 \le C'e^{C'|s-v|}.
$$

In $j$ iterations there are $2j$ integrations with ordered radii. The exponentials multiply to at most $e^{C|s|}$ and the volume is $|s|^{2j}/(2j)!$. This gives a common exponential bound and normal convergence of $\sum a_m h_m$ on compact subsets there, since $|z(s)|<1$. Equality with $\widehat B$ follows by equality of germs. No summation of a divergent eigenvector series in the original $x$ variable has been assumed.

For $p$ in a bounded disk about a sufficiently large positive number, let $a=\inf\Re p-C>0$. For $s\ge1$ the absolute Laplace integrand is bounded by a constant times

$$
 e^{-as/2}\exp(-as/2-m/(2s^2))
 \le e^{-as/2}\exp(-3\cdot 2^{-5/3}a^{2/3}m^{1/3}).
$$

For $s\le1$ use $2^{-m}$. The estimate holds for the integral of the absolute value, so choosing the disk once with $3\cdot 2^{-5/3}a^{2/3}$ larger than the forward constant permits exchange of sum and integral. Differentiation and integration by parts hold on a smaller disk using Cauchy's estimates. The exact product and derivative identities follow directly from the normalized Laplace integral. This proves $B=\sum a_m g_m$ at the base.

## 4. Time coordinate and a two-lap improvement

The large positive $p$ expansions give $u=p/\sqrt2+O(p^{-1})$ with $du/dp=1/\sqrt2+O(p^{-2})$. Shrink the common base disk once by local invertibility. This identifies $\rho$ with [Part IX, §3](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/ninth/trajectory.md) by the unique real asymptotic condition. Writing $v=\rho'$ gives

$$
 -4\rho Pg=-2\rho^2g'/v+v^{-1}\partial_u\left((v^2/\rho)\partial_u((\rho/v)g')\right).
$$

Here $v''=2v-2\rho^2-4u\rho v$ cancels the apparent pole at $v=0$, giving the equation in the note. Scaling the companion vector by $1,m^{-1/3},m^{-2/3}$ costs at most $O(m^{1/3})$ in the matrix norm on fixed tubes avoiding zeros of $\rho$. Initial derivatives follow from the one fixed base disk.

At a simple zero set $t=u-u_*$, $\Theta=t\partial_t$, $b=t\rho'/\rho=1+O(t^2)$. The equation for a homogeneous solution becomes

$$
 \left[\Theta^2(\Theta-2)+(b-1)\Theta(\Theta-1)
 +(2t^2+1-b^2)\Theta+4m\rho t^3\right]g=0 .
$$

For holomorphic $g=\sum c_j t^j$, the coefficients $c_0,c_2$ are free and $c_1=0$. Indeed the derivative terms kill constants and $4m\rho t^3$ starts at degree four. Every $j\ge3$ has divisor $j^2(j-2)$. The resulting series converge. For fixed $m$, Cauchy bounds on the analytic multipliers and this divisor give $|c_j|\le C_m\sum_{\ell=1}^j r^{-\ell}|c_{j-\ell}|$ for some $r>0$. Choose $0<s<r$ with $C_m\sum_{\ell\ge1}(s/r)^\ell<1$ and induct on $s^j|c_j|$. Both independent germs continue on the whole punctured disk avoiding further zeros of $\rho$.

For the remaining solution, in the basis $(g,tg',t^2g'')$ the residue is

$$
 M_0=\begin{pmatrix}0&1&0\\0&1&1\\0&1&1\end{pmatrix}.
$$

Transport around radius $r$ tends as $r\downarrow0$ to $\exp(2\pi i M_0)$, since the coefficient on the angle interval converges uniformly. The transports have identical characteristic polynomials by conjugacy. Thus monodromy $U$ is unipotent. In an adapted constant Jordan basis the Hermitian part of $-M_0$ is bounded above by $\epsilon I$ for any prescribed $\epsilon>0$ after rescaling off-diagonal entries. The inward radial coefficient differs by $O(|t|)$, integrable in $-\log|t|$. Hence all solutions grow at most as $O(|t|^{-\epsilon})$ on a full turn, for fixed $m$. Every single-valued one extends by removability. There are therefore exactly two invariant solutions and $\operatorname{rank}(U-I)=1$. Nilpotence now gives $(U-I)^2=0$.

Removing monodromy by right multiplication of a fundamental matrix by $I-\log t\,(U-I)/(2\pi i)$ gives holomorphic coefficients, using the same radial estimate with $0<\epsilon<1$. Thus every solution has the form $H_0(t)+H_1(t)\log t$. The three-lap functional in the note works. In fact with $w=\log t$ the two values

$$
 (1+w/(2\pi i))f(w)-(w/(2\pi i))f(w+2\pi i)
$$

already recover $H_0$. Integrating against $t^2dt/(2\pi i)$ kills each eigenfunction and returns $u_*/(4v_*)$ on $B$.

## 5. Propagation, local powers, and scope

Choose the base disk before the tube and choose both before $D,K$. On the tube only $m<N$ are needed, so the upper exponent $A$ and the three-circles exponent $\eta>0$ do not depend on $D,K$. The block contribution to the base norm costs at most $e^{-DN^{1/3}}\sum_m C_d e^{-dm^{1/3}}$. For the remaining tail absorb the polynomial from integral comparison into a slightly weaker exponential. Choosing $\eta\min(D,d_0K^{1/3})>(1-\eta)A$ gives the required contradiction. The finite sum is analytically continued on the lifted path, even when its projection overlaps. The constants of the local logarithmic representation need no uniform bound in $m$.

For [Local powers](Local_powers.md), substitution $\partial_u=w\partial_T$ gives coefficients $1,6h,\partial_T h-4h^2+2/w^2$ of the three derivative orders of $-P$. Replacing $\partial_T$ by $\partial_T-2h$ gives the stated $A,D_0$ with constant terms $1/4,-1/2$. The indicial polynomial factors as $(E-1/2)^2(E-2)$. The diagonal amplification bound follows from $\prod_{k=0}^{j-1}(1+j/(k+1))^3=\binom{2j}{j}^3$. The normalized off-diagonal coefficient sum is $O((n+1)^{-2})$ after division by the increasing weights, and the product bound for $j\ge2$ uses $6/5>1$. These give the claimed uniform $O(n^{-1})$. The monic product comparison uses $\lambda_j\ge(9/4)^3(j+1)^3$, valid since $j+3/4\ge3(j+1)/4$. The [first fractional correction](local_error.md) refines this local result.

The limit superior follows from the exact normalization in §1. This leaves both the global dominant action and exceptional integer samples open. The local pole functional also kills any polynomial in $x=\rho^2$. Its invariance under a finite-degree change of seed is consistent with this limitation.
