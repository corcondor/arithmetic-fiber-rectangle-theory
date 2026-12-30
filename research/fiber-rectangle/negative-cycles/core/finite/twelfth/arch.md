# A factorial transform of the original bracket with only one possible singular point on the unit circle

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. Unrefereed.

Put $S_n=L_n/(4^{n-1}(n-1)!)$ for the original single bracket. We use the [triangular operator](../eighth/method.md) and the [velocity series](../ninth/borel.md). The results below concern the real or complex absolute value. They use no prime distribution hypothesis.

**Theorem.** The following series is holomorphic for $|z|<1$ and its germ at zero extends as a single-valued holomorphic function to $|\arg(1-z)|<2\pi/3$.
$$
 F(z)=\sum_{n\ge1} \frac{2^n S_n}{(2n)!}z^n.
$$
Consequently
$$
 \limsup_{n\to\infty}\left(\frac{|L_n|}{8^n(n!)^3}\right)^{1/n}\le1.
$$
In addition, the velocity transform $\mathcal B(\xi)$ of the ninth note extends holomorphically to $\mathbb C\setminus[2,\infty)$.

The theorem localizes possible dominant singularities in these coordinates. For $F$ it does not prove that 1 is singular or that the radius equals 1. In particular it supplies no lower bound on a single coefficient. The normalization and the proof differ from a modular-form expansion at a cusp.

## 1. A holomorphic transform of the velocity

Write $D=x\partial_x$, $W=xA$, $A(0)=1$. For a formal series $f$ set
$$
 \widehat f(s)=\sum_{m\ge0}\frac{2^m[x^m]f}{(2m)!}s^{2m}.
$$
In the $s$ coordinate let $E=(s/2)\partial_s$, $Ih(s)=\int_0^s h(t)\,dt$, $(a*b)(s)=\int_0^s a(s-t)b(t)\,dt$ and $a\star b=(a*b)'$. Monomials give $\widehat{Df}=E\widehat f$, $\widehat{xf}=2I^2\widehat f$ and $\widehat{fg}=\widehat f\star\widehat g$. These identities also hold formally. Put $b=\widehat A$, $\alpha=b'$. The ODE $W=x+W^2 W'-2xW(WW')'$ gives
$$
 A=1-\tfrac{x}{2}A(D+2)(2D+1)A^2.
$$
The map $\tfrac{x}{2}(D+2)(2D+1)$ becomes $Th=(s^2/2)h+I(sh)$ by checking $s^{2m}$. Hence $b=1-b\star L$, where $L=T(b\star b)$. With $c=2\alpha+\alpha*\alpha$ this reads
$$
 L'=2s(1+Ic)+(s^2/2)c,\qquad
 (1+s^2)\alpha=-2s-2sIc-(s^2/2)(\alpha*\alpha)-\alpha*L'.
 \tag{1}
$$

These equations have a holomorphic solution in
$$
 \Omega=\mathbb C\setminus\big(i[1,\infty)\cup(-i)[1,\infty)\big).
$$
Here is a direct continuation argument. Take any bounded star-shaped open set about zero with closure in $\Omega$. Use integration on straight segments and the Banach norm
$$
 \|g\|_a=\sup_s (1+a^2|s|^2)e^{-a|s|}|g(s)|,\qquad a\ge1
$$
on bounded holomorphic functions there. On either half of a segment one of the two argument lengths is at least $|s|/2$. The corresponding ratio of quadratic weights is at most four. The integral of the reciprocal of the other weight is at most $\pi/(2a)$. Thus $\|g*h\|_a\le (4\pi/a)\|g\|_a\|h\|_a$. Also $Ih=1*h$, and $\|1\|_a$ is uniformly bounded. Multipliers $s$, $s^2$, $(1+s^2)^{-1}$ are bounded independently of $a$. After isolating $\alpha$ in (1), the forcing $-2s/(1+s^2)$ has bounded norm, and every other term contains a convolution. On a fixed ball of radius larger than twice the bound for the forcing plus one, the latter terms and their Lipschitz constants are $O(1/a)$. For sufficiently large $a$ the contraction theorem applies. The Taylor solution is unique by the triangular equation for $A$ (equivalently by (1)). These solutions agree on intersections, which are star-shaped. Such sets exhaust $\Omega$, proving the assertion. Since $b(s)=\mathcal B(-2s^2)$, evenness proves the stated continuation of $\mathcal B$.

## 2. The bracket operator after the transform

Let $B=(W\partial_x)^3 W$, $P=D+2\partial_x(W^3\partial_x D)$. Its equivalent expression is $P=D+2(D+1)x A^3D^2$. Thus $\widehat{Pf}=\mathcal P\widehat f$, where
$$
 \mathcal P h=Eh+4(E+1)I^2(E^2 h+\alpha_3*E^2 h),
 \qquad \alpha_3=(b\star b\star b)'.
$$
Also $\widehat B=((1+\alpha*)E)^3(2I^2 b)$, using $\alpha*$ for convolution by $\alpha$. These functions and kernels are holomorphic on $\Omega$.

Define $X(s)=s(1+s^2)/2$, $q(s)=s^2/2$. We claim
$$
 \mathcal P h=X(s)h'(s)+q(s)h(s)+\int_0^s K(s,v)h(v)\,dv,
 \tag{2}
$$
where $K$ is holomorphic whenever $s-v\in\Omega$. More explicitly, with $k=I^2\alpha_3$,
$$
 p(s,v)=k(s-v)+(s/2)k'(s-v),\qquad
 K(s,v)=\tfrac32s-4v+v^2p_{vv}(s,v)+3vp_v(s,v)+p(s,v).
$$
Indeed, on $s^m$, $4(E+1)I^2E^2$ contributes $m^2(m+4)/(2(m+1)(m+2))$ times $s^{m+2}$. Subtracting $m/2$ leaves $(1+3/(m+1)-8/(m+2))/2$, as required. For the convolution term, $k$ has order at least three at zero. After applying $E+1$, integrate $p(s,v)(v^2 h''(v)+v h'(v))$ twice by parts. Both endpoint terms vanish, giving (2).

## 3. Reducing the operator to transport

Initially work in a small disk about zero. We construct
$$
 (\mathcal T h)(s)=a(s)h(s)+\int_0^s U(s,v)h(v)\,dv,\qquad
 a(s)=\sqrt{1+s^2},\qquad
 \mathcal T\mathcal P=X\partial_s\mathcal T.
 \tag{3}
$$
Use the branch $a(0)=1$. The diagonal equation is $Xa'=qa$. In the integral part, integration by parts gives
$$
 (X(s)\partial_s+X(v)\partial_v+X'(v)-q(v))U(s,v)
 =a(s)K(s,v)+\int_v^s U(s,w)K(w,v)\,dw .
$$
Put $J(s,v)=(1+v^2)U(s,v)$. Since $X'(v)-q(v)=1/2+v^2$ and $X(v)\partial_v\log(1+v^2)=v^2$, the operator on $J$ has constant term $1/2$. Its characteristic maps for $0\le\lambda\le1$ are
$$
 \phi_\lambda(s)=\frac{\lambda s}{\sqrt{1+(1-\lambda^2)s^2}},
 \qquad
 \lambda\partial_\lambda\phi_\lambda=2X(\phi_\lambda),
 \qquad \phi_\mu\circ\phi_\lambda=\phi_{\mu\lambda}.
$$
Multiplying by $1+v^2$ and integrating gives the integral equation
$$
 J(s,v)=2\int_0^1(1+v_\lambda^2)
 \left(a(s_\lambda)K(s_\lambda,v_\lambda)+
   \int_{v_\lambda}^{s_\lambda}\frac{J(s_\lambda,w)}{1+w^2}K(w,v_\lambda)\,dw\right)d\lambda ,
 \tag{4}
$$
where $s_\lambda=\phi_\lambda(s)$ and similarly for $v$. Conversely differentiating along the characteristic recovers the kernel equation. On a small closed bidisk, $|s_\lambda|\le|s|$ and $|v_\lambda|\le|v|$. The inner integral has operator norm $O(\text{radius})$ using straight paths. Thus fixed point iteration converges uniformly to a holomorphic kernel in the interior. This proves (3) for germs. The transformation preserves leading coefficients, because $a(0)=1$ and integration raises order. It preserves even series by the parity $K(-s,-v)=-K(s,v)$ and uniqueness in (4).

Set $z=s^2/(1+s^2)$. Then $X\partial_s=z\partial_z$. To identify the resulting germ, take the $z^n$ coefficient of $\mathcal T\widehat f$. This row functional is a left eigenvector of $P$ at $n$ with final entry $2^n/(2n)!$. Acting on $B$ gives $2^n S_n/(2n)!$ by the [path identity](../eighth/method.md). Equivalently apply $\prod_{j=1}^{n-1}(P-j)$ before taking that coefficient, which multiplies the answer by $(n-1)!$ and leaves the first surviving coefficient $L_n/4^{n-1}$ in $x^n$. Hence
$$
 F\left(\frac{s^2}{1+s^2}\right)=(\mathcal T\widehat B)(s).
 \tag{5}
$$

## 4. Continuing the integral beyond the unit disk

We explain why the kernel singularities in (2) do not prevent continuation in a sector. Put
$$
 \Omega_*=\{s:1+s^2\ne0,\quad |\arg(1+s^2)|<2\pi/3\}\subset\Omega.
$$
For $s\in\Omega_*$ choose a piecewise linear contour $\gamma$ from $0$ to $s$ inside $\Omega$, with the additional condition
$$
 \phi_\lambda(v)-\phi_\lambda(w)\in\Omega
 \quad(v,w\in\gamma,\quad 0\le\lambda\le1).
 \tag{6}
$$
All the principal square roots are then defined. In particular $\phi_\lambda(\Omega)\subset\Omega$ since for $u\in\Omega$ the number $u^2$ avoids $(-\infty,-1]$ and $1+\phi_\lambda(u)^2=(1+u^2)/(1+(1-\lambda^2)u^2)$.

To construct such a contour use reflection and conjugation to assume $s=x+iy$ with $x,y\ge0$. On either axis use the straight path. On the imaginary segment one has $y<1$ and all the images are subsegments of $[0,iy]$. For $x,y>0$, use the two segments from zero to $(1-\epsilon)x$ and thence to $s$, with $\epsilon>0$ sufficiently small. The first segment stays real. For the second, let $\psi=\arg(\epsilon x+iy)$ be its direction and write $v$ for a point on it. At $\epsilon=0$, the maximum of $\arg(1+c v^2)$ for $0\le c\le1$ is $\arg(1+s^2)<2\pi/3$. Indeed the argument increases with $c$ and, on the vertical segment, with $\Im v$ since the derivative in the latter variable is $2cx(1+c|v|^2)/|1+c v^2|^2$. Thus by uniform continuity for all sufficiently small $\epsilon>0$,
$$
 -\pi/2<\psi-\tfrac32\arg(1+c v^2)<\pi/2 .
$$
As $\phi'_\lambda(v)=\lambda(1+(1-\lambda^2)v^2)^{-3/2}$, the real part of $\phi_\lambda(v)$ increases strictly along the whole path for $\lambda>0$. This proves (6).

Now iterate (4) in (5). On one such path, for fixed integration parameters $\lambda_1,\ldots,\lambda_m$, the $m$-kernel term integrates over $0\prec v_0\prec\cdots\prec v_{m-1}\prec v_m=s$ in the path order. Put $\delta_0=1$, $\delta_j=\prod_{l=1}^j\lambda_l$. Its integrand, before integration over the unit cube of the $\lambda_j$, is
$$
 2^m \widehat B(v_0)a(\phi_{\delta_m}(s))
 \prod_{j=0}^{m-1}
 \left[
 \frac{1+\phi_{\delta_{j+1}}(v_j)^2}{1+\phi_{\delta_j}(v_j)^2}
 \phi'_{\delta_j}(v_j)
 K(\phi_{\delta_{j+1}}(v_{j+1}),\phi_{\delta_{j+1}}(v_j))
 \right]\,dv_0\cdots dv_{m-1}.
 \tag{7}
$$
For small $s$ this is obtained by integrating the inner variable of (4) along the image of the corresponding subpath under the characteristic map. The semigroup identity composes these maps. Each new integration supplies the indicated Jacobian. This calculation only uses kernels near zero, where holomorphy allows the path change. Formula (7) now defines the continuation without requiring the global kernel to exist separately.

In detail, the factors in (7) are bounded uniformly over the path and the compact parameter interval by (6). The absolute values of the integrals are bounded by $C_0 C_1^m\,\operatorname{length}(\gamma)^m/m!$. The same bounds apply locally uniformly to contours perturbed slightly, by compactness and the openness of (6). The integrals therefore give holomorphic functions of $s$ locally, for instance by keeping the first vertex fixed and varying the endpoint. They are unchanged under a continuous piecewise smooth deformation of the path fixing the endpoints and preserving (6). For fixed parameters, apply Stokes' theorem to the closed holomorphic top form in (7) on the swept ordered simplex. All side integrals vanish, since there a variable is fixed or two consecutive variables coincide. Then integrate the parameters and sum.

These local functions agree for the specified paths. In each open quadrant all sufficiently small choices of tilt interpolate through admissible paths. In a neighborhood of any given endpoint in that quadrant a single sufficiently small tilt works by the strict uniform inequalities above. Varying the intermediate vertex slightly to keep it fixed gives the same integrals by deformation. At a real endpoint use that the real segment satisfies (6) with a uniform margin, and all nearby tilted paths deform to the straight segment in its small neighborhood. At a purely imaginary endpoint with modulus below one the same argument applies to the imaginary segment, since the intermediate vertex tends to zero. At zero this construction agrees with (5). This gives one even holomorphic function on $\Omega_*$, as is also clear from reflecting the paths and using parity.

Finally $s^2=z/(1-z)$ maps the stated sector back into $\Omega_*$ after either choice of square root, since $1+s^2=1/(1-z)$. Evenness handles $z=0$ and the sign of the root. The sector contains the open unit disk and all points of the unit circle other than 1. Cauchy's coefficient estimate on disks of radius less than one proves the limsup bound since
$$
 \frac{|L_n|}{8^n(n!)^3}
 =\frac{\binom{2n}n}{4n\,4^n}\left|[z^n]F(z)\right|.
$$

## 5. Consequence for runs of zero digits

This gives an archimedean restriction on the [exceptional 11-adic root](../eleventh/exception.md), conditional only on the integer in question being different from the root. In this section $\alpha$ denotes that root. For $q\in\mathbb Z_{\ge0}$, $m=17+22q$ and $L_m\ne0$, the valuation identity there reads
$$
 \nu_{11}(q-\alpha)=\nu_{11}(L_m)-\nu_{11}((m-1)!)+q+\nu_{11}(q!).
$$
The subtracted factorial expression including $q$ contributes $-m/20+O(\log m)$ by counting powers of 11 in the factorials. The [interval recurrence](../fourth/intervals.py) gives $2^{m-1}\mid L_m$. The theorem above and $\log(m!)=m\log m-m+O(\log m)$ therefore imply
$$
 \nu_{11}(q-\alpha)\le
 \frac{3m\log m+(\log4-3)m}{\log11}-\frac{m}{20}+o(m).
$$
In fact the same limsup argument works with any additional verified divisors coprime to 11 removed first. If $q$ is the truncation of $\alpha$ through a given position and another nonzero digit exists, its next occupied position, counted from zero, is precisely the left side. This bound applies as $q\to\infty$ among such prefixes. It cannot exclude termination, since a terminal prefix would have $L_m=0$ and the ordinary absolute-value bound would then give no valuation bound.

## 6. Exact checks

Run in this directory with Python 3.10 or later and assertions enabled.

~~~sh
python3 -B arch.py | diff -u arch.txt -
~~~

[The checker](arch.py) constructs the homogeneous coefficients of $K$ in (2), solves the differential equation for $U$ degree by degree over the rationals, and tests (5) against the original interval recurrence through $s^{44}$. The [sample output](arch.txt) also gives integer-certified lower endpoints for $|[z^n]F|^{1/n}$ in intervals of width $10^{-10}$. The samples suggest that the growth bound is close to sharp. They do not establish an asymptotic equivalent or a nonzero lower estimate at all orders.
