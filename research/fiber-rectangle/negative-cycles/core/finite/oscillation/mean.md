# A frequency test using the mean of just one sign

This extension of the [arithmetic argument](arithmetic.md) was developed with ChatGPT for Yuta Shibahara's question about the dominant action. Unrefereed. We give a weaker hypothesis for detection of the specified frequency, an unconditional lower bound for averages of both signs, and a uniform sampling result.

## 1. Statement

Use $D_m=m^{3/4}\exp(\kappa_*m^{1/3})R_m$, $\lambda_m=m^{1/3}$ and $b_*\ne0$ as in [the two-sided estimates](resonance.md). For a real sequence $V$ put

$$
A_{d,b}(N;V)=\frac dN\sum_{\substack{N\le m<2N\\m\equiv b\bmod d}}V_m,\qquad
D_m^\pm=\max(\pm D_m,0).
$$

Take $N\ge1$ real, $d\ge1$ integral. The following conditions are equivalent.

1. On **one** fixed progression, $\sup_N A_{d,b}(N;D^+)< \infty$ or $\sup_N A_{d,b}(N;D^-)< \infty$.
2. $\sup_N A_{1,0}(N;|D|)< \infty$.

Under either condition, for any continuous compactly supported function $\phi$ on $(0,\infty)$, uniformly in $b$ and $1\le d\le d_0(N)$ for every $d_0(N)=o(N^{2/3})$,

$$
\frac dN\sum_{m\equiv b\bmod d}\phi(m/N)D_m e^{-i\nu\lambda_m}
\longrightarrow
\begin{cases}
0 & \nu=0,\\
b_*\int_0^\infty\phi(x)\,dx & \nu=\omega_*,\\
\overline{b_*}\int_0^\infty\phi(x)\,dx & \nu=-\omega_*.
\end{cases} \tag{1}
$$

All sums are over positive indices. In particular the matching pointwise upper bound of [the average theorem](wiener.md) is unnecessary for continuous tests. Both conditions remain open.

**Unconditionally**, on every fixed progression,

$$
\boxed{\quad
\limsup_{N\to\infty} A_{d,b}(N;D^+)\ge |b_*|/2,\qquad
\limsup_{N\to\infty} A_{d,b}(N;D^-)\ge |b_*|/2 .\quad}
$$

If condition 2 holds, both lower bounds hold for the **liminf**, uniformly over the same growing moduli as in (1). If condition 2 fails, both limsups are infinite on every fixed progression.

## 2. From one sign to absolute mass on its progression

Reverse all signs if necessary, and fix the progression in condition 1. Apply the argument of Sections 2–3 of [the two-sided estimates](resonance.md) to $F_{d,b}$ as in [the arithmetic argument](arithmetic.md). We spell out the change. In the expansion of $w^2F_{d,b}$ the scalar coefficients are

$$
A_m=d\,{\bf1}_{m\equiv b\bmod d}K_m w_{\rm seq}(m)R_m.
$$

The positive part has exponential limsup at most $-\kappa_*$ in the variable $\lambda_m$, since $d{\bf1}_{m\equiv b}D_m^+=O(m)$. For $q=-\kappa_*+t$, $t>0$, it contributes at most

$$
C\sum_{j\ge0}2^{j\beta/3}e^{-t2^{j/3}}=O(t^{-\beta})\qquad(t\downarrow0),\qquad\beta=7/4 .
$$

Indeed $A_m^+ e^{\kappa_*\lambda_m}\ll d{\bf1}_{m\equiv b}D_m^+m^{\beta/3-1}$, and each dyadic block has bounded weighted positive mass by assumption. The geometric sum is bounded by splitting at $2^{j/3}=1/t$ and using exponential decay above that point.

The negative sum continues along $q>-\kappa_*$ by subtraction, since $F_{d,b}$ is regular there by the contour argument of [the simultaneous sign theorem](oscillation.md), applied on the compact segment in question. Its exponential limsup is finite from above by the original forward estimate. The nonnegative-coefficient argument of Section 2 of the two-sided estimates then gives convergence there. The negative sum is also $O(t^{-\beta})$ since $w^2F_{d,b}$ is regular at $-\kappa_*$. The normalized real eigenfunctions are positive for all sufficiently large indices uniformly nearby. Taking $t=N^{-1/3}$ bounds $A_{d,b}(N;D^-)$ by a constant, absorbing finitely many initial terms. This proves the absolute mean bound on that single class.

## 3. Interpolating the absolute mass between grids

On any fixed interval $I=[a,b']\subset(0,\infty)$, the function

$$
U_N(x)=(Nx)^{3/4}\exp(\kappa_*(Nx)^{1/3})\,\mathcal D(Nx,1)/T(Nx)
$$

is holomorphic on a fixed complex neighborhood of $I$ with bound $\exp(C L)$ there, $L=N^{1/3}$, for large $N$. This uses the sector estimate of [the sign-interval note](Bracket_sign_intervals.pdf) and the uniform tail estimate of [the audit](zeros.md). Moreover $U_N(m/N)=D_m$. There is a real polynomial $p$ of degree at most $C_1 L$ approximating $U_N$ and its first derivative on $I$ within $e^{-L}$. In fact after mapping $I$ to $[-1,1]$, substitute $x=(z+z^{-1})/2$ in the rescaled function. Its symmetric Laurent expansion converges on a fixed annulus $r^{-1}<|z|< r$, $r>1$. On a smaller annulus, truncation to exponents $|j|\le C_1L$ costs at most $e^{-2L}$ for large enough $C_1$ by geometric tails. The symmetric truncation is a polynomial in $x$ and Cauchy's estimate on the smaller ellipse gives the derivative estimate.

Here are the polynomial bounds we use. For intervals $I_0$ strictly inside $I$ and degree at most $l\ge1$,

$$
\int_I |p'|\le C l^2\int_I |p|,\qquad
\int_{I_0}|p'|\le C l\int_I |p|. \tag{2}
$$

To verify them, use $I=[-1,1]$ and $S(\theta)=p(\cos\theta)$. For trigonometric polynomials of degree $l$ one has
$\|S'\|_1\le Cl\|S\|_1$ and $\|S\|_\infty\le Cl\|S\|_1$. Indeed normalized convolution with $2F_{2l}-F_l$ reproduces $S$, where $F_n=\sin^2(n\theta/2)/(n\sin^2(\theta/2))$. This kernel is $O(l)$ and its derivative has integral norm $O(l)$. For $F_n'$ use the finite Fourier sum to get $O(n^2)$ on $|\theta|\le1/n$ and differentiate the formula to get $O(\theta^{-2}+n^{-1}|\theta|^{-3})$ elsewhere on $[-\pi,\pi]$. At most half the integral of $|S|$ can lie within distance $\epsilon/l$ of $\pi\mathbb Z$ for sufficiently small $\epsilon$, by the supremum bound. Elsewhere $|\sin\theta|\gg1/l$, so $\|S\|_1\le Cl\int_I|p|$. This proves the first estimate in (2). For the second apply the derivative estimate to $\sin^2\theta\,S(\theta)$, whose integral norm is at most $2\int_I|p|$, and use the lower bound on $\sin\theta$ over the interior interval in $[0,\pi]$.

For mesh $h=d/N$ the error between the integral over $I$ of $|U_N|$ and the grid sum with this mesh and any offset is bounded by

$$
C_I h\left(\int_I |U_N|+\int_I|U_N'|\right)
\le C'_I h L^2\int_I |U_N|+O_I(he^{-L/2}).
$$

The first inequality follows by integrating the variation on each cell and bounding the two endpoint errors by $2h\sup_I |U_N|$. This supremum is bounded by the average plus the variation. Use the fixed class from Section 2. Its grid sum is bounded on every $I$ by finitely many dyadic blocks. Since $hL^2=dN^{-1/3}\to0$, absorption gives $\int_I|U_N|=O_I(1)$. The same estimate on the unit grid proves condition 2. The converse is immediate by taking $d=1$.

Under condition 2 the same proof starts with the unit grid. The interior estimate of (2) now gives $\int_{I_0}|U_N'|=O_{I_0,I}(L)$. On $I_0$ this remains true after multiplying by $\phi(x)e^{-i\nu L x^{1/3}}$ for any fixed smooth test supported inside $I_0$, or after taking the absolute value or positive or negative part of $U_N$ before multiplication. Thus the corresponding grid sums for $d=o(N^{2/3})$ differ from the unit-grid sums by $O_\phi(dN^{-2/3})$. The sums of absolute values with a fixed smooth majorant are uniformly bounded. Uniform approximation then transfers convergence for continuous tests too.

## 4. Identification of the frequency under the mean bound

Assume condition 2. The two kernel limits in Section 4 of [the two-sided estimates](resonance.md) need only its estimate (3), exactly the dyadic absolute mean bound up to constants. For $\nu=0,\omega_*$ respectively put $Z_m=D_me^{-i\nu\lambda_m}$ and take the corresponding kernel $K_j(r)$ there. Define

$$
\mu=\sum_{m\ge1}\frac{Z_m}{m}\delta_{\log\lambda_m},\qquad
k(v)=K_j(e^v).
$$

The total variation of $\mu$ on every unit interval is bounded uniformly. Those kernel limits assert

$$
\int k(v-x)\,d\mu(v)\longrightarrow B\int_{\mathbb R}k(v)\,dv
\qquad(x\to\infty)
$$

with $B=0,3b_*$ respectively. Indeed the prefactor in the two kernel limits is $\pi/\sqrt3$ and $\int_{\mathbb R} K_1(e^v)\,dv=\alpha^{-\beta}\mathcal M(\beta)$, so the nonzero ratio is $\sqrt3 C_*/(\pi\mathcal M(\beta))=3b_*$. Both kernels are Schwartz on the log axis, and their Fourier transforms have no real zeros, by the gamma integral for $K_0$ and the Mellin calculation in [the average theorem](wiener.md) for $K_1$.

Every sequence of translates $d\mu(x+\cdot)$, $x\to\infty$, has a subsequence converging against continuous compactly supported tests, by the uniform local variation bounds and a diagonal argument. The same convergence holds against Schwartz tests by summing their suprema on unit intervals. Every limiting measure $\eta$ is tempered and satisfies $(\eta-B\,dv)*\check k=0$. As in the average theorem, Fourier division on compactly supported smooth tests gives $\eta=B\,dv$. Thus the full family converges. Take $x=(\log N)/3$ and test with $e^{3v}\phi(e^{3v})$. The integral tends to $(B/3)\int\phi$. This proves (1) for $d=1$. Conjugation and Section 3 give the other assertions.

## 5. Size of each sign

Take $0\le\phi\le1$ supported in $(1,2)$. By (1) the difference of the two weighted means for $D^\pm$ tends to zero and their sum has liminf at least $|b_*|\int\phi$, by the triangle inequality at $\omega_*$. The bounds are uniform over the stated grids. Approximating the indicator from below proves the two liminf bounds under condition 2. If condition 2 fails, the equivalence rules out a finite supremum for either sign on any fixed progression. Each bounded range of $N$ contributes a finite supremum, so both limsups are infinite there.

No estimate here controls a single preassigned sample. In particular the projections ignore isolated zeros, and the mean theorem does not establish dominance over all other frequencies.
