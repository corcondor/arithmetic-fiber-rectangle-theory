# The CM orbit at 41 and the first five discrepancies of the nonlinear equation

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Here we fix the discriminant $D=-167\cdot193=-32231$ of the original sign. With this choice, a single orbit gives a finite identity linking the Fourier coefficient $984$, the generator above $41$ and the square condition at an integer zero. The finite identities below are proved using exact certificates. We distinguish identities valid for arbitrary power series from properties verified for the particular differential equation. There is no uniqueness assertion for the choice of discriminant.

## 1. The quadratic character inside the class orbit

Let $K=\mathbb Q(\sqrt D)$, $d=242$, $\mathfrak p=(41,(1+\sqrt D)/2-18)$. The [class calculation](../fourteenth/fields41.md) gives $\mathrm{Cl}(K)=\langle[\mathfrak p]\rangle$ of order $d$. Put $j_k=j(\mathfrak p^k)$ with the complex lattice convention and $0\le k<d$. For the Hilbert class polynomial $\mathcal H_D$ set
$$
 H(X)=\mathcal H_D(X+1728)=\prod_{k=0}^{d-1}\big(X-(j_k-1728)\big).
$$
Thus $H$ is monic integral of degree 242. By the main theorem of complex multiplication these values form a torsor for the ideal class group, with the Artin action given by ideal translation up to inversion. See [Milne, *Modular Functions and Modular Forms*, chapter 12](https://www.jmilne.org/math/CourseNotes/MFletter.pdf#page=125) and [Li, Li and Ouyang, Sections 2.2–2.3](https://arxiv.org/pdf/2108.00168#page=3).

In the Hilbert class field form the quadratic resolvent
$$
 A=\sum_{k=0}^{241}(-1)^k(j_k-1728).
$$
Complex conjugation inverts the classes and fixes $A$. The squares in the class group fix $A$, and its generator changes the sign. The genus field has real subfield $\mathbb Q(\sqrt{193})$ by [Li, Li and Ouyang, Proposition 2.4](https://arxiv.org/pdf/2108.00168#page=5). Indeed this is the case of the two prime discriminants $-167$ and $193$. Therefore $A=C\sqrt{193}$ for a rational $C$. Integrality and zero trace in this quadratic field force $C\in\mathbb Z$. The exact [real calculation](genus41.txt) gives
$$
 \boxed{\quad C\equiv148\pmod{41^2},\qquad C\equiv605=5\cdot11^2\pmod{11^3}.\quad}
 \tag{1}
$$
In particular $\nu_{11}(C)=2=\nu_{11}(d)$ for this discriminant. No general principle equating those valuations is being assumed.

Reduce at a prime of the Hilbert class field above $\mathfrak p$. As 41 splits in $K$ the Frobenius acts on the $j_k$ by translation by one or minus one. The [polynomial certificate](hilbert41.txt) verifies that the reduction of $H$ is irreducible in $\mathbb F_{41}[X]$ independently by the test below. Compare also [Li, Li and Ouyang, Theorem 4.1(B)](https://arxiv.org/pdf/2108.00168#page=12). The index hypothesis of that theorem is satisfied since the polynomial certificate gives separable reduction and hence a discriminant prime to 41.

Write $F=\mathbb F_{41^d}$, $\sigma(z)=z^{41}$ and $\operatorname{Tr}=\operatorname{Tr}_{F/\mathbb F_{41}}$. Choose the reduction $\beta$ of $j_0-1728$. The first nonconstant coefficient of $V=E_4^2/E_6$ is $1728-744=24\cdot41$. This makes the two centers agree exactly in the residue field,
$$
 \beta=\overline{j_0-1728}=\overline{j_0-744}.
$$
Writing $\omega=\sum_{k=0}^{241}(-1)^k\sigma^k\beta$, the order of the orbit can be reversed without changing the sign pattern. Up to choice of initial root, $\omega$ is the reduction of $A$. The certificates give
$$
 \boxed{\operatorname{Tr}\beta=2,\quad
 N_{F/\mathbb F_{41}}(\beta)=H(0)=10=C^2\bmod41,\quad
 \omega^2=193\,H(0)=3\bmod41.}
 \tag{2}
$$
The integer computation in fact gives $H(0)=R^2$ for a positive integer $R$, verified by integer square root and multiplication. It gives $R\equiv25\equiv C\pmod{41}$, while $R^2\equiv1486$ and $C^2\equiv51\pmod{41^2}$. Thus $\nu_{41}(R-C)=1$. The equality $C^2\equiv H(0)\bmod41$ is verified for these values. The norm comes from the shifted polynomial, and $C$ comes from the separate real sum. There is also a finite-field check $\omega^2=\operatorname{Tr}(\beta\omega)$ because $\sigma\omega=-\omega$.

## 2. A trace identity from the nonlinear equation

Use $q=e^{2\pi i\tau}$, $\Theta=q\,d/dq$, $x=(j-1728)^{-1}$ and $V=\Theta x/x$. For an integer $r$ write $u_n=[z^n]U_r(z)$ in the [ordinary-layer equations](../thirteenth/curvature.md)
$$
\begin{aligned}
 W&=z+W^2W'-2zW(WW')',\qquad W(0)=0,\qquad B=W^3/z^2,\\
 f(r)&=2r^2(r+1),\quad \phi_r(t)=(f(r-t)-f(r))/t,\quad \partial=z\,d/dz,\\
 U_r&=B\{1+\phi_r(\partial+f(r)U_r)U_r\}.
\end{aligned}
$$
The two triangular equations determine the coefficients integrally, starting with $u_0=0,u_1=1$. Reduce modulo 41. Define $\lambda_r\in F$ by the identity of linear functionals
$$
 \operatorname{Tr}(\lambda_r P(\beta))=
 \sum_{n=0}^{241}u_n [X^n]P(X),\qquad \deg P<242 .
 \tag{3}
$$
The power basis is independent by irreducibility. The trace pairing is perfect, since a nonzero element paired with its inverse gives $d\ne0\bmod41$. Thus (3) determines a unique element, with $\operatorname{Tr}\lambda_r=0$.

The following meromorphic kernel is taken as a formal expansion over $F$:
$$
 \mathcal K_\beta(q)=\frac{-\Theta j}{j-(744+\beta)}
    =\frac{V}{1-\beta x}.
$$
Expanding the right side and applying (3) gives
$$
 \boxed{\quad V U_r(x)\equiv
    \operatorname{Tr}(\lambda_r\mathcal K_\beta(q))\pmod {q^{242}} .\quad}
 \tag{4}
$$
This uses $x=q+O(q^2)$. The shift by 744 is what gives $[q]\mathcal K_\beta=\beta$ since $j=q^{-1}+744+O(q)$.

Let $\mathcal C$ retain the coefficients with indices divisible by 41 and divide their indices by 41. By the logarithmic differential identity, $\mathcal C\mathcal K_\beta=\mathcal K_{\sigma\beta}$. To verify it, expand $q(j-744-\beta)$ as a product of $(1-c_nq^n)$ by successive matching of coefficients. The logarithmic derivative gives the positive coefficients $\sum_{n\mid m}n c_n^{m/n}$ of $\mathcal K_\beta$. On replacing $m$ by $41m$ the extra summands with $41\mid n$ vanish, and the sum becomes its 41st power. This proves the claim, including the fixed constant term. In particular on the right of (4) the operator is exactly $\lambda\mapsto\sigma^{-1}\lambda$, by invariance of trace.

Consequently the [first five discrepancies](../fourteenth/sampling.md) in ordinary degree, with $1\le r\le39$, are the following one-step differences on the same class orbit:
$$
 \boxed{\delta_i(41,r)=\operatorname{Tr}((\sigma^{-1}\lambda_r-\lambda_r)\beta^i),
       \qquad 1\le i\le5.}
 \tag{5}
$$
Indeed $41i\le241$ and (3) applies at both exponents. For $r=0,40$ we write $u_{41i}-u_i$ as a formal auxiliary difference only. The positive valuation layers at these residues have other indices.

**Scope.** Equations (3)–(5) work for arbitrary prescribed first 242 coefficients. They are a change of basis. In particular these equalities by themselves give no shortcut to $u_{41}$ or $u_{82}$. The extension to the next term already fails for 40 of the 41 rows. Its necessary and sufficient condition is $\sum_{n=0}^{242} [X^n]H(X)\,u_n=0\bmod41$ by $H(\beta)=0$, and the only row satisfying this is $r=35$. The next section records what is special about the given equation inside this finite representation.

## 3. The orbit ranks and the square certificate

Let $Y_r(T)=\sum_{k=0}^{241}y_{r,k}T^k$ where $y_{r,k}=\operatorname{Tr}(\lambda_r\sigma^k\beta)$. These are exactly the coefficients of $q$ under successive applications of $\mathcal C$ to the **right** side of (4). Only $k=0,1$ can be read this way from the left. The following identities are finite computations over $\mathbb F_{41}$.

**Theorem.** The element $\beta$ is normal. Its 242 Frobenius conjugates are a basis. For the ODE with $r\in\mathbb F_{41}$ one has
$$
 \gcd(Y_r(T),T^{242}-1)=
 \begin{cases}
 T-1 & r\ne30,\\
 T^2-1 & r=30.
 \end{cases}
 \tag{6}
$$
In particular the conjugates of $\lambda_r$ span the whole 241-dimensional trace-zero space except at $r=30$, where the span has dimension 240. The missing additional component is exactly the quadratic class character, since
$$
 Y_r(-1)=\operatorname{Tr}(\lambda_r\omega)=0\iff r=30.
$$
The residue $30$ is $-11\bmod41$. The computation does not explain this last numerical coincidence. In particular it yields no information on whether the 11-adic root is integral.

**Proof by exact certificate.** In the quotient by $H\bmod41$ form $b_k=X^{41^k}\bmod H$ for $k=0,\ldots,242$. The [checker](orbit41.py) starts with the columns $X^{41n}$ reduced modulo $H$ for $0\le n<242$ and applies their matrix at each step. It checks
$$
 b_{242}=X,\qquad \gcd(b_{121}-X,H)=\gcd(b_{22}-X,H)=1.
$$
These tests prove irreducibility. Every irreducible factor would have degree dividing 242, and each proper divisor divides 121 or 22. The first test also rules out repeated factors.

Write $H=X^d+h_1 X^{d-1}+\dots+h_d$. For the trace moments $s_n=\operatorname{Tr}\beta^n$ use $s_0=d$ and Newton's identity
$$
 s_n=-nh_n-\sum_{k=1}^{n-1}h_k s_{n-k}\qquad(1\le n\le d).
$$
The computed polynomial with coefficients $z_k=\sum_n [X^n]b_k\,s_{n+1}=\operatorname{Tr}(\beta\sigma^k\beta)$ is coprime to $T^d-1$. Its circulant is therefore invertible, being the matrix for multiplication in $\mathbb F_{41}[T]/(T^d-1)$ up to transposition. It is also the Gram matrix of the conjugates of $\beta$, proving normality.

For any $\lambda_r$ the matrix of pairings of $\sigma^i\lambda_r$ against $\sigma^j\beta$ has entry $y_{r,j-i}$ with the subscript taken modulo $d$. Its rank equals the dimension of the span of the first list because the second list is a basis and the pairing is perfect. The kernel of multiplication by $Y_r$ consists of the multiples of $(T^d-1)/\gcd(Y_r,T^d-1)$, so the rank is $d-\deg\gcd(Y_r,T^d-1)$. Formula (3) computes each $y_{r,k}$ directly as $\sum_n [X^n]b_k\,u_n$. The [exact output](orbit41.txt) gives (6) by ordinary polynomial division for every $r$. For $\xi^d=1$ one can also write
$$
 Y_r(\xi)=\left(\sum_{j=0}^{d-1}\xi^{-j}\sigma^j\lambda_r\right)
          \left(\sum_{j=0}^{d-1}\xi^j\sigma^j\beta\right)
$$
by expanding and grouping by the difference of the indices.

### Two low moments and the square condition

For $r=22,38$ the span has the full trace-zero dimension although the first difference vanishes. Explicitly,

| $r$ | $Y_r(-1)$ | $\delta_1$ | $\delta_2$ | $\delta_3$ | $\delta_4$ | $\delta_5$ |
|---:|---:|---:|---:|---:|---:|---:|
|22|5|0|27|18|3|36|
|38|22|0|17|22|4|4|
|30|0|6|35|9|27|0|

Let $P(R)$ and $Q(R)$ be the unique polynomials of degree at most 40 representing $r\mapsto y_{r,1}-y_{r,0}$ and $r\mapsto Y_r(-1)$, including the auxiliary rows. Using $\sum_{a\in\mathbb F_{41}}g(a)(1-(R-a)^{40})$ for interpolation and monic gcds gives
$$
 \boxed{
 \begin{aligned}
 \gcd(R^{41}-R,Q(R))&=R+11,\\
 \gcd(R^{41}-R,R(R+1)P(R))
  &=R(R+1)(R-22)(R-38)\\
  &\mid (R-1)^{20}-1.
 \end{aligned}}
 \tag{7}
$$
The last gcd has coefficients $0,16,38,23,1$ from the constant term upwards. The interval recurrence verifies $41\nmid L_r$ for $1\le r\le39$. The [prime-step theorem](../fifth/scalar.md) or the [first discrepancy valuation](../fourteenth/sampling.md) therefore forces $m(m+1)P(m)=0\bmod41$ at any positive integer zero $L_m=0$. By (7) and Euler's criterion,
$$
 \boxed{\quad L_m=0\quad\Longrightarrow\quad
 \left(\frac{m-1}{41}\right)=1,\qquad Y_{m\bmod41}(-1)\ne0.\quad}
$$
The first condition reproduces the [earlier square test](../fourteenth/branch41.md). The additional assertion involves the alternating CM sum in (2). Neither implies that low-moment cancellation is impossible. In fact the table shows that loss of the quadratic character and cancellation of the first discrepancy occur at different residues.

## 4. Certifying the real and finite reductions

The computation uses only integers. For each reduced form $(a,b,c)$ of discriminant $D$, set
$$
 \tau=\frac{-b+i\sqrt{|D|}}{2a},\quad t=e^{\pi i\tau},\quad
 \lambda=16t\left(\frac{\sum_{n\ge0}t^{n(n+1)}}{1+2\sum_{n\ge1}t^{n^2}}\right)^4,\quad
 j=256\frac{(1-\lambda+\lambda^2)^3}{\lambda^2(1-\lambda)^2}.
$$
The theta formula follows from [the definitions of modular functions](https://dlmf.nist.gov/23.15) and the identities in the [level-one construction](../thirteenth/trace.md), using $\lambda=\theta_2^4/\theta_3^4$. Pair forms with signs $b,-b$. The boundary $a=c$ or $b=a$ is self-conjugate up to modular equivalence, as is $b=0$.

The [polynomial generator](hilbert41.py) works with $S=2^{14592}$ and pairs $(x+iy,r)$ representing the center $(x+iy)/S$ with coordinate error sum bounded by $r/S$. It multiplies the linear factors for real values and the conjugate pairs as real quadratics. The [genus sum](genus41.py) uses $S=2^{4096}$ and the signs $(-1)^k$ obtained by [enumerating the ideal powers](../fourteenth/fields41.py). Both computations certify their own absolute error bounds.

* Addition adds radii. For multiplication take the product of the centers and bound the error by the two mixed products and the product of the radii, using the sum of the absolute coordinates as norm. A rounded complex product costs at most two units in the last place. For a conjugate product the center is real and the unscaled error before division by $S$ is at most $2r\max(|x|,|y|)+r^2$.
* Put $M=\max(|x|,|y|)>r$. Inverting costs at most $4rS^2/(M(M-r))$ units of error before rounding, by the difference of two reciprocals and the bound $2S/(M-r)$ on the reciprocal norm. Real division by a positive integer rounds outward in the radius.
* Compute $\pi=16\arctan(1/5)-4\arctan(1/239)$ by alternating series with one unit per rounded term and one for the tail. This is Machin's identity, obtained by the tangent addition rule. Square roots use integer square roots with one unit of error.
* Scale the exponential argument by $2^{-137}$, then use the Taylor polynomial of degree 119 and square 137 times. The scaled argument has norm below $2^{-127}$, so the tail is below $2(2^{-127})^{120}<1/S$. Both theta sums stop at 71. As $\lVert t\rVert_1<1/8$, their tails are bounded by $4(1/8)^{72^2}<1/S$.
* The exact values of the coefficients of $H$ and the signed sum divided by $\sqrt{193}$ are integers by Section 1. The code checks that each final interval has radius below $1/2$ and contains the chosen integer. The largest absolute polynomial coefficient has 9021 bits and all final polynomial coefficient radii are below $2^{-4761}$. The radius for $C$ is below $2^{-2476}$.

To reproduce in the checkout, use Python 3.10+ with assertions enabled. The last step alone rechecks the finite identities against the two preceding output files.

~~~sh
python3 -B hilbert41.py > /tmp/hilbert41.out
diff -u hilbert41.txt /tmp/hilbert41.out
python3 -B genus41.py > /tmp/genus41.out
diff -u genus41.txt /tmp/genus41.out
python3 -B orbit41.py > /tmp/orbit41.out
diff -u orbit41.txt /tmp/orbit41.out
~~~

These tests concern characteristic 41 and the chosen discriminant. They do not supply an exclusion of $p^2\mid L_{2p+1}$ for all inert primes of $K$.
