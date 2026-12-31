# A spectral coefficient and a local obstruction in one curvature matrix

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

[Crossing observable](cross.md) · [Scalar projection and rank-three curvature](eigen.md) · [Reproduction](affine.py)

Use the original $L_r=L_r(1)$ and the rational pairing $K_r$ of [equation (5)](cross.md). The letter $K$ without a subscript is a power series. The logarithmic derivative is $D=x\,d/dx$. The variable $x$ here belongs to the scalar differential equation. It is distinct from the transverse field, a modular parameter and $1/N$.

## 1. The coefficient is a resonant obstruction over the rationals

Take the unique formal solution with zero constant term of
$$
 W=x+W^2W'-2xW(WW')',\qquad
 V=WW',\quad K=W^3/x^2,\quad\beta=(W^2 V'-V^2/2)/x.
$$
The recurrence is triangular since $W=x+O(x^2)$ and the coefficient of degree $n$ on the nonlinear side uses only degrees below $n$. In particular $K\in x\mathbb Z[[x]]$, $2\beta\in x\mathbb Z[[x]]$, and $(D+1)\beta=(W\partial_x)^3 W$.

For a positive integer $r$ put $f(z)=2z^2(z+1)$ and
$$
\begin{aligned}
 B_r&=r-D-Kf(D),& M&=f(r)U,\qquad T=D+M,\\
 U&=KG,&G&=1-(6r^2+4r)U+(6r+2)TU-2T^2U,\\
 H&=1+\big((6r+2)U-2TU\big)D+2UD^2,
 &E&=\exp\left(\sum_{i>0}\frac{[x^i]M}{i}x^i\right).
\end{aligned}
$$
Here $TU,T^2U$ in coefficients are series, and $G(0)=1$. $U,G$ are determined successively over the integers, before defining $E$. Set
$$
 b=G\beta,\qquad R=D+M-r,\qquad
 s_r=\frac{L_r}{4^{r-1}(r-1)!(r+1)}=[x^r]Eb .
$$
The coefficient identity follows from [XI, equations (1)–(2)](../eleventh/layers.md). In fact $z=EG$ solves $Dz=f(r-D)(Kz)$ with $z(0)=1$. Through degree $r$ the functional $[x^r]\beta z$ is the left eigenvector calculation for $P=D+2(D+1)KD^2$ applied to $(D+1)\beta$, divided by $r+1$.

By [the scalar projection](eigen.md), $THx^{-r}=-Gx^{-r}B_r$. Thus for $Y=x^r H(x^{-r}y)$,
$$
 B_r y=\beta\ \Longleftrightarrow\ RY=-b
 \ \Longleftrightarrow\ D(x^{-r}E Y)=-x^{-r}E b . \tag{1}
$$
The transformation from $y$ to $Y$ is the identity plus an operator raising order by at least one. It is invertible on every $x^d\mathbb Q[[x]]$, $d\in\mathbb Z$, by successive approximation. The only obstruction to formal integration under $D$ is the constant coefficient. If that vanishes, a Laurent primitive starting in degree at least $-r$ exists, giving $y\in\mathbb Q[[x]]$. Otherwise the primitive needs a term $-s_r\log x$. In particular
$$
 \boxed{L_r=0\ \Longleftrightarrow\ \exists\, y\in\mathbb Q[[x]],\ B_r y=\beta,\qquad
 K_r=-4^{r+1}(r!)^2s_r.} \tag{2}
$$
The log term is in the primitive in (1). This calculation makes no assertion of a logarithmic term in the spin energy as a function of $g$.

## 2. The two entries of the curvature

Let $p\ge5$ be prime, $1\le r\le p-2$. Work on $\mathbb F_p((x))$ and reduce the integral series, keeping $E$ only through degree $p-1$. The first equivalence in (1) is still valid. Define a rank-two connection for the derivation $D$ by
$$
 \mathcal A=\begin{pmatrix} R & b\\0&D\end{pmatrix},\quad
 \delta_j=[x^{jp}]U-[x^j]U\pmod p .
$$

**Theorem.** With $D^p=D$ on scalars, its curvature is
$$
 \boxed{\mathcal A^p-\mathcal A=
 \begin{pmatrix}\Gamma&-C\\0&0\end{pmatrix},\quad
 \Gamma=-f(r)\sum_{j\ge1}\delta_j x^{jp},\qquad
 C=(1-R^{p-1})b.} \tag{3}
$$
It satisfies
$$
 \boxed{ \lambda_0=(2v/\rho)^p\Gamma,\qquad
 C\equiv s_r x^r E^{-1}\pmod{x^p},\qquad
 K_r\equiv-4^{r+1}(r!)^2[x^r]C\pmod p .} \tag{4}
$$
Here $\lambda_0$ is the eigenvalue with zero constant term in [the rank-three equation](eigen.md), after $x=\rho^2$. The affine extension, its basis and the inhomogeneous term $\beta$ are fixed. The off-diagonal entry is a coordinate in that basis.

**Proof.** The iterated Leibniz rule shows that the curvature is linear over the coefficient field. Its values on the two basis columns give $R^p-R$ and $R^{p-1}b-b$ in the top row. The rank-one product rule gives
$$
 R^p-R=D^{p-1}M+M^p-M
       =\sum_{j\ge1}(M_j-M_{jp})x^{jp},
 \qquad M_i=[x^i]M.
$$
Indeed in the set-partition expansion of $(D+M)^p1$, cycling the $p$ labels leaves just the one-block and singleton terms in characteristic $p$. This proves (3) and the first equality in (4) by the rank-three formula. Modulo $x^p$, $DE=ME$ and $R=E^{-1}(D-r)E$. On that quotient $1-(D-r)^{p-1}$ selects exactly the coefficient at exponent $r$. This gives (4) by (2). No reduction of a factorial with index $\ge p$ is used.


## 3. Pole order, including the case of infinite order of vanishing

Assume $p\nmid L_r$. Hence $\operatorname{ord}_x C=r$. If $\delta_k$ is the first nonzero discrepancy, there is a **unique** Laurent solution of $B_r y=\beta$. Its leading term is
$$
 \boxed{y=-\frac{s_r}{f(r)\delta_k}x^{r-kp}
                   +O(x^{r-kp+1}).} \tag{5}
$$
If every discrepancy vanishes, there is no Laurent solution.

Indeed $RY=-b$ forces $\Gamma Y=C$ by applying $R^{p-1}-1$. Conversely $RC=-\Gamma b$ and $D\Gamma=0$, so $Y=C/\Gamma$ solves the equation when $\Gamma\ne0$. The change from $Y$ back to $y$ preserves the leading term. For $\Gamma=0$ necessity would force $C=0$, a contradiction.

For each positive $d$, the following are equivalent.

* At least one of $\delta_1,\ldots,\delta_d$ is nonzero.
* A Laurent solution exists with pole order at most $dp-r$.
* The finite linear system
$$
 (r-i)y_i=\beta_i+\sum_{j=r-dp}^{i-1} k_{i-j}f(j)y_j,
 \qquad r-dp\le i\le r,\qquad k_j=[x^j]K \tag{6}
$$
is consistent, taking $\beta_i=0$ for $i<0$.

Only the last implication needs more proof. All operators in the first equivalence of (1) preserve order filtrations. A truncated solution gives $\Gamma Y\equiv C\bmod x^{r+1}$. If the first $d$ discrepancies were zero, the left side would have order at least $r+p$, impossible. Thus consistency of $dp+1$ equations guarantees an exact solution within the same pole bound, although the individual truncated coefficients need not all extend.

In particular, by [XIV, the two-discrepancy theorem](../fourteenth/sampling.md),
$$
 \boxed{p^2\nmid L_{2p+r}\quad\Longleftrightarrow\quad
       \text{system (6) for } d=2\text{ is consistent}.} \tag{7}
$$
For $r=1,2$ the left side is also equivalent to $\nu_p(K_{2p+r})<4$ by [the crossing calculation](cross.md). For the original all-orders question it suffices to establish (7)'s right side at every $p>200000$ with $(p/167)(p/193)=-1$ for these two rows. This sufficiency uses the prior finite results and the [quadratic-character argument](../fourteenth/characters.md); no uniform proof is assumed.

## 4. A return series using only the nonlinear equation

The following alternative skips $U,G,\beta$ entirely in the test. Set $F_0=1$ and, in order of increasing $i>0$, form
$$
 a_i=\sum_{0\le j<i} k_{i-j} f(r+j)F_j,\qquad
 F_i=\begin{cases}-a_i/i & p\nmid i,\\0 & p\mid i.\end{cases}
 \qquad A=\sum_{j\ge1} a_{jp}x^{jp}.
$$
Then **the first nonzero coefficient of $A$ equals the first nonzero coefficient of $f(r)\sum_j\delta_j x^{jp}$, at the same exponent**, or both series are zero. This assertion does not need $p\nmid L_r$.

In fact for $F=\sum_i F_ix^i$ we have $B_r(x^r F)=-x^r A$, so $T(HF)=GA$. Since $DA=0$ and $T^p-T=R^p-R$, we obtain the full relation
$$
 \Gamma\,(HF)=-\big((1-T^{p-1})G\big)A. \tag{8}
$$
Both factors multiplying $\Gamma$ and $-A$ have constant term one, as claimed. Equivalently $a_{dp}$ is a weighted sum over compositions $0=i_0<i_1<\cdots<i_\ell=dp$ omitting internal multiples of $p$, with summands
$$
 \frac{(-1)^{\ell-1}\prod_{t=1}^{\ell}
       k_{i_t-i_{t-1}} f(r+i_{t-1})}
      {\prod_{t=1}^{\ell-1}i_t}.
$$
This is an exact arithmetic path sum. Its weights have signs, unlike the original tunnelling path weights. Positivity of the latter cannot be transferred term by term.

## 5. Numerical checks using exact integer and finite-field arithmetic

Run the [code](affine.py) as part of [reproduce.sh](reproduce.sh). It obtains $L_m$ by successively applying $P-n$ to $(D+1)\beta$ over the integers. Independently it iterates the affine connection on the two basis columns, computes the discrepancy array, and checks (8)'s first-coefficient statement for $d\le2$. It also eliminates all regular variables in (6) and row-reduces only the remaining equations.

All 297 pairs $5\le p\le47$, $1\le r\le p-2$ pass the curvature and return checks. The 287 unit rows give 273 poles of order $p-r$, 11 of order $2p-r$, and three failures of the bound, $(5,3),(7,1),(13,5)$. The last case has $\delta_3=5$ by [the independent check](eigen.txt), so its first pole order is exactly 34. The two other cases are left unclassified beyond the bound here. See the [log](affine.txt). Finite checks support the identities but cannot establish the universal inert-prime assertion.

