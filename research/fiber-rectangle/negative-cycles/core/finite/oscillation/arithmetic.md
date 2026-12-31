# Interaction with the arithmetic conditions

Research problem and directions by Yuta Shibahara (corcondor). AI-assisted proof draft. All assertions about the signs below concern the original single bracket.

## 1. The complex obstruction survives projection to any fixed class

Use [the simultaneous sign theorem](oscillation.md), [the progressive path](branch.md) and the [two-sided branch argument](resonance.md). Put
$$
 D_m=m^{3/4}e^{\kappa_*m^{1/3}}R_m,\qquad
 b_*=\frac{C_*}{\pi\sqrt3\,\mathcal M(7/4)} .
$$
For every fixed $d\ge1$, $b\bmod d$, we have the same explicit bounds
$$
 \boxed{\displaystyle
 \limsup_{m\equiv b\bmod d}D_m\ge |b_*|,\qquad
 \liminf_{m\equiv b\bmod d}D_m\le -|b_*|,\qquad
 \limsup_{m\equiv b\bmod d}|D_m|\ge(\pi/2)|b_*|.}
$$
The constants do not deteriorate with the fixed modulus.

**Proof.** By the uniform continuation lemma in Section 3 of the simultaneous sign theorem, $F_{d,b}-B$ is a finite sum of eigenfunctions and a ray integral of eigenfunctions with weight bounded by $C_d\exp(C|z|^{1/3}-c_d|z|)$. We can continue it along any fixed regular initial piece of the progressive path using the same system estimate. We claim that near its endpoint, in $t=u-u_*$,
$$
             F_{d,b}-B=O_d(1+|\log t|).
$$
Here it is important to control the continuation of the integral, not just each integrand separately.

Take a small circle in the local disk and follow two laps. The integrand before multiplication by the weight has size $O(\exp(C|z|^{1/3}))$ there, by the first-order system on a fixed compact tube. The [two-lap formula](growth.md) applies also to complex spectral parameter $z$, since its proof uses only the indicial equation and the free Taylor coefficients. Both single-valued components of $g_z=H_{0,z}+H_{1,z}\log t$ are bounded by the same type of exponential on the circle, by recovering $H_{1,z}$ from the difference of the two laps. They are holomorphic inside. The maximum principle and the ray decay now permit integration of each component separately throughout the disk, proving the claim. Hence $F_{d,b}$ has exactly the same cubic pole coefficient as $B$ and $T^{7/4}w^2 F_{d,b}\to C_*$ on the final segment. On the real ray it continues regularly past $-\kappa_*$ by the same lemma and the real continuation.

Apply Sections 1–4 of the two-sided branch argument to the sequence $d\,{\bf1}_{m\equiv b}D_m$, using $F_{d,b}$ instead of $B$. If $D_m$ in the class is bounded on either one side, the two logarithmic limits are $0,b_*$ unchanged, with the class weight $d\,{\bf1}_{m\equiv b}$. The logarithmic means of a bounded Lipschitz periodic function of $m^{1/3}$ with this weight equal its ordinary period mean. Indeed for fixed $d$, replacing the sum by an integral over steps of size $d$ has summable error $O_d(m^{-5/3})$ for the integrand divided by $m$. Comparing to a bound $H$ on the class now uses the nonnegative weights $d\,{\bf1}_{m\equiv b}(H-D_m)$, and similarly after sign reversal. The absolute limsup uses the mean $2/\pi$ of the absolute cosine as in Section 5. This proves the three inequalities, including the case of infinite limsups.

## 2. Exact valuation and both signs at arbitrary depth

Use the [two-variable 7-adic theorem](../kernel/roots/README.md) in the project. For $r=13,29$, $m=r+49k$, write $\kappa_r$ for its unique root in $\mathbb Z_7$. This 7-adic number differs in meaning from the real action constant $\kappa_*$. The valuation identity and the isometry there give exactly
$$
 \nu_7(L_m)=\lfloor(m-1)/7\rfloor +\nu_7(m+1)+1+\nu_7(k-\kappa_r).
$$
For every $j\ge0$ and every digit $v=1,\ldots,6$, prescribe
$$
 k\equiv\kappa_r+7^jv\pmod{7^{j+1}} .
$$
The last valuation equals $j$ identically. This is a progression in $m$ of modulus $7^{j+3}$. Any compatible fixed congruences at other primes can also be imposed by the Chinese remainder theorem. Therefore the formula gives exact nonvanishing and both signs with the bounds of Section 1 on every such progression. In particular one may impose either $0$ or $-1$ independently at 167 and 193, as well as fixed 11-adic digits. These statements make no assumption that a progression can meet infinitely many further tests at once.

There is also a simultaneous statement as $j$ grows. For any fixed auxiliary modulus $D$ coprime to 7, all the classes just described with
$$
                   D\,7^{j+3}\le\gamma N^{2/3}
$$
have at least $cN^{1/3}$ sign changes on the same unbounded sequence of intervals $[N,2N]$, even after prescribing a class modulo $D$. This follows directly from the simultaneous sign theorem. The statement also applies to the central congruence $k\equiv\kappa_r\bmod 7^{j+1}$, but there the exact valuation is unknown. For $7\mid m$ or $49\mid m+1$, the sign and amplitude results of Section 1 hold without the displayed valuation formula.

## 3. What survives the sieve

For $m\ge5$ the [7-adic reduction](../kernel/residual.md) restricts a zero to $7\mid m$, $49\mid m+1$, or one of two exact 7-adic equalities. On the $11\mid m+1$ side the [eleven-adic layer theorem](../kernel/eleven/README.md) excludes eight classes of $\nu_{11}(m+1)$ modulo 20, and bounds the number in any 20 consecutive layers by 33. The [quadratic-character test](../fourteenth/characters.md) gives additional necessary conditions through large primes. These restrictions can be intersected with the preceding results. Even the fixed compatible classes nearest a putative root contain large terms of both signs at arbitrarily high orders.

Consequently a proof which tries to show one fixed sign on each surviving progression cannot succeed. The new sign results, however, allow a single missing sample. A necessary remaining separation is $\kappa_{13},\kappa_{29}\notin\mathbb Z_{\ge0}$ together with nonvanishing on the two exceptional families. The infinitely many real zeros of the determinant do not themselves yield an integer root.
