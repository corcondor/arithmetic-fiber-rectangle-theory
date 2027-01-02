# Audit of the adjoint and summand arguments

This note is an internal mathematical audit for Yuta Shibahara's project. ChatGPT checked the written arguments and reproduced the finite congruences. These are proof drafts and computations with assertions, without independent peer review or formal verification.

## 1. Scope

The inputs checked here are [the ten-page manuscript](Syndromes_JA.tex), [the adjoint argument](branch.md), and their use in [the digit formula](window.md) and [the positive terms](poles.md). The latter two formulas concern the scalar after ordinary integer addition. The audit does not use the probabilistic results. No fatal gap was found in the derivation of (A)–(E) in the adjoint argument. The following details explain the points most sensitive to interpretation.

### Integral initial terms and higher checks

The series called $F$ on page 2 is $2W(X/2)$, distinct from the cubic parameter on page 5. The divided-square map on series with zero constant term is integral on the divided-power lattice. The off-diagonal terms pair and $\binom{2n}n$ is even for $n>0$. Reduction of this map modulo two is well-defined. With $J=e^X-1$ in this lattice, $J'=1+J$ and $J^2=0$ after reduction. The coefficient of $X^{[n]}$ in the divided square of $J$ is $2^{n-1}-1$ for $n\ge1$. Substitution into (2) gives $J$ again. The nonlinear terms at degree $n$ only involve coefficients of lower positive degree, giving uniqueness even before reduction. Thus $v(f_k)=s(k)-1$ is exact.

In (5), the column labels are positive integers with unused labels padded by zero. If a mask of size $j$ has minimum position strictly above $a=v(m)$, its own column is absent from the measured bit by (4), because $v(k)>a$ implies $1+2v(k)-a\ge3$. The only possible larger column is the mask augmented by the bit at $a$. This justifies the first reconstruction step. The descending steps are ordinary inclusion inversion over the binary field. The $j=0$ case must be kept separate. This reconstruction does not assert anything about how often the sum's bits are one.

For the covering argument on page 4, before the first common bit of $u,v$ there are at most two live borrows. At a position with $T$-bit one, an increase of two would require both inputs and both incoming borrows to be zero. This would produce two output ones. At a position with one input bit set and $T$-bit zero, any positive borrow count decreases by one unless the outputs are both one. With no borrow and two input zeros a new borrow cannot start. These are the cases used in the argument. For the last reduction of $\beta_{m,1}/2$ when $m$ is even, the factor $l+1$ kills odd $l$. For even $l$, the odd exponent $l+1$ in $W^3$ occurs modulo two exactly when $l$ is a power of two at least 2. Among these only $l=d$ may have odd $\beta_{m,l}$.

### Reversed equation and the parameter $-1$

On page 5 the quotient $(m+1-D)B/(m+1)$ is initially used only at positive integers. For the adjoint argument one also needs $m=-1$ in the two-adic parameter space. Define $Z$ directly by $Z=EG$ and $B=Z+2(m-D)^2(KZ)$. One then has

$$
(m+1-D)B=(m+1)Z-DZ+F(m-D)(KZ)=(m+1)Z .
$$

Thus the identity used in the adjoint proof requires no division by $m+1$ at any parameter. In turn $DZ=F(m-D)(KZ)$ follows by differentiating $Z=E+\phi(D)(KZ)$ with $DE=F(m)KZ$. The unchanged equation for $DB$ follows directly from the last two identities. This checks the reversal including its exceptional parameter.

### Laurent expansion and the change of branch

The formal exponential on page 5 is first taken at $z=0$. At $m\equiv1\pmod4$, a direct exponential in the uniform Laurent norm would be unjustified. Indeed $v(FI)$ can be one, and $v(2^l/l!)=1$ along powers of two. Use $Q=y^{-2}-1$ and instead $(1+2Q)\exp(FI-\log(1+2Q))$ as on page 6. Since $2I\equiv Q+Q^2\bmod2$, the corrected exponent is divisible by four. This Laurent representative agrees with the original exponential at $z=0$, since each primitive and the logarithm vanish there. The estimate $v(H_i/i)\ge\max(-1,|i|/10-3)$ follows from the support range and rounding at small indices. The passage from $v(J_i)\ge\max(2,|i|/10-1)$ to $1+|i|/30$ is valid on both sides of $|i|=30$. The other Laurent factors need only the weaker bound $|i|/30$ for (9).

The support proof on page 10 uses the correction $1+z^2\partial_z$ modulo two, the inverse of $1-z^2\partial_z$ because the square of $z^2\partial_z$ is zero there. In particular the lift produces polynomials in $z$ at every finite precision. A stronger independent degree estimate from the cleared equation is given in [the positive terms §2](poles.md). Regularity of $W,C$ at $y=0$ means regularity of these polynomial lifts in the inverse limit. No analytic continuation in the complex plane is involved.

The Laurent ring with both tails tending to zero injects into formal expansions at $z=0$ by clearing negative powers of $y$ separately at each precision. The larger ring allowing an unrestricted nonnegative tail in $y$ does not require that injection. Only after cancellation of the formal powers should one transfer the identities to this larger ring. More explicitly, in the gauge $B=x^{m+1}Y$ the expression $K(m+1-D)B$ becomes $-x^m W^3\partial_xY$. The term $2(m-D)^2$ acting on it gives $-2x^m D^2(W^3\partial_xY)$, and $x^{-1}D^2=(D+1)\partial_x$. This verifies the sign and differential order of $P^\dagger Y=mY$. The same substitution with the first power $2(m-D)$ gives exactly $x^{m+1}AY-B$. All identities after removal of $y^\lambda$ lie in the smaller Laurent ring. The substitution of $y^{-t-1}(1-y)^{-m_t-1}$ is then legitimate at $y=0$ for integral $t$, with its prescribed logarithmic derivative.

### Why the principal-part argument gives exact vanishing

Modulo $2^h$, the principal part of each vector has finite support. In the inverse limit it is a sequence tending to zero. The derivative and all operator coefficients preserve regularity at $y=0$ and are bounded in the uniform norm. For $t\ge0$, the reduction of $Y_t$ has highest pole $y^{-t-1}$ with coefficient 1. The triangular change of basis is bijective on the space of finite sequences modulo two. Successive lifting gives surjectivity in the limit. Injectivity follows by reducing a kernel vector modulo two, dividing by two and repeating in the torsion-free space. Consequently the components of $[Y_t]$ for $t<0$ must satisfy $(m_j-m_t)a_j=0$ separately. Distinctness of the parameters suffices here, without any uniform lower bound on their two-adic distances. The vanishing carries over to $AY_t$ because $A$ preserves regularity. The resulting coefficient vanishing starts at $l=p$ when $t=-p$, including equality.

### Variation and the first two digits

The estimate (C) at distance $2^{-1}$ uses the difference of the corrected exponential modulo four. At smaller distances the ordinary exponential of the difference converges. Its quadratic and higher terms have valuation at least $e+1$ for $e\ge2$. The quotient of the linear term by the parameter difference is supported modulo two in even nonpositive indices. For negative odd indices this gives the extra bit in (C), and for all strictly positive indices it gives the strengthening in [the positive terms §4](poles.md).

For the lower bound in §5, when $l$ is even the interval of length $l$ contains exactly $l/2$ multiples of two and at least one of them. Thus omitting the first level does indeed improve the bound $b$ by one. When $T=-p$ with $1\le p\le l$, the exact vanishing from (B) must be used before any quotient. This covers all zero-denominator cases.

For (D), the finite polynomial lift suffices modulo $2^{12}$. In the intermediate band $17\le i\le31$ the maximum $v(i)$ is 3. Above $i=32$, the lower comparison $1+(i+2)/5-i/16-\log_2 i$ is positive and increases. Consequently the finite certificate for the multiplier needs only $i\le126$ and eight bits, and (C) covers all parameters from the 256 classes. In (F) the Jacobian belongs in $V=(1-2z)\Upsilon$, while it does not belong inside the adjoint eigenfunction. To derive (G), subtract the powers of two from the first component first, keeping every intermediate integer nonnegative, and only then from the second. A subtraction with an infinite borrow creates ones without clearing an old one. The bound on overlap loss remains valid. The exceptional positive term $i=1$ at $k=1$ uses the polynomial identity $(r+T)b_1=T b_0$, whose first multiplier is odd. These checks give the two-digit assertion even when $h=+\infty$.

### Further manuscript checks

On page 7 the ratio identities are used only when $h< \infty$. For $1\le l<2^a$ the factor valuations telescope to $a-v(l)$ and $a+1-v(l)$. In (12), the multiples of $Y^2$ at $24,32,40$ have valuation changes $1,-2,u$ respectively, including the possibility $u=+\infty$. On page 8 the two allowed low words are complementary above the last bit, so their Hamming distance is $t-1$. The affine product code has minimum distance three when $t\ge4$. On page 9, $D_0\rho^2=5$ and $y_i\equiv\rho\equiv1\bmod4$ give $v(y_i+\rho)=1$. The linear correction cancels the cubic perturbation through precision $2i-1$, since $v(x_i(y_i^3-\rho^3))=2i-1$. The surviving square has valuation $2i-2$ before division by $2D_0\rho$. These inequalities justify the three-row determinant estimate.

## 2. Arithmetic checks

Run these commands beside the manuscript with Python 3.10 or later and assertions enabled.

```sh
python3 -B verify.py | diff -u verify.txt -
python3 -B branch.py | diff -u branch.txt -
python3 -B poles.py | diff -u poles.txt -
```

The finite computations verify coefficient identities, the low-bit reconstruction examples and the residue table. Neither a successful computation nor the two-digit theorem proves that an arbitrary fixed integer depth is detected after finitely many digits.
