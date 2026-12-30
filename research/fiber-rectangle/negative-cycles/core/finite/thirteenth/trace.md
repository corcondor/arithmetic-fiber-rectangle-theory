# A level-one trace at the square lattice, Fourier limits and the four coefficient tests

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

After seeing the choice $m_{41}=2$ in Section 3, Yuta Shibahara asked whether 41 is related to an imaginary quadratic field. That question motivated the subsequent investigation. Here $m_p$ specifies a choice of indices giving a uniform denominator valuation.

This note constructs a level-one holomorphic form $F_r$ and a level-one meromorphic form $H_r$ of weight two directly from the centered deletion, without using the target $L_r$ as input. The number $L_r$ for the **single** word $G_r=\operatorname{ad}_{\sigma_3}^{r-1}\sigma_5$ is simultaneously a constant term, a normalized complex residue, an ordinary Fourier limit and a Fourier limit at every prime. We then use the same change of variable to identify the first four discrepancies with a Hecke congruence at the cusp. The two forms used for these purposes are distinct. This gives additional tests for nonvanishing. It does not establish that they always succeed.

## 1. Level one by tracing three markings

Fix $r\ge5$. Write $q=e^{2\pi\mathrm i\tau}$, $\Theta=q\,d/dq$, and use the normalized series $E_4,E_6,\Delta=(E_4^3-E_6^2)/1728$, $j=E_4^3/\Delta$. The theta nome in the following formulas is $q^{1/2}$. With $C=\theta_3^4$ and $D=\theta_4^4-\theta_2^4$,
$$
 E_4=(3C^2+D^2)/4,\qquad E_6=D(9C^2-D^2)/8.
$$
Indeed the expressions on the right transform in weights four and six under $S,T$ by the [theta transformations, DLMF §20.7(viii)](https://dlmf.nist.gov/20.7#viii) and Jacobi's quartic identity. They are holomorphic with constant term one, so the dimension-one statements in those weights identify them. For the level-one ring, the discriminant product and the differential identities used below see [Zagier, *Arithmetic and Topology of Differential Equations*, section on modular forms](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf#page=18).

For clarity, the cyclic polynomial $\Phi_r$ is defined by $\Phi_1(v_0,v_1)=(v_1-v_0)^4$ and
$$
 \Phi_r(v)=\sum_i\big((v_i-v_{i-1})^2-(v_{i+1}-v_i)^2\big)\Phi_{r-1}(v\setminus v_i),
$$
with indices cyclic in the current list. Use $y_i=i-r/2$ and
$$
 M_r(C,D)=\Phi_r\left(\left(
 \sum_{j=0}^{r-2}\frac{\binom{2j}j}{j+1} y_i^{j+1}D^j C^{r-2-j}
 \right)_{i=0}^r\right).
$$
Put $N=(2r+2)(r-2)$, $e=(r-1)\bmod 2$ in $\{0,1\}$, $2K=N-r+1+e$. The [centered-grid theorem](../twelfth/cm.md), based on the [interval identities](../eleventh/modular.md) and [highest derivative calculation](../eleventh/order.md), gives
$$
 \frac{C^e M_r(C,D)}{D^{r-1}}
   =\sum_{a=0}^K b_a (C^2)^{K-a}(D^2)^a,
 \qquad b_0=L_r,\qquad b_a\in\mathbb Z[1/2].
 \tag{1}
$$
Here the factor $C^e$ makes both exponents even. The $b_a$ are computed by polynomial deletion and division by a monomial. The equality to $L_r$ identifies the answer with the original integer from [the interval recurrence](../fourth/intervals.md).

Set $t=3C^2/(4E_4)$ and $X=1728/j$. Then $D^2/E_4=4(1-t)$, so
$$
 1-X=E_6^2/E_4^3=(1-t)(4t-1)^2,\qquad X=t(4t-3)^2.
$$
The three roots $t_i$ of this cubic, with multiplicity, are given by replacing $C^2$ by $\theta_3^8,\theta_4^8,\theta_2^8$. This follows by substituting $(C+D)/2$ and $(C-D)/2$ for $C$ in the numerator of $t$. At $\tau=\mathrm i$ the three values are $1,1/4,1/4$. An unweighted sum would retain contributions from the two other markings. Use instead
$$
 B_r(t)=\sum_{a=0}^K b_a t^{K-a}\big(3(1-t)\big)^a,\qquad
 \Psi_r(X)=\frac13\sum_{i=1}^3(4t_i-1)B_r(t_i).
 \tag{2}
$$
With $d=\lfloor(K+1)/3\rfloor$, this is a polynomial in $X$ of degree at most $d$ over $\mathbb Z[1/6]$. Indeed the power sums $P_n=\sum t_i^n$ start at $3,3/2,9/8$ for $n=0,1,2$ and obey
$$
 16P_n=24P_{n-1}-9P_{n-2}+XP_{n-3}\quad(n\ge3).
$$
Thus $\deg_X P_n\le\lfloor n/3\rfloor$. The linear weight in (2) annihilates both roots $1/4$ at $X=1$ and leaves exactly $B_r(1)$.

**Trace theorem.** The holomorphic level-one form
$$
 F_r=E_4^{K+1}\Psi_r(1728\Delta/E_4^3)
 \quad\text{has weight }4(K+1),\qquad
 F_r(\mathrm i)=L_r E_4(\mathrm i)^{K+1}.
$$
In particular $L_r=0$ if and only if $E_6^2$ divides $F_r$ in the ring of holomorphic level-one forms. In fact $L_r=0$ means that $1-X$ divides $\Psi_r$ and $1-X=E_6^2/E_4^3$. The degree bound clears all denominators even after taking out $E_6^2$. Conversely $E_4(\mathrm i)\ne0$ and $E_6(\mathrm i)=0$. This trace retains the sign and scale of the integer rather than its square.

## 2. A residue, a constant term and a complex limit

Define the polynomials and series
$$
 R_r(J)=(J/1728)^d\Psi_r(1728/J),\qquad
 x=\frac1{j-1728},\qquad V=\frac{\Theta x}{x}=\frac{E_4^2}{E_6},\qquad
 H_r=V R_r(j).
$$
The expression for $V$ follows from $\Theta j=-j E_6/E_4$. Equivalently, $H_r=F_r E_4^{3d+2-(K+1)}/(1728^d\Delta^d E_6)$. Its weight is two independently of $r$. Put $h_n=[q^n]H_r$ and $v_n=[q^n]V$. The two Fourier series may be computed without a CM evaluation.

Let $A_r$ be the polynomial with $A_r(0)=0$ and $A_r'(J)=(R_r(J)-R_r(1728))/(J-1728)$. As $R_r(1728)=L_r$ and $V(j-1728)=-\Theta j$, we have the exact identity
$$
 \boxed{H_r=L_r V-\Theta A_r(j).}
 \tag{3}
$$
In particular $h_0=L_r$. The differential $H_r\,dq/q$ on the modular curve equals $-R_r(j)\,dj/(j-1728)$ with residue $-L_r$ at $j=1728$. On the upper half-plane, the pulled-back differential $2\pi\mathrm i H_r\,d\tau$ has residue $-2L_r$ at $\tau=\mathrm i$ since the local degree is two. These residues detect cancellation in the original bracket exactly.

For each fixed $r$,
$$
 \boxed{\displaystyle
 \lim_{n\to\infty}\frac{h_n}{v_n}
 =\lim_{n\to\infty}\frac{h_n}{2e^{2\pi n}}
 =L_r.}
 \tag{4}
$$
To see this, $j-1728$ has a double zero at $\mathrm i$ and no zeros outside its modular orbit by the level-one valence formula. Equivalently use $j-1728=E_6^2/\Delta$ and the simple zero of $E_6$ at $\mathrm i$. The orbit has imaginary parts $1/(c^2+d'^2)$ for coprime $c,d'$. The only pole of $V$ in $|q|<e^{-\pi}$ is at $q_0=e^{-2\pi}$. Subtract $2q/(q_0-q)$ to remove it. Cauchy's estimate gives $v_n=2e^{2\pi n}+O_\eta(e^{(\pi+\eta)n})$ for every $\eta>0$. The other term of (3) has only a finite principal part at zero and is holomorphic elsewhere for $|q|<1$. This proves both limits.

In fact $\lvert h_n-L_r v_n\rvert=O_r(n\exp(4\pi\sqrt{dn}))$. On $\operatorname{Im}\tau=y<1$, a translate to the standard fundamental domain has imaginary part at most $1/y$, so $|j|=O(e^{2\pi/y})$ by the expansion at the cusp. Apply the Laurent coefficient estimate to $A_r(j)$ at $y=\sqrt{d/n}$ and multiply by $n$. Thus the loss of the CM pole changes the growth bound from exponential to subexponential. No uniformity in $r$ is claimed.

## 3. A p-adic Fourier limit at every prime

Define $m_p=1$ for $p\ne41$ and $m_{41}=2$. Let $D_r$ be the least common multiple of the denominators of the coefficients of $R_r$ in lowest terms, and set
$$
 B_{r,p}=\nu_p(D_r)+\lfloor\log_p d\rfloor+\nu_p(24).
$$
Only 2 and 3 can divide $D_r$. At **every** prime, for $a\ge0$,
$$
 \boxed{\displaystyle
 \nu_p\left(\frac{h_{m_p p^a}}{v_{m_p p^a}}-L_r\right)\ge a-B_{r,p},
 \qquad
 L_r=\lim_{a\to\infty}\frac{h_{m_p p^a}}{v_{m_p p^a}}\ \text{in }\mathbb Q_p .}
 \tag{5}
$$
If $L_r\ne0$, then $\nu_p(h_{m_p p^a})=\nu_p(L_r)+\nu_p(24)$ for every $a>B_{r,p}+\nu_p(L_r)$. If $L_r=0$ these valuations tend to infinity. This criterion is for each fixed $r$. Its use for all $r$ would require an argument preventing divisibility at arbitrarily high powers on every such subsequence.

**Proof.** Write $q(j-1728)=\prod_{n\ge1}(1-q^n)^{c_n}$ with $c_n\in\mathbb Z$. This is possible since the left series is integral with constant term one. After removing all earlier factors each next exponent is minus the first remaining coefficient in that degree. Logarithmic differentiation gives $v_n=\sum_{b\mid n}bc_b$ for $n>0$. Hence $v_{p^a n}\equiv v_n\bmod p$, and more precisely $v_{p^a n}\equiv v_{p^{a-1}n}\bmod p^a$ for $a\ge1$. We have $v_1=984=24\cdot41$, $v_2=574488\equiv37\bmod41$. Thus $\nu_p(v_{m_p p^a})=0$ for $p\ge5$. At $p=2,3$ expand $E_4^2/E_6$ modulo $24^2$. With $\sigma_j(n)=\sum_{b\mid n}b^j$,
$$
 v_n/24\equiv20\sigma_3(n)+21\sigma_5(n)\pmod{24}\qquad(n\ge1).
$$
At $n=p^a$ the right side is $41\bmod p$. This proves $\nu_p(v_{m_p p^a})=\nu_p(24)$ in all cases.

Since division by the monic $J-1728$ introduces no denominators and integration divides only by integers up to $d$, the polynomial $D_r\operatorname{lcm}(1,\ldots,d) A_r$ is integral. As $j$ has integral Laurent expansion, the derivative in (3) gives
$$
 \nu_p(h_n-L_r v_n)\ge \nu_p(n)-\nu_p(D_r)-\lfloor\log_p d\rfloor
 \qquad(n\ge1).
$$
This proves (5) and the valuation dichotomy. For a prime $p>d$ with $p\ge5$ one obtains the entire series congruence
$$
 \mathcal C_p H_r\equiv L_r V\bmod p,\qquad
 \mathcal C_p\!\left(\sum a_n q^n\right)=\sum a_{pn}q^n.
$$
In fact the poles at the cusp have order at most $d$, and $v_{pn}\equiv v_n\bmod p$. This also explains why modulo $p$ a test of one positive Fourier coefficient suffices for large $p$.

## 4. Fourier criterion for the exceptional 11-adic root

Use $t\ge0$ for the interpolation parameter to distinguish it from the Fourier variable $q$. Put
$$
 r=17+22t,\quad
 A=\nu_{11}((r-1)!)-t-\nu_{11}(t!),\quad B=\lfloor\log_{11}d\rfloor.
$$
Here $A\ge1$ follows by counting the multiples of 11 in $(16+22t)!$ and then using $\nu_{11}((2t+1)!)\ge\nu_{11}(t!)$. The [exceptional-branch theorem](../eleventh/exception.md) gives $\nu_{11}(L_r)=A+\nu_{11}(t-\alpha)$ with $\nu_{11}(0)=+\infty$. Since $11\nmid D_r$ and $v_{11^a}$ is a unit, (5) implies the finite equivalence
$$
 \boxed{\displaystyle
 t\equiv\alpha\bmod 11^k
 \ \Longleftrightarrow\
 [q^{11^{A+k+B}}] H_{17+22t}\equiv0\bmod 11^{A+k}
 }\qquad(k\ge1).
 \tag{6}
$$
In detail, the indicated Fourier coefficient is congruent to $v_{11^{A+k+B}} L_r$ to precision $11^{A+k}$. Thus $t=\alpha$ would require (6) at **every** precision with the same $t$. This does not exclude such a $t$. The index in (6) grows very rapidly. The [512-digit algorithm](../twelfth/root.md) is preferable for computing the lift itself.

For $t=0,k=1$, $K=262$, $d=87$, $A=B=1$. Direct modular expansion yields
$$
 [q^{1331}]H_{17}\equiv11,\qquad
 [q^{1331}]V\equiv16,\qquad L_{17}\equiv11/16\equiv99\pmod{121}.
$$
This reproduces the constant term of the earlier interpolation modulo 11. Denoting that interpolation by $\mathcal F_{17}$ to distinguish it from the level-one form $F_r$,
$$
 \mathcal F_{17}(0)=\frac{L_{17}}{18\cdot4^{16}16!}
 \equiv (11/11)\cdot16^{-1}\cdot(18\cdot4^{16}(16!/11))^{-1}
 \equiv7\pmod{11}.
$$
The earlier affine slope $5\bmod11$ then gives $\alpha\equiv-7/5\equiv3\bmod11$. Only the constant term is recovered independently by this calculation.

## 5. The same coordinate turns the four discrepancies into a Hecke test

Recall precisely which formal series is being tested. For $m$ fixed, use the [exponential factorization](../eleventh/layers.md) in a formal variable $z$. With $\partial=z\,d/dz$, $f(m)=2m^2(m+1)$, $\phi_m(Y)=(f(m-Y)-f(m))/Y$, put
$$
 W=z+W^2 W'-2zW(WW')',\quad W(0)=0,\qquad
 U=\frac{W^3}{z^2}\big(1+\phi_m(\partial+f(m)U)U\big)=\sum_{n\ge1}u_nz^n.
$$
Primes on $W$ mean ordinary derivatives, and $U$ inside the operator acts by multiplication. These are triangular integral equations. Write $\delta_i=u_{ip^{s+1}}-u_{ip^s}\bmod p$ with $s=\nu_p(f(m))$ when using the valuation layers. The next identity holds for any integer $s\ge0$.

For a fixed $b\ge1$ define the finite meromorphic level-one form of weight two
$$
 \mathcal G=V(q)\sum_{n=1}^{b p^{s+1}}u_n x(q)^n,\qquad x=(j-1728)^{-1}.
$$
Its only possible poles in the upper half-plane are in the orbit of $\mathrm i$. Use the weight-two level-one Hecke operator
$$
 T_p g=p\,g(p\tau)+p^{-1}\sum_{a=0}^{p-1}g((\tau+a)/p).
$$
The usual [Fourier formula](https://websites.math.leidenuniv.nl/algebra/modularforms.pdf#page=62) also follows immediately by summing the powers of a primitive $p$-th root of unity. Hence $T_p g=\mathcal C_p g+p\,g(p\tau)$ at the cusp, with integral expansion if $g$ has one. Here $T_p^s$ means iteration. All reductions below are congruences of Fourier series.

**Hecke congruence.** We have
$$
 (T_p-I)T_p^s\mathcal G
 \equiv V(q)\sum_{i=1}^b\delta_i x(q)^i\pmod{(p,q^{b+1})}.
 \tag{7}
$$
In particular all four discrepancies vanish if and only if the left side for $b=4$ has order at least five modulo $p$. The first nonzero coefficient, if present by degree four, agrees including its value. The local change of variable is invertible since $x=q+O(q^2)$ and $V=1+O(q)$.

To prove (7), modulo $p$ the logarithmic derivative above gives $\mathcal C_p V=V$. For $p\nmid n$ the equation $V x^n=\Theta(x^n)/n$ gives $\mathcal C_p(V x^n)=0\bmod p$. For $n=p\ell$ use $x^{p\ell}\equiv x(q^p)^\ell$ and $\mathcal C_p(A(q)B(q^p))=(\mathcal C_p A)B(q)$. Thus for any integral series $Y$ in $z$,
$$
 \mathcal C_p(VY(x))\equiv V(\mathcal C_pY)(x)\pmod p.
$$
Iterating proves (7), since terms of $Y$ above degree $bp^{s+1}$ cannot affect the displayed orders. The argument works in a formal power series ring. It makes no analytic convergence assumption on the original infinite $U$.

There is a precise limitation to this approach. For $p$ odd, $m\bmod p$ in $1,\ldots,p-2$, the examples $(p,m)=(5,3),(7,1)$ have the first five differences zero despite $p\nmid L_m$. Their transformed coefficients vanish to the same order. Thus a blanket nonvanishing lemma fails even with $s=0$. Neither example addresses the narrower [large-prime, quadratic-character restrictions](../twelfth/anchors.md). The CM point in (7) was chosen because it is the evaluation point of (1)–(3). The logarithmic-derivative argument for (7) would also work with $(j-a)^{-1}$ for other integers $a$, so (7) alone does not show a special CM cause for the distribution of the differences.

## 6. Reproduction

Run `python3 -B trace.py` and compare [trace.txt](trace.txt). The [checker](trace.py) uses only Python 3.10+ and previous exact recurrences. For $5\le r\le10$ it computes (1) by full cyclic deletion, tests the cubic power sums against direct three-marking evaluations, compares the constant term with independent integer intervals, and checks (3) from $q^{-d}$ to $q^{256}$. Each displayed error exponent $e$ at $n=224,256$ means $|h_n/v_n-L_r|<10^{-e}$ by an integer comparison. The prime-power tests through index 256 use $2,3,5,7,11,13,17,41$. For (7) the script compares the first five coefficients by direct substitution at all 212 pairs with $3\le p\le41$ prime and $1\le m\le p-2$. All calculations use integers and rational numbers.

Run `python3 -B cmroot.py` for [the extra check](cmroot.py) and compare [cmroot.txt](cmroot.txt). It computes the entire centered polynomial modulo 121 by [the full interval recursion, Sections 1 and 2](../fourth/intervals.md), compares it with cyclic deletion at $5\le r\le8$, and proceeds to $r=17$. To obtain the Fourier coefficient at index 1331 it expands $E_4,E_6$ through degree $1331+d+1$ and uses $qj=1728qE_4^3/(E_4^3-E_6^2)$. In both scripts a packed product of two reduced arrays of lengths $n,m$ modulo $M$ uses an integer base strictly larger than $n(M-1)^2$, leaving room for every convolution coefficient without carries.
