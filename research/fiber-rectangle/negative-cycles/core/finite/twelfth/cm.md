# A centered form and its first transverse coefficient at the square lattice

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

The [two-curve construction](../eleventh/modular.md) interprets $L_r$ as a Taylor coefficient. Here we use a different centered form to isolate the factor whose extra vanishing remains open for the **original** bracket. We apply the [simultaneous prime estimate](joint.md).

## 1. Construction with quadratic weight growth

Write $\theta_j=\theta_j(0,\exp(\pi\mathrm i\tau))$ and

$$
C=\theta_3^4,\qquad D=\theta_4^4-\theta_2^4,\qquad d=D/C=1-2\lambda(\tau).
$$

These are the same weight-two forms and the weight-zero coordinate as [before](../eleventh/modular.md). See [Beem–Rastelli, Appendix A, (A.23)](https://people.maths.ox.ac.uk/beem/papers/VOA_Higgs.pdf#page=49) and [DLMF 23.15.6](https://dlmf.nist.gov/23.15#E6). We have $C(\mathrm i)\ne0$, and $D$ has a simple zero at $\tau=\mathrm i$ by the elliptic integral inverse for $\lambda$. We work in $\mathbb Z[1/2][C,D]$, using the algebraic independence of the two generators of the graded ring of even-weight forms on $\Gamma(2)$.

For $r\ge5$ let $c_j=\binom{2j}{j}/(j+1)$ be the Catalan numbers. For $i=0,\ldots,r$ put $y_i=i-r/2$ and

$$
V_i=\sum_{j=0}^{r-2}(c_j+\epsilon\,\mathbf 1_{j=r-2}) y_i^{j+1}D^j C^{r-2-j}.
$$

Here $\epsilon$ is an indeterminate to test dependence on the highest necessary derivative. Put $N=(2r+2)(r-2)$ and $M_{r,\epsilon}=\Phi_r(V_0,\ldots,V_r)$ with the [cyclic deletion polynomial](../eleventh/modular.md). This is a holomorphic form of weight $2N=4(r+1)(r-2)$. At $\epsilon=0$ the original inverse quadratic supplies the Catalan coefficients.

**Theorem.** With $A_r=-12(3r-4)(r+1)!((r-1)!)^2/r$,

$$
M_{r,\epsilon}=D^{r-1}
\big\{(L_r+A_r\epsilon)C^{N-r+1}+D^2 B_{r,\epsilon}(C,D)\big\},
$$

where $B_{r,\epsilon}$ is polynomial over $\mathbb Z[1/2,\epsilon]$. In particular

$$
L_r=0\quad\Longleftrightarrow\quad D^{r+1}\mid M_{r,0}
\quad\Longleftrightarrow\quad
\operatorname{ord}_{\tau=\mathrm i} M_{r,0}\ge r+1.
$$

The order of the zero form is taken as infinity. At each $r$ there is precisely one rational $\epsilon$ giving this extra vanishing. The question is whether it can equal zero. The parameter is not used to alter the original sequence in any count.

**Proof.** Divide $V_i$ by $C^{r-2}$. It becomes $f_\epsilon(y_i d)/d$ where $f_\epsilon$ is the polynomial through degree $r-1$ of the inverse quadratic, with $\epsilon z^{r-1}$ added. By the [universal interval identity](../eleventh/modular.md) the deletion vanishes through degree $r-2$ in $d$. The [highest derivative theorem](../eleventh/order.md) shows that its coefficient of degree $r-1$ uses only the terms of $f$ through $z^{r-1}$. At $\epsilon=0$ it is therefore exactly $L_r$. For $Q=f_\epsilon''/f_\epsilon'$ we have $Q(0)=2$. The variation of $Q^{(r-3)}(0)$ is $(r-1)!\epsilon$, while all lower derivatives are unchanged. The coefficient of $QQ^{(r-3)}$ is $-6(3r-4)(r+1)!(r-1)!/r$, giving exactly $A_r$ as claimed.

Replacing $d$ by $-d$ reverses the list and changes the sign of every normalized point. The degree of $\Phi_r$ is even and reversal contributes $(-1)^{r-1}$. This forces the coefficient of degree $r$ to be zero. Homogenize by $C^N$. Finally $C(\mathrm i)\ne0$ and $D$ has a simple zero there, proving the two equivalences.

The [joint proof](joint.md) shows that the number of forms with extra vanishing up to $X$ is $O(\sqrt{X\log(2X)})$. On the eight classes in [the minus-side proof](minus.md) there is **never** extra vanishing. For every $r\ge5$, $\partial_\epsilon M_{r,\epsilon}$ has order exactly $r-1$ at the square point. The derivative controls changes in the profile. It cannot on its own fix the value at $\epsilon=0$.

## 2. Comparing the three reductions at the same CM curve

At $d=0$ take $E:Y^2=X^3-X$. Let $a_p=p+1-\#E(\mathbb F_p)$, including the point at infinity. The coefficient of $X^{p-1}$ in $(X^3-X)^{(p-1)/2}$ equals $a_p$ modulo $p$. Indeed $a_p$ is minus the sum of the quadratic characters of $x^3-x$. By Euler's criterion, the sum reduces to the sum of values of the indicated polynomial. Among its exponents only $p-1$ has nonzero power sum, equal to $-1$. The binomial theorem gives zero when $(p-1)/2$ is odd and $(-1)^j\binom{2j}{j}$ when $p=4j+1$.

| $p$ | $\#E(\mathbb F_p)$ | $a_p$ | $k$ sufficient on all layers for $L_m$ |
|---|---:|---:|---:|
|11|12|0|2|
|13|8|6|3|
|17|16|2|5|

The vanishing of the CM trace at 11 and its nonvanishing at 13 and 17 do not prevent the three interpolation tests from being used together. The table supplies no identity between $a_p$ and the discrepancy sequence. The periods in the proof come from algebraic sections of the nonlinear differential equation. Attributing them just to the elliptic curve would require a further argument.

[Exact check](cm.py) with [output](cm.txt) verifies the leading and next coefficient, the exceptional deformation, and the slope for $5\le r\le10$ by direct deletion over the rationals. It also counts the points over the three prime fields.
