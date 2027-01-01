# The divided variation at every dyadic scale dividing the depth

A further result on Yuta Shibahara's equal-weight question, derived and checked by ChatGPT. Unrefereed. We use the [integral path formula](v2.md) in that note's notation.

**Theorem.** Let $m=h2^s$ with $s\ge1$ and $h\ge1$ arbitrary integers. Put $u=2^s X$. Then

$$
 \boxed{
 (1+u)V_m(1+u)-V_m(1)
 \equiv
 2^{m-h} X^{\lceil h/2\rceil}(1+X)^{\lfloor h/2\rfloor}
 \pmod{2^{m-h+1}} .}
$$

This is a polynomial congruence. It is sharp at every indicated scale. For instance

$$
 v\big([z^h](1+z)V_m(1+z)\big)=m-h-sh.
$$

The scaling statement includes the disk at the full exponent $s=\nu_2(m)$. It quantifies the first nonconstant part of the variation independently of the constant $V_m(1)=(-1)^{m+1}L_m/4^{m-1}$.

For $s=1$, $m\ge6$ this follows directly from [Theorem 2](v2.md) by subtracting the value at zero after scaling. The remaining $m=2,4$ follow from their displayed coefficients in [the original checks](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/momenttransfer/polar.txt).

## Proof for all $s\ge2$

Use $N=m$ as the target in [§2](v2.md). At a vertex $d$ set

$$
 e(d)=\min(s,v(d)),\qquad R(d)=\sum_{j=1}^{d-1}e(j).
$$

In particular $R(N)=\sum_{a=1}^s(N/2^a-1)=m-h-s$. Normalize the pure and one-mark amplitudes at $d$ by dividing by $2^{R(d)}$ and call these $A_d,B_d$. At $u=0$ the marked amplitude is $dA_d$, either by symmetry or directly by the recursion. Track the variation

$$
 Z_d=(B_d-dA_d)/u .
$$

We show that this is integral at two and determine its entire reduction as a polynomial in $X$.

### The auxiliary variations

Use the same fixed polynomials $W_l,H_l$ as in [§2](v2.md) with the present $u$ in place of $2X$. In the next display write $H_l(z)$ for the marked coefficient at frequency $1+z$. Since $H_l(2X)$ has even integral coefficients for $l\ge2$, it follows by expanding that

$$
 J_l=(H_l(u)-l W_l)/u\ \in\mathbb Z_{(2)}[X],\qquad
 J_l\equiv H'_l(0)\pmod2 .
$$

Indeed each term of degree $j\ge2$ after the division has valuation at least $(s-1)(j-1)$. The derivative is $3(l-1)W_l$. To see this, make all frequencies equal to $1+z$. Every merge coefficient is homogeneous of degree three in the frequencies, and there are $l-1$ merges. Its first derivative is the sum over all single marked positions. Thus $J_l$ is even for $l\ge3$, and $J_1=0$.

### The normalized recurrence

Every skipped factor $N-j$ is divisible by $2^{e(j)}$ because $2^s\mid N$. Divide all such factors individually in the path formula. The remaining divisor in a jump from $d$ is $2^{e(d)}$. For this jump abbreviate $K_0=K(d,l,0,0)$, $K_1=K(d,l,0,u)$ and $K_2=K(d,l,u,0)$. The transfer matrix in the coordinates $(A_d,Z_d)$, prior to the skipped factors and with $e=e(d)$, is

$$
 2^{-e}
 \begin{pmatrix}
 W_l K_0&0\\
 dW_l(K_1-K_0)/u + lW_l(K_2-K_0)/u + K_2J_l & W_lK_1
 \end{pmatrix}.
$$

Here $K_0,K_2$ have a factor $d$, $K_1$ a factor $d+u$, and $(K_2-K_0)/u$ has a factor $d$ as well. This proves integrality. For $l\ge3$ the matrix vanishes modulo two by evenness of $W_l,J_l$. For $l=2$ the quantities $K_0/d$, $K_1/(d+u)$ and $K_2/d$ are even upon substitution, and $(K_1-K_0)/u$ is also even because $K(d,2,0,z)$ has all coefficients even. Thus this matrix again vanishes.

In the starting vector at $d$ there is no remaining divisor after normalizing the skipped factors. Its variation is

$$
 dW_d\frac{(d+u)^4-d^4}{u}+(d+u)^4J_d .
$$

It vanishes modulo two for every $d$, including $d=2$ due to the fourth power. The pure start vanishes modulo two for $d\ge2$.

Only unit jumps remain. Set $\alpha_d=d/2^{e(d)}\bmod2$. Substitution gives

$$
 \binom{A_{d+1}}{Z_{d+1}}
 \equiv
 \begin{pmatrix}
 \alpha_d&0\\
 \alpha_d&\alpha_d+\mathbf1_{2^s\mid d}X
 \end{pmatrix}
 \binom{A_d}{Z_d}
 \pmod2,\qquad
 \binom{A_1}{Z_1}\equiv\binom10 .
$$

The $2^s-1$ consecutive nonmultiples in each block add the first component once to the second. At a multiple $d=i2^s$, the matrix is $\left(\begin{smallmatrix}i&0\\i&i+X\end{smallmatrix}\right)$. Combining that jump with the following $2^s-1$ jumps cancels the off-diagonal entry. Thus

$$
 Z_{2^s}\equiv1,\qquad Z_N\equiv\prod_{i=1}^{h-1}(X+i)\pmod2 .
$$

Finally the endpoint equation (1) of [the preceding note](v2.md) gives

$$
 (1+u)V_N(1+u)-V_N(1)
 =(-1)^{N+1}\frac{2^{R(N)}u Z_N}{N+1+u}.
$$

The denominator reduces to one. Substitution proves the claimed formula.

## What would be required of an exact zero?

For $a=\nu_2(m)\ge1$ write $m=2^a H$ with $H$ odd. If $L_m=0$, the full-scale reduction gives exactly $(H+1)/2$ roots with $v(t-1)>a$ counted with multiplicity over the algebraic closure of $\mathbb Q_2$, including any root at $1$. In particular $H=1$ is impossible, by the forced double root at $1$. For $H\ge3$ the count already allows multiplicity two. Additional control of the constant term or of higher precision in the final disk is needed.

