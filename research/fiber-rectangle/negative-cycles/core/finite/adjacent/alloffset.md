# Ternary divisibility for every offset and exact content of the reflection

Yuta Shibahara proposed the Hamming-distance approach and the equal-mark problem. ChatGPT developed the proof and verification script. Unrefereed.

Use the notation of [trace reciprocity](reflection.md) and of [the two-parameter tower](../equalmark/weighted3.md). The offset $b$ and frequency $c$ are independent indeterminates. Put $t=c-1$, $e_m=\lfloor(m-1)/3\rfloor$, $d=2m-1$, and $Y_*=(c-1)(c+m)$. We use $Y_*$ here to distinguish the reflection variable from the moving series $Y$.

**Theorem.** For all $m\ge2$ the entire polynomial $g_m(c,b)$ is divisible coefficientwise by $3^{e_m}$. The minimum 3-adic valuation of the coefficients of $T_m$ in (1) of [trace reciprocity](reflection.md) is exactly $e_m$, including when $3\mid d$. Hence in all three congruences of [the reflection content note](reflection_content.md) one may take

$$
 b_m=2^{\mathbf 1_{m\equiv1\bmod4}}3^{e_m}.
$$

The content concerns the whole reflection polynomial. It does not give an exact valuation at any prescribed argument.

## 1. A gauge for the free offset

Before imposing the physical relation $b=-2t$, use the moving pair $(q_m,v_m)$ in §1 of the tower. In the integral pair $(q_m,w_m)$ of §2, $w_m=h^{-1}v_m$ and $h=Y/x$. Keep the lower diagonal operator $h^{-1}(P_{b/2}-t)h$. The logarithmic derivative $\omega=TY/Y$ is integral over $\mathbb Z[c,b]$ by the identical recursion in §2 with arbitrary $b$. All other entries and the initial column are therefore integral as there. In particular the triangular operator $\mathcal P$ has scalar diagonal $n$ at degree $n$ and the same recursion $F_{m+1}=(\mathcal P-m)F_m$.

Work in characteristic three at $x=z(1+z)^3$. Write $D=z\,d/dz$, $T=(1+z)^{-1}D$, and

$$
 P[j]=D-zD(D-1)(D-j).
$$

This is $P_{j/2}$ in these coordinates. Let $\mathcal R=\mathbb F_3[c,b]((z))$ and adjoin an invertible symbol $Y$ with $TY=\omega Y$. This formal construction only reduces the integral logarithmic derivative. It never reduces the potentially nonintegral coefficients of $Y$. Write $u=(1+z)Y/z$. The equation for the logarithmic derivative gives

$$
 P[b+1]u=t u. \tag{1}
$$

In detail, let $X=z(1+z)^3$, $W=z(1+z)^2$, $J=z$. The left operator on $Y$ with eigenvalue $c$ is
$(1-J)T+2XT^3+(b-1)WT^2-(b-2)TJ$, where the last term is multiplication by $-(b-2)(TJ)$. Substituting $Y=zu/(1+z)$ gives $z(P[b+1]+1)u/(1+z)$. The certificate below also verifies this operator identity.

## 2. A cubic identity independent of the offset

With $K=D^3-D$ we have

$$
 P[j]^3-P[j]=K-z^3K^2\big(K-(j^3-j)\big). \tag{2}
$$

Indeed, $[D,zD(D-1)(D-j)]=zD(D-1)(D-j)$, so in cubing the terms containing exactly two copies of the second operator cancel and the terms with one copy reproduce the linear term. The remaining cube uses $\prod_{i=0}^2(D+i-j)=(D-j)^3-(D-j)$.

On $\mathcal R$ the operator $K$ vanishes. It is a derivation on the extended ring, so $K$ and any one of its powers are $\mathcal R$-linear there. The right hand side of (2) is unchanged on passing from $b$ to $b+1$. By (1), on the whole line $u\mathcal R$ it follows that $P[b]^3-P[b]=t^3-t$. Thus $(P[b]-t)^3=P[b]-t$ on this line, and $P[0]^3=P[0]$ on $\mathcal R$.

For completeness the off-diagonal assertion is a bilinear operator identity. Put

$$
 H(f,u)=(2-b)YT^3 f+(4-2b)(TY)T^2 f+(T^2Y)Tf,
 \qquad Y=\frac{z u}{1+z}.
$$

For any such bilinear operator set
$(\mathscr R H)(f,u)=P[b]H(f,u)-H(f,P[b+1]u)$. Then

$$
 H(P[0]^2 f,u)+(\mathscr R H)(P[0] f,u)+(\mathscr R^2 H)(f,u)=H(f,u). \tag{3}
$$

The exact polynomial check of (3) is [alloffset.py](alloffset.py). All operations in $f$ are linear over $\mathbb F_3[c,b]((z^3))$, so it suffices to check $1,z,z^2$. The other input is free. After ordering its derivatives on the right, a differential operator $\sum A_i D^i$ is tested by setting $u=z^\lambda$, removing $z^\lambda$ and retaining $\lambda$ as an indeterminate. This tests every $A_i$, with no eigenfunction restriction. Multiply by $(1+z^3)^4$ to clear the denominators in $H$, which commutes with all derivatives. The certificate uses $\lambda=b^4$ after this substitution. Since the degree in the explicit parameter $b$ is at most three, distinct pairs of exponents of $b,\lambda$ give distinct powers of $b$. Thus this is an injective encoding of the polynomial check. The gauge in §1 is checked by the same method.

Apply (3) with (1), so that $\mathscr R$ acts on the output by $P[b]-t$. These are precisely the off-diagonal terms for cubing the pair $(q_m,v_m)$. Conjugate the second component back by $h=Y/x$, which spans $u\mathcal R$, to get

$$
 \mathcal P^3-\mathcal P=0\bmod3
$$

in the integral moving coordinates with **both** parameters free.

## 3. From the operator to the reflection

The three-step and nine-step argument in [§4 of the tower](../equalmark/weighted3.md) now applies over $\mathbb Z[c,b]$. Indeed its inputs are integrality, the cubic identity, scalar diagonal $n$, and commutation with $x^9$ modulo nine. The last property follows here too from $T(x^9)=9(W/x)x^9$. It gives the divisibility for $g_m$. The upper component $a_m/3^{e_m}$ vanishes modulo three for $m\ge2$ by that same argument. Hence, writing $G_m^*=\overline{g_m/3^{e_m}}$, for some polynomials $N_r$ over $\mathbb F_3$ we have

$$
 G_{m+9}^*(c,b)=N_{m\bmod9}(c,b)G_m^*(c,b),\qquad m\ge2. \tag{4}
$$

Each $N_r(c,2-2c)$ is nonzero. Indeed $G_m^*(c,2-2c)=(-1)^{m+1}c(c+m)\bar U_m(c)$ is nonzero at every depth by the physical ternary theorem, with $U_m=V_m/3^{e_m}$.

It remains to treat $m\equiv2\bmod3$ in the reflection theorem, since the other classes were proved in [the reflection content note](reflection_content.md). By the reflection identity and $b_0=2-2c$,

$$
 dY_*(2c+m-1)T_m(Y_*)
   =g_m(c,b_0)-g_m(c,b_0-d).
$$

Divide by $d3^{e_m}$ by polynomial differencing in the second argument. The result is integral. Since $Y_*(2c+m-1)$ has leading coefficient two, comparison of highest coefficients gives integrality at three of $T_m/3^{e_m}$. As $3\mid d$ we obtain

$$
 Y_*(2c+m-1)\overline{(T_m/3^{e_m})}(Y_*)=
 (\partial_b G_m^*)(c,2-2c).
$$

Three applications of (4) multiply $G_m^*$ by $N_{m\bmod9}^3$, whose derivative is zero. The displayed derivative therefore stays nonzero under $m\mapsto m+27$ once nonzero. The certificate verifies the nine starting depths $2,5,\ldots,26$ by interpolating $g_m(c,b_0+3)-g_m(c,b_0)$ and dividing by $3^{e_m+1}$ before reduction. As a polynomial of $c$ this has degree at most $2m+2$ by the fixed-exponent bound of [trace reciprocity, §4](reflection.md), here at $q=3$ and $q=0$. Its reduction is the desired derivative. This finite check proves the assertion at all depths in this class.

Run Python 3.10+ without optimization.

~~~sh
python3 -B alloffset.py | diff -u alloffset.txt -
~~~

