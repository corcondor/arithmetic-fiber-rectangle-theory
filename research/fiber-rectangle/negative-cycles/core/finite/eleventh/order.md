# How much of the two marked germs is necessary?

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Use equations (1)–(3) of [the modular construction](modular.md), in particular the two-index convention for $H_{n,m}$. All identities in this note are universal polynomial identities in the derivatives of $Q=f''/f'$. They are independent of the interpolation at the prime 11.

**Theorem.** For all $r\ge4$ the coefficient of $Q^{(r-2)}$ in $\mathcal P_r$ vanishes. For all $r\ge5$,
$$
 \boxed{[Q\,Q^{(r-3)}]\mathcal P_r
 =-\frac{6(3r-4)}{r}(r+1)!(r-1)!.}
 \tag{1}
$$
Consequently the order of the highest derivative is exactly $r-3$ for $r\ge5$. A marked jet through $h^{r-2}$ suffices and, on arbitrary profiles with $Q\ne0$, is necessary in the sense that the shorter jet does not determine the answer. The smaller depths $2,3,4$ require degrees $1,2,1$ respectively. The universal differential polynomial is nonzero at **each** depth. Cancellation among distinct monomials at the single prescribed profile is a separate problem.

## 1. Linear terms

Put $c_m=(-1)^{m-1}m!(m-2)!$ for $m\ge2$. From (2) of the modular construction the coefficient of $Q^{(m-2)}$ in $G_m$ is $c_m$. Indeed $G_2=-2Q$ and only a length-one partner can contribute to a linear derivative term for $m\ge3$, giving the factor $1-(m-1)^2$. Divide the corresponding coefficient in $H_{n,m}$ by $c_m$ and call it $a_{n,m}$. Then
$$
 a_{1,m}=m^4,\qquad
 a_{2,m}=(m^2-1)(2m-1),\qquad
 a_{3,m}=2(m^2-1),\qquad
 a_{n,m}=0\quad(n\ge4).
$$
Each formula is used only for $m\ge n$ and $m\ge2$. In detail $a_{2,2}=9$. For $m\ge3$ and $n\ge2$ the same length-one terms give
$$
 a_{n,m}=a_{n-1,m}+A a_{n-1,m-1}+D,\quad
 v_m=\frac{c_{m-1}}{c_m}=-\frac1{m(m-2)},\quad
 A=(m^2-1)v_m,\quad D=\mathbf1_{n=2}(1-2m)v_m.
$$
Substitution gives the four formulas. Weight $m-1$ rules out any nonlinear term containing $Q^{(m-2)}$.

## 2. Extracting exactly one undifferentiated factor

Substitute $Q(z)=u+v\exp(z)$ in the ring with $u^2=v^2=0$. At $z=0$, every positive derivative of $Q$ becomes $v$. For $m\ge4$ extracting $uv$ thus extracts exactly the coefficient of $Q Q^{(m-3)}$ by weight. Define, at zero,
$$
 K_m=[uv]G_m/c_m,\qquad B_{n,m}=[uv]H_{n,m}/c_m,\qquad
 T_{n,m}=B_{n,m}-a_{n,m}K_m.
$$
In this notation $[uv]$ acts after the indicated substitution. Differentiation preserves the $v$ and $uv$ coefficients and kills the $u$ coefficient. In particular the method automatically includes the factor two for a square at $m=3$.

Here are details of the low-row computation to make the rational identities reproducible. For $m\ge4$ put $w=v_m v_{m-1}$. Then
$$
 R_m=K_m-K_{m-1}
 =-2(1+(m-1)^3)v_m+4(m-2)((m-2)^2-4)w .
$$
In the first recursion of (2), the derivative terms with a length-one partner give $K_{m-1}$. The explicit $Q$ term has the two possible length-one partners, giving the first term on the right. For the remaining derivative terms, the factor contributing $u$ must have length two with coefficient $c_2=-2$. Inserting $i=2$ and $l=2$ into the two differentiated products gives the second term, including when the two lengths coincide.

For $n=2,3,4$ and $m\ge n+2$ let $b=a_{n-1,m-1}$, $d=a_{n-1,m-2}$, and $C_n=16(m-2),9,0$ respectively. Using $A,D$ above yields
$$
 \begin{aligned}
 T_{n,m}={}&T_{n-1,m}+A T_{n-1,m-1}-(A b+D)R_m\\
 &+2v_m\big((m^3-1)b+\mathbf1_{n=2}(m^3-(m-1)^3)\big)\\
 &-4w\big((m-n)(m^2-4)d+(4-4m)C_n\big).
 \end{aligned}
$$
For the first line use the two endpoint terms of the derivative part and subtract $a_{n,m}K_m$. The next line comes from the explicit $Q$. In the last line, $l=2$ contributes $\binom{m-n}{1}=m-n$ with $c_2$. The $i=2$ term has factor $\binom{m-n}{3-n}a_{n-1,2}$, zero if inadmissible, explaining all three $C_n$. All other products have zero mixed coefficient.

Starting with $T_{1,m}=0$, direct substitution and cancellation give
$$
 \begin{aligned}
 T_{2,m}&=-2(m^4-2m^3-6m^2+11m+38),\\
 T_{3,m}&=-4(2m^5-7m^4-3m^3+19m^2+m-36)/(m(m-2)),\\
 T_{4,m}/(m^2-1)&=-12-\frac{144}{m(m-1)(m-2)(m-3)}.
 \end{aligned}
$$
These hold for $m\ge n+2$ in the respective rows. At $m=4,5$ direct substitution in (2) gives $B_{4,4}=0,\ B_{4,5}=-1584/5$. Thus for $U_{n,m}=B_{n,m}/(m^2-1)$,
$$
 U_{4,m}=-12-24\int_0^1 t^{m-4}(1-t)^3\,dt+18\,\mathbf1_{m=4}
 \qquad(m\ge4).
$$

## 3. Propagation to arbitrary depth

For $n\ge5$ the previous $H$ row has zero constant and linear parts. The only mixed term in the sum comes from differentiating that row with $l=1$. As $A=-(m^2-1)/((m-1)^2-1)$, this reduces to
$$
 U_{n,m}=U_{n-1,m}-U_{n-1,m-1}.
$$
Take $r-4$ backward differences of the preceding integral formula at $m=r$. The constant vanishes. The monomial $t^{m-4}$ yields $(t-1)^{r-4}$ and the boundary term yields $18(-1)^{r-4}$. Hence
$$
 U_{r,r}=(-1)^r(18-24/r),\qquad r\ge5.
$$
Multiplication by $c_r(r^2-1)$ proves (1).

Finally the highest derivative occurs only linearly with the displayed coefficient times $Q$ by weight. The triangular inverse (3) has nonzero diagonal, and $Q^{(r-3)}$ depends on $f_{r-1}$ with coefficient $(r-1)!$. Varying $f_{r-1}$ while fixing all lower coefficients therefore changes $\mathcal P_r$ when $Q\ne0$ and leaves both marked jets through degree $r-3$ unchanged. This proves sharpness. For $r=4$ the additional cancellation follows directly from $\mathcal P_4=18000Q^3$.

[Exact differential polynomial calculation](jets.py) checks the linear and mixed coefficients through $r=18$. The proof uses rational identities and finite differences for arbitrary $r$.
