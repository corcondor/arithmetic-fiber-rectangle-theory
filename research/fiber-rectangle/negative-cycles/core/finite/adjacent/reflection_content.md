# Arithmetic of the reflection difference

This note continues Yuta Shibahara's Hamming-distance and equal-weight question. ChatGPT developed the following proof and checks. Unrefereed.

Use $P_m=(-1)^{m+1}V_m$, $d=2m-1$, $c'=1-m-c$, $Y=(c-1)(c+m)$, and $E_m,T_m$ from [trace reciprocity](reflection.md). For a prime $p$ the $p$-adic content valuation of a polynomial is the minimum valuation of its coefficients. We assume $m\ge2$.

**Theorem.** The reflection polynomial $T_m$ is coefficientwise even if and only if $m\equiv1\bmod4$. For $m\equiv0,1\bmod3$ its 3-adic content valuation is exactly $\lfloor(m-1)/3\rfloor$.

In particular, put

$$
 b_m=2^{\mathbf 1_{m\equiv1\bmod4}}\,
     3^{\mathbf 1_{m\not\equiv2\bmod3}\lfloor(m-1)/3\rfloor}.
$$

The following integer congruences hold simultaneously.

$$
\begin{aligned}
 P_m(-m)&\equiv 3a_m &&\pmod{d(m+1)^2\, b_m/\gcd(m,b_m)},\\
 P_m(1-m)&\equiv a_m &&\pmod{d m\,b_m},\\
 (m+1)P_m(-m-1)&\equiv 2(m+2)P_m(2)-(m+3)a_m
        &&\pmod{d(m+2)(m+3)b_m}.
\end{aligned}
$$

These follow by inserting $b_m\mid T_m$ into the exact equations of [§3](reflection.md). In the first line $m$ can share factors with $b_m$, which is why that line uses a gcd. No extra claim about the fourth congruence there is needed.

## 1. The complete reduction modulo two

Let $\Psi_m(c)=(cP_m(c)-a_m)/(c-1)$. Bars mean reduction modulo two. We use the [dyadic formula](../equalmark/v2.md), where the multiplier in increasing the depth by two is $c^4+c$.

For $m=2r$ we have $Y=c^2+c$ in the residue field. Then

$$
 \bar\Psi_{2r}=
 Y^{r-1}(Y+1)^{r-1}\big(Y^2+Y+1+cY\big),
 \qquad
 \boxed{\bar T_{2r}=Y^r(Y+1)^{r-1}.}
$$

For $r=1$ the formula follows from $\bar P_2=c^4$ and $\bar a_2=1$. For $r=2$ the dyadic formula gives
$\bar\Psi_4=c(1+c^3)(1+c^5)/(c+1)$.
Use $1+c^3=(c+1)(Y+1)$ and $(1+c^5)/(c+1)=Y^2+Y+1+cY$. At each subsequent step $\bar a_{2r}=0$ and $c^4+c=Y(Y+1)$, proving the formula.

For $m=2r+1$ with $r\ge1$ we have $Y=c^2+1$. Since $\bar a_m=0$, the same dyadic theorem gives

$$
 \bar\Psi_{2r+1}=Y(c^4+c)^r=Y\big((Y+1)^2+c\big)^r.
$$

The square of the factor in parentheses is $Y^4+Y$, so

$$
 \boxed{
 \bar T_{2r+1}=
 \begin{cases}
  0 & r\text{ even},\\
  Y(Y^4+Y)^{(r-1)/2} & r\text{ odd}.
 \end{cases}}
$$

Here the coefficient of $c$ over $\mathbb F_2[Y]$ is unique even when $Y=c^2+1$, by the distinct parity of the two leading degrees. This proves the parity assertion.

## 2. Exact ternary content off the reflected congruence class

Put $e=\lfloor(m-1)/3\rfloor$ and suppose $m\equiv0,1\bmod3$. In this section bars mean reduction modulo three. By [the ternary content theorem](../equalmark/weighted3.md), $U_m=V_m/3^e$ is integral with nonzero reduction, and $\bar U_m(1)=0$. Hence $\Psi_m/3^e$ is integral by monic division and reduces to

$$
 Z_m(c)=(-1)^{m+1}\frac{c}{c-1}\bar U_m(c).
$$

The decomposition over $\mathbb Z[Y]$ preserves divisibility by $3^e$, since it uses $c^2=Y-(m-1)c+m$. Also $3\nmid d$. Thus $T_m$ is divisible by $3^e$. To prove exactness we show $Z_m(c)\ne Z_m(c')$. Their difference is precisely the reduction of $d(2c+m-1)T_m(Y)/3^e$.

For $m\equiv0\bmod3$ the reflection interchanges 0 and 1. At $m=3$, the orders of $Z_3$ at these points are 1 and 2. On raising $m$ by three, the three periodic multipliers $M_3,M_6,M_0$ of the ternary theorem have orders $(0,0),(0,0),(1,1)$ there, respectively. Thus the two orders stay distinct.

For $m\equiv1\bmod3$ the reflection interchanges 1 and $-1$. At $m=4$, the orders of $Z_4$ there are 2 and 3. The three multipliers $M_4,M_7,M_1$ have orders $(0,0),(0,2),(2,0)$ there. The two orders always differ by an odd number.

This proves exactness on both classes. For $m\equiv2\bmod3$ the factor $d$ itself is divisible by three. Comparing the reduction of $\Psi_m/3^e$ to its reflection does not give the same argument in that class. The theorem makes no assertion of nonvanishing of the original diagonal at all depths.
