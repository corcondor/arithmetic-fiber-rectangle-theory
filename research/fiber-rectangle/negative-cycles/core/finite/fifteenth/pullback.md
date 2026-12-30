# The two inverse coefficients pick out the prime ideal above 41

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

The differential equation supplies a distinguished variable $x$, and the frozen cubic supplies two parameters near its cusp. We compare their inverse series in $y=x/288$. This gives an exact ideal identity **for the specified field**. It determines an orientation once the sign of $\sqrt{-32231}$ is fixed. It also admits a concrete test at the next 41-adic digit.

## 1. From the actual differential equation to two parameters

Write $D=x\,d/dx$ and
$$
 W=x+W^2W'-2xW(WW')',\quad W(0)=0,\qquad
 a=1-WW',\quad h=\frac{a^2 W^2}{2x}-a^2+\frac23a^3,\quad A=1+6h.
$$
These are the [Newton variables](../ninth/curvature.md) on the distinguished formal trajectory. At each position the invariant of the frozen cubic is $J=1728/(1-A^2)$. Put
$$
 y=x/288,\quad z=(1+A)/2,\qquad
 j(q)=q^{-1}+744+196884q+\cdots=J,\qquad
 X=\frac1{J-1728}.
$$
Thus $q$ means the local inverse of the classical $j$ at this $J$. The reciprocal $X$ uses the square-lattice level of the same family. We distinguish the original variable $x$ from this capital $X$. Series comparisons at the cusp are formal. Freezing the cubic parameter does not identify auxiliary time with a physical time variable.

Direct expansion gives
$$
 \begin{aligned}
 W&=x-x^2+10x^3+O(x^4),\\
 A&=-1+3x-6x^2+56x^3+O(x^4),\\
 J&=288/x+1008-3576x+O(x^2)
   =y^{-1}+1008-1029888y+O(y^2).
 \end{aligned}
$$
Since $1/J$ starts with $y$, both $q(y)$ and $X(y)$ start with $y$. All these parameter changes and their inverses are integral outside 2 and 3, by the integral recursion for $W$, the Laurent expansion of $j$ and triangular series reversion with linear coefficient 1. Write $y_q(q)$ and $y_X(X)$ for the two inverse series. Equating constant terms and then the linear term in $j(q)=J$ gives
$$
 \boxed{\begin{aligned}
 y_q(q)&=q+264q^2-1157076q^3+O(q^4),\\
 y_X(X)&=X-720X^2+O(X^3).
 \end{aligned}} \tag{1}
$$
In particular $c_q=[q^2]y_q=1008-744$ and $c_X=[X^2]y_X=1008-1728$. The two numbers come from the same constant term 1008. Their difference is independent of this term.

## 2. A precise ideal identity

Fix the quadratic sign from [the preceding field computation](../fourteenth/fields41.md),
$$
 \chi(n)=\left(\frac n{167}\right)\left(\frac n{193}\right),\quad
 K_0=\mathbb Q(\sqrt{-32231}),\quad
 \omega=\frac{1+\sqrt{-32231}}2,\quad g(T)=T^2-T+8058 .
$$
Let $\mathcal O=\mathbb Z[\omega]$. For an ideal $I$, $I:6^\infty$ denotes the ideal of elements $b$ of $\mathcal O$ for which $6^k b\in I$ for some $k\ge0$. This contracts the ideal back from $\mathcal O[1/6]$. With $V=E_4^2/E_6$, the two identities are
$$
 \boxed{\begin{aligned}
 c_q-c_X&=[q]V=984=24\cdot41,\\
 (\omega-c_q,\omega-c_X):6^\infty&=(41,\omega-18).
 \end{aligned}} \tag{2}
$$
The ideal on the right generates the ideal class group of order $242=2\cdot11^2$, by the [reduced-form certificate](../fourteenth/fields41.md). This last assertion is in the original ring $\mathcal O$, using the contracted ideal.

**Proof.** $X(q)=q+984q^2+\cdots$ gives the first identity by $\Theta\log X=V$, where $\Theta=q\,d/dq$. For the second take the quotient by both generators. Setting $\omega=c_q$ first gives
$$
 \mathcal O/(\omega-c_q,\omega-c_X)
 \simeq\mathbb Z/(c_q-c_X,g(c_q))
 =\mathbb Z/\gcd(984,77490)\mathbb Z=\mathbb Z/246\mathbb Z .
$$
Removing the 2 and 3 parts leaves order 41. The images $264\equiv-720\equiv18\bmod41$ select the root 18 rather than 24. In particular $g(18)=41\cdot204$. This proves (2).

**Scope of the identity.** For another negative fundamental discriminant $d\equiv1\bmod4$ the same calculation selects a prime above 41 exactly when
$$
 d\equiv(2\cdot18-1)^2\equiv36\pmod{41}.
$$
It therefore cannot alone choose the original field. Even in the same field, a reparametrization $\widetilde y=y+c y^2+\cdots$ adds $c$ to both coefficients of (1). The difference 984 survives, but the common root changes. At 41 it still satisfies $g$ only for $c\equiv0,6$, and the latter picks the conjugate prime. Thus the orientation uses $x=\rho^2$ and its pure scaling $y=x/288$, with no nonlinear reparametrization.

## 3. What happens one digit further?

The formal series here converge at every $q\in41\mathbb Z_{41}$ by integrality. In this disc $X(q)=q$ has a single **nonzero** solution $q_*$, with
$$
 q_*/41\equiv12\bmod41.
$$
Indeed $(X(q)-q)/q^2=984+(984^2-196884)q+\cdots$ has constant term $24\cdot41$ and linear term $-2\bmod41$. The divided difference is a unit on the disc, so digit lifting gives the unique root. At this collision $y_q(q_*)=y_X(q_*)$. Set $c_*=(y_q(q_*)-q_*)/q_*^2$. Then
$$
 c_*\equiv18\bmod41,\qquad
 \boxed{\quad g(c_*)/41\equiv18\bmod41.\quad} \tag{3}
$$
In fact $(c_*-264)/41\equiv12(-1157076)\equiv25\bmod41$. Now $g(264)/41=1890$ and $g'(264)\equiv35\bmod41$ give (3). The direct fixed-point lift thus fails to give a root modulo $41^2$. The Hensel lift of the ideal root and this analytic fixed-point quotient are different objects.

### Which conjugate passes the actual residue test?

The generator enters the residue restriction with the shifted sign $c=-(m+1)$. This shift tests the simple root $-1$ of $f(m)=2m^2(m+1)$, while the [previous quadratic condition](../fourteenth/branch41.md) tests $m-1$. For $g(c)=0\bmod41$ the two tests give

| $c$ | $m=-1-c\bmod41$ | $(\frac{m-1}{41})$ | $\delta_1(41,m)=0$ |
|---:|---:|---:|---|
|18|22|$+1$|yes|
|24|16|$-1$|no|

The symbols are opposite since $N(\omega+2)=8064=2^7\,3^2\,7$ is a nonsquare modulo 41, and $21=12^2\bmod41$. The last column uses the original ODE, checked by integration-free coefficient arithmetic. In particular the prime selected in (2) is exactly the unique prime above 41 for which $-\omega-2$ is a square in the residue field. The assertion compares the two roots. It does not say that every hypothetical zero must have $g(-1-m)=0\bmod41$.

### The two exceptional branches through the cube of 41

Put $p=41$. On either residue $r=22,38$ any integer zero requires $m=r+p(1+2T)$. By the [offset proof](../thirteenth/slopes.md) there is a restricted integral series $F(T)$ for this progression with the same nonnegative integer zeros and a unique $41$-adic root. Its reduction is given in [the previous table](../fourteenth/branch41.md). Denote the resulting $41$-adic index $r+p(1+2T_{\rm root})$ by $m_r$. We get the following additional digit.

| $r$ | $\bar F$ | $T_0$ | $F(T_0)/41\bmod41$ | $T_{\rm root}\bmod1681$ | $m_r\bmod68921$ |
|---:|---|---:|---:|---:|---:|
|22|$7+19T$|32|25|155|12773|
|38|$26+10T$|22|20|1621|64080|

For reproducibility the two quotients in column four were computed at $m=2687,1883$ by the [reversed triangular equation](../thirteenth/reductions.py) with its scaling extended across $p^2$. Write $v_i=\nu_p(i!)$, $a=v_{m-1}-T_0$. Work modulo $p^{a+2}$. For $j<m$ store $Z_j=p^{v_j} z_j$, with $Z_0=1$. The exact recursion modulo this power is
$$
 Z_j=\frac{f(m-j)}{j/p^{\nu_p(j)}}\sum_{i<j}p^{v_{j-1}-v_i}Z_i k_{j-i}.
$$
With $\beta=(W^2(WW')'-(WW')^2/2)/x$ as in the offset proof, the integer residue $Y=\sum_{i<m}p^{v_{m-1}-v_i}Z_i[x^{m-i}]\beta$ represents $p^{v_{m-1}}S_m/(m+1)$. The offset formula $F(T_0)=p^{T_0}T_0!\sigma^{-T_0}S_m/(m+1)$ gives
$$
 \frac{F(T_0)}p\equiv T_0!\,(f(r)\delta_2/2)^{-T_0}\frac{Y}{p^{a+1}}\pmod p .
$$
Divisibility of $Y$ by $p^{a+1}$ is checked. Then $T_{\rm root}\equiv T_0-F(T_0)/\bar F'\bmod p^2$ since $F$ is a restricted integral series and its derivative reduces to a unit. This also sharpens the [previous necessary condition](../fourteenth/branch41.md) for an ordinary nonnegative integer $\alpha$ by substituting $m=17+22\alpha$:
$$
 \boxed{\alpha\equiv16,29\bmod41\quad\text{or}\quad
 \alpha\equiv25642,43638\bmod68921.}
$$
These congruences do not apply to a general $11$-adic integer.

Finally let $\rho_{41}$ be the Hensel lift of 18 as a root of $g$ in $\mathbb Z_{41}$. Direct substitution gives $\rho_{41}\equiv13179\bmod41^3$. From the table, $m_{22}+1+\rho_{41}\equiv738=18\cdot41\bmod41^2$, so even the actual lifted multiplier branch ceases to equal the negated, shifted ideal root. In comparison with the fixed-point defect in (3) the agreement lasts one further digit:
$$
 m_{22}+1+\rho_{41}-g(c_*)\equiv-4\cdot41^2\bmod41^3 .
$$
Indeed $q_*\equiv2671601,\ c_*\equiv1732719\bmod41^4$ by series substitution and the unit derivative, giving $g(c_*)\equiv32677\bmod41^3$. This documents a finite congruence and its exact stopping point.


## 4. A differential identity valid in every order

The local equality in (2) has a differential source. The ODE gives $2Da=a-x/W$. Differentiating $h$ then yields
$$
 Dh=a(2DW-W)/2,\qquad
 \Gamma=\frac{Dz}{z(1-z)}=\frac{6a(2DW-W)}{1-A^2}.
$$
Use $F(z)={}_2F_1(1/6,5/6;1;z)$, the [normalized period](../ninth/period.md) of the frozen potential. We obtain
$$
 \boxed{\qquad
 \Lambda:=D\log q=\frac{\Gamma}{F(z)^2},\qquad
 D\log X=-\frac{\Gamma}{A}=\frac{E_4(q)^2}{E_6(q)}\Lambda .
 \qquad} \tag{4}
$$

For details let $R=E_4(q)^{1/4}$ with constant term 1. Then $E_6=(1-2z)R^6$ and $\Theta z=z(1-z)R^2$ since $j=432/(z(1-z))$ and $\Theta\log j=-E_6/E_4$. The [Ramanujan identities](../thirteenth/trace.md) give
$$
 12\Theta R=R(E_2-(1-2z)R^2),\qquad 12\Theta E_2=E_2^2-R^4 .
$$
Applying $\Theta$ to $12z(1-z)R_z=E_2/R-(1-2z)R$ and simplifying gives $(z(1-z)R_z)'=5R/36$ in $z$. The normalized solution is $F(z)$. This proves the first formula. Differentiating $X=z(1-z)/(432(1-2z)^2)$ proves the second.

For $p\ge5$ let $H_p=P_{\lfloor p/6\rfloor}(1-2z)$ be the normalized Legendre polynomial of the frozen Hasse invariant. Modulo $p$, the period has $F(z)=H_p(z)F(z^p)$, so
$$
 \Lambda^{p-1}=\Gamma^{p-1}H_p(z)^2\pmod p.
$$
Indeed $[z^n]F=(6n)!/((3n)!(2n)!n!432^n)$. If $n=pb+d$ with $0\le d<p$, the units digit in the multinomial has a carry whenever $d>p/6$, since $6d/p-\lfloor3d/p\rfloor-\lfloor2d/p\rfloor\ge1$ there. Otherwise the coefficient is the product for $b,d$ modulo $p$ by expanding $(X+Y+Z)^{6n}$ under Frobenius and using $432^p\equiv432$. The truncation through $p-1$ is $H_p$ by the period computation. In particular (4) concerns the singular cusp $A=-1$ and the period along its formal neighborhood, not just the CM value at $A=0$.

## 5. A fixed differential operator detecting the first discrepancy

For fixed $r\ge1$ use $U(x)=U_1(x)$ in [the deformation notation](pencils.md), i.e. the prescribed undeformed nonlinear equation with this $r$. Transport $\Omega=U(x)\,dx/x$ to $S=y,X,q$ by writing $\Omega=B_S(S)\,dS/S$. In particular
$$
 B_q(q)=\left.\frac{F(z)^2}{\Gamma}U(x)\right|_{x=288y_q(q)}.
$$
No truncation depending on $p$ is needed to define this formal series. The fixed operator $\mathcal T_r=(F(z)^2/\Gamma)(D-U)$ has, at every prime $p\ge5$ and $1\le r\le p-2$, the exact scalar defect
$$
 \boxed{\quad
 \mathcal T_r^p-\mathcal T_r
 = \Lambda^{-p} \sum_{i\ge1}\delta_i(p,r)x^{ip}
 \quad\bmod p.} \tag{5}
$$
Here powers mean composition after reduction. In particular its coefficients at $q^p,q^{2p}$ are
$$
 d_1=288\delta_1,\qquad d_2+528d_1,\qquad d_2=288^2\delta_2.
$$
The corresponding pair in the $X$ coordinate for $(D\log X)^{-1}(D-U)$ is $d_1,d_2-1440d_1$. The transition between the second entries is exactly $2\cdot984\,d_1$. Thus 41 is the unique prime above 3 at which the two changes induce *equal linear maps* on the first two discrepancy coordinates. The analogous prime for $q$ compared with $y$ is 11. For $r=1$ the first difference is nonzero at both 11 and 41, so these equalities of the second entries there do not come from vanishing of the first. At any prime with $\delta_1=0$ the three second entries agree automatically.

To prove this, put $\mathcal C_p(\sum b_i S^i)=\sum b_{ip}S^i$ over the prime field. The [logarithmic-derivative proof](../thirteenth/trace.md) applies to either change of variables. Explicitly, $\mathcal C_p$ fixes $d\log x/d\log S$ by removing the initial monomial and expanding the remaining unit as an Euler product. For $p\nmid n$ the product with $x^n$ is an exact derivative divided by $n$ and has zero section. For $n=pj$ the factor $x^n$ passes through the section as $x^j$. This proves
$$
 (\mathcal C_p-I)B_S=(d\log x/d\log S)\sum_{i\ge1}\delta_i x^i.
$$
In $q$, $\mathcal T_r=\Theta-B_q$. By the [rank-one operator identity](../thirteenth/curvature.md) its scalar defect is $((\mathcal C_p-I)B_q)^p$, giving (5). Expansion of the transported differential using (1) gives the two entries. The argument also shows that changing the coordinate cannot remove a simultaneous zero.

## 6. The deformation calculation and 41

In [the new polynomial criterion](pencils.md) let $P(t)$ denote the first coefficient of the minor. Since $P(0)=k_3=33\bmod p$, the ODE numbers satisfy
$$
 \boxed{[q]V=720+8k_3,\qquad
 [q]V\equiv720+32r[t^2]\delta_1(t)\pmod p.}
$$
The factor 8 also follows without using the modular coefficient 984 as input. The expansion of $A$ gives $[y^0]J=1008$ from the ODE. Subtract $[q^0]j=744$ to obtain $c_q=264=8k_3$. In particular the vanishing of the quadratic deformation coefficient is equivalent to the agreement of the first two transport maps for $q,y$.

An independent occurrence of the same integer is visible at depth 3. Let $L_m(t)$ use the original triangular seed and operator on $W_t$. Then
$$
 -[t]L_3(t)/16=2\cdot32\cdot15+24=960+24=[q]E_4^4+[q](E_4^2 E_6)^{-1}=[q]V.
$$
Indeed the seed at degree two is $-15t$, the entry from degree two to three is $32$, and the direct jump from one to three is $-24t$ by [the depth-three matrix](../ninth/grid.md). The two modular values follow from $E_4=1+240q+\cdots$ and $E_6=1-504q+\cdots$. Consequently 41 is exactly the prime above 3 at which $L_3'(0)$ vanishes. This first variation has a formula at every depth $m\ge2$,
$$
 -\frac{L_m'(0)}{L_m(0)}
 =\frac{m-7}4+\frac{3}{2m}+\frac{3m}2\sum_{j=1}^{m-1}\frac1{j^2}.
$$
At zero only the seed at degree 1 followed by unit steps contributes, giving $L_m(0)=4^{m-1}\prod_{i=1}^{m-1}2(i+2)i^2$. In the [left eigenvector formula](../eighth/method.md), a jump skipping degree $j$ omits the denominator $m-j$. At first order the seed at degree 2 thus contributes $15(m-1)/6$ to the negative ratio. For $2\le j<m$, the skip replaces two unit steps by one step with coefficient $-6(j+2)(j-1)^2t$, contributing $3(m-j)/(2j^2(j+1))$. Summation gives the formula. Neither this first variation nor the ideal equality implies that a value at $t=1$ is nonzero for every depth.

[Exact checks](pullback.py) and [output](pullback.txt) test the inverse changes of variable, the ideal and fixed-point calculation, both formulas in (4), Hasse transport, the scalar defect, and the depth variation. Run `python3 -B pullback.py`.
