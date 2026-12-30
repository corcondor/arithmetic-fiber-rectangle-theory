# A marked reflection, the third coefficient and a degree-two quotient

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. Unrefereed.

## 1. What is held fixed

Use the [velocity coordinates](../ninth/trajectory.md) $x=r^2$, $v=dr/du=-W(x)$ and $a=ur$. The original equation gives $u r''=2a(1-a)$. Retain the coordinate origin $a=0$, the equilibrium $a=1$, and the linear restoring coefficient $2$ at that equilibrium. **Every** polynomial force of degree at most two with the last two conditions has the form

$$
 u r''=Q_\kappa(a)=-2(a-1)-2\kappa(a-1)^2.
$$

The original force has $\kappa=1$. The perturbations are used to compare calculations in these coordinates. They have not been derived from a family of spin models. The symbol $\kappa$ here is a shape parameter, independent of the time scaling in [the earlier counterexample](../ninth/period.md).

For each shape, keep the [triangular recipe](../seventh/deformation.md) for the scalar. Given the new velocity series, set

$$
 D=x\partial_x,\quad B=(W\partial_x)^3W,\quad
 P=D+2\partial_x(W^3\partial_x D),\qquad
 \mathcal L(\kappa)=16[x^3](P-2)(P-1)B .
$$

Only at the original point do we identify this scalar with the original $L_{G_3}$. The frozen potential, with its additive constant chosen to make the minimum zero, is

$$
 V_\kappa(a)=(a-1)^2+\tfrac{2\kappa}3(a-1)^3,\qquad -V_\kappa'=Q_\kappa .
$$

The unique affine reflection exchanging the two marked coordinates is $a\mapsto1-a$. Its fixed coordinate is $1/2$. With $b=uv$, take the frozen level through $(1/2,0)$ and define

$$
 F_\kappa(a,b)=b^2/2+V_\kappa(a)-V_\kappa(1/2),\qquad
 \rho(a,b)=(1-a,ib).
$$

These choices do not use any value of $\mathcal L$. At $\kappa=1$ this is the original level $h=-1/6$ before adding $1/3$ to the potential. For other shapes the mark is fixed in the original coordinates. Recentring at each potential's moving inflection point instead would produce an order-four symmetry for every cubic.

## 2. An identity on the whole phase plane

Write $C=(\mathcal L(0)+\mathcal L(2))/2$. The endpoints are used for polynomial evaluation only. They do not have smooth marked elliptic fibers.

**Theorem.** For all $\kappa$ there is a polynomial identity

$$
 \boxed{(\mathcal L(\kappa)-C)(a-1/2)^2
       =1920\big(F_\kappa\circ\rho+F_\kappa\big).} \tag{1}
$$

For real $0<\kappa<2$, the following are equivalent.

* $\rho$ preserves the marked frozen curve.
* The elliptic curve obtained by quotienting by the marked point of order two is isomorphic over $\mathbb C$ to the original curve.
* The curve has $j=1728$.
* $\mathcal L(\kappa)=C$, where $C=(5568-2112)/2=1728$.

**Derivation of (1).** In formal series at infinity use $s=u^{-2}$ and $a=1+\alpha s+\beta s^2+\cdots$. Since $r=a/u$, the first two terms of $ur''$ are $2s+12\alpha s^2$. Equating coefficients on both sides gives $\alpha=-1,\ \beta=6-\kappa$. Uniqueness at arbitrary order follows because the coefficient of the new unknown on the right is $-2$ and the left involves only earlier terms. Eliminating $s$ in

$$
 x=s a^2,\qquad W=s(a+2sa')
$$

gives $W=x-x^2+w x^3+\cdots$, where $w=3\beta-5=13-3\kappa$. In the basis $x,x^2,x^3$ modulo degree four the seed and triangular operator are

$$
 B=(1,-15,50+40w)^\mathsf T,\qquad
 P=\begin{pmatrix}1&0&0\\6&2&0\\-24&32&3\end{pmatrix}.
$$

Thus $\mathcal L$ is affine in $\kappa$. Compute it at the two endpoints without evaluating it at the point under investigation.

| $\kappa$ | $w$ | $[x^3]B$ | $[x^3](P-1)B$ | $[x^3](P-2)(P-1)B$ | $\mathcal L$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 13 | 570 | 636 | 348 | 5568 |
| 2 | 7 | 330 | 156 | −132 | −2112 |

This gives $\mathcal L-C=3840(1-\kappa)$. Independently, reflection removes the linear and cubic Taylor terms about the midpoint, and multiplication of $b$ by $i$ cancels the kinetic term. Hence

$$
 F_\kappa\circ\rho+F_\kappa
  =V_\kappa''(1/2)(a-1/2)^2
  =2(1-\kappa)(a-1/2)^2 .
$$

This proves (1). All complex $a$ occur on the affine curve, so preservation by $\rho$ is equivalent to vanishing of the coefficient of $(a-1/2)^2$. When the curve is smooth, $\rho$ fixes infinity and squares to the group inverse. It realizes multiplication by a square root of $-1$.

## 3. Intrinsic test using the marked quotient

Set $t=1-\kappa$. For $|t|<1$ change coordinates by $Z=1+2\kappa(a-1)$ and $Y=\sqrt{-6}\,\kappa b$. Then $F_\kappa=0$ becomes

$$
 E_t:\qquad Y^2=Z^3-3Z-(t^3-3t).
$$

Its marked point is $(t,0)$. The remaining roots are $r_\pm=(-t\pm\sqrt{12-3t^2})/2$ with $r_-<t<r_+$. In particular the cubic is nonsingular. On shifting to $X=Z-t$ it becomes $Y^2=X(X^2+pX+q)$ for $p=3t,\ q=3(t^2-1)$. The quotient by $(0,0)$ has coefficients $p'=-2p,\ q'=p^2-4q$. Indeed the map

$$
 X'=X+p+q/X,\qquad Y'=Y(1-q/X^2)
$$

satisfies the target equation by substitution. Its generic degree is two. The two points over infinity are infinity and $(0,0)$, and the map is invariant under translation by $(0,0)$, which sends $(X,Y)$ to $(q/X,-qY/X^2)$.

For either model use $j=256(p^2-3q)^3/(q^2(p^2-4q))$, obtained by eliminating the square term in $X$. One obtains

$$
 j=\frac{6912}{(4-t^2)(1-t^2)^2},\qquad
 j'=\frac{432(4-5t^2)^3}{(4-t^2)^2(1-t^2)}.
$$

Writing $d=t^2$ yields

$$
 j-j'=\frac{432d(8-5d)(25d^2-45d+36)}{(4-d)^2(1-d)^2}.
$$

The quadratic has negative discriminant. Thus $j=j'$ implies $t=0$, which is also the unique point with $j=1728$ in this interval. Conversely at $t=0$ the source has $Y^2=X^3-3X$ and the quotient $Y'^2=X'^3+12X'$. They are isomorphic by scaling $(X,Y)\mapsto(c^2X,c^3Y)$ with $c=1+i$. The endomorphism $1+\rho$ has precisely this marked kernel. This finishes the equivalences. They concern this particular quotient, not every possible isogeny or every imaginary quadratic order.

## 4. Period interpretation

The ordered branch points give

$$
 \lambda=\frac{t-r_-}{r_+-r_-}
     =\frac12+\frac{3t}{2\sqrt{12-3t^2}},\quad
 t=\frac{2\lambda-1}{\sqrt{1-\lambda+\lambda^2}}.
$$

Taking $K(k)=\int_0^{\pi/2}(1-k^2\sin^2\theta)^{-1/2}d\theta$ with modulus $k$, let $\tau=iK(\sqrt{1-\lambda})/K(\sqrt\lambda)$. The change $X=(Z-r_-)/(r_+-r_-)$ gives the Legendre cubic with roots $0,\lambda,1$. The intervals $(0,\lambda)$ and $(\lambda,1)$ give the two complete integrals up to their common scale and the factor $i$. The substitutions are $X=\lambda\sin^2\theta$ and $X=1-(1-\lambda)\sin^2\theta$. In this choice of periods $\lambda=\lambda(\tau)$ by [DLMF §20.9, equations 1 and 2](https://dlmf.nist.gov/20.9) and [§23.15, equation 6](https://dlmf.nist.gov/23.15#E6). Therefore

$$
 \boxed{\mathcal L(\kappa)=C+3840
 \frac{2\lambda(\tau)-1}{\sqrt{1-\lambda(\tau)+\lambda(\tau)^2}}.}
$$

The positive square root is used on $0<\lambda<1$. The shape reflection $\kappa\mapsto2-\kappa$ sends $\lambda$ to $1-\lambda$ and $\tau$ to $-1/\tau$. It reverses the sign of $\mathcal L-C$. The unique fixed ratio is $\tau=i$. The two sides of the reflection have the same unmarked $j$ but opposite deviations from $C$. This is an identity along the specified real family, not a claim that the divergent series $W$ is a modular function.

## 5. Scope of the implication

The numerical scale $C$ comes from the triangular extraction and its independently evaluated boundary values. The marked symmetry forces the deviation from this scale to vanish. The curve alone does not determine the normalization of the Lie generators. Changing their scales, the linear stiffness, the observable, or the rule for following the marked level need not preserve (1). In particular the statement does not deduce an absolute Lie coefficient from an arbitrary unmarked CM curve or establish a general physical equivalence.

[Exact checks](marked.py) evaluate the formal jets, the phase-plane identity, the quotient formula and the branch parameter. [Output](marked.txt).
