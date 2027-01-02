# Residues, reflection and the third candidate

Yuta Shibahara (corcondor) and AI, 2 January 2027. Unrefereed. Here $p\ge13$ is prime, $k=\overline{\mathbb F}_p$, $f=\lfloor p/6\rfloor$. A uniformizer has order one. We distinguish the order in $s=1/u$ from that in a local uniformizer $t$.

## 1. The cover and the marked point

On $k(u,\rho,v)$ use the equation of motion

$$
\partial u=1,\qquad \partial\rho=v,\qquad
\partial v=2\rho-2u\rho^2 .
$$

In affine coordinates $(u,R,V)$ let $\mathcal D=\partial_u+V\partial_R+(2R-2uR^2)\partial_V$. Consider the reduced horizontal curves cut out by $\mathcal D^p R=\mathcal D^{p+1}R=0$. The main component is the one containing

$$
\rho=s\sum_{j\ge0}c_j s^{2j},\quad
c_0=1,\qquad c_j=-j(2j-1)c_{j-1}-\sum_{i=1}^{j-1}c_ic_{j-i},\quad v=\partial\rho.
$$

We use the [previous local theorem, pp. 11–17 and 25–31](../branches/branches.pdf) and [proof of the normalizing equation](../theta/extension/uniform/cone/ramification.md). Over infinity the normalized reduced curves together have the zero point (on its own component), the marked unramified point above, and $f$ further points of degree $p$ over the completed base. Their labels are the simple roots $h$ of

$$
H(h)=[X^{p-1}]F_h(X)^{(p-1)/2},\quad
J(h)=[X^{p-2}]F_h(X)^{(p-1)/2},\quad F_h(X)=4X^3-X/3+h .
$$

At such a label $J(h)\ne0$. This $J$ is a coefficient, not the modular $j$-invariant. Let $S$ be the set of labels on the main component. It is Frobenius stable and the degree of the main field $K$ over $k(u)$ is $1+p|S|$. We do **not** assume $|S|=f$. The marked series is defined over the prime field. Uniqueness at that point gives Frobenius stability and invariance under $(u,\rho,v)\mapsto(-u,-\rho,v)$.

On a pole branch, $u=1/q+t$, $t^p=w(q)$, $\rho=qU/t^2$ where $U=\sum_{j< p}U_j(q)t^j$. Here $w$ is odd, $w_1=3/J(h)$, $U_{p-1}=0$, $U_j(-q)=(-1)^j U_j(q)$. The local uniformizer is $t$ and $q$ is a series in $t^p$, so $du=dt$. In the algebra with $t^p=w(q)$, $\theta=t\partial_t$, one has

$$
(\theta-2)(\theta-3)U-2t^2 U+2(1+qt)U^2=0,\qquad
U_1=q\left([t^2]U^2+\frac76[t^4]U^3\right).
\tag{1}
$$

Fold before extracting. At $q=0$, $(U_0,U_2,U_4,U_6)=(-3,1/2,-1/20,3h/28)$. The Jacobian of the system with row 6 replaced by the second equation is a unit, with $U_{p-1}=0$ imposed. In row 1 the linear response at fixed $q$ is $\delta U_1=-3J(h)\delta w$ when that row still holds. The same response holds for a change of sign of the linear term, by the substitution in §3 below.

## 2. Residues at infinite time

For even $2\le n< p$ define $T_n(h)=\operatorname{Res}_h(u^n\rho\,du)$. We obtain

$$
T_n(h)=[q^{n-1}]\frac{q w'(q)}{w(q)}
\left(U_1+nqU_0+w\sum_{j=2}^n\binom nj q^j U_{p+1-j}\right).
\tag{2}
$$

Indeed after multiplication by $t$ the constant term in $t$ can only come from powers divisible by $p$. In $t^{-1}(1+qt)^n U$ the exponents are between $-1$ and $2p-3$. Only 0 and $p$ contribute. The resulting expression, including $q^{1-n}$, must be read at constant degree in $w=t^p$, **not** at constant degree in $q$. Now use ordinary formal change of variable for the logarithmic residue from $w$ to $q$. Equivalently, for a Laurent polynomial in $w$ only its constant coefficient contributes to $\operatorname{Res} g(w)\,dw/w$. This holds in characteristic $p$ by lifting finite jets to characteristic zero and reducing the universal Laurent polynomial identity in the coefficients and the inverse of $w_1$.

With $U_{ij}=[q^i]U_j(q)$ and $w_i=[q^i]w$,

$$
T_2=-66/5,\qquad
T_4=U_{31}+4U_{20}-\frac{192}5\frac{w_3}{w_1}.
\tag{3}
$$

Here $U_{11}=-36/5$ and the term $j=2$ uses $U_{p-1}=0$.

## 3. A reflection law at fourth order

**Theorem.** For every label,

$$
T_4(h)+T_4(-h)=246.
\tag{4}
$$

In particular $T_4(0)=123$ when that label exists. This identity is independent of the component question.

Write $A=U/t^2$. Temporarily replace $2A$ by $2dA$ in $A''=2A-2(1+Qt)A^2$ for $d=\pm1$. The normalizing equation becomes

$$
U_1/Q=d[t^2]U^2+\tfrac76[t^4]U^3.
$$

For $d=-1$ it follows immediately by replacing $t$ by $it$ and the parameter by $-iQ$, where $i^2=-1$. At the same initial value $3h/28$ of $U_6$ the exact negative solution and its folding coefficient are

$$
U^*=U_{-h}(it,-iQ),\qquad w^*=i^{-p} w_{-h}(-iQ),
$$

where the subscript $-h$ here denotes the whole positive solution at that label. In particular the response multiplier in row 1 is unchanged from the positive solution at $h$ since $i^{p+1}J(-h)=J(h)$ by the parity of the cubic coefficients.

To compare the two signs put $\lambda=1+Q^2$, $q=Q/\lambda$, $c=(1+\lambda^2)/2$ and

$$
Z=U_h(\lambda t,q),\qquad V=\frac{t^2}{1+Qt},\qquad
\widetilde U=Z-cV,\qquad \widetilde w=w_h(q)/\lambda^p .
$$

Then $Z/t^2$ solves the equation for $d=\lambda^2$. Substituting $\widetilde U/t^2$ into the negative equation leaves, in its Euler form, exactly

$$
t^4\left(\frac{2c(c-1)}{1+Qt}-\frac{2cQ^2}{(1+Qt)^3}\right).
$$

It vanishes modulo $Q^3$, and row 1 vanishes even modulo $Q^4$ since the first possible term at order 3 has degree 5 in $t$. The centre row is unchanged through degree 3. All following coefficient computations take place with $t^p=\widetilde w$.

Set $W=[t^2]Z^2,\ Y=[t^4]Z^3,\ B=[t]Z^2$. The scaled equation in rows 1 and 2 gives

$$
W=\lambda^2 Z_0-Q B,\quad B=-9Q/5+O(Q^3),\quad
Y=-18/5+O(Q^2),\quad Z_0=-3+O(Q^2).
$$

The positive normalization reads $Z_1/Q=\lambda^{-2} W+\tfrac76\lambda^{-4}Y$. For the negative normalization, expand its right hand side at $\widetilde U$. Modulo $Q^3$ the result is

$$
-W+2c Z_0+\tfrac76\{Y-3c(W-Q B+9Q^2)+3c^2 Z_0\}.
$$

For example $[t^2]ZV=Z_0\bmod Q^3$ by $Z_{p-1}=0$. The displayed value minus $Z_1/Q$ is $-54Q^2\bmod Q^3$. Also $[t]V=0\bmod Q^4$. Thus the residual in the undivided normalizing equation starts in degree 3. The invertible Jacobian shows that the exact and trial solutions agree through degree 2. The normalizing equation then fixes

$$
[Q^3](U^*_1-\widetilde U_1)=-54 .
$$

Row 1 gives $[Q^3](w^*-\widetilde w)=18/J(h)=6w_1$. Using $[Q^3]\widetilde w=w_3-w_1$, one obtains

$$
\begin{aligned}
U_{20}(-h)+U_{20}(h)&=0,\\
U_{31}(-h)+U_{31}(h)&=54,\\
(w_3/w_1)(-h)+(w_3/w_1)(h)&=-5.
\end{aligned}
$$

Insert these into (3) to prove (4).

## 4. The remaining candidate in the curvature test

For $r\ne0,-1$ the order of the determinant $D_r$ in [the height argument](height.md) at a pole is controlled by a different observable. With $A=U/t^2$ put

$$
M=t^3\left(\partial_t^3+\frac{A'}A\partial_t^2+
\big(2-(A'/A)^2\big)\partial_t+4rq A\right).
$$

Divide row 0 by $w$, hold $[t^0]\phi=0$ and solve every row except row 5 of

$$
M(1+rq\phi)=rq R_h(q)t^5.
$$

The [centred determinant lemma](../theta/extension/uniform/poles/README.md) gives the unit minor, even parity,
$R_h(q)=\tfrac32(r+1)(6r+1)q^2+O(q^4)$ and $w^2 D_r=(\text{unit})rqR_h$. The argument applies locally to any of the constructed pole branches since it only uses (1), the autonomous initial solution and the centre. An identically singular branch on the distinguished component would require $R_h=0$ for **each** $h\in S$.

For $r=-1/6$, [spectral.py](spectral.py) and [spectral.cpp](spectral.cpp) check every label over the algebraic closure for $13\le p\le257$, counting Frobenius orbits with their degrees. Of 1,026 labels only $(19,0)$ and $(181,128)$ have zero coefficient at order 4. Their coefficients at order 6 are $15$ and $1$, respectively. Both are on the main component by [the global test](global.md). For $p=37,79$ use the earlier [direct discrepancies](../cusp/small.txt) instead of inferring anything from an empty set of poles. These finite tests do not prove a uniform exclusion of $-1/6$.

In particular when the main component has $b>0$ labels and the determinant is nonzero, write $\ell_h=\operatorname{ord}_q R_h-1$. For the cases above $\ell_h\le5< p$. The same conclusion below holds whenever all $\ell_h<(2j(r)+1)p$. The main value has order $(2j(r)+1)p$ in $s$ while its conjugates have orders $\ell_h$. Thus it is distinct from every other conjugate, giving

$$
K=k(s,D_r),\qquad
\operatorname{ord}_s N_{K/k(s)}D_r=p\big(2j(r)+1+\sum_{h\in S}\ell_h\big).
$$

If $\ell_h< p$ for all $h\in S$, the trace of $1/D_r$ differs from the main reciprocal by a regular term at $s=0$ by the $p$th-power argument of the centred determinant lemma. This treats the third candidate in the checked range, including both exceptional fourth coefficients.
