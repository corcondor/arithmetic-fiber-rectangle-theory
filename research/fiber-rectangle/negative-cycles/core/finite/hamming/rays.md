# A moving 3-adic binomial exponent for the original repeated bracket

The problem and evaluation are due to Yuta Shibahara. This is an unrefereed AI-assisted derivation. It concerns the full scalar $L_m=L_{\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5}$, with initial terms $1,-36,1728,144000$. The proof uses no restriction to selected forests.

Prior inputs in [the repository at 55258d9](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/55258d92b041d575b64a90161e2deda216f9e792/research/fiber-rectangle/negative-cycles/core/finite) are the reversed equation in eleventh/layers.md, the substitution and linearization in sixth/lift.md, and the adjacent-index problem in sixth/minus.md. The related argument in background/rays.md concerns the prime 5. Here the prime is 3. The new step is to extract a varying exponent directly from the residue of the logarithmic derivative in the reversed equation and retain its first derivative.

## The theorem

Let $N=m+1=k3^a$, $k>0$, $3\nmid k$, $b=\lfloor\log_3 k\rfloor$, and $\nu=\nu_3$ with $\nu(0)=+\infty$. There is a constant $\alpha\in\mathbb Z_3$, $\alpha\equiv34\bmod81$. Write $r_k$ for the least nonnegative residue of $\alpha k$ modulo $3^{b+1}$. Then

$$
a\ge\max(12,b),\quad L_{k3^a-1}=0
\quad\Longrightarrow\quad
r_k<k,\qquad a=\nu(\alpha k-r_k)-1. \tag{1}
$$

Thus at most one such $a$ can give zero for any fixed $k$, and every fixed $k$ gives nonvanishing for all sufficiently large $a$. If $\alpha k=r_k$, even that single candidate is absent. This does not decide whether a candidate survives.

**Separation of distinct zeros.** If $L_{k3^a-1}=L_{l3^{a'}-1}=0$, with $a,a'\ge12$ and $3\nmid kl$, and the indices are distinct, then

$$
kl\ \ge\ 3^{\min(a,a')+1}. \tag{1a}
$$

Thus for fixed $a\ge12$ at most one cofactor $k<3^{(a+1)/2}$ can give zero. This proof does not require $a=a'$. In the region $k\le3^{\theta a}$ for any fixed $0< \theta<1/2$, the number of zeros up to depth $X$ is $O_\theta(1+\log\log X)$ for $X\ge3$. Indeed, ordering the zeros with $a\ge12$ by increasing $a$, (1a) forces the next $a'$ to exceed $(1/\theta-1)a$.

Every exceptional cofactor covered by (1) is at least 17. In fact $\alpha k\equiv r_k\bmod 3^{a+1}$ implies $(34k\bmod81)< k$. For $k=1,2,4,5,7,8,10,11,13,14,16$ the residues are $34,68,55,8,76,29,16,50,37,71,58$.

## 1. Formal equation

Let $\partial=\partial_x$, $D=x\partial$, and set

$$
W=x+W^2 W'-2xW(WW')',\quad W=x+O(x^2),\quad F=W/x,\quad
V=WW',\quad \beta=(W^2V'-V^2/2)/x,\quad K=xF^3 .
$$

For the integer parameter $m$ define $f=2m^2(m+1)$,
$A=3m^2+2m$, $C=3m+1$, and

$$
U_m=KG_m,\qquad
G_m=1-2\{AU_m-C(DU_m+f U_m^2)+D^2U_m+3fU_m DU_m+f^2U_m^3\}.
\tag{2}
$$

Here the auxiliary scalar $G_m(x)$ is a series, distinct from the Lie word. The equation determines it recursively over $\mathbb Z[m]$. Equations (1) and (2) of eleventh/layers.md give

$$
T_m:=\frac{L_m}{4^{m-1}(m-1)!(m+1)}
=[x^m]\beta G_m\exp\left(f\int_0^x U_m\,d\log x\right). \tag{3}
$$

Indeed the reversed series $Z$ has $Z(0)=1$ and $DZ=f(m-D)(KZ)$, where $f(s)=2s^2(s+1)$. Set $\phi(t)=(f(m-t)-f(m))/t$, $Y=Z-\phi(D)(KZ)$. Then $DY=fKZ$, $G_m=Z/Y$ and conjugation by $Y$ gives (2).

Use

$$
w=1+z,\quad d=1+z^3,\quad x=zd,\quad h=\frac{dx}{dz}=1+4z^3,\quad
R_m=hF^3G_m,\qquad B_m=zh\beta G_m.
$$

All the series in $x$ are pulled back by this substitution. In particular $U_m\,d\log x=R_m\,dz$.

## 2. A uniform Laurent bound

Complete $\mathbb Z_3[w,w^{-1}]$ in the 3-adic norm. Expansion at $w=1+z$ embeds the completion into $\mathbb Z_3[[z]]$, even modulo each power of 3, since after clearing $w$-denominators the substitution is invertible on polynomials. In particular congruences of these series are detected coefficientwise in either coordinate. Write an element as a sum $\sum_{j\ge0}3^j P_j(w)$ of integral Laurent polynomials. A bound on height means a bound on the largest absolute exponent in $P_j$. The $P_j$ need not have canonical digits. For $m\equiv-1\bmod3$ we claim that

$$
R_m:\ 300j+8,\qquad B_m:\ 300j+63 \tag{4}
$$

are valid heights.

Here are the details to make the numerical thresholds reproducible. Products add heights and a derivative in $z$ costs one. Since $h\equiv w^3\bmod3$, expanding $h^{-1}$ as $w^{-3}\sum_{i\ge0}(1-hw^{-3})^i$ costs $3+3i$ at additional digit $i$. Thus $\partial$ costs $4+3i$ and $D$ costs $8+3i$. Likewise $d^{-1}$ costs $3+2i$.

For $W$ the initial representative is $W_0=z-z^2+z^3$ of height 3, by substitution modulo 3. At this solution the linearization of $W-x-WV+2xWV'$ has inverse in the basis $1,z,z^2$ over $\mathbb F_3[d,d^{-1}]$ given by

$$
d^{-1}\begin{pmatrix}1-y&-y&y(y-1)\\0&1&-y\\1&0&1-y\end{pmatrix},
\qquad y=z^3.
$$

This is the inverse in sixth/lift.md and follows by applying the linearization to the basis. It raises height by at most 7, since $w^{3q+r}=d^q(1+z)^r\bmod3$ for $0\le r<3$ and the matrix shifts the power of $d$ by at most one.

We may take $W_j$ of height $\le100j-40$ for $j\ge1$. To see this, cancel the residual at digit $j$ by applying the negative inverse to it modulo 3. Each cubic term uses three earlier $W$ digits and at most two derivatives and one $x$. If none of these $W$ digits is positive, the bound including the inverse is $9+12+3j+7$. With one positive digit $j-i$, one has $i\ge1$ and the bound is $100(j-i)-40+6+12+3i+7$. With at least two positive digits, the bound is at most $100j-80+3+12+7$. All fit the claim. Contributions of lower digits when dividing the residual by $3^j$ fit the same bounds, using the residual expansion through degree $j$. Each correction can be lifted to vanish at $z=0$ as the triangular solution vanishes there. Division by $z=w-1$ then does not increase height. Thus $F=W/(zd)$ has bound $100j+6$. It follows that $K$ has bound $100j+22$ and $\beta=x(F^2 V'-(F W')^2/2)$ has bound $100j+37$.

For (2), modulo 3 we have $D=z\partial_z$, $K=z$, $f=0$, $U_0=z+z^2$. In the equation for $U_m$ the linearization is $1-z(D+1)^2$. The cube of $z(D+1)^2$ vanishes, as one of three consecutive exponents is killed. Its inverse after subtraction from 1 therefore raises height by at most 2 in the $w$ coordinate, where $D=(w-1)\partial_w$ can lower the exponent by one. More explicitly, on the basis $1,z,z^2$ over $\mathbb F_3[d,d^{-1}]$ the inverse sends $1$ to $1+z+z^2$, $z$ to $z+z^2$, and $z^2$ to $z^2$. Each block of exponents $3q,3q+1,3q+2$ in $w$ is preserved.

Choose corrections for $U_m$ of heights $\le300j-80$ for $j\ge1$. The products use one $K$, at most three earlier $U$ entries, and at most two $D$'s. With no positive $U$ digit their height after inversion is at most $100j+22+6+16+2$. With a positive $U$ digit the sum $j-i$ of all $U$ indices has $i\ge1$ since a nonlinear term carries $f$ and a linear term uses only earlier digits. The bound is $300(j-i)-80+100i+46$. Both suffice, again including carries from lower digits. Equation (2) now bounds $G_m$ by $300j+22$. For $R_m=(h/d)U_m/z$, choose representatives of $U_m$ vanishing at zero, as above. The bound is $300j+8$. The formula for $B_m$ gives $300j+63$. This proves (4).

## 3. The moving residue

In the Laurent completion define

$$
\alpha_m=4-2m^2[w^{-1}]R_m,\qquad \alpha=\alpha_{-1},
\qquad c=\sum_{\ell<0}[w^\ell]B_{-1}.
$$

The companion program rays.py verifies over $(\mathbb Z/81)[w,w^{-1}]$ that

$$
[w^{-1}]R_{-1}=66,\quad [w^{-1}]\dot R_{-1}=48,\quad
c=9,\quad \alpha=34,\quad \dot\alpha_{-1}=6\pmod{81}. \tag{5}
$$

Dots denote derivatives in $m$. The certificate substitutes finite Laurent polynomials in the equations for $W$, $G_{-1}$ and $\dot G_{-1}$. In particular

$$
\dot G_{-1}=-2\left((D+1)^2 K\dot G_{-1}+(4+3D)(U_{-1}^2-U_{-1})\right),
$$

where $(D+1)^2$ acts on $K\dot G_{-1}$. The triangular recursions give uniqueness at $z=0$. The derivative lies in the Laurent completion since the integral parameter polynomials in each coefficient give Cauchy difference quotients there by the embedding modulo every power of 3. For the same reason

$$
\alpha_m=\alpha+(m+1)\dot\alpha_{-1}\pmod{3^{2a}},
\quad B_m\equiv B_{-1}\pmod{3^a}.
$$

Consequently $\nu(\alpha_m-\alpha)=a+1$ for $a\ge2$. More generally, for distinct $m,n\equiv -1\bmod9$,

$$
\nu(\alpha_m-\alpha_n)=1+\nu(m-n). \tag{5a}
$$

Indeed the divided difference of each coefficient polynomial in $m$ is congruent modulo 9 to its derivative at $-1$. The Laurent embedding carries this congruence to the residue, whose derivative in (5) has valuation one.

Remove the simple Laurent pole before integrating. With $\lambda_m=[w^{-1}]R_m$ put

$$
H_m=2m^2\int_1^w(R_m-\lambda_m/w)\,dw-\log(d/w^3).
$$

The primitive vanishes at $w=1$. The logarithm converges since $d/w^3\equiv1\bmod3$. In (3) change the coefficient residue to $z$. The factor $d^{-N}$ contributes $w^{-3N}(d/w^3)^{-N}$, which yields

$$
T_m=[z^N]w^{-(\alpha_m-1)N}E_m,\qquad E_m=B_m\exp(NH_m). \tag{6}
$$

The binomial power is expanded at $z=0$. The other factors admit Laurent expansions as follows.

By (4) the primitive has blocks of height at most $300j+9$ and valuation at least $j-\lfloor\log_3(300j+9)\rfloor\ge j/2-6$ for $j\ge0$. The last inequality follows by inspection for $j=0,1,2$ and geometric growth thereafter. The terms indexed by $j\ge1$ in the logarithm have height $\le2j$ and valuation $\ge j-\nu(j)\ge j/2$. Hence a product of $n$ blocks of $H_m$ and one block of $B_m$, with total block index $J$, after multiplication by $N^n/n!$, has height $\le300J+9n+63$ and valuation at least

$$
n(a-6.5)+J/2 .
$$

For $a\ge12$ the terms surviving modulo $3^{2a+4}$ have $n\le5$ and $J<4a+8$. Thus $E_m$ is integral, congruent to $B_{-1}$ modulo 27, and has a Laurent representative of height at most $1200a+2508$ modulo $3^{2a+4}$. Also $E_m(1)=0$.

## 4. A single binomial controls the coefficient

Put $A_*=\alpha_m N$, $Q=\binom{A_*}{N}$. In (6) a term $w^{-\ell}$ gives $(-1)^N\binom{A_*+\ell-1}{N}$. For $\ell\ge1$ this binomial equals $Q$ times

$$
\prod_{i=1}^{\ell-1}\frac{A_*+i}{A_*-N+i}.
$$

For $\ell\le0$ the factor is

$$
\frac{\alpha_m-1}{\alpha_m}
\prod_{i=1}^{-\ell}\frac{A_*-N-i}{A_*-i}.
$$

These identities include $Q=0$ by cross multiplication. All product factors are $1\bmod27$ because $0< i\le1200a+2508<3^{a-2}$. By (5), the sum of coefficients at negative exponents of $w$ in $E_m$ is $9\bmod27$, and the sum of the others is $-9\bmod27$. We have proved

$$
T_m\equiv(-1)^N Q\,u_m\pmod{3^{2a+4}},\qquad
u_m\equiv9/\alpha_m\pmod{27}. \tag{7}
$$

In particular $\nu(u_m)=2$. For $v_m=\nu\binom{\alpha_m k}{k}$ one has $\nu(Q)=v_m$ by the common digit shift. Whenever $v_m<2a+2$ this gives the exact valuation

$$
\nu(L_m)=\nu((m-1)!)+a+2+v_m. \tag{8}
$$

For completeness, for every $s\in\mathbb Z_3$ and positive integer $k$, counting multiples of powers of 3 among the factors $s,s-1,\ldots,s-k+1$ gives

$$
\nu\binom{s}{k}
=\sum_{j\ge1}\mathbf 1_{\{(s\bmod3^j)<(k\bmod3^j)\}}.
$$

This also proves the digit shift and covers an infinite valuation. If $L_m=0$, (7) forces $v_m\ge2a+2$. Since $k<3^{b+1}\le3^{a+1}$, the residue of $\alpha_m k$ modulo $3^{2a+2}$ must be smaller than $k$. Otherwise all indicators at and above $2a+2$ vanish. Denote this residue by $r$. Then $r< k$, and $\nu(\alpha_m-\alpha)=a+1<2a+2$ gives

$$
\nu(\alpha k-r)=a+1,\qquad r=r_k.
$$

This proves (1). The surviving index must in addition satisfy $\alpha k+\dot\alpha_{-1}k^2 3^a\equiv r_k\bmod3^{2a}$. Neither this congruence nor the preceding necessary conditions establish a zero.

To prove (1a), suppose $kl<3^{\min(a,a')+1}$. Both indices satisfy the hypotheses of (1). The products $lr_k,kr_l$ are congruent modulo $3^{\min(a,a')+1}$ and smaller than that modulus, so $r_k/k=r_l/l$. Taking the valuation of the difference between $\alpha$ and this common rational value gives $a=a'$ by (1). Put $m=k3^a-1$, $n=l3^a-1$. The stronger congruence $\alpha_m k\equiv r_k\bmod 3^{2a+2}$ proved above, and the corresponding one for $l$, give $\nu(\alpha_m-\alpha_n)\ge2a+2$. By (5a), $\nu(k-l)\ge a+1$. As both cofactors are strictly smaller than $3^{a+1}$, they coincide, a contradiction.
