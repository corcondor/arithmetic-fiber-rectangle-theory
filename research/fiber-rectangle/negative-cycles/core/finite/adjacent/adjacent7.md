# Adjacent depths at every 7-adic scale

A consequence of Yuta Shibahara's question about varying the Hamming weight and returning to equal weights. Proof and finite checks by ChatGPT. Unrefereed.

Use $v=\nu_7$ over $\overline{\mathbb Q}_7$, with $v(0)=+\infty$. Let $N=7^h k$, $h\ge2$, $k\ge1$, $7\nmid k$, and put

$$
 \Delta_m(c)=cV_m(c)-V_m(1).
$$

**Theorem.** For every $1\le s<h$ the open annulus $s<v(c-1)<s+1$ has no roots of $\Delta_{N-1}$. It has exactly two simple roots of $\Delta_N$, both of valuation $v(c-1)=s+1/2$, with one exception. If $s=h-1$ and $k\equiv1\bmod7$, there are none.

**Theorem for the original polynomials.** Unconditionally $V_{N-1}$ has no root in any of these open annuli. Also $V_N$ and $V_{N-1}$ have no common root with $0<v(c-1)\le1$. For $V_N$ put

$$
 j=N/7^{s+1},\qquad
 T_m=\frac{(-1)^{m+1} V_m(1)}{(m-1)!(m+1)},\qquad
 d_* = v((j-1)!)+v(T_N)-s-1.
$$

Let $e=1$ in the exception above and $e=0$ otherwise. Then the number of roots of $V_N$ in this open annulus, with multiplicities, is

$$
 \begin{cases}
 0 & d_*\le-j,\\
 j+1 & -j<d_*<e,\\
 2-2e & d_*\ge e.
 \end{cases}
$$

In the last case, when there are two roots, both are simple with $v(c-1)=s+1/2$. That case applies in particular when $v((j-1)!)\ge s+1+e$ or $V_N(1)=0$.

## 1. The reduction at scale $s$

Let $m=N+t$, $t=0,-1$, and $1\le s\le h$. Write $p=7^s$, $n=N/p$, $q=n-1=7l+d$, $0\le d<7$, $a=d+1$. Define

$$
 P_s(z)=(-1)^{m+1}\frac{q!}{p(m-1)!}\Delta_m(1+pz).
$$

This polynomial is integral at seven. At $s=1$, the [49-step formula](../equalmark/zoom.md) gives, up to nonzero scalars, with $b=N/49$,

$$
 \bar P_1\sim
 \begin{cases}
 z^2(1+4z+5z^2+z^3+2z^4+3z^5)(4z+3z^7)^{b-1}&t=0,\\
 (4z+z^7)^b&t=-1.
 \end{cases}
$$

Indeed $(m-1)!/(7^q q!)$ is a unit. At **all** $s\ge2$ in range we have

$$
 \bar P_s=z(4z+3z^7)^l A_{t,a}(z).
$$

Here are the coefficients of $A$ in ascending order, including trailing zeros.

| $a$ | $t=0$ | $t=-1$ |
|---|---|---|
|1|0|4|
|2|20|65|
|3|150|651|
|4|4550|0623|
|5|62660|04532|
|6|633150|041036|
|7|0565040|3000004|

To prove this use (1) and (2) of [zoom.md](../equalmark/zoom.md) with $u=pz$, so $P_s=zq![x^m]E F J_*$. The scalar $E$ is integral at every degree by [the integral exponential theorem, §5](../kernel/layers/README.md). This uses $v(f_0(m))\ge2$. Modulo seven, the first row and first column of $C$ vanish. At $u=0$ write $G_t$ for the reduced scalar diagonal of $G$ and $U_t=K G_t$. The surviving entries reduce to

$$
 C_{11}=R+(4t^2+2t) U_t,\quad R=(x/W)(3DW/W-2)-1,\qquad
 F_1=(1+3D)(\beta G_t).
$$

For $C_{11}$ differentiate $N_{11}$ in $u$. Terms from differentiating $G$ carry $f_0(m)$. For $F_1$, $G_{01}=3DG_t$ and $n$ of §4 there vanishes modulo seven. The variation of $W$ defining $\beta_1$ at $u=0$ is $3DW-2W$. Substituting $W_\tau(x)=e^{-2\tau}W(e^{3\tau}x)$ in $\beta$ gives $e^\tau\beta(e^{3\tau}x)$ as required.

Set $b_i=\lfloor i/p\rfloor![x^i]J_*$. These columns are integral and vanish modulo seven for $p\nmid i$ by induction, since $pz/i$ then has positive valuation. At $i=pj>0$ division by $j$ leaves $(j-1)!$. Thus only the last entry survives and its reductions $y_j$ satisfy

$$
 y_0=1,\qquad y_j=z\sum_{i=1}^{\min(j,7)}
 (j-1)_{\underline{i-1}} [x^{pi}]C_{11}\ y_{j-i}.
$$

As in the block proof of (4) in zoom.md, $y_{7l+j}=y_7^l y_j$ for $0\le j\le6$. In the convolution the ratio $q!/\lfloor i/p\rfloor!$ kills all indices below $7lp$, and $F$ has zero constant. Since $DE\equiv0$, moving $1+3D$ outside $E$ gives the factor $1+3t$. Consequently

$$
 A_{t,a}=(1+3t)\sum_{j=0}^d \frac{d!}{j!} y_j
 \sum_{i=0}^{a-j-1} e_i [x^{p(a-j-i)+t}]\beta G_t,
$$

where $e_i=[x^{pi}]E\bmod7$ for $i\le6$. Indeed below $7p$ all other indices of $E$ vanish modulo seven by $DE=f_0(m)U(m)E$ and $v(f_0(m))\ge s$. Here $U(m)=K G_{00}$, and $f_0(m)/p\equiv2t^2 a$, so

$$
 e_0=1,\qquad i e_i=2t^2 a\sum_{j=1}^i [x^{pj}]U_t\ e_{i-j}.
$$

## 2. Why one finite calculation works at every higher scale

For a power series $A$ over $\mathbb F_7$ write $\mathcal C A=\sum_{j\ge0} A_{7j} z^j$. Under the substitution $x=X(z)$ of [the integral exponential theorem](../kernel/layers/README.md), put $J_X=zX'/X$. For $r\ge1$ the constant-term change of variable and Frobenius give

$$
 [x^{pr}]B(x)=\operatorname{CT}_z
 \big(\mathcal C^s(J_X B(X))\big)X^{-r}.
$$

The source's §5 proves that $\mathcal C^2$ applied to either pullback for $B=U_t,x^{-t}\beta G_t$ is fixed by $\mathcal C$ (these pullbacks are $\theta,\Phi_t$). For $R$, write $w_0=W(X)$ and $H_0=w_0/X'$. Then

$$
 J_X R(X)= z/H_0 -3z(X/w_0)'-J_X,\qquad
 H_0=\frac{-z(z-1)^2(z+2)^2}{(z-3)^2(z-2)}.
$$

The derivative term vanishes after one application of $\mathcal C$. The logarithmic derivative $J_X$ is fixed because $X$ splits into linear factors over $\mathbb F_7$. The proper fraction $z/H_0$ has only split poles of order at most two. After one application it is fixed too, as $\mathcal C(1-z/b)^{-2}=(1-z/b)^{-1}$ for $b\in\mathbb F_7^\times$. Hence all inputs to the finite formulas are independent of $s\ge2$.

[adjacent7.py](adjacent7.py) computes them at $p=49$ through degree $343$ from the scalar recursions. In particular

$$
 G_t=1-2\big(3t^2+2t-(3t+1)D+D^2\big)U_t
$$

by the diagonal recursion at $f_0(t)=0$. Substitution gives $y_7=4z+3z^7$ for both choices of $t$ and the displayed table. See [the transcript](adjacent7.txt).

## 3. Root counts

For a nonzero reduction of a normalized polynomial write $D_s$ for its degree and $r_s$ for its order at zero. These count roots with $v(c-1)\ge s$ and $v(c-1)>s$, respectively, including multiplicities, by reduction of the linear factors as in [§7 of the disk proof](../equalmark/zoom.md). Thus the count in the open annulus is $r_s-D_{s+1}$.

At $s<h$ we have $a=7$. On the shifted side $t=-1$, $r_s=n/7$ and $D_{s+1}=n/7$ by the table. For $t=0$, $r_s=n/7+1$, and $D_{s+1}=n/7-1$ except when $s+1=h$, $k\equiv1\bmod7$. In the exception $P_h$ reduces to zero, but $P_h/7$ has nonzero reduction of degree $k+1$. Indeed

$$
 P_h(z)=\frac{(k-1)!}{7(7k-1)!}P_{h-1}(7z).
$$

The prefactor has valuation $-k$. The coefficient at degree $k+1=r_{h-1}$ therefore has valuation one, and all higher coefficients have valuation at least two. In this case $D_h=k+1$ after renormalization. This proves the counts. Whenever the count is two, each root has a nonintegral valuation of $c-1$, so its minimal polynomial has degree at least two. All its conjugates have the same valuation and the polynomial is separable. Hence both roots are simple, conjugate, and have the indicated half-integral valuation.

## 4. Restoring the constant

By the scalar extraction $T_m=[x^m]E\beta G_{00}$, $T_m$ is integral. Adding the constant back to $\Delta_m$ changes $P_s$ by a constant of valuation

$$
 v(q!)+v(m+1)+v(T_m)-s.
$$

In these disks $c$ is a unit. On the shifted side $v(m+1)=h$, so the change has positive valuation at $s<h$ and nonnegative valuation at $s+1\le h$. This leaves the order at $s$ and the positive degree at $s+1$ unchanged.

For $m=N$ the two added constants have valuations $d_*+j$ and $d_*$ since $q=7j-1$. At scale $s$, nonpositive valuation leaves no roots in the open disk, after normalizing by that constant if necessary. Positive valuation preserves the order $j+1$. At scale $s+1$ the minimum coefficient valuation before adding the constant is $e$, attained at positive degree. Thus for $d_*<e$ the new normalized degree is zero. For $d_*\ge e$ the degree stays $j-1+2e$. This proves the formula, with the same conjugacy argument for a pair.

For $N\ge147$, the first-scale constant is negligible since $v((N/7-1)!)\ge2$. The two first-scale reductions are coprime after removing powers of $z$ by the Euclidean check in the script. For $N=49,98$ only the unshifted reductions need adjustment. Here $T_N\equiv[x^N]\beta G_0\bmod49$ with $G_0$ computed at parameter zero modulo 49. Indeed $v(f_0(N))\ge4$ and all integration divisors up to degree 98 cost at most two powers of seven, so $E\equiv1\bmod49$ through that degree. Also $G_{00}$ depends polynomially on $m$ at each coefficient. The script obtains $T_N\equiv28,23\bmod49$ respectively. Consequently in the [normalization of zoom.md](../equalmark/zoom.txt) the two additional constants $V_N(1)/7^{N/7}$ reduce to $4,5$, respectively. Both degrees remain unchanged and the two gcd checks still pass.

Thus no common root has $v(c-1)=1$. The [unscaled orders](../equalmark/weighted7.md) on both sides equal $N/7$, also the two first-scale degrees, leaving no roots at $0<v(c-1)<1$.

These statements control fractional valuations away from the center. They do not exclude an exact double root at $c=1$.
