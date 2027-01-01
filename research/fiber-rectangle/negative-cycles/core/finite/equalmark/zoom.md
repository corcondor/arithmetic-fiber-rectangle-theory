# The second 7-adic disk of the actual one-mark polynomial

Yuta Shibahara proposed combining his Hamming-distance observation, dyadic valuations and the earlier 7-adic first variation to test the equal-weight point. This proof and its code were developed by ChatGPT. Unrefereed. We use $V_m$ of the [mixed-moment paper](../momenttransfer/Positive_moments.pdf#page=13).

## 1. A 49-step law

Use $v=\nu_7$, $v(0)=+\infty$, $q=\lfloor(m-1)/7\rfloor$ and $a_m=L_m/4^{m-1}=(-1)^{m+1}V_m(1)$. Put

$$
 B_m(z)=\frac{(1+7z)V_m(1+7z)-V_m(1)}{7^{q+1}}.
$$

**Theorem 1.** In each line below $B_m$ is 7-integral and $\bar B_{m+49}=M\bar B_m$ coefficientwise modulo 7. The starting polynomials occur in [zoom.txt](zoom.txt).

| Depth $m=r+49k$, $k\ge0$ | $M$ | $\operatorname{ord}_0\bar B_m$ |
|---|---|---|
| $r=13$ | $3+4z+z^7$ | $2$ |
| $r=29$ | $1+5z+z^7$ | $2$ |
| $r=7,14,21,35,42$ | $4z+3z^7$ | $k+1$ |
| $r=28,49$ | $4z+3z^7$ | $k+2$ |
| $r=48$ | $4z+z^7$ | $k+1$ |

In particular $\bar B_{13}=z^2$ and $\bar B_{29}=5z^2+5z^3+4z^4+2z^5$. Always $\deg\bar B_m=q+1$. These families exhaust the remaining candidates by [the diagonal classification](../kernel/slopes/README.md).

**Theorem 2.** At every $m=13+49k$ or $29+49k$,

$$
 \boxed{\frac{V_m''(1)}{2\cdot7^{q-1}}\equiv
 \begin{cases}3^k&r=13,\\5&r=29\end{cases}\pmod7.}
$$

Thus the rational multiplicity at 1 on these progressions is either zero or **exactly two**. The second alternative remains unresolved.

## 2. Moving the frequency and exponent together

Use the two-offset tower in [the ternary note, §1](weighted3.md). Write $c=1+u$, $b=-2u$, and denote its leading marked coefficient by $g_m(c,b)$. Its formulas give

$$
 (-1)^{m+1}c(c+m)V_m(c)=c a_m+g_m(c,b).
$$

Use $x=X$, $T=W\partial_x$, $W=TX$, $J=TW$, $D=x\partial_x$, $K=W^3/x^2$. Thus $W=x+O(x^2)$ and $x=W(1-J)+2xTJ$. Our coordinate $h=Y/W=x^u H$, $H(0)=1$, differs from $Y/x$ in the ternary note. Write $\omega=Th/h$ and $\gamma=\omega/u$. The equation for $Y$ gives

$$
 \omega=u-2x\left(\Omega_3+3(J/W)\Omega_2+3(TJ/W)\omega\right)
 -(b-1)(W\Omega_2+2J\omega)+J\omega,\quad
 \Omega_2=T\omega+\omega^2,\quad \Omega_3=T\Omega_2+\omega\Omega_2 .
$$

Indeed $Y=W$ solves the equation at $u=0$ even with arbitrary $b$. Every term after $u$ raises $x$-order. Consequently $\gamma$ is in $\mathbb Z_7[u][[x]]$ with constant term 1, and $\lambda=D\log H=u(x\gamma/W-1)\in ux\mathbb Z_7[u][[x]]$. At $u=0$,

$$
 \gamma_0=3DW/W-2=DK/K .
$$

In fact to first order in $u$, $Y=W+u(W\log y+3W-3x)$ in the tower variable $y$. To check this, $X_*=(1+u)^{-3}X(y^{1+u})$ satisfies
$(T-1)X_*-(TX_*)(T^2X_*)+2X_*T^3X_*=u(1+u)^{-3}(TX)(y^{1+u})$.
Differentiate at zero and add $3W$ to normalize the leading term. The term proportional to $b$ in the equation for $Y$ vanishes on $W$.

Put $\beta=(W^2\partial_x J-J^2/2)/x$ and define $\beta_1$ by varying $W$ by $h\omega W$, keeping $x$ fixed, and dividing the first variation of $\beta$ by $hu$. This is in $x\mathbb Z_7[u][[x]]$ because derivatives of $h$ after division by $h$ use only $\omega$. In the notation $q_n,v_n$ of the tower, introduce $\widehat v_n=(v_n-hTq_n)/(ux^u)$. At the first step,

$$
 q_1=(D+1)\beta,\qquad \widehat v_1=(D+1+u)H\beta_1 .
$$

Indeed $Y''''-hT(X'''')$ is the variation of $T^4 x$ at fixed $x$: the variation of $T$ there is $h\omega T$, by the commutator of $T$ with $hT$. The identity $(D+1)\beta=T^4x$ holds for any $W$.

The off-diagonal operator after subtracting $hTq_n$ satisfies

$$
 \begin{aligned}
 &(2-b)YT^3+(4-2b)(TY)T^2+(T^2Y)T+(P_{b/2}-u)hT-hTP_0\\
 &\hspace{20mm}=6(D+1)h\omega K D^2,\qquad
 P_\alpha=D+2(D+1)K D(D+\alpha).
 \end{aligned}
$$

To check it, divide the left side by $6h$. The coefficients at $T^3,T^2,T$ after using the equation for $\omega$ are $x\omega,\ 2W\omega+x\Omega_2,\ (W-xJ/W)\Omega_2+(J-xTJ/W)\omega$. These are also the coefficients on the right since $KD^2=WT^2+(W^2/x-J)T$.

Remove the row factors $D+1,D+1+u$ from the unmarked and corrected marked components. Their column starts at $(\beta,H\beta_1)^{\mathsf T}$ and is propagated by $\mathcal Q-n$, where

$$
 \mathcal Q=D I+
 \begin{pmatrix}K&0\\3K H\gamma&K\end{pmatrix}
 \begin{pmatrix}f_0(D)&0\\0&f_1(D)\end{pmatrix},
 \qquad f_0(i)=2i^2(i+1),\quad f_1(i)=2i(i+u)(i+1+u).
$$

The factor $i$ in $f_1$ uses $b=-2u$. It would be $i+u$ in the older frequency direction.

## 3. Reverse propagation

The reversed column selecting the second component at degree $m$ has constant column $(0,1)^{\mathsf T}$ and satisfies

$$
 DZ_1=f_1(m-D)(K Z_1),\qquad
 DZ_0=f_0(m-D)(K Z_0+3K H\gamma Z_1).
$$

These identities result from transposing under the coefficient pairing $[x^m]$. On degrees $1,\ldots,m$, $\mathcal Q$ has distinct scalar diagonal blocks $1,\ldots,m$ and is triangular. Back substitution gives the left eigenrow at $m$ with the prescribed last block. The corresponding last row of $\prod_{n=1}^{m-1}(\mathcal Q-n)$ is $(m-1)!$ times that eigenrow, since the product kills the other eigenspaces. Extracting the leading coefficient of $\widehat v_m$ gives

$$
 \begin{aligned}
 g_m(1+u,-2u)-m a_m&=u(m+1+u)(m-1)!\,S_m(u),\\
 S_m(u)&=[x^m](\beta Z_0+\beta_1 H Z_1),\\
 (-1)^{m+1}(1+u)V_m(1+u)&=a_m+u(m-1)!\,S_m(u).
 \end{aligned} \tag{1}
$$

The last equality is polynomial, including $u=-m-1$.

## 4. An integral triangular connection

Write $Z=(Z_0,H Z_1)^{\mathsf T}$, $P=\operatorname{diag}(0,\lambda)$, $\nabla=D-P$ and
$K_* = K\begin{pmatrix}1&3\gamma\\0&1\end{pmatrix}$. Put $A=\operatorname{diag}(f_i(m))_{i=0,1}$ and $\phi_i(s)=(f_i(m-s)-f_i(m))/s$. The diagonal matrix polynomial $\phi$ acts row by row. Then $Y_*=Z-\phi(\nabla)(K_*Z)$ satisfies $\nabla Y_*=A K_* Z$. Set

$$
 G=I+\phi(\mathcal D)(K_*G),\qquad
 N=P+A K_*G,\qquad
 \mathcal D U=D U-PU+U N.
$$

This is an integral triangular recursion over $\mathbb Z_7[m,u][[x]]$. Each occurrence of the unknown on the right costs at least one order in $x$. If $D Y_*=NY_*$ with initial column $(0,1)^{\mathsf T}$, the identity $\nabla(UY_*)=(\mathcal D U)Y_*$ shows $Z=GY_*$ solves the reverse system. Uniqueness by degree justifies the substitution.

Write $n=N_{00}$ and $E=\exp\int n\,d\log x$ with initial value 1. The first diagonal entry is the scalar system of [the slopes proof, §3](../kernel/slopes/README.md), independent of $u$. At $u=0$ the diagonal entries agree and $N_{01}=3Dn$. Indeed $a\mapsto aI+3(Da)e_{01}$ preserves products and differentiation. It gives precisely $K_*$ at $u=0$, and $P=0$, so the same assignment applies by recursion to $G,N$. Here $e_{01}$ denotes the upper off-diagonal matrix unit.

Put $R=I+3n e_{01}$, $Y_*=E R J_*$ and $F=(\beta,\beta_1)G R$. Thus

$$
 S_m(u)=[x^m]E F J_*,\qquad
 D J_*=u\,C J_*,\quad C=\frac{R^{-1}((N-nI)R-DR)}u .
 \tag{2}
$$

The initial column is unchanged. $F$ and $C$ are integral and start in degree at least 1. The first column of $C$ is zero. If $49\mid f_0(m)$ the top row of $C$ is zero modulo 7, since $N_{01},n$ are multiples of $f_0(m)$ and the numerator has zero constant coefficient in $u$.

## 5. The two factorial normalizations

Set $u=7z$, $m=r+49k$, $q=7k+d$, $d=\lfloor(r-1)/7\rfloor$, $a=m-7q\in\{1,6,7\}$. In (2) both $F,C$ reduce modulo 7 independently of $k,z$.

Write $n_i=[x^i]n$. For the two classes $13,29$ use $s=(n_{49}-n_7)/7$ with residues $4,6$ respectively. On all the other lines of Theorem 1 use $s=0$. Then

$$
 E=E_\circ\exp(s x^{49}/7),\qquad
 v([x^i]E_\circ)\ge-\lfloor i/84\rfloor,\qquad
 [x^i]E_\circ\in\mathbb Z_7\quad(0\le i\le97).
$$

For $13,29$ these are the scalar estimates in [the slopes proof, §3](../kernel/slopes/README.md) **before** multiplying by $\beta G_{00}$. In its Artin–Hasse factorization the residual logarithm below degree 98 has coefficients divisible by 7 except at 49 where it is integral and can occur only once. For the other lines $49\mid f_0(m)$, so $v(n_i)\ge2$. The loss per degree in the exponential is at most $\max_{h\ge0}(h-2+1/6)/7^h=1/294$. In all cases $E_\circ$ through degree 48 is independent of $k$ modulo 7, since the difference in the logarithms is divisible by 7 there by polynomial dependence of $n_i$ on $m$.

For **any** $1\le a'\le7$ put $D^{a'}_j=j![x^{7j+a'}]E F$. These rows are integral, and if $j=7l+e$ with $0\le e<7$ then

$$
 D^{a'}_{7l+e}\equiv(-s)^l D^{a'}_e
 =(-s)^l e![x^{7e+a'}]E_\circ F\pmod7. \tag{3}
$$

Indeed the exponential term of index $L$ has $L\le l$ since $F$ starts at degree 1. The factor $j!/(7^L L!)$ has valuation $l-L+v(l!/L!)$. At $l-L=1$ the remaining coefficient of $E_\circ$ has index at most $48+49=97$, hence no loss. For $l-L\ge2$, $48+49(l-L)<84(l-L)$ suffices. The term $L=l$ gives (3) by grouping the nonmultiples of 7 in the factorial into blocks, each with product $-1$ modulo 7. In particular the base rows in (3) are independent of $k$ modulo 7.

Now put $b_n=\lfloor n/7\rfloor![x^n]J_*$. These columns are integral by induction from (2). For $7\nmid n$ the factor $7z/n$ makes $b_n$ zero modulo 7. For $n=7j>0$ division by $j$ replaces $j!$ by $(j-1)!$. Only earlier indices divisible by 7 can contribute. Write $y_j=\bar b_{7j}$, $y_0=(0,1)^{\mathsf T}$. Thus

$$
 y_j=z\sum_{i=1}^{\min(j,7)}
 (j-1)_{\underline{i-1}}\bar C_{7i}\,y_{j-i},
 \qquad C_i=[x^i]C . \tag{4}
$$

Here the falling factorial is zero modulo 7 for $i>7$. In each block starting at $7l$, the recursion at $7l+e$ for $1\le e\le7$ cannot reach before $7l$ because then the product contains $7l$. The first column of $C$ is zero. Writing $y_7=(b,w)^{\mathsf T}$, we obtain $y_{7l+e}=w^l y_e$ for $1\le e\le7$ and in particular $y_{7l}=(b w^{l-1},w^l)^{\mathsf T}$ for $l>0$. No division by $w$ is involved.

## 6. Collapse to a single multiplier

The convolution for $q! S_m(7z)$ is integral term by term. Indeed, for $0\le n<m$ the two factorial indices $\lfloor n/7\rfloor$ and $\lfloor(m-n-1)/7\rfloor$ sum to at most $q$. Terms with $7\nmid n$ vanish modulo 7. The rest give

$$
 q!S_m(7z)\equiv
 \sum_{j=0}^q\binom qj D^a_{q-j}y_j
 \equiv (w-s)^k\sum_{e=0}^d\binom de D^a_{d-e}y_e . \tag{5}
$$

For the second equality put $j=7l+e$. Modulo 7 the binomial factor is $\binom kl\binom de$, so only $e\le d$ survives. Apply (3) and (4). The only correction to $y_{7l+e}=w^l y_e$ occurs for $e=0$, $l>0$ in the first entry. For $49\mid f_0(m)$ this entry vanishes because the top row of $C$ vanishes modulo 7. For $r=13,29$ the first entry of the row $D^a_d$ is zero modulo 7. Indeed it is $d! [x^r]E\beta G_{00}$ at the base point, which is $d! T_r$ in the slopes notation, where $T_{13}\equiv7$, $T_{29}\equiv28$ modulo 49. Thus the correction always drops out. The sum over $l$ gives (5).

By (1), the prefactor multiplying $q! S_m(7z)$ in $B_m$ is

$$
 (-1)^{m+1} z\frac{(m-1)!}{7^q q!}
 \equiv (-1)^{m+1+q} z(a-1)!\pmod7 .
$$

It too is independent of $k$ modulo 7. This proves a fixed multiplier $M=w-s$ on each progression, determined by its first two polynomials since the first is nonzero. [zoom.py](zoom.py) computes those two polynomials by the exact marked recurrence of [weighted7.md](weighted7.md), giving [the stated table](zoom.txt). For depth $m$ the calculation uses $q+2$ integer values of $z$. This is exact modulo $7^{q+2}$ before division since the omitted powers in $V_m(1+7z)$ have coefficients divisible by $7^{q+2}$, and taking a remainder by the monic node polynomial preserves this divisibility. The degree and order in Theorem 1 now follow by multiplication. The extension in $k$ uses (5), independently of any numerical extrapolation.

## 7. Rational multiplicity and splitting

Let $r=13,29$, $w_0=v(m+1)=1,0$ respectively. The earlier [scalar valuation](../kernel/slopes/README.md) gives

$$
 v(V_m(1))=q+1+D_0,\qquad D_0=w_0+v(k-\kappa_r),\quad
 \kappa_r\equiv6\pmod7 .
$$

As $V'_m(1)=2m V_m(1)/(m+1)$, its valuation is at least $q+1$. Reading $[z^2]\bar B_m$ gives Theorem 2 since this is the reduction of $7^{1-q}(V''_m(1)/2+V'_m(1))$.

There is a sharper dichotomy over $\overline{\mathbb Q}_7$ inside $v(t-1)>1$. In the coordinate $t=1+7z$, divide $tV_m(t)$ by $7^{q+1}$ to obtain

$$
 A(1+7\ell z)+z^2 U(z),\qquad
 A=V_m(1)/7^{q+1},\quad \ell=(3m+1)/(m+1),
 \quad U\in\mathbb Z_7[z],\quad U(0)\in\mathbb Z_7^\times .
$$

Here $7\ell$ is integral. If $D_0=0$ there are no roots in this open disk. If $0<D_0<\infty$, exactly two simple roots occur, both with $v(t-1)=1+D_0/2$. Indeed a root there must satisfy $2v(z)=D_0$ by equality of the two valuations. Substitute $z=\sqrt{A}\,\xi$ and divide by $A$. The reduction $1+U(0)\xi^2$ has two simple nonzero roots over the residue field of a finite extension, each lifting uniquely. If $A=0$, the only root there is the double root at $t=1$.

On any line of Theorem 1, **conditional on** $V_m(1)=0$, the root count with multiplicities in $v(t-1)>1$ is $\operatorname{ord}_0\bar B_m$, and on $v(t-1)=1$ it is $q+1-\operatorname{ord}_0\bar B_m$. Indeed $B_m$ then equals the normalized $tV_m(t)$ and its reduction is nonzero. Factoring it over a splitting field, normalize each linear factor to have maximum coefficient norm 1. A root outside the closed $z$-disk contributes a constant to the reduction, an interior root contributes a multiple of $z$, and a unit root a degree-one factor with nonzero constant term. The extra root $t=0$ lies outside. In particular an order of one rules out vanishing by the first variation. Higher orders alone do not force or exclude a rational double root.

## 8. When the close pair is defined over the ground field

Suppose $j=v(k-\kappa_r)<\infty$, $D_0=w_0+j>0$, and let $\epsilon=(k-\kappa_r)/7^j\bmod7$. The leading unit of the two roots is determined by
$$
 -\frac{A}{7^{D_0}U(0)}\equiv
 \begin{cases}
  2\epsilon & r=13,\\
  5\epsilon & r=29
 \end{cases} \pmod7. \tag{6}
$$
To check the signs, use $T_m=a_m/((m-1)!(m+1))$ and $F_r(k)=7^k k!s^{-k}T_m$ of [the slopes proof](../kernel/slopes/README.md), distinct from the row $F$ in (2). Its divided difference gives $F_r(k)/7^{1+j}\equiv c_r\epsilon$ with $(c_{13},c_{29})=(1,4)$. Indeed $F_r/7$ reduces coefficientwise to $c_r(1+k)$ and vanishes at $\kappa_r$. Factoring multiples of 7 twice gives
$$
 \frac{(m-1)!}{7^{q+k} k!}\equiv (-1)^{q+k}(a-1)!d!\pmod7.
$$
Since $U(0)\equiv u_r(-s)^k$ with $(u_{13},u_{29})=(1,5)$, the multiplier of $\epsilon$ on the left of (6) reduces to $(-1)^{m+q}(a-1)!d!\,(m+1)7^{-w_0}c_r/u_r$. Substitution proves (6).

Both roots lie in $\mathbb Q_7$ if and only if $D_0$ is even and the right side of (6) belongs to $\{1,2,4\}$. For odd $D_0$ the valuation is not integral. For even $D_0$ scale $z=7^{D_0/2}\xi$ and reduce to the square equation given by (6), whose two simple roots lift if they are in $\mathbb F_7$. The [simultaneous classes theorem](ray.md) with $m\equiv r+49(\kappa_r+7^j\epsilon)\bmod7^{j+3}$ realizes every prescribed $j\ge1$ and nonzero $\epsilon$, even after fixing any finite binary prefix. Thus the distinction between splitting and coalescence persists to arbitrary precision.
