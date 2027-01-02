# The real trajectory and its unique square-lattice level

Original idea by Yuta Shibahara. Research developed jointly with AI.

The variable $u$ is auxiliary. The spin Hamiltonian in [Part III](../../soliton.pdf) does not evolve in this time. The real solution constructed here has the original formal series as its asymptotic expansion. See [growth of those coefficients](borel.md).

## 1. The mechanical system

Write $D=W\partial_x$, $V=DW$ and take

$$
r=\sqrt x,\qquad u=(1-V)/r,\qquad v=-W.
$$

The equation $W=x+W^2W'-2xW(WW')'$ gives $2xDV=x-W(1-V)$, so $Du=-1/(2r)$. Thus

$$
\frac{dr}{du}=v,\qquad\frac{dv}{du}=2r(1-ur),\qquad
H=\frac{v^2}{2}-r^2+\frac23ur^3,\qquad \frac{dH}{du}=\frac23r^3.
\tag{1}
$$

Conversely, wherever $r>0$, $v<0$, set $x=r^2$ and $W(x)=-v$. We recover $WW'=v'/(2r)=1-ur$ and the original equation.

**Theorem.** There is a unique solution with $r=1/u+O(u^{-3})$ as $u\to+\infty$. It extends to $[0,\infty)$ with $r>0,\ v<0$. The scaled energy parameter

$$
A=1+6u^2H=1+3(uv)^2-6(ur)^2+4(ur)^3
$$

decreases strictly from 1 to $-1$ as $u$ increases from zero to infinity. In particular there is exactly one level with $A=0$. See the [full certificate](orbit.txt) for decimal bounds. Uniqueness refers to $j=1728$ on this branch. It does not exclude complex multiplication by other orders at other levels. Existence and the asymptotic expansion have an analytic proof. The global monotonicity and decimal bounds use a finite integer certificate.

## 2. A frozen energy curve

Fix $u>0$ and hold that value in the potential. Put $a=ur,\ b=uv,\ h=u^2H$. The scaled energy curve is

$$
b^2=2h+2a^2-\tfrac43a^3,\qquad
6b^2=2A+3z-z^3,\qquad z=2a-1,\quad A=1+6h .
$$

Its complex Weierstrass equation is $Y^2=z^3-3z-2A$ after a constant change of ordinate. Thus

$$
\Delta=1728(1-A^2),\qquad j=\frac{1728}{1-A^2}.
\tag{2}
$$

Here $\Delta$ uses the short Weierstrass convention $-16(4a_4^3+27a_6^2)$. The critical values of the scaled potential are $0$ and $-1/3$. At their midpoint $h=-1/6$, the roots are $0,\pm\sqrt3$. The automorphism $(z,Y)\mapsto(-z,iY)$ has square the group inverse. Over $\mathbb C$ the endomorphism ring contains $\mathbb Z[i]$, already a maximal imaginary quadratic order. Its lattice is square up to homothety. See [MIT 18.782, §26](https://math.mit.edu/classes/18.782/2013fa/LectureNotes26.pdf) and [LMFDB 32.a3](https://www.lmfdb.org/EllipticCurve/Q/32/a/3) for the convention and a standard model over the complex numbers. Over other fields the constant twist may matter.

The orbit of (1) goes through the family of curves. It does not stay on any one of them since $H$ changes. See [the frozen period](period.md) for the precise role of this family.

## 3. Analytic solution at positive infinity

Put $r=1/u+y$. Then $y''+2y=-2/u^3-2uy^2$. On $u\ge16$ consider the integral map

$$
(\mathcal T y)(u)=\int_u^\infty
\frac{\sin(\sqrt2(t-u))}{\sqrt2}(-2t^{-3}-2t\,y(t)^2)\,dt .
$$

In the norm $\sup u^3|y|$, the radius-three closed ball of continuous functions is preserved. Integration by parts bounds the contribution of the prescribed forcing by $2/u^3$. The quadratic one is bounded by $18/(4\sqrt2\,u^4)$. The Lipschitz constant is at most $12/(4\sqrt2\cdot16)<1$. The fixed point solves the equation by differentiating the integral. Conversely any solution $y=O(u^{-3})$ must equal its integral, since the difference solves the homogeneous oscillator equation and tends to zero. It enters the same ball on a sufficiently late ray, which gives uniqueness.

For $N\ge1$ define

$$
R_N=\sum_{k=0}^N c_k u^{-2k-1},\quad c_0=1,\quad
c_n=-n(2n-1)c_{n-1}-\sum_{i=1}^{n-1}c_i c_{n-i}.
$$

Substitution gives $\mathcal R_N=R_N''-2R_N+2uR_N^2=O(u^{-2N-3})$. For any twice differentiable comparison $P$, put $e=r-P,\ Y=(2e^2+(e')^2)^{1/2}$. Then

$$
e''+2e=4(1-uP)e-2ue^2-\mathcal R_P,\qquad
|Y'|\le 3|1-uP|Y+uY^2+|\mathcal R_P| .
\tag{3}
$$

The integrated bound holds also at $Y=0$ by the oscillator variation of constants. For $P=R_N$ the derivative of the integral gives $Y=O(u^{-2})$ initially. Since $e=O(u^{-3})$, we can use the sharper estimate $2ue^2=O(u^{-2})Y$ in (3). Integration from infinity improves the exponent by one at a time until $Y=O(u^{-2N-2})$. Using $N+1$ also gives the differentiated expansion through any prescribed order. Therefore on writing $t=1/u^2,\ a(t)=\sum c_nt^n$ we have, in asymptotic series,

$$
x=t a^2,\qquad W(x)=t(a+2ta').
$$

By substitution and triangular uniqueness this is the original formal $W$. In particular $A\to-1$ at infinity.

For existence on the remaining interval, $H<0$ for large $u$. Going backwards on the positive branch, $H$ decreases, so $r$ cannot reach zero. For $u\ge0$ the inequality $|v|< \sqrt2 r$ now prevents blow-up and keeps $r$ positive on every bounded interval. Ordinary continuation reaches $u=0$ with $A(0)=1$. This already proves at least one crossing without a computer.

## 4. Rigorous error control and uniqueness

Run [orbit.py](orbit.py) with assertions enabled. It uses integer and rational arithmetic. Along (1),

$$
A'=6u\big(v^2-2r^2(1-ur)\big).
$$

**Tail from infinity.** Set $U=128$, $N=90$. The sum $\rho$ of the absolute residual coefficients of $R_N$, weighted by their powers of $U^{-1}$, is below $7\cdot10^{-80}$. Hence $|\mathcal R_N(u)|\le\rho(U/u)^{2N+3}$. Direct coefficient sums also give $|1-uR_N|<2/u^2$. Set $E=2U\rho/(2N+2)$. Then for $u\ge U$ we have $Y(u)\le E(U/u)^5$. Indeed (3) integrated from infinity under this proposed bound gives, after division by $E(U/u)^5$, at most

$$
\frac12+\frac{8}{U}+\frac{EU^2}{8}<1.
$$

Here the last two terms bound the linear and quadratic error integrals respectively. The estimate holds near infinity by the preceding asymptotics and cannot first fail as $u$ decreases. Including this error, the code bounds $|ur-1+u^{-2}|<6/u^4$ and $|u^2v+1|<4/u^2$. In particular $r>0,v<0$ and $A'<0$, since for $0\le t\le U^{-2}$ we have $(1+4t)^2<2(1-t-6t^2)^2(1-6t)$ by checking the endpoints of the monotone factors.

**Finite mesh.** Put $M=16,\ D=2^{360}$. Step backwards from $u=i/M$ to $(i-1)/M$ with $s=i-Mu$. Use a polynomial $P=\sum_{k=0}^{64} a_k s^k/D$ with integer coefficients and prescribed initial value and derivative. Each next coefficient is chosen by integer division to reduce the residual $M^2 P_{ss}-2P+2uP^2$. What matters is the exact residual of the resulting polynomial. The program sums absolute values of all its coefficients up to degree 129, including rounding discrepancies. Write this bound as $R/(MD^2)$, and similarly use $B/(MD)$ for $|1-uP|$. With $Y\le E_0/D$ at the start, and provisionally $Y\le\epsilon/D$ throughout, (3) over any subinterval starting at this node gives

$$
D\sup Y\le \frac{M^2 D E_0+R}{M^2D-3B-i\epsilon}.
$$

Here $\epsilon=\lceil D/10^{60}\rceil$. The denominator is checked positive. The ceiling of this fraction is below $\epsilon$, so the provisional bound holds by continuity. This ceiling gives the next node's error numerator. The mesh starts with the tail bound plus initial rounding, and successive values and derivatives match exactly at all nodes.

On each segment, use the constant coefficient minus the sum of the absolute nonconstant coefficients to bound $P$ and $1-uP$ below, and the corresponding upper and lower bounds for $-MP_s$. Add the certified errors in $r,v$ and multiply the one for $r$ by at most $i/M$ for $ur$. The code checks $r>0,\ v<0,\ 1-ur>0,\ v^2<2r^2(1-ur)$ on all 2,048 closed segments. Thus $A'<0$ everywhere on the positive ray. Finally bisect $A$ on $[14/16,15/16]$ for 198 steps, checking both signs by interval arithmetic with outward rounding. Interval evaluation of the last enclosure gives $r_*,x_*,W(x_*)$ and $u_*r_*$. The name CM in the output refers specifically to the square lattice.
