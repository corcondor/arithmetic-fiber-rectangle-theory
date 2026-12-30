# Eliminating the static series for the original bracket

Original idea by Yuta Shibahara. Research developed jointly with AI.

This is a direct link from the time-dependent Hamiltonian to the path formula for $L_n=L_{G_n}$. It does not require reducing the Hamiltonian modulo a prime. Use

$$
 D=W\partial_x,\quad V=DW=WW',\quad
 W=x+WV-2xWV',\quad B=D^3 W=D^2V.
$$

Let $C\in x\mathbb Z[[x]]$ be the unique triangular solution of $C+2\partial_x(W^3\partial_x C)=B$ used in [the prime-power limits](../seventh/cartier.md). Write $S_n=L_n/(4^{n-1}(n-1)!)$. The series $C$ results from freezing the moving denominators in that path sum. This operation differs from freezing the time variable in the cubic energy.

## 1. Exact identities in characteristic zero

The following identities specify $C$ without a second differential equation:

$$
 \boxed{\ 10WC=3V-1+\frac{W(1-V)^2}{x},\qquad
 10C=\partial_x(2W-2V+V^2).\ } \tag{1}
$$

**Proof.** Use [the Hamiltonian coordinates](curvature.md) $x=r^2,\ u=(1-V)/r,\ v=-W,\ dr/du=v,\ dv/du=2r(1-ur)$. For the rest of this proof dots denote $d/du$. Write $A=WC$. Since $W^2DC=WDA-VA$, differentiation gives

$$
 D(W^2DC)=W D^2 A-(DV)A.
$$

Using $1-2DV=W(1-V)/x$, the equation for $C$ becomes

$$
 (1-V)A+2xD^2 A=xD^2 V.
$$

As $D=-(2r)^{-1}d/du$, define $QY=\ddot Y-(v/r)\dot Y+2urY$. The equation is now

$$
 QA=\tfrac12 QV-ur(1-ur).
$$

Direct differentiation gives $Q1=2ur$, $Qv=-2r^2$, and

$$
 Q(u^2v-2ur)=4ur-10u^2r^2 .
$$

Thus $A=V/2-(u^2v-2ur+3)/10=(2-3ur-u^2v)/10$ solves the equation. This gives the first expression of (1). For the second observe that

$$
 2D(W-V+V^2/2)=2V-2(1-V)DV
 =3V-1+W(1-V)^2/x.
$$

The derivative expression is in $x\mathbb Q[[x]]$ since $W,V$ both start with $x$. Uniqueness of the triangular solution proves (1), including its integrality.

There is a second cancellation. The original equation gives $2V'=1/W-(1-V)/x$. Multiply by $xV$ and use $V/W=W'$ to obtain

$$
 x\partial_x(W-V^2)=V-V^2,\qquad
 W-V=(x\partial_x-1)(V^2-W).
$$

It follows for every $n\ge1$ that

$$
 \boxed{\ 10[x^n]C=(n+1)[x^{n+1}]\big((2n+1)V^2-2nW\big).\ } \tag{2}
$$

In particular $n$ divides $[x^{n+1}](W-V)$, and $n+1$ divides $10[x^n]C$. Both are integral statements.

## 2. A one-series test at prime powers

Let $p$ be prime, $n=kp^a$ with $k\ge1$, $b=\lfloor\log_p k\rfloor$, $a>b$. Then $S_n$ is $p$-integral and

$$
 \boxed{\ 10S_n\equiv[x^{n+1}](WW')^2\pmod {p^{\,a-b}}.\ } \tag{3}
$$

Indeed the [ordinary path recursion](../sixth/ternary.md) uses for $0<i<n$ the factor
$i^2/(n-i)=-i-n+n^2/(n-i)$. Its difference from $-i$ has valuation at least $a-b$ since $n<p^{a+b+1}$. After this replacement, the recursion has generating function $C$. Hence $S_n\equiv[x^n]C\bmod p^{a-b}$. Substitution into (2) proves (3). For $p=2,5$, retain (2) and compute its right side modulo $p^{a-b+1}$ before dividing by 10 to recover $S_n$ at full precision.

For $p\nmid10$ let $e=\nu_p([x^{n+1}](WW')^2)$. If $e<a-b$, we obtain

$$
 \nu_p(L_n)=\nu_p((n-1)!)+e.
$$

The condition is sufficient. It does not require $p$ to be a good prime. It also does not decide the cases with $e\ge a-b$. For example, (3) gives a unit for $n=p=7$ and gives zero modulo 23 for $n=p=23$, even though 23 is good and 7 is not. The good-prime test explicitly leaves index $0\bmod p$ outside its conclusion.

## 3. Checks

[The script](static.py) compares the characteristic-zero identity to the original triangular equation, then computes the moving denominators with [the existing path implementation](../sixth/lift.py) while using only the nonlinear equation for the other side. It checks prime powers as well as cofactors larger than $p$, and checks the guard digit when $p=2,5$. [Recorded output](static.txt).
