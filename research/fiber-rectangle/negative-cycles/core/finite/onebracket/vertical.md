# When the largest exponent of the marked input cancels

**柴原勇太 (Yuta Shibahara, corcondor) × AI** · Research draft,
2 January 2027 JST. The question of losing the signal on specialization
is Shibahara's. The calculations and proof proposal are by AI.
Use [the conventions of the variation proof](variation.md) throughout.
Here $n$ is the absolute frequency, $q$ the absolute exponent of $v$.
All rational expressions below are evaluated at $n\ge2$ or treated
in $\mathbb Q(n)$ before clearing denominators.

## 1. Statement

Let $\nabla g(n)=g(n)-g(n+1)$, $a_n=n^D-1$,
$P_r(n)=\prod_{j=0}^{r-1}a_{n+j}$, and
$R(n)=(n^E-1)/(n^D-1)$. The first formula holds for every even
outer exponent $D\ge2$:
$$
 [q^{r-1}]J_F(n,q)=P_r(n)\nabla^{r-1}R(n)\qquad(r\ge2).         \tag{1}
$$
Here $\nabla$ is a **negative** forward difference. For $D=2$
and $E\ge4$ even, $R(n)=1+n^2+\cdots+n^{E-2}$.
The right side is nonzero with sign $(-1)^{r-1}$ for
$2\le r<E$, as follows by expanding ordinary forward differences
of each monomial. It vanishes identically for $r\ge E$.

**Theorem.** If $D=2$ and $r\ge E\ge4$, the next coefficient is
$$
 \boxed{\begin{aligned}
  [q^{r-2}]J_F(n,q)&=(r-1)!\,P_r(n)
   \left((E-2)\mathbf1_{r=E}-\frac{B_{r,E}}{(n)_r}\right),\\
  B_{r,E}&=(r-1)(2^{E+1}-2)-3Er+6,\qquad
  (n)_r=n(n+1)\cdots(n+r-1).
 \end{aligned}}                                                 \tag{2}
$$
It is positive for $r=E$ and negative for $r>E$ at every integer
$n\ge2$. Indeed $B_{r,E}>0$ already at $E=4$ and increases with
$E$. For $r=E$, $B_{r,r}<r2^{r+1}<(r-2)(r+1)!$ by induction,
and $(n)_r\ge(r+1)!$. Thus the drop in degree is **exactly one**.
For the original $(3,5)$ and $r\ge5$ this gives
$$
 [d^{r-2}]j_F(s,d)=
 -6(3r-4)(r-1)!\ s(s+r+1)\prod_{j=2}^{r-1}(s+j).
$$
The factor $3r-4$ also occurs in the [earlier lattice variation](../eleventh/order.md).
The calculation below allows the terminal letter to vary.

## 2. Two largest powers and a shift commutator

Write $A=\sigma_{D+1}$, $B=\sigma_{E+1}$, $F_r=\operatorname{ad}_A^{r-1}B$,
and use $V_H=[\mathcal S_H,U]_0$. Define $C_r,D_r$ by
$$
 dV_{F_r}(p)[v^q p^n]=-v^{q+M+2}p^{n+r} P_r(n)
       (C_r(n)q^r+D_r(n)q^{r-1}+\cdots).                        \tag{3}
$$
By [(6)](variation.md), at $r\ge2$ the first coefficient of $J_F$
is $P_r C_r$. At $r\ge3$ with $C_r=0$ the second is $P_r D_r$.
At depth one the scalar on the left of (3) is
$-(n^E-1)q-E(n^E+n)$.

Consider just the highest $\partial_z$ power in the linearized field.
For the outer generator it has coefficient
$$
   -v^{D+2}\big(U_\xi\partial_\xi^D-(\partial_\xi^{D+1}U)\big).
$$
The second term in parentheses acts by multiplication. This formula
holds even if $U$ depends on $z$. The Hessian terms in §4 of
[the variation proof](variation.md) have order at most $r$
in $\partial_z$, one short of the new leading order. Derivatives
in $z$ hitting coefficients also miss that order. Thus, after
extracting the minus sign and the powers of $v$, the leading operator
is the ordinary iterated commutator of the operators in parentheses.
At $p$ these are the two shifts
$$
 A_0:p^n\longmapsto a_n p^{n+1},\qquad
 B_0:p^n\longmapsto a_n R(n) p^{n+1}.
$$
The order-$r$ coefficient without the minus sign is
$M_r=\operatorname{ad}_{A_0}^{r-1}B_0$. Divide each shift by $P_r$.
Left composition by $A_0$ leaves the scalar unchanged and right
composition shifts its argument by one. This proves
$C_r=\nabla^{r-1}R$ and (1), with $C_1=R$.

## 3. A derivative of the leading commutator

From now on $D=2$. Then $M+2=4r+E-2$ and
$V_A(p)=-2v^4p^2$. Mark the change of $U$ by $v^4p^2$, without
the factor $-2$. Once the common power of $v$ is removed, the two
shift variations $\delta A_0,\delta B_0$ have length two and
coefficients $2(n^2-4)$ and $2(n^E-2^E)$. Divide by $P_2(n)$ and set
$$
 \begin{aligned}
 h(n)&=\frac{2(n-2)}{(n-1)n(n+1)}
      =-\frac1{n-1}+\frac4n-\frac3{n+1},\\
 k(n)&=-\frac1{n-1}+\frac3n,\qquad h=\nabla k,\\
 S(n)&=h(n)\left(\frac{n^E-2^E}{n^2-4}-R(n)\right)
               -k(n)(R(n+1)-R(n)).
 \end{aligned}
$$
Here the quotient at 2 is its polynomial value. If $K_0$ is
the length-one shift with coefficient $a_nk(n)$,
$\delta A_0=[A_0,K_0]$ and
$\delta B_0=[B_0,K_0]+P_2(n)S(n)$, the last term a shift of length
two. Differentiate $M_r$ and use Jacobi. Its marked scalar divided
by $P_{r+1}(n)$, denoted by $\dot C_r$, is therefore
$$
 \dot C_r(n)=k(n)C_r(n+1)-k(n+r)C_r(n)+\nabla^{r-1}S(n).        \tag{4}
$$
In (4) the scalar is the variation of the *operator*, divided
after variation. It is not a derivative of the fraction $C_r(n)$
with respect to $n$.

## 4. The second coefficient

Put $H_0(n)=2n/(n-1)$. The two compositions in the derivative
of the flow bracket contribute, in order, the arguments
$(n+1,q+4)$ for the inner word following the outer generator
and $(n+r,q+4r+E-2)$ for the generator following the inner word.
Equation (3), including its minus sign, gives
$$
 \begin{aligned}
 D_{r+1}(n)={}&\nabla D_r(n)
 +(4r+E-2+H_0(n+r))C_r(n)\\
 &-(4r+H_0(n))C_r(n+1)-2\dot C_r(n)
               +\mathbf1_{r=1}E h(n).
 \end{aligned}                                                  \tag{5}
$$
In detail the product $dV_{F_r}dV_A$ has positive sign before
the normalization in (3) and contributes the shifted $C_r(n+1)$
with a minus sign afterwards. The term $d^2V_{F_r}[V_A,\cdot]$
gives $-2\dot C_r$. For the other Hessian,
$-d^2V_A[V_{F_r},\cdot]$, the highest possible degree in $q$
is one. For $r=1$, $V_{F_1}(p)=-Ev^{E+2}p^2$ gives exactly the
last term in (5).

Set $H=H_0+2k=2+6/n$, $H_r^*(n)=\sum_{i=0}^{r-1}H(n+i)$.
Substitution of (4) in (5) and telescoping yield, for $r\ge2$,
$$
 \begin{aligned}
 D_r={}&(H_r^*+2r(r-1)) C_r+\nabla^{r-1}(D_1-HR)\\
       &+(r-1)\nabla^{r-2}\big((E-2)R-2S\big)
           +E\nabla^{r-2}h .
 \end{aligned}                                                   \tag{6}
$$
Indeed the term $H(n+r)C_r(n)-H(n)C_r(n+1)$ changes
$\nabla(H_r^* C_r)$ to $H_{r+1}^* C_{r+1}$. The remaining
$4r C_{r+1}$ increments $2r(r-1)$ to $2(r+1)r$.
The inhomogeneous source $(E-2)C_r-2\nabla^{r-1}S$ accumulates
$r-1$ copies, and the last term of (5) occurs only once.
The initial value is $D_1=E(n^E+n)/(n^2-1)$.

## 5. The terms that survive

First $D_1-HR=(E-2)R+E/(n-1)-6R/n$. Since $R(0)=1$,
the last fraction differs from $-6/n$ by a polynomial of
degree at most $E-3$. Next, writing $B=2^E-1-3E/2$,
$$
 S(n)=B\left(\frac1n-\frac1{n+1}\right)
                        +\text{a polynomial of degree at most }E-4 .
$$
Indeed the potential residue at 1 is zero because
$(1-2^E)/(1-4)=R(2)$. Those at $0,-1$ are $B,-B$;
the degree bound follows at infinity. Finally
$$
 \nabla\left(\frac E{n-1}-\frac6n\right)+Eh
               =(3E-6)\nabla(1/n),\qquad
 \nabla^{r-1}(1/n)=\frac{(r-1)!}{(n)_r}.
$$
For $r\ge E$ we have $C_r=0$ and
$\nabla^{r-2}R=(r-2)!\mathbf1_{r=E}$ (the surviving exponent
is even). Substitution in (6) leaves the coefficient
$3E-6-2(r-1)B=-B_{r,E}$ in front of $(r-1)!/(n)_r$.
This proves (2).

[Exact symbolic checks](marked.py) · [independent full-grid checks](grid.py)
