# A ninth power in the inverse of the original differential equation

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
Shibahara proposed using the generation rule of the single iterated
bracket to distinguish it from polynomial modifications. Here the
nonlinear equation from that rule fixes the leading binary digits
of two inverse series. No modified polynomial is used.

## 1. Formal inversion

Let $v_2(0)=+\infty$. Use $W=x+O(x^2)$ given by
$$
 W=x+W^2W'-2xW(WW')',\qquad V=WW'.
$$
Write $u=W$, $x=u(1-u a(u))$, $V=u v(u)$. With $\delta=u\partial_u$,
$$
 v^{-1}=1-u(2+\delta)a,\qquad
 a=v-2v(v+\delta v)+2u a v(v+\delta v).                  \tag{1}
$$
Indeed $dx/du=1/v$ and $dV/dx=v(v+\delta v)$. These triangular
equations determine integral series with $v(0)=1,\ a(0)=-1$.

**Theorem.** Write $a_n=[u^n]a$ and similarly for $v$. Both coefficients
satisfy
$$
 4v_2(a_n)\ge 3n,\qquad 4v_2(v_n)\ge 3n.                    \tag{2}
$$
For either inequality equality holds precisely for $n=4j$ such that
no two ones of the binary expansion of $j$ are three places apart.
This includes $n=0$. More precisely the common initial series
$$
 A(z)=\sum_{j\ge0}\overline{2^{-3j}a_{4j}}\,z^j
     =\sum_{j\ge0}\overline{2^{-3j}v_{4j}}\,z^j
$$
satisfies $A=1+z A^9$ over $\mathbb F_2$.

## 2. Four classes and a cancellation

Use $\rho^4=2$, set $X=\rho^3 u$ and substitute $u=X/\rho^3$ in
the two series. We prove that they have decompositions
$$
 a=A+\rho^2 P+\rho^3 Q+\rho^5 D,\qquad
 v=B+\rho J+\rho^2 K+\rho^3 L,                               \tag{3}
$$
with the letters in $\mathbb Z_2[[X]]$. Here $A,B$ are series in
$z=X^4$, the other letters are supported on the classes of their
exponents of $\rho$ modulo four. In this section letters denote
the exact series until reduction is specified. On class $i$ write
$\dot F=X^i z\partial_z(F/X^i)$ for $0\le i<4$, so
$\delta F=iF+4\dot F$.

Prove (3) by induction in $X$-degree, computing $v$ first at each
degree. The first equation of (1) has right side
$$
 d-\rho\alpha-\rho^2\beta-\rho^7 X(P+\dot P),\quad
 \begin{cases}
 d=1-X(5Q+4\dot Q),\\
 \alpha=X(A+2\dot A),\\
 \beta=X(3D+4\dot D).
 \end{cases}                                               \tag{4}
$$
All exponents are nonnegative, which suffices for the assertion
about $v$, by the congruence of the exponent of $\rho$ and the
degree in $X$ modulo four. In the second equation of (1) the same
applies to $a$ except for the improvement from $\rho$ to $\rho^5$
on class one. Modulo two in the separate components, $A=B$,
$dB=1$ and $J=XAB^2$. The coefficient at level $\rho$ of that
equation is $J+XAB^2=0$ in $\mathbb F_2$. Only earlier degrees
of $A,B$ occur after the factor $X$. This proves the improvement
and closes the induction.

## 3. The extra digit that determines $A$

Now (3) is established, read the equations for $J,K,L,P,Q$
modulo two. With $A=B$ they give
$$
 \begin{aligned}
 1&=A(1+XQ),& J&=X A^3,\\
 K&=X^2 A^5+X A^2D,&L&=X^3 A^7,\\
 P&=K+X A^2J=X A^2 D,&Q&=L+X A^2 P.
 \end{aligned}                                             \tag{5}
$$
For example in the class-three equation for $L$ the two terms
linear in $D$ cancel. The component $D$ needs **one more binary
digit** of the class-one equation. In this display only, use
the exact letters from (3) and work modulo four. Equation (4)
times $v$ gives
$$
 d B=1+2(\alpha L+\beta K),\qquad d J=\alpha B+2\beta L.
$$
Taking the first class of the second equation of (1) gives
$$
 2D=J-2JB+X\left(AB^2+2(AK^2+QJB)\right)\pmod4.
$$
In fact $v+\delta v$ has classes $B,0,K,0$ for the reductions
needed in the terms with a factor two. In the first term $B$ is
unchanged modulo four since $\delta B=4\dot B$. Two terms involving
$P$ cancel modulo two.

Eliminate $d$ in the preceding pair, use $\alpha=X(A+2\dot A)$,
and divide the class-one equation by two. Back over $\mathbb F_2$,
$$
 D=XA^3+X\dot A A^2+X D L A+
          X A^3(X A L+X D K)+JA+X(AK^2+QJA).
$$
Inserting (5) gives
$$
 D=XA^3+XA^4+X\dot A A^2+X^5 A^{11}+X^4 A^8 D.
$$
Since $A=1+X^4 A^8+X^3 A^5D$ by (5), this simplifies to
$D=X A^2\dot A$. Thus
$$
                  A=1+z A^8+z A^7\dot A.                     \tag{6}
$$
This is triangular in $z$. The unique solution of $A=1+z A^9$
solves (6): differentiating gives $\dot A=z A^{10}$ using
$1+z A^8=1/A$. Consequently it is precisely the desired series.

Lifting the ninth-power equation to the integers and applying
ordinary series reversion gives
$[z^j]A=\binom{9j}{j}/(8j+1)$ modulo two. The denominator is odd.
The numerator is odd exactly when $j$ and $8j$ have no common
one bit, by expanding $(1+Z)^{9j}$ in characteristic two.
This proves the theorem.

## 4. The variable for the moving exponent

Put $c=x/u^2=1/u-a$, $t=x^2/u^3=u c^2$, $Y=\rho^3 t$ and $b=v/c$.
Let $\mathcal O$ be the integers of $\mathbb Q_2(\pi)$, $\pi^8=2$,
$\rho=\pi^2$. All Laurent operations at the boundary take place in
$$
               \mathcal S_X=\varprojlim_j
                    (\mathcal O/\pi^j)((X)).
$$
Only finitely many negative powers occur at each precision. By
(3), $c=\pi^6/X-a$ reduces to $A(X^4)$ and $Y=X c^2$ reduces
to $X A(X^4)^2$. This last series has invertible linear term.
Thus substitution is invertible in these rings. Indeed, first
invert the reduced series, then lift one digit at a time by the
unit ordinary derivative. Substitutions converge at every fixed
precision since a term with a negative power in the inner series
costs at least one digit and its reduction has positive order.
In the new variable the inverse series theorem above reads
$$
 \bar c=1+Y^4\bar c,\qquad
 \boxed{\bar c=(1+Y^4)^{-1},\quad\bar b=1.}                    \tag{7}
$$
For (7) one may equally reduce modulo $\pi^2$, since the
coefficients here are in $\mathbb Z_2[\rho]$. This rational
function is the source of the periodic restriction in the
[boundary computation](radius.md).
