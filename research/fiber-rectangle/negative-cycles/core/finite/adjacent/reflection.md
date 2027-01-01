# Trace reciprocity of the marked Lie coefficient

Yuta Shibahara proposed the Hamming-distance interpretation and the equal-weight nonvanishing problem. ChatGPT developed the following argument and check. Unrefereed.

## Notation and result

Use [the marked moment paper, §§7–12](../momenttransfer/Positive_moments.pdf) and the [two-parameter normalization](../equalmark/weighted3.md). Write

$$
 a_m=\frac{L_m}{4^{m-1}},\qquad P_m(c)=(-1)^{m+1}V_m(c),\qquad
 d=2m-1,\quad c'=1-m-c,\quad Y=(c-1)(c+m).
$$

Here $P_m$ denotes a polynomial in the marked frequency. It has $P_m(1)=a_m$. Define

$$
 \Psi_m(c)=\frac{cP_m(c)-a_m}{c-1}.
$$

**Theorem.** For every $m\ge1$ there are unique $E_m,T_m\in\mathbb Z[Y]$ with

$$
 \boxed{\Psi_m(c)=E_m(Y)+d\,c\,T_m(Y).} \tag{1}
$$

The leading coefficient of $E_m$ is $(2m-3)!!$ in degree $m$. For $m\ge2$, $T_m$ has degree $m-1$ and leading coefficient $-(m-1)(2m-5)!!$, with $(-1)!!=1$. For $m=1$, $E_1(Y)=Y+2$ and $T_1=0$.

The factor $d$ is exact at each depth where $d$ is prime. In fact, the coefficient of $c$ in the decomposition over $\mathbb Z[Y]$ then has a coefficient of valuation exactly one at that prime.

There are three consequences involving only physical marks, plus one involving the next depth.

$$
\begin{aligned}
 P_m(-m)&\equiv 3a_m &&\pmod{d(m+1)^2},\\
 P_m(1-m)&\equiv a_m &&\pmod{d m} &&(m\ge2),\\
 (m+1)P_m(-m-1)&\equiv 2(m+2)P_m(2)-(m+3)a_m &&\pmod{d(m+2)(m+3)},\\
 (m+1)P_m(-m-1)&\equiv (2m^2(m+2)-1)a_m-a_{m+1} &&\pmod{(2m+1)(m+2)}.
\end{aligned} \tag{2}
$$

In particular these statements supply exact necessary conditions for a double root at the equal mark. They do not exclude such a root in every degree.

## 1. Trace and the full derivative

Use symbols $e(i,q)=p^i v^{2q}$ with rational indices, multiplied by adding the indices. Set

$$
 \partial e(i,q)=i e(i,q+1/2),\qquad
 [e(i,q),e(j,r)]=(ir-jq)e(i+j,q+r+1).
$$

This bracket removes the factor 2 per commutator from §8 of the marked moment paper. It is a derivation in each argument and satisfies Jacobi, as follows directly on three monomials. The functional $\tau$ extracts the coefficient of $e(0,1)$. Both $\tau\partial$ and $\tau[\,\cdot\,,\,\cdot\,]$ vanish. For the latter assertion, a term contributing to the trace would have $j=-i$ and $r=-q$, so its determinant is zero. Therefore

$$
 \langle F,H\rangle=\tau(FH),\qquad
 \langle\partial F,H\rangle=-\langle F,\partial H\rangle,\qquad
 \langle[F,G],H\rangle=\langle F,[G,H]\rangle.
$$

Write $F'[h]$ for the ordinary directional derivative of a polynomial map of the input $U$, keeping $\partial$ fixed. The Ihara bracket is

$$
 \{F,G\}=G'[[F,U]]-F'[[G,U]]+[G,F],
$$

where the outer square brackets after a prime indicate evaluation of a linear map. For $F$ and $G$ with self-adjoint derivatives, differentiate the scalar $\langle G,[F,U]\rangle$ in the direction $h$. The three terms are

$$
 \langle h,G'[[F,U]]\rangle,\qquad
 -\langle h,F'[[G,U]]\rangle,\qquad
 \langle h,[G,F]\rangle.
$$

Thus $\{F,G\}$ has self-adjoint derivative by symmetry of second derivatives. The maps $A=\partial^2 U$ and $B=\partial^4 U$ have self-adjoint derivatives, hence this result applies to every $G_m=\operatorname{ad}_A^{m-1}B$ with the Ihara bracket. This argument works for any nested Ihara bracket of even derivative maps.

At $U=p$, define $f_m(c,q)$ and $g_m(c,b)$ by

$$
 G_m(p)=a_m e(m,2m),\qquad
 G_m'(p)[e(c,q)]= f_m(c,q)e(m-1+c,2m+q),\qquad
 g_m(c,b)=f_m(c,2(c-1)+b).
$$

These polynomials have integer coefficients, since all expressions use only $\partial^2$, addition, subtraction and the displayed bracket on symbols of integral second index. Pair the first variation with $e(c',1-2m-q)$ and use self-adjointness. This proves the two forms of reciprocity

$$
 \boxed{f_m(c,q)=f_m(c',-d-q),\qquad
 g_m(c,b)=g_m(c',3-b).} \tag{3}
$$

The calculation with rational indices gives polynomial identities. The reflected physical line $q=0$ has $q=-d$, a constant independent of $c$.

## 2. Factoring the tangent and identifying its derivatives

The substitution $e(i,r)\mapsto e(i,r)(1+i\eta v^{2q})$ with $\eta^2=0$ preserves the product, bracket and $\partial$. In the bracket the two extra terms in its determinant are $-ijq$ and $ijq$, which cancel. Applying the substitution to $G_m(p)$ gives $f_m(1,q)=ma_m$ for every $q$. By (3) the same holds at $-m$. Hence

$$
 g_m(c,b)=m a_m+Y H_m(c,b),\qquad H_m(c,b)=H_m(c',3-b)
 \quad\text{in }\mathbb Z[c,b]. \tag{4}
$$

Both factors are monic and distinct. Divisibility by their product follows by successive division in $\mathbb Z[b][c]$. The marked moment extraction reads

$$
 c(c+m)P_m(c)=c a_m+f_m(c,0).
$$

In particular $\Psi_m(c)=H_m(c,2-2c)$. The [earlier frequency variation](../kernel/frequency/README.md) is $R_m(t)=H_m(1+t,0)$, so (3)–(4) give

$$
 \Psi_m(c)=H_m(c',1+2c),
 \qquad
 \Psi_m(c')=H_m(c,2-2c-d).
$$

For comparison with $R_m$, the exact congruences are

$$
 \Psi_m(c)\equiv R_m(c-1)\pmod{2(c-1)},\qquad
 \Psi_m(c)\equiv R_m(-m-c)\pmod{1+2c}. \tag{5}
$$

The two polynomials $\Psi_m(c)$ and $\Psi_m(c')$ agree modulo $d$ coefficientwise. Any polynomial in $c$ with integral coefficients can be expressed uniquely as $E(Y)+cJ(Y)$ by $c^2=Y-(m-1)c+m$. Uniqueness follows from the leading degrees of the two summands having opposite parity. The reflection difference is $(2c+m-1)J(Y)$. Since $d$ is odd, comparing successive highest coefficients shows that $d$ divides every coefficient of $J$, proving (1).

At a fixed offset, writing $g_{m,c}$ for the partial derivative with respect to $c$, (4) gives

$$
 g_{m,c}(1,b)=(m+1)H_m(1,b),\qquad
 g_{m,c}(-m,b)=-(m+1)H_m(1,3-b).
$$

At both frequencies the offset derivative vanishes, so these formulas also apply to a varying offset through its value there. Scaling a common frequency by $s$ gives $G_m(p^s)=s^{3m+1}a_m e(ms,2m)$, since each term uses $2m+2$ derivatives and $m-1$ brackets. In the first variation the sum of derivatives of the $m$ frequency slots is exactly $f_{m,c}(1,0)$. Hence

$$
 (m+1)\Psi_m(1)=(3m+1)a_m,\qquad
 f_{m,c}(-m,0)=-(3m+1)a_m+d(m+1)^2T_m(0). \tag{6}
$$

In particular $P_m'(1)=2ma_m/(m+1)$. The second identity of (6) retains the correction coming from the reflected offset.

## 3. The four congruences

Use (1) at $1,-m$, where $Y=0$. Equation (6) gives

$$
 m(3a_m-P_m(-m))=d(m+1)^2T_m(0).
$$

Since $m$ is coprime to $d(m+1)^2$, the first congruence of (2) follows. At $0,1-m$ we have $Y=-m$ and $\Psi_m(0)=a_m$. For $m\ge2$ this gives

$$
 P_m(1-m)=a_m-md T_m(-m).
$$

At $2,-m-1$ we have $Y=m+2$. Thus

$$
 (m+1)P_m(-m-1)=2(m+2)P_m(2)-(m+3)a_m
             -d(m+2)(m+3)T_m(m+2).
$$

Finally evaluate $\{A,G_m\}$ at $p$. The insertion $[A,p]=-e(2,2)$ gives $-g_m(2,0)$, the term $-\partial^2[G_m,p]$ gives $2m(m+1)^2 a_m$, and $[G_m,A]$ gives $-ma_m$. Consequently

$$
 (m+2)H_m(2,0)=2m^2(m+2)a_m-a_{m+1}.
$$

By (4), $\Psi_m(-m-1)=H_m(2,-2m-1)$. Reducing this expression modulo $2m+1$ and multiplying by $m+2$ proves the last congruence of (2).

## 4. A sharp leading term

Set $C_m=[c^{2m+2}]f_m(c,q)$ and $D_m(q)=[c^{2m+1}]f_m(c,q)$. We justify the asserted independence of $C_m$ from $q$ below. Computations in this section involve the original symbol parameter $q$.

For a single large frequency $c$ with fixed exponent and any other fixed inputs, the degree bound is $2m+2$ as in §9 of the marked moment paper. Indeed every differentiated letter has at least one derivative, so the maximum letter order is $m+3$ and at most $m-1$ additional degrees come from brackets.

For the two top degrees in $f_{m+1}$, all unmarked inputs have exponent zero. The insertion of two unmarked labels leaves a term of degree at most $2m+2$. When the large mark enters $[A,U]$, the resulting symbol is $(q-c-(q+1)c^2)e(c+1,q+2)$. In $-\partial^2[G_m,U]+[G_m,A]$ the terms with the mark external to $G_m$ have degree at most three. When internal, the two terms give the multiplier $(q+2m)(c+m)^2+(c+m-1)-(q+2m)$. Thus, up to terms of degree at most $2m+2$,

$$
 \begin{aligned}
 f_{m+1}(c,q)={}&(q-c-(q+1)c^2) f_m(c+1,q+2)\\
 &+\big((q+2m)(c+m)^2+(c+m-1)-(q+2m)\big)f_m(c,q).
 \end{aligned}
$$

Since $f_1(c,q)=c^4$, coefficient extraction gives $C_1=1$, $D_1=0$ and

$$
 \begin{aligned}
 C_{m+1}&=(2m-1)C_m,\\
 D_{m+1}(q)&=(q+2m)D_m(q)-(q+1)D_m(q+2)\\
 &\hspace{12mm}+(4m^2-2m-2-2q)C_m .
 \end{aligned}
$$

In particular $D_m(q)$ is affine in $q$. Its slope $A_m$ satisfies $A_{m+1}=(2m-3)A_m-2C_m$, so $A_m=-2(m-1)(2m-5)!!$ for $m\ge2$.

Now $f_m(c,0)-f_m(c,-d)=Yd(2c+m-1)T_m(Y)$, by (1), (3) and (4). Comparing coefficients of $c^{2m+1}$ gives the leading term of $T_m$ stated in the theorem. The coefficient $C_m$ gives that of $E_m$.

## Scope

At a putative zero, (6) forces $E_m(0)+dT_m(0)=0$ and $E_m(-m)=0$. The top coefficients alone leave both conditions possible. For instance for $m\ge2$ set $T(Y)=-(m-1)(2m-5)!!\,Y^{m-1}$ and $E(Y)=(2m-3)!!\,Y^{m-1}(Y+m)$. Then $(c-1)(E(Y)+dcT(Y))/c$ is an integral polynomial with a double root at $1$ and the prescribed leading coefficients in (1). This is an example about the limitations of (1) and (6). It does not assert that the polynomial comes from an Ihara bracket.

Run [reflection.py](reflection.py) with Python 3.10+ and assertions enabled for independent checks using the two-parameter recurrence.
