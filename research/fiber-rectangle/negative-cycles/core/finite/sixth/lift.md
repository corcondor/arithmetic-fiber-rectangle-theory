# Removing the carry restriction for large powers of three

Continue with the notation $S_n,W,B,C$ from the [ternary congruence](ternary.md). Write $n=k3^a$ with $3\nmid k$. Let $b=\lfloor\log_3 k\rfloor$ and let $v$ be the number of ternary carries when adding $k$ and $3k$, equivalently

$$
 v=v_3\binom{4k}{k}.
$$

**Theorem.** If $a\ge v+3+\max(3,b)$, then

$$
 \boxed{v_3(L_n)=v_3((n-1)!)+2+v.}
$$

In particular, every fixed $k$ is allowed once $a$ is sufficiently large. Since $v\le b+1$ (the units column cannot carry, and the last possible carry is from column $b+1$), the uniform sufficient condition $a\ge2b+6$ works for $b\ge1$. For $b=0$ the preceding note already covers every $a\ge3$. Only the upper bound on $k$ is needed here, with no restriction on which ternary digits occur.

## 1. Paths and the required precision

Put $m=v+3$. Because $v_3(n-i)\le a+b$ for $0<i<n$, we have

$$
 \frac{i^2}{n-i}=-i-n+\frac{n^2}{n-i}\equiv -i\pmod{3^m}.
$$

Indeed $a-b\ge m$. The same path recursion as before therefore yields $S_n\equiv[x^n]C\pmod{3^m}$.

## 2. Rational lifts at arbitrary precision

Again put $y=z^3$, $d=1+y$, $x=zd$. Work in the ring of Laurent polynomials in $d$, extended by $z^3=d-1$. Each element has a unique expansion

$$
 f=f_0(d)+zf_1(d)+z^2f_2(d).
$$

This ring embeds in ordinary series in $z$, even modulo $3^m$. One can multiply by a large power of $d$ and separate powers of $z$ by their residue modulo three. Denote by $H(f)$ one plus the largest absolute value of a Laurent exponent appearing, and set $H(0)=0$. We have $H(fg)\le H(f)+H(g)$ by $z^3=d-1$, and $H(f+g)\le\max(H(f),H(g))$. Differentiation by $z$ raises $H$ by at most one, since $d'=3z^2$. Modulo $3^m$,

$$
 (1+4y)^{-1}\equiv d^{-1}\sum_{i=0}^{m-1}(-3y/d)^i.
$$

Thus $\partial=(1+4y)^{-1}d/dz$ raises $H$ by at most $m+2$.

**Claim.** For every $m\ge3$ there are representatives $W_m,C_m$ of $W(x(z)),C(x(z))$ modulo $3^m$ with

$$
 H(W_m)\le 3^m/2,\qquad H(C_m)\le 3\cdot3^m .
$$

The initial fractions at $m=3$ in the preceding note have $H\le3,4$, respectively. For lifting, write

$$
 R(W)=W-x-WV+2xW\partial V,\qquad V=W\partial W.
$$

Modulo 3 one has $W_0=z-z^2+y$. The derivative of the map $R$ at $W_0$ is the operator

$$
 \mathcal L(f)=f-f(1+x\partial)(W_0\partial W_0)
 -W_0(1+x\partial)\partial(W_0 f).
$$

Here $-2\equiv1$ and all Laurent polynomials in $d$ are constants for the derivative. In the basis $1,z,z^2$ the following inverse formulas are obtained by multiplication of three-by-three matrices:

$$
\begin{aligned}
 \mathcal L^{-1}&=d^{-1}
 \begin{pmatrix}1-y&-y&y(y-1)\\0&1&-y\\1&0&1-y\end{pmatrix},\\
 \mathcal K^{-1}&=
 \begin{pmatrix}1&0&-y\\0&1&0\\0&0&1\end{pmatrix},
 \qquad \mathcal K(f)=f-\partial(W_0^3\partial f).
\end{aligned}
$$

For instance $d\mathcal L$ has columns $(1-y,-y,-1)^t$, $(y-y^2,1-y,-y)^t$ and $(y,y-y^2,1-y)^t$. Each inverse raises $H$ by at most one. Therefore the correction to $W_{m-1}$ is $-3^{m-1}\mathcal L^{-1}(R(W_{m-1})/3^{m-1})$, with the quotient and action taken modulo 3. Division is allowed coefficientwise by the embedding just established. This cancels the error modulo $3^m$ by linearization.

Write $w_m=H(W_m)$, $c_m=H(C_m)$. With $H(x)=2$, the displayed formulas imply

$$
 w_m\le3w_{m-1}+2m+8.
$$

Dividing by $3^m$ gives $w_m/3^m\le3/27+\sum_{i\ge4}(2i+8)3^{-i}=23/54<1/2$. For $C$ first substitute the new $W_m$ into the equation, then correct $C_{m-1}$ by the preceding $\mathcal K^{-1}$ in the same manner. Counting products and derivatives in $B=(W\partial)^3W$ and $C+2\partial(W^3\partial C)$ gives

$$
 c_m\le\max(4w_m+3m+7,\ 3w_m+c_{m-1}+2m+5).
$$

Induction starting at $m=3$ gives $c_m\le3\cdot3^m$. Uniqueness of the original triangular series proves the claim.

## 3. Extracting the decisive coefficient

Let $R_m(d)$ be the component with powers divisible by three of $C_m(1+4y)/d$. It has exponents of absolute value at most $3\cdot3^m+1$. By the explicit modulo 27 computation,

$$
 R_m(d)\equiv9(2y^2+y^3)/d^3=9(1-d^{-1}-d^{-2}+d^{-3})\pmod{27}.
$$

The embedding shows every Laurent coefficient is divisible by nine. Write $R_m(d)=9\sum_\ell r_\ell d^{-\ell}$, so $\sum_{\ell\ge1}r_\ell\equiv-1\pmod3$. Set $q=n/3$ and note $|\ell|+1<3^{a-1}$ by $a\ge m+3$. Changing the residue variable as before gives

$$
 [x^n]C\equiv9(-1)^q\sum_\ell r_\ell\binom{4q+\ell-1}{q}\pmod{3^m}.
$$

Now compare each binomial with $\binom{4q}{q}$. For $\ell\ge1$ the quotient is

$$
 \prod_{j=1}^{\ell-1}\frac{4q+j}{3q+j}\equiv1\pmod3
$$

because $v_3(j)<a-1=v_3(q)$. For $\ell\le0$ the quotient is

$$
 \frac34\prod_{j=1}^{-\ell}\frac{3q-j}{4q-j}\equiv0\pmod3 .
$$

Also $v_3\binom{4q}{q}=v$ by the digit shift. Consequently

$$
 S_n\equiv9(-1)^{q+1}\binom{4q}{q}\pmod{3^{v+3}}.
$$

The right side has exact valuation $2+v$. This proves the theorem.

## Numerical cross-check using the original path fractions

Run `python -B lift.py` with Python 3.10+ and compare the six lines with [lift.txt](lift.txt). These checks use the equation for $W$ directly in $x$, without the rational parametrization or the substitution $i^2/(n-i)\mapsto-i$. The largest test has $n=52488$, two ternary carries and $S_n\equiv81\pmod{243}$.

For speed the code evaluates products by packing coefficients into blocks of an integer wide enough to contain each unreduced convolution coefficient. The triangular recursions are evaluated by halving their index ranges. For $F=W/x$ the equation is $F=1+xFG$, where $[x^i]G=-(i+2)(2i+1)[x^i]F^2/2$. Each product contributing to a later index is accumulated at the unique split separating the larger factor index from the output. Terms on the diagonal of $F^2$ involving $F_0$ are added directly. In the path recursion every term has a strictly earlier input, so the same splitting rule applies directly.
