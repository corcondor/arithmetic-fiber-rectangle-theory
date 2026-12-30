# A common nonzero limit at five

Use the normalization of [the ordinary path recursion](../sixth/ternary.md), with $L_n$ the unmodified repeated bracket and $S_n=L_n/(4^{n-1}(n-1)!)$. Throughout, $\nu=\nu_5$. All congruences are 5-adic.

**Theorem.** Write $n=k5^a$, $5\nmid k$, $b=\lfloor\log_5 k\rfloor$, $v=\nu\binom{3k}k$. A single 5-adic unit $\Lambda_5\equiv73\pmod{125}$ satisfies, for $M\ge1$,

$$
 a\ge M+v-1+\max(4,2b)
 \quad\Longrightarrow\quad
 \frac{5 S_n}{n\binom{3n}n}\equiv\Lambda_5\pmod{5^M}.
$$

In particular, every fixed $k$ gives the same limit when $a\to\infty$. For $a\ge v+\max(4,2b)$ the original integer is nonzero and

$$
 \boxed{\nu(L_n)=\nu((n-1)!)+a-1+v.}
$$

The correction $v$ counts the carries when adding $k$ and $2k$ in base five. The additional factor $5/n$ is essential here. The division by $\binom{3n}n$ alone gives limit zero.

## 1. The moving system and two fixed equations

Set $\partial=d/dx$ and define ordinary series

$$
 W=x+W^2\partial W-2xW\partial(W\partial W),\qquad
 B=(W\partial)^3 W,\qquad U_j=[x^j]W^3.
$$

The path recursion is
$$
 c_j=[x^j]B+2(j+1)\sum_{1\le i<j}\frac{i^2}{n-i} U_{j-i+2} c_i,
 \qquad S_n=c_n .
$$

For positive-degree series put

$$
 K T=T+2\partial(W^3\partial T),\qquad
 J T=2\partial(W^3 T/x),\qquad
 C=K^{-1}B,\qquad F=-K^{-1}J C.
$$

The operators $J$ and $K-I$ increase degree and are integral, so $K^{-1}$ exists and is integral. Write $C_i=[x^i]C$, $F_i=[x^i]F$. The main tasks are a uniform estimate for both $C_i,F_i$ and a first-order asymptotic for $C_n$. The auxiliary series $F$ is needed because replacing $i^2/(n-i)$ by $-i$ without further control could lose the leading term.

## 2. Choosing the coordinate

Use $z=W\partial W=x+O(x^2)$ as a coordinate. Write $x=X(z)$, $w=W(X)$, $h=(W\partial z)(X)$, $s=1-z$ and $u=1-3z$. Primes denote $d/dz$. Then $W\partial=h\,d/dz$ and

$$
 hX'=w,\qquad hw'=z,\qquad 2h=1-s w/X .
$$

The third relation is the equation for $W$ divided by $W$ and rearranged. Modulo five the solution has a particularly short form

$$
 X_0=zs^2,\quad w_0=zu,\quad h_0=z/s .
$$

Indeed $X_0'=su$ and $w_0'\equiv s$. The equations hold and recover the original triangular equation for $W$ by inversion of $X_0$.

For $T=C$ or $F$ write $A_T=wT(X)$. Differentiating $A_T/w$ and using $hw'=z$ gives

$$
 X(KT)(X)=sA_T+2Xh(hA_T')'=:\mathcal M A_T .
$$

In particular

$$
 \mathcal M A_C=Xhh',\qquad
 \mathcal M A_F=-4z A_C-2h w A_C'+2w^2 A_C/X .
$$

For the second identity use $X(JC)(X)=2Xh(w^2 A_C/X)'/w$. The new equations remove the apparent pole at $u=0$.

## 3. Rational lifts with just one finite pole

We give bounds sufficient to justify taking the leading term after division by $n$. In the following representations every digit is a rational function with denominator a power of $s$, regular at $z=0$. A digit of index $i$ is multiplied by $5^i$. The *pole bound* denotes the allowed order at $z=1$. The *degree at infinity* of a quotient is the numerator degree minus the denominator degree.

The following bounds can be imposed simultaneously.

| Series | Pole bound at digit $i$ | Degree at infinity |
| --- | --- | --- |
| $X,w$ | $64i-25$ for $i>0$, polynomials at $i=0$ | $3,2$ respectively |
| $D=X/(zs^2)$, $D^{-1}$ | $64i-23$ for $i>0$, constant 1 at $i=0$ | $0$ |
| $h$ | $64i-22$ for $i>0$, bound 1 at $i=0$ | $0$ |
| $E=sh/z$, $E^{-1}$ | $64i-23$ for $i>0$, constant 1 at $i=0$ | $0$ |
| $A_C,A_F$ | $64i+20,\ 64i+40$ respectively | $0$ |

### Inverse operators in characteristic five

Use the basis $1,z,\ldots,z^4$ over the rational function field in $y=z^5$. Differentiate treating $y$ as constant. Linearize the two polynomial equations
$$
 (X-sw)X'-2Xw=0,\qquad (X-sw)w'-2zX=0
$$
at $(X_0,w_0)$. The resulting operator on $(\xi,\omega)$ and the operator $s\mathcal M$ reduced modulo five are

$$
 \mathcal D(\xi,\omega)=
 \begin{pmatrix}
 2z^2s\,\xi'+u^2\xi-s^3\omega\\
 2z^2s\,\omega'+u\xi-s^2\omega
 \end{pmatrix},
 \qquad
 \mathcal N A=s^2 A+2z^3s A''+2z^2 A' .
$$

Their determinants in this basis are $-2y(y-1)^3$ and $(y-1)^2$, respectively. The short polynomial checks are in [five.py](five.py). The same inverses act on Laurent expansions at zero by the analogous basis over $\mathbb F_5((y))$. Consequently whenever an actual formal solution regular at zero exists it is that rational solution. In particular an apparent denominator $y$ in the first inverse introduces no pole at zero. For input pole bound $d\ge0$ at $z=1$, first multiply by $s^{5\lceil d/5\rceil}$ to clear the pole. This factor commutes with the operators. The adjugates have polynomial entries in $y$, so the inverse operators increase the pole bound by at most $19,14$ respectively.

At infinity, for $m=\max(\deg_\infty\xi-1,\deg_\infty\omega)$ the leading coefficients at degrees $m+1,m$ map to those at $m+3,m+2$ by

$$
 \begin{pmatrix} 7-2m&1\\-3&-2m-1\end{pmatrix}.
$$

Its determinant is $4(m^2-3m-1)$ with quadratic discriminant $13\equiv3$ nonsquare modulo five. Likewise $\mathcal N$ sends degree $j$ to $j+2$ with coefficient $1-2j(j-1)$, always nonzero. These rules apply also when a leading degree is negative.

### Induction on digits

At digit $i>0$ the residuals from the known lower digits of $X,w$ are divisible by $5^i$. This is coefficientwise division of rational functions after multiplying by a common power of $s$, a unit at zero. Reduce the negative of the quotient modulo five and solve by $\mathcal D^{-1}$. The needed formal solutions exist since the actual series satisfy the equations. In quadratic products of total digit index $i$, both indices are positive, so even with a derivative the pole bound before inversion is at most $64i-50+1$. Lower total index gives at most $\max(0,64(i-1)-25+1)$. Adding 19 is within $64i-25$. The input degrees at infinity are at most $5,4$, proving the two desired output degree bounds. Each correction can be lifted to integer numerators with the same bounds and vanishing through degree one at zero, since $X,w$ start with $z$. This construction applies at every digit.

The bounds for $D$ and $D^{-1}$ follow by dividing by $zs^2$ and expanding the inverse around 1. The formula $h=(1-wD^{-1}/(zs))/2$ gives the bounds for $h$. Its positive-index corrections vanish at zero. Hence $E$ and $E^{-1}$ satisfy the asserted bounds too. Derivatives of terms of degree at infinity at most zero have degree at infinity at most $-2$.

For $A_C$ multiply the equation by $s$ and use $\mathcal N^{-1}$ at each digit, including digit zero. The source $sXhh'$ has pole bound at most $64i+3$. In the term $2sXh(hA_C')'$ using only earlier digits of $A_C$, a product of total index $i$ must involve a positive digit of $X$ or $h$. Compared with the coarse bounds $64j$ for $X$ and $64j+1$ for $h$, this saves at least 23. The two derivatives therefore give bound at most $64i+20+2+2-23=64i+1$. Smaller total indices save at least 64 instead. Adding 14 suffices. All input degrees at infinity are at most two. This proves the stated bounds for $A_C$. For $A_F$ the source multiplied by $s$ has pole bound at most $64i+22$, by $1/X=D^{-1}/(zs^2)$, and degree at infinity at most two. The same count now with 40 instead of 20 proves the bounds for $A_F$. Both series start in degree at least two at zero, which can again be preserved in lifting.

## 4. Coefficient extraction and the vanished constant term

For $T=C,F$ put
$$
 P_T(z)=T(X)\frac{zX'}{X}=\frac{A_T}{zs}E^{-1}D^{-1}.
$$
Each digit has degree at infinity at most $-2$, vanishes at zero and has pole bound $H_i=64i+41$ at digit $i$. The same statements hold for $P_T D^{-n}$ for every positive integer $n$ by multiplication of the digit expansions. Consequently the digit at $i$ is of the form
$$
 \sum_{\ell=2}^{H_i} c_{i,\ell}(n)s^{-\ell},
 \qquad \sum_{\ell=2}^{H_i} c_{i,\ell}(n)=0 ,
$$
with integral coefficients. These expansions can be formed with exact zero sums at each digit by retaining the lifted rational products, without reducing each product separately. Write $c_{i,\ell}(0)$ for the corresponding coefficients of $P_T$.

The formal change of variable gives
$$
 [x^n]T=[z^n]P_T D^{-n}s^{-2n}.
$$
Thus $s^{-\ell}$ contributes $\binom{3n+\ell-1}{n}$. Write $G_n^*=\binom{3n}n$. If $a>J_i=\lfloor\log_5 H_i\rfloor$, then
$$
 \frac{\binom{3n+\ell-1}{n}}{G_n^*}
 =\prod_{j=1}^{\ell-1}\left(1+\frac{n}{2n+j}\right)
 \equiv1+n\,\mathsf H_{\ell-1}\pmod{5^{2(a-J_i)}},
 \qquad \mathsf H_d=\sum_{j=1}^d\frac1j.
$$
This uses $\nu(j)\le J_i$ and the expansion of each factor to first order. The constant term cancels because the coefficients at that digit sum to zero. In particular
$$
 \nu([x^n]T)\ge a-2 .
 \tag{1}
$$
Indeed $J_i-i\le2$ and $2J_i-i\le4$, since $64i+41<5^{\lfloor i/2\rfloor+3}$ by checking $i=0,1$ and increasing $i$ by two. The digit contributes valuation at least $i+a-J_i$ when $a>J_i$. If $a\le J_i$ the integral binomials give at least $i\ge a-2$. This proves (1) uniformly in the cofactor $k$.

## 5. First-order term of the static coefficient

Use $T=C$ and define the convergent sum
$$
 \Lambda_5=5\sum_{i\ge0}5^i\sum_{\ell=2}^{H_i}
 c_{i,\ell}(0)\,\mathsf H_{\ell-1}.
$$
Convergence follows from $i-J_i\to\infty$. Equivalently expand $P_C$ in powers of $s^{-1}$ at each precision and collect the coefficients. The linear independence of these powers modulo $5^m$ follows by clearing denominators and using the coordinate $s=1-z$.

We claim, for $a\ge4$,
$$
 \nu\left(C_n-\frac{nG_n^*}{5}\Lambda_5\right)\ge2a-4 .
 \tag{2}
$$
For the digits with $a>J_i$ the omitted quadratic terms have valuation at least $i+2(a-J_i)\ge2a-4$. For $a\le J_i$ the actual binomial sum has valuation at least $i\ge2a-4$, while the linear approximation has valuation at least $i+a-J_i\ge2a-4$. For the remaining difference between the harmonic sums of $P_C D^{-n}$ and $P_C$, expand $D^{-n}-1$ in powers of $D-1$. A term from $j\ge1$ copies of $D-1$ of total digit index $i$ including $P_C$ has $1\le j\le i$ and valuation at least $i+a-\nu(j)$ by $\binom{-n}j=(-n/j)\binom{-n-1}{j-1}$. The harmonic sum loses at most $J_i$. After the factor $nG_n^*$ this gives at least $2a+i-\nu(j)-J_i\ge2a-4$, using $\nu(j)\le i/2$ and $J_i\le i/2+2$. This proves (2).

## 6. Restoring all moving denominators

Assume $a\ge\max(4,2b)$. For $1\le i<n$ let $t_i=n/(n-i)$, so $\nu(t_i)\ge-b$ since $n<5^{a+b+1}$. Write $f=\sum_{j=1}^n c_j x^j$, using the actual path recursion. The identity
$$
 \frac{i^2}{n-i}=-i+n(t_i-1)
$$
gives, through degree $n$,
$$
 f=C+n K^{-1}J\left(\sum_{i=1}^{n-1}(t_i-1)c_i x^i\right).
$$
The operator $K^{-1}J$ is integral and strictly increases degree. Induction gives $f\equiv C\bmod 5^{a-b}$, so the $c_i$ are integral. Subtracting the first-order term $nF$ gives
$$
 f-C-nF=n K^{-1}J\left(
 \sum_{i=1}^{n-1}\big[t_i C_i+(t_i-1)(c_i-C_i)\big]x^i\right)
 \quad\bmod x^{n+1}.
$$
The second summand in brackets has valuation at least $a-2b$. For the first, if $\nu(i)<a$, then $\nu(t_i)=a-\nu(i)$ and (1) gives $\nu(t_i C_i)\ge a-2$. If $\nu(i)\ge a$, then $\nu(t_i C_i)\ge a-b-2$. Applying (1) also to $F_n$ now gives
$$
 \nu(S_n-C_n)\ge 2a-\max(2+b,2b) .
 \tag{3}
$$
This bound accounts for all moving denominators, including those at indices arbitrarily close to $n$ in the 5-adic metric.

Combine (2) and (3). Since $\nu(G_n^*)=v$ by shifting base-five digits, we obtain
$$
 \nu\left(\frac{5S_n}{nG_n^*}-\Lambda_5\right)
 \ge a+1-v-\max(4,2b).
$$
This is the asserted estimate. The valuation formula follows using the unit calculation below.

## 7. Determining the unit and checking the paths

At indices $i\ge5$ one has $J_i\le i-2$ by $64i+41<5^{i-1}$. Therefore the digits through index four suffice for $\Lambda_5\bmod125$. They give a polynomial in $s^{-1}$ of degree at most $H_4=297$ modulo $5^5$. Changing a coefficient by $5^5$ affects $5$ times its harmonic sum by a multiple of $5^{1+5-3}=125$.

The [calculation](five.py) recovers this polynomial from the first 297 coefficients of $P_C$ in $z$. It solves $P_C(z(x))=C(x)z(x)/(x\partial z(x))$ triangularly, then substitutes $z=T/(1+T)$ and $T=s^{-1}-1$. The last nonzero coefficient modulo $5^5$ is at degree 31. Exact rational summation gives $\Lambda_5\equiv73\bmod125$, in particular a unit. The leading digit can also be seen explicitly. The polynomial $P_C\equiv(z-z^2-z^3-z^4)/s^6$ modulo five (by substitution) has coefficient $3$ at $s^{-6}$, and only this term among the first six has a harmonic denominator divisible by five. The same finite computation gives degrees 10 and 21 in $s^{-1}$ modulo 25 and 125, so their additional digits do not change the answer modulo five. For $i\ge3$ use $J_i\le i$.

Run `python -B five.py` with Python 3.10+ and [lift.py](../sixth/lift.py) at the indicated relative path. The [saved output](five.txt) includes determinant checks and direct evaluations using the original moving denominators through $n=21875$. These finite path checks illustrate the estimate. The proof depends only on the stated finite algebraic calculations and the uniform bounds above.
