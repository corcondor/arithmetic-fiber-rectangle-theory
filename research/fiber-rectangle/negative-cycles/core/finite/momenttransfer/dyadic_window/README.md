# A dyadic determinant bound for zeros of the single iterated bracket

Yuta Shibahara proposed the problem of detecting the chosen Lie word at every depth. This unrefereed argument and its finite certificate were developed by ChatGPT. The arithmetic input is [the dyadic binomial criterion, §§2–4](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/hamming/dyadic.md) for the original scalar $L_m$. The proof below does not assume positivity of a motivic projection.

## A uniform window

Let $s$ be either $0$ or $-1$. For every integer $A\ge80$,

$$
\boxed{\#\{m\ge1:L_m=0,\quad 2^A\mid m-s,\quad m-s\le 2^{21A/4+2}\}\le 76.} \tag{1}
$$

Thus among depths $m=k2^A+s$, even when the multiplier $k$ ranges over all positive integers up to $4\cdot2^{17A/4}$, at most 76 depths can be zeros. This allows varying multipliers and does not restrict their Hamming weight. The estimate applies simultaneously to all valuations at least $A$ for each fixed $s$.

For any fixed $0<\theta<17/4$, consider depths $m=k2^a+s$ with $k$ odd, $a\ge1$, and $1\le k\le2^{\theta a}$. The number of zeros in this set up to $X\ge3$ is

$$
 O_\theta(1+\log\log X).
$$

Indeed choose $1<\rho<21/(4(1+\theta))$. In each interval $A\le a\le\lfloor\rho A\rfloor$, the depths satisfy (1). Starting at 80, use the next left endpoint $\lfloor\rho A\rfloor+1$. Only $O_\theta(1+\log\log X)$ such intervals are needed, and the exponents below 80 contribute a constant. These bounds do not rule out all zeros.

## 1. Reducing a zero to a nearly integral value of one analytic function

Use $v=\nu_2$ and the following notation from the dyadic criterion. All Laurent expansions in $y$ are taken in the 2-adic completion of the Laurent polynomial ring, with polynomial dependence on $m$ at each precision. Write

$$
 x=z(1-z),\quad y=1-z,\quad w=W(x)/z,\quad
 W=x+W^2W'-2xW(WW')',\quad K=zw^3y^{-2}.
$$

Here the prime is differentiation in $x$, $W=x+O(x^2)$, and $D=x\partial_x$. Put $f(m)=2m^2(m+1)$, $U=KG$, and

$$
 G=1-2\left((3m^2+2m)U-(3m+1)(DU+fU^2)+D^2U+3fU\,DU+f^2U^3\right).
$$

The series we interpolate is

$$
 R(m)=[y^0]\big(-(1-2z)w^3 G y^{-2}\big),\qquad \Lambda(m)=f(m)R(m).
$$

Both are restricted power series over $\mathbb Z_2$. In particular $\Lambda(0)=\Lambda(-1)=0$. If $m$ satisfies the conditions in (1), the dyadic criterion provides an integer $b$ with

$$
 m<b<2m,\qquad v(b-\Lambda(m))\ge A-2+2^{A-1}/10. \tag{2}
$$

In detail, set $a=v(m(m+1))\ge A$. Vanishing forces $v\binom{2m-1-\Lambda(m)}{m-1}\ge a-2+2^{a-1}/10$. This valuation is at most the maximum of $v(b-\Lambda(m))$ for $m<b<2m$, by counting multiples of each power of two in the numerator and denominator. The case $m=1$ is excluded by $L_1=1$.

## 2. The finite Taylor calculation

For $s=0,-1$ define a $78\times78$ integral 2-adic matrix

$$
 T_s=\Big([t^n]\,t^i\Lambda(s+t)^j\Big)_{0\le n<78,\ i,j\ge0,\ i+j\le11}.
$$

The certificate below gives

| $s$ | $v(\det T_s)$ | largest valuation of a Smith factor |
|---|---:|---:|
| $0$ | 2529 | 79 |
| $-1$ | 2525 | 74 |

Consequently $2^{79}T_s^{-1}$ is integral. The values of the determinant valuations are obtained by summing small pivot valuations. We do not reconstruct a determinant to 2529 bits.

### Precision in the parameter

We need $v([m^j]R)\ge\lceil(3j+2)/5\rceil$. To verify this, use the static estimate from the dyadic criterion that $w$ has degree at most $5r$ in $y$ modulo $2^{r+1}$. For $G$ we claim that at precision $2^{r+1}$ the upper exponent in $[m^j]G$ is at most $5r-3j$. For $U$ the bound is $5r-3j-1$ since $K=zw^3 y^{-2}$. The bound for $G$ holds at its constant starting value and is preserved by iteration. In fact a term with $l$ factors of $U$ and $q$ derivatives $D$ has scalar coefficient divisible by $2^l$ and of degree at most $2l-q$ in $m$. The operator $D=zy(1-2y)^{-1}\partial_y$ increases the upper exponent by at most $1+i$ at extra valuation cost $i$. For total input degree $j'$ from the $U$ factors, the resulting upper exponent is at most $5(r-l)-3j'-l+q\le5r-3j$ because $j-j'\le 2l-q$. Extra valuation costs of the derivatives only improve the inequality. The factor $-(1-2z)w^3y^{-2}$ then bounds the upper exponent by $5r-3j-2$. A nonzero coefficient of $y^0$ needs this bound to be nonnegative.

### A 140-point interpolation

Work in $\mathcal O=\mathbb Z_2[\omega]$ with $\omega^2+\omega+1=0$. Modulo two this is the field of four elements. For $0\le i<140$, form the node $u_i$ by separating the even and odd binary digits of $i$ into the two coordinates of $1,\omega$, starting at digit zero. Thus $u_i\equiv u_j\bmod 2^r$ exactly when $i\equiv j\bmod 4^r$. For a fixed $j$,

$$
 v\left(\prod_{i\ne j}(u_j-u_i)\right)
 \le\sum_{r\ge1}\left\lfloor139/4^r\right\rfloor=44.
$$

[jet.cpp](jet.cpp) evaluates $R(u_i)$ modulo $2^{128}$ by the Laurent equations above. For $w$ it starts at 1 and uses the fixed point $w=y+wV-2yW\partial_xV$ with $V=W\partial_x W$. The output is checked against the fixed point, which is unique as a series at $z=0$ by the triangular equation for $W$. For $G$ it iterates the displayed equation in the variable $U$ and checks the result. Laurent polynomials are detected faithfully by expansion at $z=0$ since powers of $y=1-z$ can be cleared. In $y$ the derivative $\partial_x=(1-2y)^{-1}\partial_y$ uses a geometric sum that terminates at this precision. Unsigned 128-bit arithmetic implements the coefficient ring exactly.

[check.py](check.py) recovers the interpolating polynomial modulo $2^{84}$ by Lagrange interpolation. The loss is at most 44 bits as proved above. This polynomial agrees coefficientwise with $R$ at that precision. Indeed, each monomial of degree at least 140 reduces modulo the monic polynomial $\prod_i(m-u_i)$ to a polynomial with integral coefficients. The coefficient of the original monomial has valuation at least 85 by the parameter bound. Thus the entire tail contributes zero even after interpolation. Multiplication by $f$ and the shifts by $s=0,-1$ retain 84 bits.

Finally compute the transposed Taylor matrices and pivot on entries of minimum valuation. At each step the pivot divides all entries over $\mathbb Z_2$. Row and column elimination are integral equivalences. In computing the Schur complement modulo $2^{84}$, division by a pivot of valuation $e$ is followed by multiplication by entries divisible by $2^e$, so no precision is lost. Every pivot valuation is below 84. This proves the table above.

## 3. A determinant on the actual integer points

If (1) fails, choose 77 distinct zero indices and their integers $b$ from (2). Take the 77 integer pairs $(t,b)=(m-s,b)$ together with the exact pair $(0,0)$, giving 78 distinct first coordinates $t_i$. Form $V=(t_i^n)_{i,0\le n<78}$ and the integral matrix $P=(t_i^u b_i^v)_{i,u+v\le11}$, where the exponents $u,v$ are nonnegative and exponent zero means 1.

We claim

$$
 V^{-1}P=T_s+E,\qquad E\in 2^{80}M_{78}(\mathbb Z_2).
$$

First replace each $b_i$ by $\Lambda(s+t_i)$. Then $V^{-1}$ interpolates each column at the $t_i$. The terms of degree at least 78 reduce modulo $\prod_i(t-t_i)$ to polynomials all of whose coefficients are divisible by $2^A$, since this monic divisor is $t^{78}$ modulo $2^A$. The degree below 78 gives $T_s$. Next restore the $b_i$. The error before interpolation has valuation at least $A-2+2^{A-1}/10$ by (2). Each entry of $V^{-1}$ loses at most $77(21A/4+2)$ bits by the Lagrange formula since all $|t_i-t_j|\le 2^{21A/4+2}$. The remaining precision is greater than 80 for $A\ge80$. This proves the claim.

Since $T_s^{-1}E$ is divisible by two, $\det P$ is a nonzero integer with

$$
 v(\det P)=v(\det V)+v(\det T_s)\ge 3003A+2525.
$$

Indeed $\binom{78}2=3003$ and every pairwise difference is divisible by $2^A$. On the other hand $|t_i|,|b_i|\le 2^{21A/4+3}$, and the sum of the degrees of the monomials is $\sum_{j=0}^{11}j(j+1)=572$. Therefore

$$
 0<|\det P|\le78!\,2^{572(21A/4+3)}
 < 2^{3003A+2525},
$$

using $78!<2^{546}$. This contradicts the divisibility and proves (1).

## Reproduction

Use Python 3.10 or later with assertions enabled. To regenerate the finite input use a C++17 compiler supporting unsigned 128-bit integers. The commands run in this directory.

~~~sh
c++ -O3 -std=c++17 jet.cpp -o jet
./jet > regenerated.txt
diff -u samples.txt regenerated.txt
python3 -B check.py > verified.txt
diff -u check.txt verified.txt
~~~

Each row of [samples.txt](samples.txt) stores the node index and the high and low 64-bit words of each coordinate. [check.txt](check.txt) records all pivot valuations. The samples are evaluations at auxiliary parameters in a finite ring. No upper cutoff on the positive integers $m$ is used.
