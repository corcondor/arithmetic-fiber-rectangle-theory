# A 3-adic congruence for the single repeated bracket

Let $L_n$ be the integer leading coefficient of the repeated word with seed weights 3 and 5. Write $S_n=L_n/(4^{n-1}(n-1)!)$. All congruences below are taken in the localization of the integers at 3.

**Theorem.** Put $a=v_3(n)$. If $a\ge3$ and $n\le3^{2a-2}$, write $m=n/9$. Then

$$
 S_n\equiv 9(-1)^{m-1}\binom{4m-1}{m-1}\pmod{27}.
$$

Consequently whenever adding $m-1$ and $3m$ in base three has no carries,

$$
 v_3(L_n)=v_3((n-1)!)+2.
$$

This includes $n=3^a$ and $n=2\cdot3^a$ for all $a\ge3$. More generally, take $n=k3^a$ where $k$ is coprime to 3, $1\le k\le3^{a-2}$, and the addition of $k-1$ and $3k$ is carry-free. The lower $a-2$ digits of $m-1$ are all 2 and meet zeros of $3m$. The carry criterion follows directly from the factorial valuation formula $v_3(r!)=(r-s_3(r))/2$, where $s_3$ denotes ternary digit sum.

## Removing the moving denominators

Use the triangular operator of the dyadic note before the factor-of-two rescaling. Work in ordinary powers of $x$, and write $\partial=d/dx$, $D=x\partial$. We recall its equations

$$
\begin{aligned}
 W&=x+W^2 W'-2xW(WW')',\\
 B&=(W\partial)^3W,\\
 P&=D+2\partial(W^3\partial D).
\end{aligned}
$$

All coefficients of $W$ are integers since $W=x+O(x^2)$ and subsequent coefficients are obtained from lower ones. Set $U_j=[x^j]W^3$ and $B_j=[x^j]B$. The strictly triangular part has entries $2(j+1)i^2 U_{j-i+2}$ for $j>i$. The left eigenvector at $n$ with last coordinate one evaluates $B$ to $S_n$. Indeed the row applied to $(P-n+1)\cdots(P-1)B$ gives $(n-1)!$ times its value on $B$, and the transformed series starts with $L_n x^n/4^{n-1}$. Equivalently, summing paths by their last edge in increasing order,

$$
 c_j=B_j+2(j+1)\sum_{i=1}^{j-1}\frac{i^2}{n-i}U_{j-i+2}c_i
 \quad(1\le j\le n),\qquad S_n=c_n.
$$

For $0<i<n\le3^{2a-2}$ we have $v_3(n-i)\le2a-3$. Hence

$$
 \frac{i^2}{n-i}=-i-n+\frac{n^2}{n-i}\equiv-i\pmod{27}.
$$

In particular the path sum has no 3 in its reduced denominator. After the replacement, the fixed series $C$ defined by

$$
 C+2\partial(W^3\partial C)=B
$$

satisfies $S_n\equiv[x^n]C\pmod{27}$.

## A rational parametrization modulo 27

Set $x=z(1+z^3)$ and $d=1+z^3$. The following are identities of formal series modulo 27.

$$
\begin{aligned}
 W&\equiv \frac{z+26z^2+10z^3+17z^4+7z^5+14z^6+7z^7+26z^8+13z^9}{d^2},\\
 C&\equiv \frac{z+6z^2+5z^4+12z^5+18z^6+4z^7+24z^8+9z^9}{d^3}.
\end{aligned}
$$

They follow by substitution in the two defining equations, using $\partial=(1+4z^3)^{-1}d/dz$. Denominators are units at zero, so this requires only two finite polynomial identities. The defining triangular recursions ensure uniqueness. The script [ternary.py](ternary.py) checks the identities by cross multiplication with no truncation. For example, the first fraction reduces to $z-z^2+z^3$ modulo 3.

The formal residue change of variable gives

$$
 [x^n]C=[z^n]\,C(x(z))\frac{1+4z^3}{d^{n+1}}.
$$

One may perform this identity first over the rationals and reduce its integral coefficients afterwards. Keeping only terms with exponent divisible by three in $C(x(z))(1+4z^3)/d$ leaves $(18z^6+9z^9)/d^3$ modulo 27. Since $9\mid n$, we may reduce the remaining power $d^{-(n+3)}$ modulo 3, giving $(1+z^9)^{-(n/3+1)}$. Thus only $9z^9$ in the numerator contributes, and

$$
 [x^n]C\equiv9[y^{m-1}](1+y)^{-(3m+1)}
 =9(-1)^{m-1}\binom{4m-1}{m-1}\pmod{27}.
$$

This proves the theorem. Where the displayed result is zero modulo 27 the test leaves the nonvanishing question open.

## Reproduction

Run `python -B ternary.py` with Python 3.10+ and compare with [ternary.txt](ternary.txt). In addition to the polynomial identities, the program computes the finite path recursion with the unmodified fractions through $n=486$ under the theorem's hypotheses. In constructing $W$, it forms the coefficients of $W^2$ modulo 54 before the exact division by 2. Working from representatives modulo 27 gives the correct result because the identity uses $(W^2)'=2WW'$.
