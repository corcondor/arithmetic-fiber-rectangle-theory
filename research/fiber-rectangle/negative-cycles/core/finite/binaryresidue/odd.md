# First upper resonance at odd depth

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
This calculation uses the original differential equation. In the
equations below $b=v/c$ as in [the outer identity](outer.md).
Use $\nu=\nu_2$ and $Q=2^a$, $a\ge1$.

## 1. Result

For $m=Qk-1$, $k\ge3$ odd, put
$$
 F(k)=k-\Lambda(m)/(2Q),\qquad D_1=\nu(F(k)-1),\quad
 T=3Q/2+2+2\mathbf1_{Q=4}-\mathbf1_{Q=2}.
$$
Thus $T=4,10,14,26,50,98$ for $Q=2,4,8,16,32,64$.
Exclude secondary candidates, meaning odd $j$ with
$$
 3\le j<k/2,\qquad
 \nu(F(k)-j)\ge\left\lceil
        \left(\frac34-\frac1{8Q}\right)(2Qj-2)\right\rceil-a . \tag{1}
$$
Then **the same four conclusions as in
[the even-depth table](count.md) hold** with the $F,T$ above.
Below $T$ the binomial valuation holds, at $T$ there is a tie
and the valuation strictly increases, beyond $T$ the first upper
summand dominates and the original Lie value cannot vanish.
At exact resonance the binomial vanishes and the original scalar
does not. As for even depths, this leaves open whether a tie
can ever give an integer zero.

## 2. A finite calculation with formal Laurent series

First let $Q\ge8$. Use $i=2Q-2$, $N=i+1$,
$Y=\rho^3 t$, $\rho^4=2$, $z=Y^4$, $\delta=Y\partial_Y$.
A bar will denote reduction modulo $\rho$. By
[the inverse note](inverse.md), $\bar c=C=1/(1+z)$.
In this section $d=1/c$. Every scaled series here decomposes
uniquely as $g=\sum_{j=0}^3\rho^j g_j$ with $g_j$ over the
2-adic integers supported in exponents $j\bmod4$.
Indeed the original coefficients in $t$ are rational 2-adic
numbers, and $-3j\equiv j\bmod4$. Calculations take place in
the completed Laurent ring of that note.

The key extra digit is
$$
 \boxed{\displaystyle d_0\equiv1-z+2z^2+2z^3\bmod4.}           \tag{2}
$$
We give the details because only knowing $d_0\bmod2$ gives
the wrong information for the small exceptional power $Q=4$.

Put $P=3b-2K$ and $K=\rho^3/Y$. The equations for $b,c$ are
$$
 \delta\log c=(2b-K)/P,\qquad
 b=1+\rho Y b(b+3\delta b)-K c-4\delta b.                    \tag{3}
$$
They follow from (4) of [the radius proof](radius.md).
To expand the derivative of $d$ one can treat $c$ as a symbol,
using the first rule in (3) for the derivative. The following
table gives $\delta d=-(2b-K)d/P$ modulo 16. An entry in row
$j$ is multiplied by $\rho^j$; the letters $c,d$ in the entries
are **not yet split** into classes.
$$
\begin{array}{c|l}
0& -4(1+z)d-4+8z+8z^2d+8c^2/z\\
1& 4Y-4c/Y^3+8c^2/Y^3\\
2& -2Y^2d+4d/Y^2+2/Y^2+4c/Y^2
      +8(Y^2+Y^{10}d+Y^2c+c^2/Y^2)\\
3& -d/Y+2/Y-4c/Y-4Y^3
      +8(Y^3d+Y^3c+Y^7+c^3/Y^5).
\end{array}                                                 \tag{4}
$$
For an explicit way of checking the table, start both $b$ and
$\delta\log c$ at $1,0$, respectively. In each round use the
old derivative to form the new $b$ by (3), and the new $b$
to form the new logarithmic derivative. Each corrected digit
of $b$ gives the same precision for $\delta\log c$ and the next
round gains at least one $\rho$ digit. This works for symbolic
derivatives because a derivative of the current expression with
respect to $c$ never costs a digit. The constant $b=1$ is correct
modulo $\rho$; one can initialize the log derivative from it.
Use 17 rounds, then multiply the negative logarithmic derivative
by $d$. The [finite ring verifier](outer.py) implements this
calculation and the one below; the table can also be checked
by substituting in (3).

Write $\Theta=z\partial_z$, applied to a class $Y^j g(z)$
as $Y^j\Theta g$. Thus $\delta=j+4\Theta$ on class $j$.
We have $d_0\equiv1+z\bmod2$, $d_1\equiv0\bmod2$ from
(3), and $c_1\equiv0\bmod2$. Taking the third and second
classes of (4) gives
$$
 d_3\equiv(d_0-2)/Y\bmod4,\qquad
 (1+2\Theta)d_2\equiv-2(1+z)d_2-Y^2d_0+
             (2d_0+2C+1)/Y^2-d_3/Y\bmod4 .
$$
The latter implies $d_2\equiv Y^6\bmod2$ and then
$$
                Y^2d_2\equiv(1-z)d_0+3+2C-2z^3\bmod4.
$$
Also $c_2\equiv Y^6 C^2$ and $c_3\equiv C/Y\bmod2$.
In the first and zeroth classes the necessary precision is
$$
 \begin{aligned}
 d_1&\equiv 4Y-4C/Y^3-4Y^2d_3-2d_2/Y &&\bmod8,\\
 4\Theta d_0&\equiv-4(1+z)d_0-4+8z+8z^2d_0+8C^2/z\\
 &\quad -2d_1/Y-4Y^2d_2+8(d_2+c_2)/Y^2-8c_3/Y^3 &&\bmod16 .
 \end{aligned}
$$
Here $C$ only occurs multiplied by powers of two leaving one
digit. Insert the preceding formulas and use $(1+z)C=1$ to get
$$
       \Theta d_0\equiv(1+z^{-1})d_0-z^{-1}+2z\bmod4.
$$
Put $d_0=1+z+2U$. Then over $\mathbb F_2$,
$\Theta U=(1+z^{-1})U+1+z$. There is no negative or constant
coefficient, by comparing the lowest power. For $j\ge0$,
$$
              U_{j+1}=(j+1)U_j+\mathbf1_{j=0,1}.
$$
Thus $U=z+z^2+z^3$, proving (2).

## 3. Computing the fixed factor

Use $G_*=1-2(1+D)^2(KG_*)$ from [the outer identity](outer.md).
With $D=-tP\delta$ first form $J_*=(P+K)G_*-P\delta G_*$,
then $G_*=1-2J_*+\rho Y P\delta J_*$. Iterating from 1
gains at least one digit per round. Substituting (3) and
keeping only the terms modulo four gives
$$
 \begin{aligned}
 L:=G_*(1+2\delta)b\ \equiv\
 &1+2z+\rho Y(-1+2z)\\
 &+2\rho^2(Y^2(1+c)+Y^6)+\rho^3(c+2)/Y \pmod4.              \tag{5}
 \end{aligned}
$$
To make the extraction explicit,
$$
 d^2\equiv(1+z)^2+2Y^{12}
    +2\rho^2\big((1+z)Y^6+(1+z)^2/Y^2\big)
    +2\rho^3(1+z)^2/Y\pmod4 .
$$
In the final term of (5) use $cd^2=d$. Taking the third
class after multiplication now yields
$$
 (d^2 L)_3\equiv\frac{d_0+2(1+z^3)}{Y}
              \equiv\frac{3-z+2z^2}{Y}\pmod4.                \tag{6}
$$
The remaining power of $c$ is $c^{Q(k+2)}$. Since
$c\equiv (1+z)^{-1}\bmod\rho^2$ and $Q\ge4$, it equals
$(1+z)^{-Q(k+2)}$ modulo four. Put $h=Q/2$.
By repeated squaring $(1+z)^Q\equiv1+2z^h+z^{2h}\bmod4$.
For $h\ge4$,
$$
 [z^h](3-z+2z^2)(1+z)^{-Q(k+2)}\equiv2\bmod4.
$$
For $Q=4$ this coefficient is zero modulo four because $h=2$.
This explains the extra cancellation, but does not determine
its full size. Since $N=2Q-1$ has class three and $m+i+1=Q(k+2)-2$,
we obtain for $Q\ge8$
$$
 \nu\big([t^N]c^{m+i+1} G e^J (1+2\delta)b\big)
    =3N/4+7/4=3Q/2+1.                                      \tag{7}
$$
Here the error in (3) of [the outer identity](outer.md)
has strictly larger valuation.

## 4. The threshold

By (1) of that note the first upper residue is the sum of a term
of valuation $3Q/2+a$ and an error of valuation at least
$\nu(2m-i-\Lambda)-1=a+D_1$ for $Q\ge8$.
Also
$$
 \nu\left(i\binom{m-1}i\right)=1+\nu(k-1),\qquad
                         \nu(F(k)-k)=2 .
$$
For the first identity use $i=2Q-2$ and
$\binom{Qk-2}{2Q-2}=\frac{2Q-1}{Qk-1}\binom{Qk-1}{2Q-1}$.
For $D_1\le2$ the normalized first upper summand is even by the
bounds above; for $D_1>2$ we have $\nu(k-1)=2$, and the error
in that summand has valuation at least two. Its main part has
valuation $3Q/2+2-D_1$. This gives the claimed four alternatives,
including the exact resonance, by (7) of [the one-end theorem](left.md).
All other upper terms are even by (10) there and (1) here.

For the two small cases a finite computation in
[checks.py](checks.py) gives
$$
 \begin{array}{c|c|c|c}
 Q & i & \nu(B_i^+(Qk-1)) &\text{number of odd classes checked}\\ \hline
 2&2&3&4\\
 4&6&10&256
 \end{array}
$$
Each value holds for every odd $k$: $B_i^+$ is 1-Lipschitz
by the proof for $B_i^-$ with the stronger positive-exponent
bounds in (6) of the one-end theorem. Checking $k$ modulo
$2^{v+1-a}$ therefore suffices for valuation $v$. The same
calculation of the normalized summand gives $T=4,10$.
The interval argument of §3 of [the even-depth note](count.md)
applies here too: $F$ is a bijective isometry, and the lower
bound in (1) is greater than $\log_2(j-1)$ for $j\ge3$.
Hence each power $Q$ gives both a tie and a certified nonzero
failure at odd depths.
