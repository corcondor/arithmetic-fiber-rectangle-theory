# A leading binary digit for every MZV word

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara proposed using Hamming weights, arithmetic
after addition, and ordered observations. AI derived the recurrence,
the partition interpretation, and the tests. This builds on
[the two letter-count bounds](optimal.md) and gives the input
to [the all-pairs theorem](terminal.md).

## 1. Normalization and a recurrence without Galois parameters

Use the same $H$, $f$, $g$ and later-letter-first convention as in
[§§3–4 of the lattice proof](optimal.md). Let $w=|W|$ and $d=|W|_Y$.
The bit
$$
       h(W)=4^d w!\,[W]H\bmod2
$$
is defined, even for a nonadmissible word. It vanishes for $2d>w$.
On the middle Hamming layer it agrees with [the balanced bit](balanced.md).
Off that layer it keeps more information. If the inputs have a common
weight and depths at most $d$, normalize the sum by $4^d w!$.
Only the summands of depth exactly $d$ can contribute modulo 2.
In particular any proposed depth reduction with coefficients integral
at 2 has to respect the bit.

All of this is in the specialization of the **motivic** periods.
For an admissible word we can ignore the factor $(-1)^d$ relating
the integral to a positive MZV, since the residue field is binary.
The bit is not a valuation on complex numbers.

Use divided powers over $\mathbb F_2$:
$t^{[j]}t^{[k]}=\binom{j+k}j t^{[j+k]}$ and
$(t^{[j+1]})'=t^{[j]}$. The constant differentiates to zero.
Put
$$
    F=\sum_W h(W)W t^{[|W|]},\quad E=\sum_{j\ge0}X^j t^{[j]},
    \qquad A=FEF^{-1}.
$$

**Theorem 1.** $h$ is independent of the choice of $g$ with
cyclotomic character 5. It is given by the initial value problem
$$
               F'=A Y F E+YF,\qquad F(0)=1.                 \tag{1}
$$
Here $E^2=A^2=1$. Also $[W]F^{-1}$ has the bit of the reversed
word, by path inversion, or by the antipode for the group-like
series $H$ (the sign disappears).

**Proof.** In the equation $H(5X,5Y)=Hf(e^X-1,H^{-1}(e^Y-1)H)$,
subtract $H$ and divide by $5^w-1$ in weight $w>0$. As in
[the letter-count estimate](optimal.md), if the new $Y$ blocks
have total length $B$ and one of them has length $b>0$, the
available valuation in the numerator after normalization is at least
$2B+\nu_2(w)-\nu_2(b)$. For $B\ge2$ this is strictly larger than
$2+\nu_2(w)$, so only one new $Y$, in a linear block, survives.
That letter removes a factor $4w$ from the normalization, and
$4w/(5^w-1)$ is a unit. What remains is divided-power multiplication
in total degree $w-1$.

If $U,V$ are the two loop differences, only $U^i V U^j$ in $f-1$
are in question. The coefficients for blocks of length $l$ in
$(e^X-1)^i$ become $i!\left\{\begin{smallmatrix}l\\i\end{smallmatrix}\right\}$
after normalization, even for $i\ge2$. The same applies to $j$.
The term with $i=j=0$ is absent. The coefficients of $UV,VU$ are
odd by the calculation of $\zeta^{\mathfrak m}(2)$ in
[§2 of the balanced proof](balanced.md). So is that of $UVU$:
for a word in the two loops of zero first exponent sum, the part
linear in $V$ is a sum of terms
$\pm(1+U)^k V(1+U)^{-k}$, one for each signed step of the second
loop. The coefficients $k,-k^2$ have the same parity. This argument
passes to the pro-2 completion by continuity. Equivalently, for
arbitrary finite approximations use $D-k$ on the right, where the
total first exponent $D$ tends to zero. Thus the surviving expression
is
$$
 F\left((E-1)B_0+B_0(E-1)+(E-1)B_0(E-1)\right)
       = F(EB_0E+B_0),\qquad B_0=F^{-1}YF .
$$
This is (1), and it uniquely determines each next degree. $\square$

For example, if $w-1=2^u$, then in degree $w$ one gets just
$X^{w-1}Y+YX^{w-1}$. Indeed in degree $w-1$ a product can use
just one positive degree, by the binary binomial rule. This is a
whole sequence of weights in which every depth $\ge2$ has zero bit.

## 2. Height one and partitions with no singleton blocks

For $1\le d\le w$, let $T(w,d)$ be the number of partitions of a
labelled $w$-set into $d$ blocks with at least two elements per block.
Take $T(0,0)=1$ and the other impossible cases to be zero.

**Theorem 2.** In $\mathbb F_2$,
$$
 \begin{aligned}
 h(X^{w-d}Y^d)&=h(Y^dX^{w-d})=T(w,d),\\
 T(2n,d)&=\binom{n-d+\lceil d/2\rceil-1}{\lceil d/2\rceil-1}
             \quad(n\ge d),\\
 T(2n+1,d)&=d\,T(2n,d).
 \end{aligned}                                                \tag{2}
$$

In (1), a nonempty pure $X$ or pure $Y$ word has zero bit.
For $X^{w-d}Y^d$, $w>d$, the explicit $Y$ in $AYFE$ must be
last, so one uses $A=1+F(E-1)F^{-1}$. The positive $X$ run from
$E-1$ must be at the start. For its length $l$ the contribution is
$\binom{w-1}l h(Y^{d-1}X^{w-d-l})$. For the reversed input the
explicit $Y$ is first. The sum $YFE+YF$ gives the very same rule
with a final run from $E-1$. Together with the initial conditions
this proves the first line by choosing the block containing a fixed
label, with $l\ge1$ other labels.

Inserting the last label in a block or pairing it with one older
label gives
$$
      T(w,d)=d T(w-1,d)+(w-1)T(w-2,d-1).
$$
This proves the third line. For even argument it yields
$T(2n,d)=d T(2n-2,d)+T(2n-2,d-1)$ modulo 2. Thus
$\sum_{n\ge d}T(2n,d)t^n=t^d/(1+t)^{\lceil d/2\rceil}$ modulo 2,
proving the binomial expression. $\square$

Here $T$ counts associated Stirling partitions. The Stirling
congruence for the generalized bracket in the
[rectangle paper](../rectangleperiods/README.md) uses unrestricted
partitions and a different modulus. The two counting questions
come from distinct operations.

[All odd outer weights](terminal.md) · [The three-cycle check](cyclic.md)
· [Code](cyclic.py) · [Output](cyclic.txt)
