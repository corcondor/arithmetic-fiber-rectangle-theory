# Reading a mixed moment using only equal-weight brackets

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara proposed the use of Hamming distances,
several observables and recovery of lost information. AI derived
the reconstruction and checked it on the original 16-row example.
The polynomial argument is algebraic. The interpretation as a
spin coefficient uses the prescribed motivic lifts of the earlier
papers.

## 1. What the mark actually measures

Use the [variation notation](variation.md). Allow $F$ to be any
rational combination of Ihara words in odd depth-one letters, all
of the same depth $r\ge1$ and weight $w$, and put
$h=w+r$, $K=w-r$, $M=h-2$, $\delta=w-3r$.
Write $Q_F(t)$ for the one-position polynomial of the
[mixed moment theorem](../rectangleperiods/rect_phys/weighted.md),
with the $1/h!$ included. Then
$$
 \boxed{\qquad
 Q_F(t)=(-1)^{r+1}2^r r!M\,
          \frac{t}{t+r}\big(t f_F+J_F(t,0)\big).
 \qquad}                                                       \tag{1}
$$
In the argument $(t,0)$ the second coordinate is the absolute
exponent. With the alternative convention this is
$j_F(t-1,4-4t)$. Thus for $t>1$ it is outside the usual range
of legal excesses. It will be obtained by polynomial interpolation.

To prove (1), apply equation (1) of the mixed moment proof to
$(t,1,\ldots,1)$ with $r$ ones. Omitting the distinguished
label contributes $t r! f_F$. Omitting any of the $r$ ordinary
labels contributes $(r-1)!J_F(t,0)$ because marking one position
already sums over its possible slots. The product of the labels is
$t$ and their sum $t+r$. This proves (1), first at positive
weights. By (3)–(4) of the variation proof $J_F(-r,0)=r f_F$,
so the numerator is divisible by $t+r$. Also $J_F(0,0)=0$.
The result is a polynomial of degree at most $K$ divisible by $t^2$.
For a single iterated pair its coefficient of $t^K$ is
$$
 (-1)^{r+1}2^r r! M\prod_{i=0}^{r-2}(b-a+i(a+1)).
$$
Taking $t=1$ gives $(-1)^{r+1}2 r!M L_F$. In particular the
leading coefficient need not tell us the value at 1.

The degree and reflection statements used here extend from
[the first variation](variation.md) to all words in the specified
subalgebra. For a bracket of two words use the Hessian and commutator
formula there with both children arbitrary. The total order of
the linearized field is at most $(K_1+1)+(K_2+1)-1$ and the order
in $\partial_z$ at most $r_1+r_2$. Formula (6) there gives the
bounds for $J_F$ also when it vanishes. The contraction identity
uses $\partial K_F=[F,U]$, closed under the same brackets.

## 2. An explicit extrapolation to weight two at one position

For any such $F$ set $W(j)=L_{\{\sigma_{3+2j},F\}}$,
$X=(r+1)^2$ and $W(-1)=0$. By equation (1) of
[the variation proof](variation.md),
$$
 W(j)=2M X^{j+1} L_F
      +2^r\big((r(2j-2)+2-\delta) f_F-(2j+2)j_F(1,2j)\big).       \tag{2}
$$
The polynomial part has degree at most $r$, so the $r+1$
values $W(0),\ldots,W(r)$ suffice to recover
$$
 L_F=\frac{\Delta^{r+1}W(-1)}{2M(X-1)^{r+1}} .                 \tag{3}
$$
Subtract the exponential from (2), interpolate the polynomial
at $-2$ and restore $2M L_F/X$. This defines $W(-2)$ without
introducing a negative-weight Lie generator. By (1) and (2),
$$
 \boxed{\quad Q_F(2)=
 (-1)^{r+1}\frac{r!M}{r+2}
 \left(W(-2)+2L_F\left(6r+2+\delta-\frac M X\right)\right).
 \quad}                                                       \tag{4}
$$
If $L_F$ is already known, only $W(0),\ldots,W(r-1)$ are needed.
In particular for $L_F=0$,
$$
 W(-2)=\sum_{j=0}^{r-1}(-1)^{j+1}\binom{r+1}{j+2} W(j).       \tag{5}
$$
This is the vanishing of the $(r+1)$-st forward difference
starting at $-2$.

For the original outer exponent 2 and a *single* word with
$r\ge b-1$, formula (8) of [the zero bound](zeros.md) and
$\deg_q J_F=r-2$ reduce the count to $r-1$ legal observations
even without prior knowledge of $L_F$. Subtract the exponential
using that recovered value. Its remainder now has degree $r-1$,
and $-1,0,\ldots,r-2$ suffice.

## 3. The 16-row kernel, using just three extra letters

Take $F=77\,\operatorname{ad}_{\sigma_3}^2\sigma_7
 -157\,\operatorname{ad}_{\sigma_5}^2\sigma_3$, so
$r=3$, $h=16$, $M=14$. Its scalar is $77(60288)-157(29568)=0$.
Direct insertion on the grid gives
$$
 \begin{array}{c|rrr}
  3+2j&3&5&7\\ \hline
  W(j)&381841920&1066947840&1948320000
 \end{array}
$$
Equations (4)–(5) recover
$$
 \begin{aligned}
 W(-2)&=-6W(0)+4W(1)-W(2)=28419840,\\
 Q_F(2)&=\frac{84}5\,W(-2)=477453312.
 \end{aligned}
$$
The earlier mixed calculation used a doubled position.
Here only equal-weight bracket inputs are used to obtain its answer.
The **weights and depths of the tests have changed**. In the
spin interpretation all three new tests are available together
at 24 rows and correction order 4.

## 4. The whole one-position polynomial

In fact (3) can be followed by a finite rectangular reconstruction
of $J_F(t,0)$. Use $f_F=L_F/2^{r-1}$. For $s=1,\ldots,K-2$ take
$r$ tests $G$ at each depth $s$, with distinct positive even
excesses $d$ and $f_G\ne0$. They may be obtained from
[the raising construction](../raising/initial.md) or single
brackets with sufficiently large terminal weight.
For $m=4s+d-2$ the measured scalar $R_G=2^{1-r-s}L_{\{G,F\}}$
yields
$$
 J_F(s+1,4s+d)=
 \frac{M f_F j_G(r,\delta)+(rm-sM) f_F f_G-R_G}{m f_G}.
$$
The coefficients depending only on the **chosen tests** are
computed once from their words. Interpolate each polynomial of
degree at most $r-1$ in $q=4s+d$ to $q=0$.
We now have values at $t=2,\ldots,K-1$ and also at
$t=0,1,-r$ with values $0,r f_F,r f_F$. These $K+1$ distinct
nodes reconstruct $J_F(t,0)$ exactly and hence (1).
For $K=2$ the rectangular step is empty. Depth one on its own
also follows immediately from the generator formula.
This is a linear procedure, so it recovers any coefficients
of $Q_F$ even on subspaces where the equal-weight functional
is identically zero. We make no assertion that one-position
moments separate all Lie elements.

## 5. A single larger spin cell

Let $S_{H,u}$ have the two normalizations and the meaning specified
in the [motivic transfer theorem](../pathlength/transfer.md).
For $H$ even and $H\ge h+4+2j$, that theorem gives
$$
 \partial_{\{\sigma_{3+2j},F\}} S_{H,r+1}=
 -c_H\frac{2(r+1)!}{r+2}(h+2+2j)
 W(j)\,[z^{H-h-4-2j}]\frac{\mathcal M((r+2)z)}{\mathcal M(z)^{r+2}},
 \quad\mathcal M(z)=\frac{\pi z}{\sin(\pi z)}.
$$
The last factor is a positive rational times a known Tate power:
in its logarithm all positive even coefficients are positive.
Here $c_H=(-1)^{H/2}2H/(H/2-1)!$. The scalar is read as
the coefficient on that Tate line. Thus the following statements
refer to several derivations on one *specified motivic coefficient*.

* $H=h+4+2r$ suffices for (3)–(4) via $j=0,\ldots,r$.
  When $L_F$ is known one can use $H=h+2+2r$.
* For $F=\operatorname{ad}_{\sigma_3}^{r-1}\sigma_b$, $r\ge b-1$,
  the smaller $H=h+2r=6r+b-3$ suffices for the reduced reconstruction.
  At least one of the $r-1$ corresponding derivations is nonzero by
  [the arithmetic bound](zeros.md). Any even larger $H$ works too.
  For $(3,5)$ the bound is **$6r+2$ rows**.
* At correction order $r$ the original derivation is still zero
  at every larger graph if $L_F=0$. The operation above passes to
  correction order $r+1$. It neither determines the response of
  the generator $\sigma_3$ in isolation from nonvanishing alone,
  nor gives a procedure to perform motivic derivations on a scalar
  experimental measurement.

[Independent reconstruction](reflection.py) ·
[outputs](reflection.txt) · [Catalan grid](grid.py)
