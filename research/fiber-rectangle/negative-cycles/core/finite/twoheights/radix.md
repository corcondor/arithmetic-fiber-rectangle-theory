# One fixed extra letter and two ways of reading it

**柴原勇太 (Yuta Shibahara, corcondor) × AI** · 2 January 2027 JST.
Research draft. Shibahara asked which information survives integer
addition and suggested varying a measurement before specializing.
AI derived the two bounds and implemented the modular grid calculation.

Let $r\ge2$ and start with one of the [repeated pairs](proof.md).
Set $k=r-1$, $K=kD+E$, $h=K+2r$, $M=h-2$, $R=r+1$, $f=2^{-k}L_F$.
For an integer $x\ge1$ write
$$
 Z(x)=L_{\{\sigma_{2x+1},F\}},\quad
 2^{-r} Z(x)=M R^{2x}f+V(x),\qquad
 V(x)=-Mf+2x(rf-J_r(2,2x+2)).                                 \tag{1}
$$
Here $f\in\mathbb Z$, $V\in\mathbb Z[x]$, $\deg V\le r$, by the
[leading rules on integral modes](../onebracket/variation.md).
In particular the division by $2^r$ comes before any choice of modulus.

**The ordinary absolute value.** For every $x\ge h$, the exact
integer $L_F$ is given by
$$
 \boxed{\quad L_F=2^{r-1}\operatorname{nint}
       \left(\frac{Z(x)}{2^r M R^{2x}}\right).\quad}              \tag{2}
$$
The nearest integer is unique. If $L_F\ne0$, all these outer
letters return a nonzero value with its sign. At $x=h$ the
minimal row count for this enlarged test is $3h+2$.

**Integer digits.** Define
$$
 H=20^k(16/15)^K R^M,\qquad
 b_0=R^\ell,\quad\ell=\min\{j\ge1:R^j>8MH\}.
$$
Then the single extra generator of weight $2b_0+1$ has a **nonzero**
equal-weight evaluation, without first deciding whether $L_F=0$.
More precisely
$$
 \boxed{\quad 0\ne 2^{-r}Z(b_0)\bmod b_0^{r+1}
  \quad\text{determines both }L_F\text{ and }J_r(2,q).\quad}    \tag{3}
$$
The extra weight itself can be very large. The required residue,
including the extra $r$ bits for the initial division, uses
$O(rh\log(r+1))$ bits. This size bound does not bound the cost
of evaluating the original word by direct expansion. The proof
of (3) uses the two-power theorem. For an arbitrary integral
combination of repeated pairs of the same bidegree, multiply $H$
by the sum of absolute coefficients (assumed positive) in the
choice of $b_0$. In that version one still recovers both quantities.
The residue is zero exactly when both vanish identically.

## 1. Absolute bounds from the Catalan grid

Use the [unscaled Catalan form](../raising/operation.md) with
$\lambda$ the expansion variable,
$Y_j=(1-\sqrt{1-4j\lambda})/(2\lambda)$ and $v(t)=(1-4t)^{-1/2}$.
Each term of the depth-$r$ repeated bracket is a product of
$K$ gaps. The number of signed terms is at most
$$
 C_r=\prod_{j=2}^r(2j+2)=2^k R!/2\le 2^k R^k.
$$
Indeed each insertion at depth $j$ gives $2(j-1)$ terms for
the derivation in the longer child, two for the other derivation
and two from the ordinary commutator. This counting does not
expand the individual gap powers into monomials in the positions.

For $f$, take $2^{-k}[\lambda^k]$ with frequency one at all positions.
For $J_r(2,2x+2)$ make one frequency two, sum over the $r$ possible
positions, and multiply inside each term by
$v(j\lambda)^{2x+2}=(1-4j\lambda)^{-x-1}$ at the start $j$ of the
marked slot. This follows by inserting $v^{2x+2}p^2$ in the shift
representation before extracting the leading order. All positions
are integers between $0$ and $R$.

Majorize at $\lambda=1/(20R)$. Forward gaps have nonnegative
coefficients bounded termwise by $Y_R$. At this argument
$Y_R=10R(1-\sqrt{4/5})<16R/15$. The marking factor has nonnegative
coefficients also as a polynomial in $x$ at each order of $\lambda$
by its rising-factorial expansion. Hence at every real $x\ge0$,
$$
 |f|\le C_r(10R)^k(16R/15)^K\le H,\qquad
 \sum_i |[x^i]J_r(2,2x+2)|x^i\le rH(5/4)^{x+1}.                 \tag{4}
$$
The sum of the absolute coefficients of $V$ is therefore at most
$(M+2r+25r/8)H<4MH$, since $M\ge4r$.

## 2. Rounding with a linear increase of the weight

For $x\ge h$ the bound (4) gives $|V(x)|\le 8rxH(5/4)^x$.
Consequently $2|V(x)|/(M R^{2x})$ is bounded above by a quantity
decreasing with $x$ on this range. At the first integer $h$ it is
at most
$$
 \frac{16r h}{M R^2}20^k\left(\frac{4}{3R}\right)^h
 \ \le\ \frac{40}{9}20^{r-1}(4/9)^{4r+2}<1 .
$$
Here $h\ge4r+2$, $h/M\le5/4$, $r/R^2\le2/9$. The last bound
is below one at $r=2$ and the successive ratio is $20(4/9)^4<1$.
This proves (2). It bounds the error relative to a unit in the
integer $f$, with no assumption on the sign or magnitude of that
integer.

## 3. One residue containing all marked coefficients

Since $2R^\ell\ge(r+1)\ell$, $R^{2b_0}$ is divisible by
$b_0^{r+1}$. In that modulus the exponential in (1) drops out.
The residue is just $V(b_0)$. By (4) each integer coefficient of
$V$ lies strictly between $-b_0/2$ and $b_0/2$. Read the centered
residue, subtract it and divide by $b_0$, repeating $r+1$ times.
This recovers every coefficient of $V$ even when $R$ is composite.
Recover $f$ from $V(0)=-Mf$, and then
$$
 J_r(2,2x+2)=rf-\frac{V(x)-V(0)}{2x}.
$$
If the residue vanished, both $f$ and $J_r(2,q)$ would vanish.
That contradicts [Theorem 1](proof.md) for one repeated pair.
The residue length follows by minimality of $\ell$.

For $(r,a,b)=(3,3,5)$ this conservative rule gives $b_0=2^{40}$,
and the four centered digits, lowest first, are
$$
          -5184,\quad -33120,\quad -20880,\quad -5760 .
$$
Thus $f=432$ and $L_F=1728$. The previous 16-row combination
has first digit zero and three nonzero higher digits. It visibly
separates the failure of the scalar test from the failure of a
whole first variation.

[Reproduction](radix.py) · [integer output](radix.txt). The outer
power in the raw grid insertion is computed by binary powering
truncated in $\lambda$ and reduced modulo $2^r b_0^{r+1}$.
The test uses no full spin table of that row count. The comparison
uses a separate slot-marking computation in depths 2 through 8.
