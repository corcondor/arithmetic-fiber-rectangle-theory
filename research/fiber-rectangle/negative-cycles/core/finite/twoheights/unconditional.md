# A divided difference that cannot vanish at any possible zero

**柴原勇太 (Yuta Shibahara, corcondor) × AI** · 2 January 2027 JST.
Research draft. Shibahara proposed the information-theoretic
reconstruction question and reading digits after integer addition.
AI derived the congruence and supplied the checks.

Use [the variation notation](proof.md) for a **single** repeated
pair and put $X_0=(r+1)^2$, $Z(x)=L_{\{\sigma_{2x+1},F\}}$ for
positive integers $x$, $Z(0)=0$, and
$$
 Z^\circ(x)=Z(x)-2M(X_0^x-1)L_F,\qquad k=r-1.
$$
Thus $Z^\circ$ is a polynomial, $Z^\circ(0)=0$. Define
$$
 \begin{gathered}
 P=P_r(2)=\prod_{n=2}^{k+2}(n^D-1),\qquad
 \mathcal B=kD(2^E-1)-((k+1)E-D)(2^D-1),\\
 b_*=\frac{-2\mathcal B}{D(k+1)(k+2)},\qquad
 \Omega=-2^{2r-1}P b_* .
 \end{gathered}
$$

## 1. Statements

**Theorem.** Suppose
$$
 k\ge1024,\qquad D,E\le2^{k/32}.                               \tag{1}
$$
For any distinct nonnegative integers $t_0,\ldots,t_k$ and
any positive integer stride $d$, both
$$
 \frac{[t_0,\ldots,t_k]Z^\circ}{\Omega},\qquad
 \frac{[t_0,\ldots,t_k](Z(x+d)-X_0^d Z(x))}
      {(1-X_0^d)\Omega}                                        \tag{2}
$$
lie in $1+2^{\lceil k/4\rceil}\mathbb Z_2$. The bracket denotes
a Newton divided difference in $x$. In particular $\Omega\ne0$,
and the expressions are defined even at nodes arbitrarily close
to each other 2-adically. The second expression requires no value
of $L_F$.

**Consequences.**

* Without restrictions on the distinct odd pair or depth $r\ge2$,
  if $L_F=0$ then **any $r-1$ distinct extra generators** of odd
  weight $\ge3$ include a nonzero test. Equivalently at most $r-2$
  legal extra letters can miss a zero of the original scalar.
* In (1), for every $d\ge1$ at least one of
  $Z(d),Z(2d),\ldots,Z(rd)$ is nonzero, even with no knowledge of
  the scalar. More precisely
  $$
  \nu_2\big(\Delta_d^k(Z(x+d)-X_0^d Z(x))\big)
   =\nu_2(\Omega)+\nu_2(k!)+k\nu_2(d)+\nu_2(1-X_0^d)
  $$
  at every nonnegative integer $x$, where $\Delta_d$ takes a
  forward difference with step $d$. Take $x=0$ for the list above.
* With no restrictions on the pair, **$r-1$ prescribed tests** suffice
  without knowing $L_F$ if one has label $x\ge K+2r$ and all labels
  are distinct positive integers. Indeed, if $L_F\ne0$, use
  [the rounding bound](radix.md). If $L_F=0$, use the first bullet.
  This is a statement of nonvanishing, stronger than algebraic
  reconstruction on a list using side information.

For the first bullet we use the earlier [finite-depth theorem](../resonance/finite.md),
[outer bound](../rectangleperiods/specialization/all-depths.md)
and [terminal bound](../weightflow/terminal.md). A possible zero
has $r>1024$, $D\le k$, $E<D+12r$. These imply (1): $13k+12\le
2^{k/32}$ at 1024 and the ratio of the exponential to the linear
function increases thereafter. Take the nodes $0$ and any $r-1$
positive integers. Vanishing of all their $Z$ values would give
a zero divided difference in (2), since $Z^\circ=Z$. The proof
of (2) itself does not use the large finite-depth computation.
For the second bullet just express a divided difference on an
arithmetic progression by the ordinary forward difference.

None of these statements forces $Z(1)$ in isolation, nor shows
that $L_F$ is always nonzero.

## 2. Remove the assumption on the top power

Continue the notation of [§§2–4 of the proof](proof.md), where
$X=2^D$ (different from $X_0$). Put
$$
 C=C_r(2),\quad B=B_r(2),\quad L=\lfloor\log_2 k\rfloor,\quad
 e=\nu_2(D)-1,\quad
 \beta=\nu_2((k-1)!)-L-2e-\lfloor k/2\rfloor.
$$
We first prove for every $k\ge2$, even without (1),
$$
 \nu_2(C)\ge\beta+L+e+\nu_2(k),\qquad
 \nu_2(B-b_*)\ge\beta .                                        \tag{3}
$$
For the first inequality use $C=\nabla^k R(2)$ and the reciprocal
bound for $R$ on consecutive integers. For the second let $R_*$
interpolate $R$ only at $2,\ldots,k+1$ with degree at most $k-1$.
Then $R(k+2)-R_*(k+2)=(-1)^k C$. Use the same $U,V$ formed from
$R_*$ as in §3 there. In the left side of (6) replacing $R_*$ by
$R$ adds
$$
 (u(k+2)+k u(k+1))C .
$$
Rewriting $U$ in the right side with $k\nabla R$ in place of
$k\nabla R_*$ adds $k h(k+1)C$. The difference of these changes
is $(k+1)u(k+2)C$. Thus the right side of (7) with its $R(x+1)$
unchanged needs just the extra term
$$
 \begin{aligned}
 C\big(H_r^*(2)+(D+2)\tbinom r2-D(k+1)u(k+2)\big)
 =C\left((D+2)\tbinom r2+\sum_{j=2}^{k+2}H_0(j)
                 +D\sum_{j=2}^{k+1}(j-1)h(j)\right).             \tag{4}
 \end{aligned}
$$
The partial fractions and all the error bounds in §4 apply to the
unchanged part: the interpolation errors there only used the first
$k$ nodes. In (4) both $H_0(j)$ and $D h(j)$ have valuation at least
$1-\lfloor\log_2(k+3)\rfloor\ge-L$. Indeed, for odd $n\ge3$,
$$
 \nu_2(n^D-1)=\nu_2 D+\nu_2(n-1)+\nu_2(n+1)-1.
$$
Only one of $j,j+1$ can be odd. The numerator $j^D+j$ is even
when $j$ is odd. The other numerator has the explicit factor 2.
This proves (3).

## 3. Relative precision and the exponential

Under (1), $b_*\ne0$. For $E>D$ use $R(2)>2^{E-D}\ge2E/D$.
For $D>E$, $R(2)<2^{-(D-E)}\le E/(2D)$. If $\mathcal B=0$,
the positive integer $kE-(D-E)=kD R(2)$ forces $D-E>kE/2\ge k$,
whereas $kD2^{-k}<1$ by (1).

Write $H=\lfloor k/32\rfloor+L+3$. In the three-term expression
for $\mathcal B$ the coefficients have absolute values less than
$2^H$. The constant coefficient and the sum of the two lowest
terms are nonzero by the same inequalities as in §5 of the proof.
Splitting according to the first gap $\min(D,E)\ge H$ or not,
then the higher exponent $\max(D,E)\ge2H+1$ or not, gives
$$
 \nu_2(b_*)\le 3H+2\le3k/32+3L+11 .
$$
On the other hand $\nu_2((k-1)!)\ge k-L-2$, $e\le k/32$, so
$$
 \beta-\nu_2(b_*)\ \ge\ 11k/32-5L-13\ \ge\ k/4 .
$$
The last inequality holds at 1024 and at every subsequent left
dyadic endpoint, and the margin increases within each interval.

By [the two-coefficient readout](decode.md), the $k$-th divided
difference of $Z^\circ$ divided by $-2^{2r-1}P$ is
$$
            B+\left(2k-M+2\sum t_i\right)C .                   \tag{5}
$$
For the shifted combination divide also by $1-X_0^d$. The
exponential cancels, and constants contribute nothing. Translation
adds $2rd C/(1-X_0^d)$ to (5). If $r$ is odd the denominator is
odd. If $r$ is even then $X_0\equiv1\bmod8$, so
$$
 \nu_2\left(\frac{2rd}{1-X_0^d}\right)=1-\nu_2(r+2)\ge-L .
$$
Thus (3) applies with the same accuracy $\beta$ in both cases.
Dividing by $b_*$ proves (2).

[Exact arithmetic check](unconditional.py) · [output](unconditional.txt).
The tests include nonzero $C$, nonconsecutive nodes, arbitrary strides,
the original unmarked Catalan grid and an exact check beyond the
threshold. No small-depth test is used as a substitute for (3).
