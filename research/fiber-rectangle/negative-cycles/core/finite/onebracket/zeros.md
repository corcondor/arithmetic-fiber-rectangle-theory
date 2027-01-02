# How many extra odd weights can miss?

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed, computer-assisted proof. The motivating equal-weight
specialization and arithmetic reconstruction questions come from
Shibahara. AI developed this divided-difference proof and certificates.
The computation in §4 uses only the Python standard library and
does not check individual high-depth bracket values.

## 1. A power and a polynomial

Use the [notation of the first variation](variation.md). Take
$D=2$, $E=b-1\ge4$ even, $F=F_r=\operatorname{ad}_{\sigma_3}^{r-1}\sigma_b$.
The variable below changes the **new outside letter**, not $b$.
For $j\ge0$ let $W(j)=L_{\{\sigma_{3+2j},F\}}$. Put
$$
 X=(r+1)^2,\quad M=4r+E-4,\quad A=2MX L_F .
$$
Equation (1) of the variation proof gives
$$
 \begin{aligned}
 W(j)&=AX^j+P(j),\\
 P(j)&=2^r\left((r(2j-2)+4-E)f_F-(2j+2)j_F(1,2j)\right).
 \end{aligned}                                                  \tag{1}
$$
This formula extends to $j=-1$ with $W(-1)=0$, exactly the
cancellation for the extra letter $U$. This is a formal boundary
condition, not a motivic generator of weight one.

**Theorem.** If $r\ge E$, then
$$
           \#\{j\in\mathbb Z_{\ge0}: W(j)=0\}\le r-2.            \tag{2}
$$
There is no unproved nonvanishing assumption on $L_F$.

By [the second coefficient](vertical.md), $P$ has degree exactly
$k=r-1$. Indeed set
$$
 \begin{aligned}
 B_{r,E}&=(r-1)(2^{E+1}-2)-3Er+6,\\
 D_{r,E}&=B_{r,E}-(E-2)(r+1)!\mathbf1_{r=E},\\
 C=[j^k]P&=2^{2r-2}r!(r+2)(r-1)!\,D_{r,E}.
 \end{aligned}                                                  \tag{3}
$$
To see the factor, $P_r(2)/(2)_r=r!(r+2)/2$ in that proof,
and the exponent of $v$ is $4+2j$. In particular $C\ne0$.
Writing $\Delta f(j)=f(j+1)-f(j)$, we obtain the explicit identity
$$
        \Delta^k W(j)=k! C+AX^j(X-1)^k .                        \tag{4}
$$
It holds at $j=-1$ as well. This identity alone only controls
consecutive nodes. We next allow arbitrary gaps.

## 2. Arithmetic at the formal boundary

Suppose there are $k$ distinct nonnegative zeros. With $-1$ they
give $k+1$ distinct integer nodes $x_0,\ldots,x_k$. If $A=0$
we already contradict $\deg P=k$. Otherwise their divided difference
of order $k$ gives
$$
          -C=A[x_0,\ldots,x_k]X^x .                             \tag{5}
$$
Here the bracket denotes Newton divided difference, not an Ihara
bracket. Put $z=X-1=r(r+2)$. For a prime $p\mid z$ write $v=\nu_p z$.
If $p=2$ then $v\ge3$. Thus $\ell=\log_p X$ exists, has valuation
$v$ by the series, and $X^x=\exp_p(\ell x)$ converges for all the
nodes, including $x=-1$. The difference of $x^i$ is zero for $i<k$
and the complete homogeneous symmetric polynomial of degree $i-k$
at the nodes otherwise (apply the difference to $1/(1-tx)$).
In particular it is integral regardless of how close two nodes are
$p$-adically. Hence
$$
 \begin{aligned}
 \nu_p[x_0,\ldots,x_k]X^x
   &\ge \min_{i\ge k}(iv-\nu_p(i!))\\
   &\ge kv-\lfloor(k-1)/(p-1)\rfloor .
 \end{aligned}                                                  \tag{6}
$$
For the second line use $\nu_p(i!)\le(i-1)/(p-1)$ and round up
the increasing affine lower bound at $i=k$.

Let $u_p=\mathbf1_{p=2}$. Since $f_F\in\mathbb Z$,
$\nu_p(A)=r u_p+\nu_p M+\nu_p(f_F)$ for these primes.
Use $r!(r+2)(r-1)!=z(k!)^2$ in (3). Then (5)–(6) force
$$
 \begin{aligned}
 \nu_p(D_{r,E})&\ge b_p+\nu_p M+\nu_p(f_F),\\
 b_p&=(r-2)v-\lfloor(r-2)/(p-1)\rfloor
                   -2\nu_p(k!)-(r-2)u_p .
 \end{aligned}                                                  \tag{7}
$$
Only the last two cases below use the exact $\nu_p(f_F)$.
This argument keeps the contribution of $M=4r+E-4$ separate.
Replacing $\nu_p M$ by $\nu_p(4r)$ is generally invalid.

## 3. The large range, without a depth table

Set
$$
 B=\prod_{p\mid z}p^{\max(0,\nu_p z-3/(p-1)-u_p)} .
$$
Equation (7) implies $|D_{r,E}|\ge B^{r-2}$. On the other hand
$0<|D_{r,E}|<r(r+1)!$ by (3) and the estimates after (2)
of [the vertical proof](vertical.md).
For $r\ge64$, $r(r+1)!<r^{r-2}$: AM–GM gives the ratio at most
$r^4(1/2+1/r)^{r+1}<1$ (replace $1/2+1/r$ by $33/64$ and use
the decreasing bound from 64 on).
For $p\ge13$, $3/(p-1)\le1/4$. Charging the possible deficits
relative to $3\nu_p z/4$ at $2,3,5,7,11$ gives
$$
 B\ \ge\
 \frac{z^{3/4}}{2^{15/4}3^{5/4}5^{1/2}7^{1/4}11^{1/20}}
 >\frac{z^{3/4}}{256}.
$$
For $r\ge65536$ this exceeds $r$. This contradicts both bounds.

## 4. The finite complement

[finite.py](finite.py) performs the following integer comparisons
for $4\le r<65536$, factoring $r$ and $r+2$ with multiplicity.
There are no floating-point logarithms.

* For $r\ge64$ compare
  $\prod p^{\max(0,20\nu_p z-\lceil60/(p-1)\rceil-20u_p)}
   \le B^{20}$ to $r^{20}$. Just 132 depths, including the small
  ones not tested by this comparison, remain. The largest is 1870.
* If $\prod p^{\max(0,b_p)}>r(r+1)!$ discard the depth.
  Only 24 depths remain, the largest 238.
* For each of their 778 pairs with $4\le E\le r$ even, test
  $\nu_p(D_{r,E})\ge b_p+\nu_p M$ at every $p\mid z$.
  Only $(4,4)$ and $(6,6)$ remain.
* Use the actual $f_F=2^{1-r}L_F$ from [direct insertion](grid.py).
  For $(4,4)$ and $(6,6)$ one gets $L_F=144000$ and
  $-536293933056$, respectively. The lower bounds (7) at 2
  are 8 and 16, whereas the valuations are 6 and 4.
  Both contradict (7).

This proves (2). [Complete short certificate](finite.txt).

## 5. Other ranges and actual reconstruction

For $2\le r<E$, (1) of [the vertical proof](vertical.md) gives
a nonzero leading coefficient of $P$ in degree $r$. If $A\ne0$,
the derivative of order $r+1$ of $W$ on the real line has no zero.
By Rolle's theorem there are at most $r+1$ distinct real zeros;
one is $-1$. Hence at most $r$ legal zeros. If $A=0$ the bound
improves to $r-1$. At $r=1$, $W(j)$ is a nonzero exponential
plus a linear polynomial, and the additional zero at $3+2j=b$
is the only legal one, by the same argument.

For $r\ge E$ the original scalar itself can be recovered by
$$
 \boxed{\quad L_F=
 \frac{\Delta^{r-1}W(-1)-(r-1)!\,C}{2M(X-1)^{r-1}}.\quad}       \tag{8}
$$
This uses the boundary and $r-1$ consecutive extra letters.
The first legal value $W(0)$ is the original word one depth higher.
A zero count for all the probes is not a nonvanishing proof for
that one value. Higher row counts in a spin observation are treated
in [the readout](readout.md).

[Grid checks including (4)](grid.txt) · [leading terms](marked.txt)
