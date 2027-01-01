# Summing after the path decomposition

This completes the [logarithmic bound](logarithmic.md). Write
$P_0=\mathcal D_m f$ for the uncorrected finite difference. Reserve
$P$ here for the integer cost in [paths.md](paths.md). Use
$B=|P_0|$ in the first three cases and $B=1$ for $T=s<m$.

## 1. A bound on a vertical line

For $N\le m,\ 1\le8q<N$ with integer $q$, put $x=8q+1/2$.
Then
$$
 \int_{-\infty}^{\infty}|K_N(x+iy)|(1+|x+iy|)^3\,dy\le m^{64q}.
                                                                    \tag{1}
$$
At $y=0$ the factors $j/|j-x|$ with $j\le2x$ cost at most
$(2m)^{17q}$ together. The others cost at most
$\exp(2x(1+\log m))$. At any $y$ the first six factors improve
the product by at least a divisor $(1+y^2/m^2)^3$. Substitute $y=mt$,
use $1+|x+iy|\le m(2+|t|)$ and integrate, giving (1).
We use the residue theorem on the right of this line: for a
holomorphic factor of growth at most cubic there, the **modulus of
the alternating sum** at $j=8q+1,\ldots,N$ is bounded by the integral
of the absolute value of the product on the line divided by $2\pi$.
Indeed the kernel has residues $-(-1)^{j-1}\binom{N-1}{j-1}$ and
decays as $|z|^{-N}$.

## 2. Every last large transition

Use the second line of (5) of [paths.md](paths.md). Expand
$c_\ell t^*_{i+\ell}=\sum_{P\ge0}W_{P,i}(\ell)$ and put $q=i+P$.
For $\ell\le8q$ each binomial costs at most $m^{8q}$.
For $\ell>8q$ the terms are the boundary values of the analytic
continuation in the path lemma. Use (1) with $N=m-i$ on
$U_i(z)W_{P,i}(z)$ if that interval is nonempty.
In both portions use the bounds (6) there. The factor $D_i'$ cancels,
so the combined contribution with fixed $i,P$ has modulus at most
$$
 B\,m^{120(i+P)}2^{-id}\rho^P,\qquad \rho=m^{18}2^{-d}.
$$
Indeed the two prefactors cost $m^{49i}$, the integral costs at most
$m^{64q}$, and the finite segment at most $m^{8q+5}$.
As $2^{-d}\le m^{-512\log 2}$ and $\rho<m^{-335}$, summing
over $i\ge1,P\ge0$ costs less than $Bm^{-10}$.

## 3. Paths with no large transition, away from the omitted multiples

Now take the first line of (5) there. Its cost-zero term is $P_0$.
If $12P\ge m$, use only the integer estimate of [comparison.md](comparison.md)
and $\binom{m-1}{j-1}\le m^j$. The entire sum at this cost is at
most $m^{21m+1} B\rho^P\le m^{253P} B\rho^P$.
For $12P<m$, the portion with $j\le8P$ costs at most
$$
 m^{169P} B \rho^P
$$
by $\binom{m-1}{j-1}\le m^j$ and the integer bound in (1) of
[comparison.md](comparison.md). For $j>8P$ use the contour
$\mathcal C_P$ there and the continuation of $W_{P,0}$.
All poles of the rational path factors and $f$ are outside the
enclosed region. Thus the alternating sum over these nodes costs
at most $m^{160P} B \rho^P$ by the integral bound there, including
the vanishing of the closing arc in the two unbounded cases.
Summing proves
$$
 |Z\,t_m^*/C_\infty-P_0|< B/m^2 .
$$
Both scalar factors are positive, so this gives precisely the first
three signs in the theorem.

## 4. Paths with no large transition, at $T=s<m$

In this case $f(z)=z^d H(z)$, $H(z)=u z^2/(z-\alpha)$,
$u=1-\alpha$. For $P\ge2$ split at $8P$ as in §3, using (1)
on the vertical line and (4) of [paths.md](paths.md) on both
portions. Since $|H(z)|\le2(1+|z|)$ on the relevant lines,
the total cost of these terms is at most
$$
 \sum_{P\ge2} m^{66P}m^{24P}(2/3)^{(P-1)d} <m^{-10}.
$$
Here $(2/3)^d\le m^{-512\log(3/2)}<m^{-207}$.
Only costs zero and one still matter.

Use the $R,U,w$ of [first.md, §3](first.md). Directly from the
cost-one steps in (1), (2) of [paths.md](paths.md) we have
$$
\begin{aligned}
 W_{1,0}(j)={}&-\sum_{n\ge j}n^{-d}R(n)
     -\sum_{n\ge j+1}n^{-d}U(n-1)
     +\mathbf1_{j=1}+2^{-d}w\,\mathbf1_{j\le2}+V(j),\\
 V(z)={}&\sum_{l\ge0}
 \frac{u(m-y-1)(\alpha y+2u)}{(y+u)(y+1+u)}
       \left(\frac2{(y+1)(y+2)}\right)^d,\qquad y=z+l .
\end{aligned}
$$
Indeed in the forward recurrence the $p=1$ terms coincide at $n=2$
and are absent at $n=1$. In the backward recurrence $V$ retains
the smaller term in the step of length two.
The extra contribution $\mathcal D_m(fV)$ is less than $m^{-10}$
in modulus. For $j\le8$, after multiplication by $j^d$, the
geometric base in $V$ is at most $1/3$, since
$2j/((j+1)(j+2))\le1/3$. On the line $\Re z=8+1/2$ and to
its right, $|2z/((y+1)(y+2))|\le2/(10+l)$. In either case the
rational prefactor is at most $10m$, and keeping two powers to
sum over $l$ gives $|z^d V(z)|\le m^3(1/3)^{d-2}$ at the specified
points. Apply (1) and the trivial bound for the first eight nodes.

The remaining expression is now exactly
$$
 Z\,t_m^*/C_\infty
   = P_0+1+2^{-d}w-(m-1)H(2)w-\mathcal D_m\Phi+E,
 \qquad |E|\le 3m^{-10},
$$
where $\Phi$ is the rational series in [first.md, §4](first.md).
There is no cutoff correction here since the two sums already run
to infinity. Only the contour estimate of §5 there is needed:
$$
 |\mathcal D_m\Phi|\le
 2\alpha+288/(m\pi)+1392/(d-2).
$$
Its hypotheses $m\ge512$, $\alpha<0.008$, $2\alpha(1+\log m)<1/2$
and $b_m>3/4$ all follow from the logarithmic bound. Also
$0<P_0\le2\alpha^{d+2}/m$ since $d+1<r$.
This proves the fourth case including the explicit error claimed
in [the theorem](logarithmic.md).
