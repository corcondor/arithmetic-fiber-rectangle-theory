# The odd-prime row test gains a digit and a Stirling factor

**Yuta Shibahara (corcondor) × AI.** 1 January 2027. Unrefereed.
The conjecture and the proposal to test several weights and arithmetic
fibres are Shibahara's. This calculation continues
[the 7-adic argument](../rectangleperiods/rows/odd.md). The normalized
scalar is evaluated at equal spin weights throughout.

## 1. A formula for all terminal weights

Let $a,b\ge3$ be odd, $m\ge2$. Put $a=2A+1,\ b=2B+1$,
$C=A+1$, $n=m-1$ and
$$
 \rho=Cn+B=(h-2)/2,\qquad c_m=\frac{L_m^{(a,b)}}{4^n n!}.
$$
Here $h=(a+1)m+b-a$. Suppose $p$ is odd prime and
$2A=k(p-1)$. Make the two Euclidean divisions
$$
               m=pM+j,\qquad 2B-1=q(p-1)+r,
        \quad 0\le j<p,\quad 0\le r<p-1.
$$
In particular $r$ is odd. With $u=\nu_p(\rho)$ we have
$$
 \boxed{\quad
 m\le p^{u+1}\quad\Longrightarrow\quad
 c_m\in\mathbb Z_{(p)},\qquad
 c_m\equiv(-A)^n
 \left\{\begin{matrix}j+r\\j\end{matrix}\right\}
 \binom{kn+M+q}{M}\pmod p .\quad}                           \tag{1}
$$
The braces are Stirling numbers of the second kind. At $j=0$
the residue is zero. For $j>0$, the nonzero test is exact for
$\nu_p(L_m^{(a,b)})=\nu_p(n!)$. It needs $p\nmid A$, a small
Stirling number nonzero modulo $p$, and no base-$p$ carries in
adding $M$ to $kn+q$. A zero residue gives only a higher valuation.
No division by $n!$ modulo $p$ is performed.

The previous row test took $m\le p^u$, $p\nmid m$ and
$2B=2+t(p-1)$. Then $r=1$ and the formula is its binomial
test by Lucas, since the low digit factor is $\binom{j+1}{2}$
(with a carry giving zero at $j=p-1$). For $p>m$ the same
calculation gives the earlier Stirling congruence for the
original recurrence.

The intervening [extension, §3](../rectangleperiods/rows/odd_extension.md)
at `c6a10b2` allows arbitrary terminal exponents and $p\mid m$
within $m\le p^u$ by two sums. The present refinement permits
$m\le p^{u+1}$ and evaluates the result by **one product**, including
$j=0$ where the positive-index Stirling number gives zero.

### Proof of the extra digit

Let $D=x\partial_x,\ V=W\partial_x,\ d=2A,\ e=2B$ and use
the generalized operator
$$
\begin{aligned}
 W&=x+W V^{d-1} W-Cx V^d W,\\
 \mathcal A g&= V^d(Wg)-(V^d W)g,\quad T=I+C\mathcal A,\quad
 K=T^{-1}\mathcal A,\quad P=D+\mathcal A(CD+B-C).
\end{aligned}
$$
$W$ is determined integrally by increasing degree.
$\mathcal A$ strictly raises order. In degrees 1 through $m$,
$P$ has diagonal $1,\ldots,m$. The operator formula in
[the preceding paper](../rectangleperiods/rows/odd.md)
gives $c_m$ by the last row of the projector
$\prod_{i=1}^{m-1}(P-i)/n!$ applied to $V^e x$. Write that row
as $\beta$ and put $\gamma=\beta T$. Thus
$$
 \gamma_m=1,\qquad
 (m-i)\gamma_i=\rho\sum_{l>i}\gamma_l K_{li},\qquad
 c_m=\gamma T^{-1} V^e x .                                  \tag{2}
$$
This uses $P-m=T(D-m)+\rho\mathcal A$.

In characteristic $p$ put
$$
 U=1-AxU^{pk+1},\quad R=AU^{pk},\quad U=(1+Rx)^{-1}.
$$
The earlier characteristic-$p$ calculation gives
$$
 W=xU,\qquad K=\mathcal A=-U^{pk}[x\,\cdot\,]_0,\qquad
 T^{-1}=I-C\mathcal A,                                      \tag{3}
$$
where $[\,]_0$ retains the terms in $x^p$. For clarity, on
$\mathbb F_p((x))$ over $\mathbb F_p((x^p))$, $UD$ has
characteristic polynomial $\lambda^p-U^p\lambda$. Multiply by
$1+Rx$ and take the diagonal product and one cyclic product
in the basis $1,\ldots,x^{p-1}$. Its image is the kernel of
$g\mapsto[g/U]_0$, a projector onto constants for this derivation.
Thus $V^{p-1}$ equals $U^p$ times the complementary projection.
Both $x=V(x+Rx^2/2)$ and $W=Vx$ are in its image. Substitution
proves $W=xU$, the formula for $\mathcal A$, then
$\mathcal A^2=0$ and (3).

Now $K_{li}$ can be nonzero modulo $p$ **only** from residue
$-1$ to residue zero. If $u\ge1$, descending induction in (2)
gives $\gamma_i\in p\mathbb Z_{(p)}$ for all $i<m$. Indeed
$\nu_p(m-i)\le u$. If equality holds, $m\equiv i\pmod p$ and
the last entry $K_{mi}$ vanishes modulo $p$, while all other
terms have the earlier factor $\gamma_l$. This is where the
extra digit is saved. If $u=0$ and $m<p$, the denominators are
units and the last row of $K$ vanishes modulo $p$, with the
same conclusion. For $u=0,m=p$ the only possible off-diagonal
term of $\gamma$ modulo $p$ is at $i=p-1$ by (3). Its input
will be zero there.

### Proof of the product formula

In characteristic $p$ one has $DR=0$. Repeatedly applying
$V=(1+Rx)^{-1}D$, treating $R$ as constant under $D$, gives
$$
 V^e x=x\sum_{t\ge0} S_e(t)(-Rx)^t,\qquad
 S_e(t)=\left\{\begin{matrix}t+e\\t+1\end{matrix}\right\}
       =[z^{e-1}]\prod_{i=1}^{t+1}(1-iz)^{-1}.              \tag{4}
$$
Indeed $S_1(t)=1$, and each iteration takes a prefix sum with
multiplier $t+1$ on the term at $t$. This gives the complete
homogeneous polynomial in $1,\ldots,t+1$ and the Stirling
recurrence. If $t=pl+j-1$ with $1\le j\le p$, the product in (4)
reduces to
$$
 (1-z^{p-1})^{-l-1}
     \prod_{i=j+1}^{p-1}(1-iz).
$$
The last product has degree less than $p-1$, with its $r$th
coefficient equal to $\left\{\begin{smallmatrix}j+r\\j\end{smallmatrix}\right\}$
modulo $p$. For both $j=p-1$ and $p$ it is 1, so the coefficient
is zero because $r>0$. Since $R$ is a series in $x^p$, the
same two residue classes vanish in $V^e x$. Therefore
$\mathcal A V^e x=0$ modulo $p$ and even the extra entry at
$m=p$ above contributes nothing. The desired residue is simply
$[x^m]V^e x$.

For $t\le n$ the substitution $Z=-Rx=-Ax(1-Z)^{-pk}$ gives
$$
 [x^n] Z^t=(-A)^n [y^{n-t}](1-y)^{-pkn}\quad\pmod p.          \tag{5}
$$
Indeed lift the equation integrally and use the formal residue
substitution $x=y(1-y)^{pk}/(-A)$. Its log-Jacobian
$1-pk\,y/(1-y)$ reduces to 1. Alternatively first do this with
an indeterminate for $-A$, so the case $p\mid A$ follows by
specialization. This avoids division even if $p\mid n$.
For $j>0$ take $t=pl+j-1$. Then $n-t=p(M-l)$. The two factors
apart from the common scalar in (1) give
$$
 \sum_{l=0}^M \binom{l+q}q\binom{kn+M-l-1}{M-l}
       =[y^M](1-y)^{-q-1-kn}.
$$
This proves (1), including the case $j=0$ by the earlier
vanishing.

The endpoint cannot simply move one place to the right.
For $(p,m,a,b)=(3,4,3,5)$ the expression on the right is 1
but $c_4=375$ gives 0 modulo 3. At $(p,m,a,b)=(5,26,5,11)$
one has $u=1$, and the right side gives 3 while the actual
residue is 4. These failures are of the extrapolated formula,
not counterexamples to nonvanishing.

## 2. A family at 11 with a complete digit classification

Let $v\ge0$ be integral, and put
$$
 a=31+80v,\qquad b=5+10v,\qquad A=15+40v,\quad B=2+5v .
$$
Take $D=2s+\epsilon\ge1$ with $\epsilon=0$ or 1,
$P=11^D$, $R=1+2\epsilon$, and $0\le l\le10$. Set
$$
         n=(RP-1)/8+lP,\qquad m=n+1.
$$
Then
$$
 c_m\equiv (-A)^n 5\cdot2^s4^{s+\epsilon-1}
                  \binom{4R+l}l\pmod {11}.                 \tag{6}
$$
In particular
$$
 \boxed{\quad \nu_{11}L_m^{(a,b)}=\nu_{11}((m-1)!)
       \iff v\not\equiv1\pmod {11},\quad l\le6+3\epsilon .\quad}
$$
The complementary cases have higher valuation. With $v=l=0$
the depths begin $5,16,500,1831,60395,\ldots$.
For even $D=2s\ge2$ these special residues are $3^{s-1}$.

Indeed $C=8B$, so $\rho=B(R+8l)P$ and $m\le 11P$.
We have $k=3+8v$, $q=v$, $j=5$, $r=3$ and the Stirling
number is $1050\equiv5$. Let $n_0=(RP-1)/8$. Its $D$ digits
from the bottom alternate $4,1,4,1,\ldots$, ending in 4
when $D$ is odd. Then
$$
\begin{aligned}
 11 M &= n_0-4+lP,\\
 11(kn+M+q)&=2(n_0-4)+((4+11v)R+(34+88v)l)P .
\end{aligned}
$$
The lower $D$ digits contribute $2^s 4^{s+\epsilon-1}$ in
Lucas's formula, because $\binom21=2$ and
$\binom84\equiv4\bmod11$. The next digit contributes the
binomial in (6). Its nonzero ranges are $l\le6$ and $l\le9$,
respectively. Also $A\equiv0$ precisely when $v\equiv1$.
This proves (6).

For $v=0$, and more generally when $v\not\equiv4\pmod{11}$,
these are **all** depths $n\ge11$ covered by the bound in (1)
if one takes $D=\lfloor\log_{11}n\rfloor$ and $1\le l\le10$.
Indeed $B$ is a unit and $8n+1\equiv0\bmod 11^D$ fixes all
but the top digit. When also $v\not\equiv1$, among every two
successive lengths of $n$ there are exactly $6+9=15$ depths
certified by this unit test. The top digit zero in (6) is allowed
for convenience but not counted in this statement.

## 3. A limitation at resonant weights

The small positive side omitted by [the real estimate](localized.md)
has $b+1=(h_0+1)(a+1)$ for an integer $h_0\ge1$. For any
**fixed** such pair and fixed odd prime with $p-1\mid a-1$,
formula (1) can certify only finitely many depths by a nonzero
residue. This is a limitation of the test, not a vanishing result.

Here $\rho=C(m+h_0)-1$. We can assume $p\nmid AC$ and
$j>0$, otherwise the assertion follows immediately. Take an
arbitrarily large $P=p^t$ with $P\equiv1\bmod C$, and restrict
to $u\ge t$ (smaller $u$ allows only finitely many depths).
Write $L=(1+(C-1)P)/C$. Then $m\equiv L-h_0\bmod P$.
With $\lambda=\lfloor(2h_0-1)/(p-1)\rfloor$ we have
$q=k(h_0+1)+\lambda$. The lower $t$ digits of the bottom and
top in the binomial, **both multiplied by $p$**, are given by
$$
\begin{aligned}
 pM&\equiv L-h_0-j,\\
 p(kn+M+q)&\equiv 2+(k-1)L-h_0-j+p\lambda\pmod P.
\end{aligned}
$$
Here we used $pk+1=2C+k-1$. For $k\ge3$ we have
$1<k-1<C$. The residue of $(k-1)L$ is
$((k-1)+(C-k+1)P)/C$, smaller than $L$ by a quantity
tending to infinity. For $P$ sufficiently large all the
fixed shifts leave the top residue strictly below the bottom.
This gives a carry. The case $k=2$ would give $C=p$.

For $k=1$ the top expression is the fixed multiple of $p$
given by $2-h_0-j+p\lambda$. If $\lambda\ge1$ it is nonnegative,
since $h_0\le(\lambda+1)(p-1)/2$ and $j\le p-1$ make it
strictly bigger than $-p$. If $\lambda=0$, the Stirling
factor is already zero unless $j+2h_0-1\le p-1$ by (4).
This again makes the expression greater than $-p$. Thus there
is a carry for all sufficiently large $P$ whenever the
Stirling factor has not already vanished. This proves the
limitation. Only finitely many primes divide the fixed outer
exponent in the sense $p-1\mid 2A$, so taking the union does
not evade it.

## Checks

[odd.py](odd.py) compares (1) with the integer recurrence, and
also with a separate polynomial calculation. In that check
$V^j x=x Q_j(U)$, $Q_0=1$,
$Q_{j+1}=U(Q_j-U(1-U)Q_j')$, using $DU=-U(1-U)$.
For $e=p' (p-1)+j$ multiply by $U^{pp'}$.
Extract coefficients of powers $U^i$ via (5), or directly
by Lagrange inversion. At $p\mid m$ the auxiliary calculation
uses $[x^m]g=-A[x^{m-1}]U^{pk}g$ for $g=V^e x$ in the image
of $V$, the $C$ term of $T^{-1}$ and the extra $-\rho$ entry
when $m=p$. Both terms at residues $0,-1$ vanish. The tests
include 11,012 small instances (including equal generators),
39 direct computations for (6) and 1,452 comparisons of the
two residue formulas for that family. For large depths these
are digit checks, not unnormalized integer computations.
[Output](odd.txt).
