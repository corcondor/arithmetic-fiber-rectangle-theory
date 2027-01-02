# A prime just below twice the last node

**柴原勇太 (Yuta Shibahara, corcondor) × AI** · 2 January 2027 JST.
Unrefereed. The problem of recovering information by weight
variation is Shibahara's. AI supplied the short-interval argument
and the certificate.

Use the [two highest coefficients theorem](proof.md), with
$D=a-1,E=b-1$ unequal positive even integers, $r=k+1\ge2$.
The quantity studied here is the highest coefficient of the first
variation at the **specific** position $2$.

**Theorem.** Let $D=2^v3^w\ell^z$ where $\ell\ge5$ is any prime and
$v\ge1,w,z\ge0$. If
$$
       (4\mid D,\ 4\nmid E) \quad\text{or}\quad
       (3\mid D,\ 3\nmid E),
$$
then $[q^k]J_r(2,q)\ne0$ for every $k\ge1$.
In particular this covers all the proper cases for $D=12$.
For $D=8$ the [quartic certificate](quartic.md) supplies the
remaining residue $E\equiv4\bmod8$.

The large-depth proof uses two published estimates for primes. It
needs neither the distribution of roots of polynomial congruences
nor a conjecture about primes. For $D=4,6$ there is also a
[proof without these two inputs](quadratic.md).

## 1. Reduction to a quadratic, including the adjacent pair

By (3) of [the coefficient proof](proof.md) we need
$$
 \nabla^k R(2)=\sum_{j=2}^{N}(-1)^{j-2}
      \binom{N-2}{j-2}\frac{j^E-1}{j^D-1}\ne0,\qquad N=k+2 .
$$
Set $u=0$ in the first case and $u=1$ in the second,
$Q(j)=j^2+uj+1$, $b_0=4+2u$. Seek a prime $p$ and an integer
$j$ such that
$$
 2\le j\le N,\quad p\mid Q(j),\qquad p>N+u+j,\qquad
 \gcd(p-1,D)=b_0,\qquad 2j\ne N+1\ \ (u=1).                 \tag{1}
$$
Here $p$ is larger than $N$, possibly *smaller* than $2N$.
No node is $0$ or $\pm1$ modulo $p$. Thus any denominator
divisible by $p$ comes from an order dividing $b_0$.

For $u=0$ only $j$ occurs, since $p-j>N$. Its numerator is a
unit, as is its binomial weight. It cannot be canceled even if
the denominator contains a higher power of $p$.

For $u=1$ the roots of $Q$ are $j$ and $p-1-j>N$. The primitive
sixth roots are one more than each primitive third root. Thus
the only possible nodes are $j$ and $j+1$. At either such node $x$
the replacement
$$
 \frac{D/6}{x^D-1}=\frac{1}{x^6-1}
       \big(1+O(p)\big)
$$
is valid in the relative $p$-adic sense, even if $p\mid D$. Indeed
$((1+y)^n-1)/(ny)\equiv1\bmod p$ for $y=x^6-1$ divisible by
$p$ and $n=D/6$, since the degree $i-1$ term has valuation at
least $i-1-\nu_p(i)\ge1$ for $i\ge2$.
Multiply the entire sum by $(D/6)Q(j)$ and reduce. All other terms
vanish. Use $x^6-1=(x^2-1)Q(x)Q(x-1)$ and
$$
 \frac{x^E-1}{x^2-1}\equiv
 \begin{cases}1 & E\equiv2\bmod6,\\ x^2+1 & E\equiv4\bmod6\end{cases}
$$
at the two possible nodes. The residual partner factors are
$Q(j-1)=-2j$ and $Q(j+1)=2(j+1)$ modulo $p$.
If $j=N$ the first term alone is nonzero. Otherwise the ratio of
consecutive signed binomial weights is $-(N-j)/(j-1)$.
In the first residue case cancellation would imply $jN=1$ modulo
$p$, so $N=-1-j$ modulo $p$, contrary to (1). In the second case
both reduced quotients are $1/2$, so cancellation would require
$2j=N+1$ modulo $p$. The absolute difference is smaller than $p$,
and (1) excludes equality.

## 2. Two prime witnesses up to $2^{40}$

For $12\le N\le 2^{40}$ use [13 intervals](short.py), five for
$u=0$ and eight for $u=1$. Each interval has a pair of witnesses
$(j,p),(j',p')$ working throughout, with
$$
 \gcd(p-1,p'-1)=b_0.
$$
At $u=0$ both primes are $5\bmod24$, so their predecessors are
divisible by 4 but neither by 8 nor by 3. At $u=1$ both primes
are $7$ or $31\bmod36$, so the powers of 2 and 3 in their
predecessors are exactly 2 and 3. At least one predecessor is
coprime to the optional extra prime $\ell$. All primalities are
checked by trial division.

For $3\le N\le11$ the same script checks 1,089 nonzero rational
differences. This is enough by §5 of [proof.md](proof.md):
$k=1$ follows also from strict monotonicity of $R$ (differentiate
at $x>1$ and use monotonicity of $t/(1-x^{-t})$ in $t>0$).
For $k\ge2$ one need only check $D<6k$, $k>E-D$, when the
polynomial part disappears and $E$ reduces to its nonzero even
residue modulo $D$.

## 3. The short interval and the number of candidates

Take $N>2^{40}$, $x=2N+u$, $L=\log x$, $R_0=\sqrt x/L$,
$T=\delta R_0$, $\Delta=\delta x/L$, $y=x-\Delta$. We use
$x\ge2^{40}$, $L>27.7$, $T>4000$. Choose prime classes as follows.
The last two columns are the total progression density and the
number of classes before removing the obstruction from $\ell$.

| $u$ | $\delta$ | candidates in $(y,x]$ | $\eta$ | $t$ |
|---|---:|---|---:|---:|
| 0 | $3/25$ | $5\bmod24$ | $1/8$ | 1 |
| 1 | $4/25$ | $7,31\bmod36$ | $1/6$ | 2 |

Delete primes $p\equiv1\bmod\ell$. This ensures the gcd condition.
We claim that more than $(2/5)T^2$ candidates remain.

Use [Bennett, Martin, O'Bryant and Rechnitzer, *Explicit bounds for
primes in arithmetic progressions*, Theorem 1.2, (1.10)–(1.12)](https://arxiv.org/pdf/1802.00085#page=5).
For $3\le q\le10^4$, $(a,q)=1$, $X\ge8\cdot10^9$,
$$
       |\theta(X;q,a)-X/\varphi(q)|\le X/(840\log X).
$$
Both endpoints qualify. Each application to the interval costs
at most $2x/(840L)$ in the log-weighted count.
For $\ell\le277$ remove one progression per class, of modulus at
most $36\cdot277=9972$. The remaining density is at least
$3\eta/4$. Divide the lower bound by $L$ to get at least
$$
      \left(\tfrac34\eta\delta-\tfrac{4t}{840}\right)R_0^2
             > \tfrac25 T^2 .                                  \tag{2}
$$
For larger $\ell$ the initial count is at least
$(\eta\delta-2t/840)R_0^2$. If $\ell\le\sqrt x$, then
$\log(\Delta/\ell)\ge L/2-\log(L/\delta)>0.29L$.
[Montgomery and Vaughan, *The large sieve*, Theorem 2 (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)
bounds the deleted count by
$2\Delta/((\ell-1)\log(\Delta/\ell))<7\delta R_0^2/277$.
If $\ell>\sqrt x$, use $\Delta/\ell+1\le T+1$, smaller still.
In either case
$$
    \left(\eta\delta-\tfrac{2t}{840}
               -\tfrac{7\delta}{277}\right)R_0^2>\tfrac25 T^2.
$$

## 4. Both quadratic roots rarely lie among the nodes

For any surviving prime the two roots of $Q$ exist. Take their
smaller representative $j$, so $2\le j<(p-u)/2\le N$.
The prime fails $p>N+j+u$ precisely when
$$
 0<h=p-u-2j\le x-p .
$$
Hence, with $c=4-u$,
$$
       h^2+c=p m,\qquad 1\le m\le(\Delta^2+4)/y < B^2,\qquad
       B=1.01T.                                                 \tag{3}
$$
When $u=0$, $h$ is odd and $p=5\bmod8$, so $m=1\bmod8$.
When $u=1$, $h$ is even and $p=3\bmod4$, so $m=1\bmod4$.
These restrictions on the **cofactor** save a constant needed
in (2).

Let $w=8$ or 4 respectively, and let $\rho(m)$ count the roots
of $h^2+c=0\bmod m$. We use
$$
 A(H)=\sum_{\substack{m\le H\\m=1\bmod w}}\rho(m)
             \le H/4+4\sqrt H,\qquad H\ge1.                    \tag{4}
$$
Indeed for odd $m$, $\rho(m)\le\sum_{d\mid m}\chi(d)$ where
$\chi$ is the real nonprincipal character modulo 4 or 3, respectively.
Check prime powers: outside $2,3$ the relevant roots give the
primitive fourth or third roots via $h/2$ or $(-1+h)/2$.
There are two simple roots at a split prime and none at an inert
prime. The fourth-root case at 3 is inert. In the third-root case
3 has a single root and 9 has none. Multiplicativity proves the bound.

Sum over odd $d,b$ with $db\le H$ and $db=1\bmod w$. For
$d\le\sqrt H$ count $b$ in its unique class. This gives at most
$H/w+\sqrt H$ since $\sum_{d\le Z,\ d\ {\rm odd}}\chi(d)/d\le1$:
its nonzero signs alternate, starting with $+1$. For $d>\sqrt H$
sum first over $b\le\sqrt H$. If $w=8$, $\chi(d)=\chi(b)$
on the class, so counting the interval
$(\sqrt H,H/b]$ gives at most $H/w+2\sqrt H$ by the same estimate.
If $w=4$, the values of $\chi$ on the progression of $d$ have
period three with sum zero, hence each interval costs at most one
in absolute value. This proves (4).

For each $m$ the possible $h$ lie in an interval of length at most
$$
 \sqrt{xm-c}-\sqrt{ym-c}\le\frac{\Delta\sqrt m}{2\sqrt{y-4}}.
$$
Their prescribed parity doubles the spacing in each root class
to $2m$. Consequently the number of bad primes is at most
$$
 A(B^2)+\frac{1.01T}{4}\left(\frac B2+4+4\log B\right).
$$
Here we used (4) and partial summation to bound the sum of
$\rho(m)/\sqrt m$ over the allowed $m$ by the parenthesis.
In the case $u=1$ remove at most one further prime for
$2j=N+1$: the positive number $Q((N+1)/2)$, when integral
with integral node, is smaller than $y^2$.
Even after adding 1 the upper bound is strictly less than
$(2/5)T^2$. To check, divide by $T^2$, use $B=1.01 T$,
$T\ge4000$ and $\log(1.01T)/T\le9/4000$. All endpoint
inequalities after these substitutions are checked in
[short.py](short.py), with [output](short.txt). A prime satisfying
(1) remains. This completes the proof.

The argument studies a specific linear functional in the first
variation. No nonvanishing statement for the unvaried $L_r$ is
inferred from this theorem.
