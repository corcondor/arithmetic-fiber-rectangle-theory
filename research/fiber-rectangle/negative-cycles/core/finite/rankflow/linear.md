# A linear bound for the first nonzero degree of the original grid

Yuta Shibahara (corcondor) × AI. Unrefereed mathematical proof,
1 January 2027. This uses the actual equal grid and the actual single
bracket. It is independent of any equidistribution conjecture.

## 1. Result

Let $m\ge2$, $k=m+1$, and let $d_m$ be the order of the principal
series $\Phi_m$ from [detection.md](detection.md). Define
$r=\lfloor m/3\rfloor$, with $(-1)!!=1$, and set
$$
 e_m=\begin{cases}
  r-1+\nu_3((2r-1)!!),&m=3r,\ 3r+1,\\
  r+\nu_3((2r-1)!!)+\nu_3(r+1),&m=3r+2 .
 \end{cases}
$$
Write $\beta_m=m+{\bf1}_{3\nmid m}$. Then
$$
 \boxed{\quad m-1\le d_m\le 2k+12 e_m-\beta_m
                        \le 7m+2+18\log_3 m .\quad}             \tag{1}
$$
The old bound was $2^m(m-1)-m-1$ for $m\ge3$. Even the
[cyclic count on all branches](detection.md) has exponential size.
The idea here is to keep **four** branches and pay for repeated
residue classes with a controlled loss in 3-adic precision.
The lower bound is [the interval cancellation](../fourth/intervals.md).

By [the empirical detection identity](detection.md), for each $m$
there exists an even $j$ with
$$
  4m+2\le j\le 3m+3+2k+12e_m-\beta_m\le 10m+5+18\log_3 m
$$
at which the **same** primitive bracket applied to the series for
$[z^j]\mathbb E U(z)^{m+1}$ is nonzero. This observation is positive
at every finite size $N>1$. In particular all orders of $1/N$ for
one such moment can no longer be annihilated by this test. It is
still open whether $j=4m+2$ always suffices. Equivalently, we have
bounded the possible delay, not ruled it out.

## 2. The series at four choices of signs

For an index $i\in[0,m]$ put $R_i=\sqrt{1-2i\tau}$ with constant
term 1. Choose signs per residue class modulo 3, with the class of
0 positive. Let $P_s(\tau)$ be (1) of [the period-three calculation](flow.md),
using $q_{ij}=(s_iR_i-s_jR_j)^2/4$. All four series belong to
$\mathbb Z_{(3)}[[\tau]]$, since 2 is a unit. Write $+$ for the
constant positive choice. By homogeneity,
$$
   P_+(\tau)= (4u)^{-k} J_m(u),\qquad
   \tau=1/(2u),\qquad
   \operatorname{ord}_0 P_+=2k+d_m .                           \tag{2}
$$
The last equality uses the relation between $J_m$ and $\Phi_m$
in [the grid note](../eighteenth/moment.md).
The other three series have order at least $c_s/2$ by cyclic
deletion. Summing these three bounds gives $\beta_m$. Indeed each
edge between two different residue classes changes sign in two
of the four patterns. There are $m$ consecutive edges and a closing
edge if its classes are distinct.

At the particular pattern of [flow.md, (2)](flow.md) the valuation of
the leading coefficient is **exactly** $e_m$. For the last residue
class use $m+1=3(r+1)$, $3\nmid m-1$. This is the only 3-adic
nonvanishing input needed in the proof.

## 3. A simultaneous approximation without branch selection

Put $e=e_m$, $D_a=1-2a\tau$ for $a=0,1,2$, and work modulo
$3^{e+1}$. For $i\equiv a\bmod3$ use the single substitution
$$
 R_i=R_a\sum_{\ell=0}^{e}\binom{1/2}{\ell}
                 \left(\frac{-2(i-a)\tau}{D_a}\right)^\ell
                \pmod{3^{e+1}} .                               \tag{3}
$$
The binomial coefficients have denominators that are powers of
two, as also follows by solving the square-root equation. Terms
with total $\ell$ exceeding $e$ in any product can be discarded.
This is a statement about all formal coefficients, including
those well after degree $e$.

Use the algebra
$$
 \mathcal A=\mathbb Z_{(3)}[\tau,Y_1,Y_2]/
                   (Y_1^2-D_1,Y_2^2-D_2)
$$
and substitute $Y_a$ for $R_a$ in (3), with $Y_0=1$.
After multiplying by $D_1^e D_2^e$, the truncated formula for
the entire expression gives **one** polynomial $P\in\mathcal A$.
Its four evaluations $Y_a\mapsto s_a R_a$ are congruent to
$D_1^eD_2^e P_s$ modulo $3^{e+1}$. The truncation uses total
$\ell$ in each term; truncation only within individual radicals
would not by itself justify this common denominator.

Assign degree 1 to $\tau$ and $1/2$ to $Y_1,Y_2$. The starting
polynomial has degree $2k$ in radicals. The terms with $a=1,2$
use one power of a linear denominator per added power of $\tau$;
those with $a=0$ can add at most $e$ powers of $\tau$ without a
denominator. Thus $P$ has weighted degree at most $k+2e+e=k+3e$.
Reducing to the four basis elements never increases this bound.

## 4. Why reduction cannot lose the principal branch

Let $b$ be the least 3-adic valuation of the rational coefficients
of the four basis polynomials of $P$. At least one branch has a
coefficient of valuation $e$ by §2 and the common denominator has
constant 1, so $0\le b\le e$. Reduce $3^{-b}P$ modulo 3, obtaining
a nonzero polynomial in the reduced algebra. Over $\mathbb F_3(\tau)$
the two linear polynomials $D_1,D_2$ have distinct simple zeros,
so neither nor their product is a square. The reduced algebra embeds
in the field of degree four. Its four embeddings into
$\mathbb F_3((\tau))$ by the signed square roots are **injective**.
In particular no conjugate of this nonzero element is the zero
series. This step is essential: simply reducing the unscaled norm
modulo 3 would not work.

The norm is a nonzero polynomial of degree at most $4(k+3e)$.
Its order at zero is at least $2k+d_m+\beta_m$: reduction after
division by $3^b$ cannot introduce a term below any of the known
orders, since (3) holds through precision $3^{e+1}$ in all four
evaluations. This proves the first upper bound in (1), and also
rules out an identically zero principal series.

Finally, among $1,3,\ldots,2r-1$ there are at most $r/3^j+1/2$
multiples of $3^j$. Hence
$\nu_3((2r-1)!!)\le r/2+\tfrac12\log_3 m$ by summation, and
$\nu_3(r+1)\le\log_3 m$. Substitution and $3r\le m$ prove (1).

All nonvanishing in this note uses a selected algebraic series
and its prescribed lift. We make no assertion of independence
for the real periods of distinct motivic multiple zeta values.
