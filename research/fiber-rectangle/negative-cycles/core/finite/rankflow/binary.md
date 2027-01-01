# Two branches on one disk and the first-moment bound

**Yuta Shibahara (corcondor) × AI.** 1 January 2027. Unrefereed
proof. This strengthens [the four-branch estimate](linear.md) using
2-adic translation of the actual deletion equation. Here a moment
always means a Taylor coefficient of the positive empirical
observable from [detection.md](detection.md).

## 1. The result and the two endpoints

Use the notation $d_m,j_*,k=m+1$ of [detection.md](detection.md).
For the original single bracket and the original, equally spaced
grid the following hold:
$$
 \boxed{\begin{array}{ll}
 m\ge3:\quad
   m-1\le d_m\le 3m-5-2\nu_2(m),\\
   4m+2\le j_*\le 6m-2-2\nu_2(m).
 \end{array}}                                                   \tag{1}
$$
At depths 1 and 2 we have $d_m=m-1$ and $j_*=4m+2$.
In particular at every depth one of a specified **linear** list of
even moments has a nonzero projection by the same single bracket.
The conjecture asks for the **first** member of the list. For example
at depth 9 the list in (1) is $38,40,\ldots,52$. We know
independently that $38$ works there.

Put $z=R(1-R)$. At $R=0$ choose all the square roots
$\sigma_i=\sqrt{1-4iz}$ with constant 1. Let
$$
 Y_i=(1-\sigma_i)/2,\qquad
 Q_{ij}=\left((Y_j-Y_i)/R\right)^2,\qquad
 f_m(R)=H(0,\ldots,m;Q).
$$
The last operation is the cyclic recursion in [flow.md](flow.md),
with seed $Q_{ij}^2$. The result is a power series converging
also at $R=1$, where the signs are $(-1)^i$. Indeed let
$a=i\bmod 2$ be 0 or 1 and
$C(t)=(1-\sqrt{1-4t})/2=\sum_{l\ge1}{\rm Cat}_{l-1}t^l$. Then
$$
 Y_i=aR+(1-2aR)C\left(\frac{(i-a)R(1-R)}{(1-2aR)^2}\right).
                                                                  \tag{2}
$$
This also constructs both germs without choosing a complex path.
Homogeneity gives $f_m=P_m^\pm(z)/R^{2k}$, with $+$ at zero
and $-$ at one in the notation of [alternating.md](alternating.md).
In particular
$$
 \begin{array}{ll}
 R\to0:& f_m=D R^{d_m}+O(R^{d_m+1}),\\
 R\to1:& f_m=a_m(1-R)^{m-1}+O((1-R)^m),
 \quad v(a_m)=3m-3-v(m),
 \end{array}                                                     \tag{3}
$$
where $v=\nu_2$ and $D\ne0$ is the first coefficient of $\Phi_m$.
The relation at zero follows by $z=x/(1+kx)^2$ in the quadratic
grid, since $P_m^+(z)=(x/(1+kx))^{2k}\Phi_m(x)$.
In particular $f_m$ is not the zero series, separately from the
previous arguments proving this. Equivalently
$$
   f_m(R)=R^{m-1}(1-R)^{m-1}U_m(R),\qquad
   U_m(0)=L_m,\quad U_m(1)=a_m.                                 \tag{4}
$$
Division here is inside the ring of 2-adically convergent restricted
power series over $\mathbb Z_2$. For $R$ this is immediate. For
$1-R$, when the sum of the coefficients is zero, the coefficients
of the quotient are partial sums, equal to negative tails, so
convergence on the closed disk is retained.

The main estimate is a divisibility of **all coefficients**:
$$
 \boxed{\displaystyle
 v([R^n]f_m)\ \ge\ \left\lceil n/2\right\rceil +m-1+
                \mathbf1_{m\ge3}\qquad(m\ge2).}                \tag{5}
$$
To see why it suffices, reduce modulo $2^{3m-2-v(m)}$. The result
is a polynomial of degree at most $2(3m-3-v(m)-m)$ if $m\ge3$.
By (3) its coefficient at $(1-R)^{m-1}$ is nonzero. It is divisible
by $R^{d_m}$ and $(1-R)^{m-1}$, hence by their product even over
this non-field, as the two ideals are comaximal. Since the product
has unit leading coefficient, $d_m+m-1$ is at most that degree.
This proves (1), using $j_*=3m+3+d_m$. At $m=2$ the weaker last
term of (5) suffices. Below we prove (5).

## 2. The integral ring and a shift

Use the coefficient ring
$$
 \mathcal A=\left\{\sum_{j\ge0}c_jR^j\in\mathbb Q_2[[R]]:
                                v(c_j)\ge j/2\right\}.
$$
Equivalently set $\pi^2=2,\ W=\pi R$. Elements are integral series
in $W$ with coefficients in $\mathbb Z_2$ at even exponents and
$\pi\mathbb Z_2$ at odd exponents. Thus they converge at both
endpoints in (3). For intermediate estimates denote by $v_*$ the
infimum of $v(c_j)-j/2$; inequalities in this valuation also hold
for Laurent series bounded below in degree. In particular
$v_*(R)=-1/2,\ v_*(z)=-1,\ v_*(2R)=1/2$. The last term in (2)
has $v_*\ge0$ by coefficientwise substitution. In particular
$$
 Y_i/R=i\bmod 2+O_*(1/2),\qquad
 Q_{ij}\equiv (j-i)\bmod 2\mathcal A ,
$$
where $O_*(b)$ means valuation at least $b$, and the first residue
is represented by 0 or 1. The congruence follows by squaring,
including the factor 2 in the cross term.

For a nonnegative integer $a$ define
$$
     \gamma_a=(Y_{a+1}-Y_a)/R,\qquad R_a=R\gamma_a/\sigma_a .
$$
Then $R_a(0)=0,\ R_a'(0)=1$, and
$R_a(1-R_a)=z/(1-4az)$. As formal germs at zero, shifting the
starting slot by $a$ replaces $R$ by $R_a$ and multiplies every
$Q$ by $\gamma_a^2$. This follows by dividing the shifted square
roots by $\sigma_a$. Composition adds the shifts. To keep track
of the scale, adjoin a variable $b$ and write
$$
      T_a F(R,b)=F(R_a,b\gamma_a^2).
$$
Then $T_a=T_1^a$ and $T_a(b Q_{ij})=b Q_{i+a,j+a}$.

These substitutions preserve $\mathcal A[b]$ and are the identity
modulo **$2\mathcal A[b]$**, not just on the residue field of the
ramified extension. Indeed $\gamma_a=\pm1+O_*(1/2)$,
$\sigma_a=1+O_*(1/2)$, hence $\gamma_a^2=1+O_*(1)$ and
$W_a=\pi R_a=W+O_*(1/2)$. In even powers of $W$ the substitution
changes the value by $O_*(1)$, by the binomial formula. In odd
powers there is already an extra $\pi$ in the coefficient. This
proves the assertion termwise since $W_a$ has order one.

## 3. A factor of two for every bracket

Work with the algebra of polynomials in a shift $p$ with coefficients
in $\mathcal A[b]$, with multiplication
$$
   (F p^i)*(G p^j)=F(T_iG)p^{i+j}.
$$
All formulas can also be used through any fixed degree in $p$.
This is associative by the shift rule. Put
$A(Fp^i)=bQ_{0i}F p^i$ and $B=A^2$ (composition).
Thus the matrix entry on an interval starting at $a$ has multiplier
$bQ_{a,a+i}$, transported by $T_a$. The commutator is in twice
the algebra, so write $\{f,g\}=(f*g-g*f)/2$.

Use the polynomial maps
$$
  C_1(U)=B(U),\qquad
  C_{n+1}(U)=C_n'(U)\{\!A(U),U\!\}
          - A(\{C_n(U),U\})+\{C_n(U),A(U)\}.                     \tag{6}
$$
Here the prime is the directional derivative applied to the vector
following it. One may take the coefficient of an indeterminate $t$
in $C_n(U+t\{A(U),U\})$, keeping $t$ fixed under shifts. This
makes the same reduction valid for all derivatives. Formula (6)
is (3) of [flow.md](flow.md) with each commutator divided by 2.
At $U=p$ it gives
$$
         C_m(p)=2^{1-m}b^{m+1} f_m(R)\,p^m .
$$
In particular the factor $2^{m-1}$ in (5) holds even before
using the specific seed modulo 2. This argument uses a
commutative reduction of the transport of **both** the scale and
the coordinate; imposing this on an arbitrary deformation of
the endpoint polynomial would not be justified.

## 4. One more factor from the seed

On the commutative reduction modulo 2 let
$\delta=(T_1-1)/2\bmod2$ act on coefficients and $\delta p=0$.
This is a derivation since $T_1\equiv1\bmod2$.
If $E=p\partial_p$, then
$$
    \{f,g\}=Ef\,\delta g+\delta f\,Eg,\qquad
         A(U)=b EU,\qquad B(U)=b^2 EU
$$
on this reduction. The bracket formula uses
$(T_i-1)/2\equiv i\delta\bmod2$ on coefficients.
In particular $E$ is the projection onto the odd powers. Write
$U=V+Z$ for the even and odd parts. The vector
$\{A(U),U\}$ has parts $(\delta b)Z^2$ and $b Z\delta V$.

For clarity, the three terms in (6) at $n=1$ reduce respectively
to $b^3 Z\delta V$, $b^3 Z\delta V$ and $b^2(\delta b) Z^2$.
So $C_2=b^2(\delta b)Z^2$. This is even and has zero directional
derivative in characteristic two. The other two terms for $C_3$
are both $bZ\delta C_2$ and cancel. Thus $C_3=0$ in the reduction
as a polynomial identity, including after adjoining indeterminates
fixed by the shifts. It follows that every subsequent $C_n$ also
vanishes there. This proves (5).

The alternation theorem and the divisibility argument can be
checked separately. [binary.py](binary.py) expands at $R=0$ by the
integral quadratic equation and checks the estimates and the
Taylor coefficient at 1 at finite precision. No claim that the
Lie cut preserves the cone of positive measures enters the proof.
