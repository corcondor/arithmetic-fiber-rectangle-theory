# A complementary matching recovers the single bracket

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
We keep one variable pair, the same row and column counts, and the
original two signs at every edge. Instead of reading the mass (empty
boundary), we can recover the equal mark using **nonempty** triangle
observations only. Their coefficients in the recovery have the same
sign. The new inputs change which rows carry the parity constraint.
This does not replace the diagram in [Odd forests](../hamming/Odd_forests_and_brackets.pdf)
by a positivity-preserving operation on periods.

## 1. The experiments

Let $h=4m+2=2d$, $m\ge2$, $k=m+1$. Use the original
$N=2^{h-1}+3+2t$, $t\ge0$. For $0\le s\le d-1$, choose $2s$ rows $C$,
and put $B=[h]\setminus C$, $b=h-2s$. For $\eta=\pm1$ take one of each
sign vector $v$ satisfying $\prod_{i\in B}v_i=\eta$. Add one all-negative
column, $t$ opposite constant pairs, and $(w,-w)$ with uniform $w$.
Since $b\ge2$, every row sum is $-1$. Denote $\gamma/A_N$ by
$\Gamma_{B,\eta}(w)$. Define
$$
  R_s=(-1)^d\,\mathbb E_w
       \left[\left(\prod_{i\in C} w_i\right)
         \big(\Gamma_{B,+}(w)-\Gamma_{B,-}(w)\big)\right].           \tag{1}
$$
For the factor on $C$ use any matching covering $C$ at the observed
column, or any edge set of boundary $C$. The triangle character equals
$+1$ on a negative triangle. The case $s=0$ is the mass of the **original**
difference $\rho$ in [fixed.md](fixed.md).

**Theorem.**

* All these $R_s$ are strictly positive for sufficiently large $N$ at
  fixed $h$. This holds simultaneously for all $s$ and even at the
  unpadded size for sufficiently large $h$.
* Put $D_m=2^{2m+1}m^2(m-1)!$. The following identity is for the
  specified single-bracket projection at order $N^{-(h+m)}$:
$$
 \boxed{\displaystyle
   \mathscr D_m \sum_{s=1}^{m+2}\binom{h-1}{2s} R_s
       =-\mathscr D_m R_0
       =\frac{2^{h+1}h!(h-2)m!}{m+1}L_m .}                        \tag{2}
$$
* Every $s>m+2$ has zero projection. At $m\ge3$ the last term
  $s=m+2$ has nonzero projection of sign $(-1)^m$. For $m=2$
  that term vanishes and $s=3$ works. Thus the positive sum
  **including** $s=0$ has vanishing projection and contains both
  signs after projection at every depth, without assuming $L_m\ne0$.

The coefficient $\binom{h-1}{2s}$ counts choices of the observed
rows that avoid one distinguished row. Each choice gives the same
answer. On fourteen rows the active experiments in (2)
use one through five triangles, with parity on the complementary
twelve through four rows. A single unchanged background with one
variable pair and a full-boundary observation still has zero target
projection.

## 2. From spins to ordered measures

Fix a balanced row spin $\xi$. Entrywise multiplication of the background
by $\xi$ takes its parity on $B$ to $\eta\prod_{i\in B}\xi_i$.
Let $E,O$ now be the two resulting charge spectra with parity $+,-$
on $B$. The symmetric law of the positions gives the same two lists of
charges for every spin up to exchange. The observation on $w$ after
averaging contributes
$\prod_{i\in C}\xi_i\cosh^h(D/N)x^s$, where $D=|X_+-X_-|$,
$x=\tanh^2(D/N)$. The parity switch contributes $\prod_{i\in B}\xi_i$.
Their product is $(-1)^d$ and cancels the prefactor in (1). Therefore
$$
      R_s=\int x^s\,d(\mu_{E,B}-\mu_{O,B}),\qquad
          \sum_E e^{zq_i}-\sum_O e^{zq_i}
                  =2^h(\sinh z)^b(\cosh z)^{h-b}.                \tag{3}
$$
The measures use (1) of [fixed.md](fixed.md) with the indicated
background charges. The first changed power sum is $\Delta P_b=2^h b!$.

The uniform density ratio to $\mu_*$ for this difference is
$$
    \frac{2^{h+1}(b-1)!\zeta(b)}{N^b}
       \left(1+O\big(h^A (4/3)^b n^{-1/2}\big)\right),
       \qquad n=N-2,                                             \tag{4}
$$
by the last section of [uniform.md](uniform.md), including $b=2$.
For fixed $h$ the relative error is $O_h(N^{-1})$ by the proof of
[fixed.md](fixed.md). The sign is uniform even near $x=1$.
This proves the positivity assertion, as the reference gives
positive mass to every open subinterval.

## 3. A one-mark and a two-mark polynomial

Use [kernel.md, (1)](kernel.md). Set
$$
 \begin{aligned}
   H(c)&=\prod_i c_i^2\,\mathcal P_m(c),\qquad a=H(1^k)=L_m/4^{m-1},\\
   v(z)&=H(z,1^m),\qquad w(z)=H(z,-z,1^{m-1}),\\
   T(z)&=\sum_{s=0}^{d-1} u_s z^{2s},
           \qquad u_s=\frac{\binom h{2s}\mathscr D_m R_s}{2^h h!D_m}.
 \end{aligned}
$$
Then the **whole coefficient polynomial** is
$$
       \boxed{\displaystyle
          T(z)=-\frac a{k}+\frac{v(z)+v(-z)}m-\frac{w(z)}{m-1}.}   \tag{5}
$$

Indeed the first possible explicit degree on the background is $b$,
by (3). On the observed pair it is $2s$. As their sum is $h$,
only the first term on each can reach the tested depth. The coefficient
from the pair is $(X_+-X_-)^{2s}$ with no factorial. To read it from an
exponential one multiplies $[z^{2s}]$ by $(2s)!$. In the background there
must be $r$ distinct labels, where $r=k,k-1,k-2$ according as zero, one,
or two observed labels are used. The exact-support and square rules in
[spin.md](spin.md) apply. Partition inversion in these $r$ background
labels contributes
$$
    \frac{(-1)^{r-1}}r\,\Delta P_b
        =\frac{(-1)^{r-1}}r\,2^h b!,
$$
just as in [fixed.md, §4](fixed.md). The spin test contributes
$(-1)^{m+1}D_m H$. The two one-label choices are $z$ and $-z$,
and the two-label assignment is $(z,-z)$. The signs in the three
cases are $-,+,-$. This proves (5), including the factorials.

Every monomial in $H$ uses each coordinate at least twice. Hence
$\deg v\le2m+2$, $\deg w\le2m+4$, and $w$ is even. Since
$2m+4\le h-2$ for $m\ge2$, no further term is needed.
For $s=m+2$ we have
$$
           u_{m+2}=-\mathcal P_m(1,-1,0^{m-1})/(m-1).
$$
By [pairs.md, (4)](pairs.md) this is nonzero of sign $(-1)^m$ for
$m\ge3$. At $m=2$ the value is zero. Here the coefficient of $z^6$
in $v(z)$ is $1$ and that in $w(z)$ is $-10$ by
$\mathcal P_2(1,-1,t)=t^4-10t^2$, giving $u_3=11$.

## 4. Why the recovery weights are positive

The next identity follows solely from the symmetry and homogeneity of
$H$. Let $b_-=v(-1)=w(1)$. At all ones, $v'(1)=ha/k$. At the point with
one negative entry, the derivative at each of the $m$ positive coordinates
is $(hb_-+v'(-1))/m$ by Euler's identity. Therefore
$$
  w'(1)=\frac{h b_-}{m}-\frac{m-1}{m}v'(-1).
$$
Substitution in (5) cancels the unknown derivative:
$$
   T'(1)=\frac{h a}{mk}-\frac{h b_-}{m(m-1)}=h T(1).
$$
Thus $\sum_s(h-2s)u_s=0$. Because
$(h-2s)\binom h{2s}/h=\binom{h-1}{2s}$, moving just the zeroth
term to the other side proves (2). In particular a possible failure of
nonvanishing can be located entirely among the nonempty observations:
$$
  L_m=0\quad\Longleftrightarrow\quad
             \sum_{s=1}^{m+2}\binom{h-1}{2s}\mathscr D_m R_s=0.
$$
One term has known sign, but the others are not constrained to have
that sign. This relation holds for any symmetric homogeneous input
of the indicated support, including ones vanishing at equal marks.
It identifies what to measure and does not supply the missing
arithmetic inequality.

## 5. Fourteen rows

At $m=3$ the coefficients computed in the normalization of (5) are
$$
 (u_0,u_1,u_2,u_3,u_4,u_5)
       =(-27,-46/3,365/3,-84,16/3,-11/3).
$$
Using only $s\ge1$, the right combination is
$$
  \frac{12(-46/3)+10(365/3)+8(-84)+6(16/3)+4(-11/3)}{14}=27,
  \qquad L_3=4\cdot16\cdot27=1728.
$$
For $m=2$ the vector is $(3,-4,-7,11,0)$, so the corresponding sum
is $-3$ and $L_2=-36$. The positive weights in (2) are applied to
the unnormalized observables. After division by $2^h h!D_m$ those
same summands are $(h-2s)u_s/h$.

[complement.py](complement.py) compares (1) and (3) by the finite
path recurrence for $h=4,6$, verifies the zero-sum identity orbit
by orbit through $m=13$, and obtains the coefficients from the unequal
grid or its half-bracket polarization through $m=7$. See the
[exact output](complement.txt). Neither the finite tests nor (4) use
the nonvanishing conjecture.
