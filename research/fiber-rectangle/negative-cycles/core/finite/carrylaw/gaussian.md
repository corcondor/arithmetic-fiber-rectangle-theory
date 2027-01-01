# A Gaussian law for the original single-bracket valuation

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
Shibahara proposed studying information loss, the positive Laurent
shifts and the binary digits after ordinary integer addition.
The comparison of joint moments by Fourier sums, the deductions
and the verification programs are AI-assisted work on that proposal.

## 1. The variables and what is proved

Write $\nu=\nu_2$ with $\nu(0)=+\infty$, $s_2$ for the number of one
bits in a nonnegative integer, and use the integer normalization
$L_1=1,L_2=-36,L_3=1728$ for the single Lie word
$\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$. Keep the
[previous residue](../binaryresidue/radius.md)
$\Lambda(m)$ and put
$$
 \begin{aligned}
 r=m-1,\qquad s=m-\Lambda(m),\qquad
 B_m&=\binom{r+s}{r},\qquad
 c_m=L_m/(4^r r!),\\
 C&=\nu(c_m),\quad G=s_2(r\mathbin{\&}s),\quad R=s_2(r),\\
 D&=\nu(L_m)-3r=C-R.
 \end{aligned}
$$
Here $s\in\mathbb Z_2$. The bitwise AND uses only positions present in
$r$. The last identity is Legendre's factorial formula. In particular,
the deterministic trend $3r$ is subtracted from **the original
integer**, with no binomial in its definition.

**Theorem.** Fix a positive integer modulus $d$ and any residue class.
Choose $m$ uniformly in that class among $1,\ldots,X$, where
$X\to\infty$. Set $L=\lceil\log_2 X\rceil$. Then
$$
 \boxed{
 \frac1{\sqrt L}
 \begin{pmatrix}C-L/2\\G-L/4\\R-L/2\end{pmatrix}
 \ \Longrightarrow\
 \mathcal N\left(0,\frac1{16}
     \begin{pmatrix}12&4&4\\4&3&2\\4&2&4\end{pmatrix}\right).}  \tag{1}
$$
At exceptional zeros one can assign any finite placeholders in
a weak convergence statement. In particular
$$
 \boxed{\frac{\nu_2(L_m)-3(m-1)}{\sqrt{L/2}}
           \Longrightarrow \mathcal N(0,1),\qquad
       \frac{\nu_2(c_m)-G-L/4}{\sqrt{7L/16}}
           \Longrightarrow \mathcal N(0,1).}                    \tag{2}
$$
Natural logarithms are not used for the digit lengths. One can
replace $L$ in (1)–(2) by $\log_2 X$, or by $\log_2 m$ with any
convention at $m=1$, since $L-\log_2 m=O_{\mathbb P}(1)$.
In the second limit the random variable before centering measures
the number of zero bits before the first one in the normalized
digit query of [the earlier algorithm](../binaryresidue/packet.md).

Consequently $D>0$ and $D<0$ each have density $1/2$ in every fixed
progression. The event $D=-\nu_2(m)$, despite known infinite families,
has density zero, since $\nu_2(m)/\sqrt L\to0$ in probability.
None of these statements estimates the probability of a specified
atom by a Gaussian density. No local central limit theorem for $D$
or convergence of unbounded moments of $C$ is used.

In addition, the limiting Gaussian is independent of the fixed-scale
valuation error $E=\nu(c_m)-\nu(B_m)$ in the sense of §5. Its law
can be very far from Gaussian. We use the
[earlier density proof](../binaryresidue/law.md) for that assertion.
[Independent estimates](precision.md) give (1)–(2) even without
the limiting law of $E$.

## 2. The two inputs to the addition are dependent

For $u\in\mathbb Z_2$ denote its least residue modulo $2^j$ by $[u]_j$.
At each $1\le j\le L$ let
$$
 x_j=[r]_j/2^j,\quad y_j=[s]_j/2^j,\quad
 C_j=\mathbf1_{x_j+y_j\ge1},\quad
 G_j=\mathbf1_{x_j\ge1/2,\ y_j\ge1/2},\quad
 R_j=\mathbf1_{x_j\ge1/2}.
$$
Then $G=\sum G_j$, $R=\sum R_j$ and $C^*=\sum_{j=1}^L C_j$ counts
the carries out of the first $L$ positions. There may be further
carries, and also the shift from $B_m$ to $c_m$. By
[the precision estimate](precision.md), $C-C^*=o_{\mathbb P}(\sqrt L)$.

The digits of $s$ and $r$ are both determined by $m$. In fact
$s\equiv r+1\bmod 8$. Independent bits would already give a
wrong answer at the first position. We prove a comparison for
any fixed number of positions in the interior of the digit string.

Write
$$
                 s=m-8f(m),\qquad
 f(x)=x^2(x+1)R_0(x)/4,\quad R_0(x)=\sum_{i\ge0}r_i x^i,
$$
where $R_0$ is called $R$ in the [radius proof](../binaryresidue/radius.md).
That proof gives $\nu(r_0)=2$ and $8\nu(r_i)\ge7i+18$ for $i>0$.
Hence $f$ is restricted integral (coefficients tend to zero
2-adically) and $f\equiv x^3+x^2\bmod 2$ **coefficientwise**.
In particular the coefficient of $x^2$ in $f'$ is odd and every
higher coefficient is even. The maps $m\mapsto s$ and
$m\mapsto m-4f(m)$ are isometries and bijections on every binary
residue ring by the strict contraction of the other term.

### Complete sums

Use $e(u)=\exp(2\pi i u)$. For a reduced dyadic frequency pair
$(a,b)/2^n$ (at least one of $a,b$ odd),
$$
 \left|2^{-n}\sum_{m\bmod2^n}
   e\left(\frac{a r(m)+b s(m)}{2^n}\right)\right|
                      \ll 2^{-n/4}.                             \tag{3}
$$
Here and below when a 2-adic quantity enters $e$ take its
appropriate finite residue. Write $u=\lfloor n/2\rfloor$.
Group the input in classes modulo $2^{n-u}$. On each class
the phase polynomial or series is linear modulo $2^n$ in the
increment, since $2(n-u)\ge n$. Orthogonality kills the class
unless
$$
                  a+b-8b f'(m)\equiv0\pmod{2^u}.
$$
For $u>3$ this requires $b$ odd and $8\mid a+b$. Then
$f'(m)-c\equiv0\bmod 2^{u-3}$ for $c=(a+b)/(8b)$. Any second
divided difference of $f'-c$ at three distinct 2-adic integers
is odd. The quadratic term gives its odd coefficient and the
higher terms contribute even multiples of complete homogeneous
symmetric polynomials. Thus the solutions occupy at most two
classes modulo $2^{\lceil(u-3)/2\rceil}$. Otherwise choose three
representatives. Every term of the second divided difference has
valuation at least $u-3-2(\lceil(u-3)/2\rceil-1)>0$ by the
Lagrange formula. This contradiction proves (3) with an absolute
constant, including the bounded small $n$.

### An incomplete progression

Let $A,B$ now be dyadic rationals with denominators dividing $2^L$.
If $B$ has exact denominator $2^n$ with $n\ge1$, then on the
progression in §1,
$$
             |\mathbb E e(A r+B s)|\ll_d (1+L)2^{-n/4}.         \tag{4}
$$
Fourier-expand its indicator in the cyclic group modulo $2^L$,
using representatives $1,\ldots,2^L$. Its normalized transform
has $\ell^1$ norm $O_d(1+L)$ by the geometric series bound
$\min(1,1/(2^{L+1}\|id/2^L\|))$ at frequency $i$, with value
bounded by 1 at exact resonance. Here $\|\cdot\|$ is distance to
the nearest integer. Multiplication by $d$ has at most $d$
preimages per value on this group. Completion changes only the
first frequency (and an irrelevant constant). The reduced pair
still has denominator at least $2^n$, and the progression has
density bounded below in the full interval. This proves (4).
If $B=0$ and $A\ne0$ has exact denominator $2^n>d$,
a geometric sum directly gives $O_d(2^{n-L})$.

## 3. Moment comparison including carries

Compare with a pair $(r',s')$ of **independent uniform** residues
modulo $2^L$, using the same definitions for the three indicators.
We give the details because the carry at a position uses every
lower digit. Fix a positive integer $p$ and $M>0$. Put
$D_L=\lceil(\log_2 L)^2\rceil$. For any product of at most $p$
of the three indicators at arbitrary positions
$$
                    D_L\le j\le L-D_L,
$$
its expectation differs from the independent model by
$O_{d,p,M}(L^{-M})$. Repetitions of positions are allowed.

On the two-torus convolve each indicator with the product of the
one-dimensional Fejér kernels of degree $H-1$,
$H=\lceil L^{2M+8}\rceil$. The result lies between zero and one,
has frequencies $|a|,|b|<H$ and coefficients of modulus at most one.
Outside a strip of width $2\eta$ about the boundary lines the error
is $O(1/(H\eta))$, where $\eta=H^{-1/2}$. Indeed the normalized
kernel is at most $1/(4H\|x\|^2)$ away from zero, so integrate
the tail. The possible strips concern $x,y$ at 0 or $1/2$ and
$x+y$ at 0 modulo 1. Under either model they have probability
$O_d(\eta+2^{-j})$. For the dependent model first use the full
$2^L$ interval. Both marginals are uniform on the grid and
$r+s=2(m-4f(m))-1$ is uniform on the **odd** grid. Restricting
to the progression costs a bounded factor. This argument also
controls the chosen inequalities at boundary points. The total
smoothing error follows by telescoping the product.

Each surviving Fourier term now has phase $Ar+Bs$, where
$A=\sum_i a_i/2^{j_i}$ and $B=\sum_i b_i/2^{j_i}$.
The independent expectation is zero unless both are integers.
Their absolute values are at most $pH2^{-D_L}$, hence the
integer case has $A=B=0$ and agrees exactly. Any nonzero
frequency has denominator between $2^{D_L}/(pH)$ and
$2^{L-D_L}$. Apply (4) if $B\ne0$ and the linear bound otherwise.
There are at most $(2H)^{2p}$ terms. The claimed error follows,
since $2^{-D_L/4}$ beats every negative power of $L$.

Expanding a fixed centered moment of any real linear combination
of the three sums over the interior positions costs $O_p(L^p)$
terms. Choose the comparison accuracy afterwards. The discarded
ends contribute $O_p(D_L/\sqrt L)$ deterministically on the
normalized scale (constants here may depend on the linear form).
All fixed moments in the independent model are bounded on this
scale by §4. Hölder's inequality therefore permits restoring the
ends for moments of $C^*,G,R$. This proves moment transfer for
these three **bounded digit sums**, not for $C$.

## 4. The independent calculation

Label a pair of independent fair bits at step $j$ by $A_j,B_j$.
Then $G_j=A_jB_j$, $R_j=A_j$, and the new carry is one at
$11$, zero at $00$, and the previous carry at $01,10$.
With $C_0=0$ the transition matrix has rows $(3/4,1/4)$
and $(1/4,3/4)$. The limiting mean vector is
$(1/2,1/4,1/2)$. For a direct moment proof the tilted transition
matrix with variables $u,v,w$ for $C,G,R$ is
$$
 T=\frac14
 \begin{pmatrix}
       2+e^w & e^{u+v+w}\\
       1     & e^u(1+e^w+e^{v+w})
 \end{pmatrix}.                                                \tag{5}
$$
The moment generating function is $(1,0)T^L(1,1)^\top$. Near
zero the two eigenvalues and spectral projectors are analytic
because the eigenvalues at zero are 1 and $1/2$. The dominant
projector has prefactor 1 at the origin. Along a fixed linear
form at argument $z/\sqrt L$, centering cancels the linear
term of $L\log\lambda_{\max}$. Taylor expansion leaves the
quadratic term, uniformly on bounded complex $z$-disks. Cauchy's
formula gives convergence of every moment. Here $\lambda_{\max}$
means the analytic continuation of the eigenvalue 1.

For clarity the Hessian can also be computed in stationarity.
At lag zero the variances are $1/4,3/16,1/4$ and the three
off-diagonal covariances all equal $1/8$. Fresh bits are independent
of the past. The conditional expectation of the future centered
carry $j$ steps later is $2^{-j}$ times the present centered carry.
Summing the geometric series doubles each covariance with one
carry and triples the carry variance. This gives precisely the
matrix in (1). The stationary initial distribution gives the same
Hessian, since changing the initial row only changes the analytic
prefactor, nonzero at zero.

The one-dimensional Gaussian is determined by its moments. Apply
the moment comparison to every linear form and use Cramér–Wold.
This proves (1) for $C^*,G,R$. The precision estimate and Slutsky's
lemma replace $C^*$ by $C$. Finally (2) follows by subtraction.

## 5. Independence from the fine error

The [frequency proof, §2](../binaryresidue/law.md) approximates
each test $E\ge e$ to arbitrarily small upper-density error by a
finite union of binary classes. First restrict to finitely many
charts, cut off the tails and remove small balls about the finitely
many poles of each truncation. On the remaining compact open sets
the test is locally constant. The chart coordinates preserve
congruences up to fixed shifts of the modulus. A fixed progression
costs only a bounded factor in the approximation error. Intersections
of progressions remain progressions when nonempty. Hence the same
frequency argument gives a probability law for $E$ inside any
fixed progression, with total mass one. In a binary progression it
can differ from the unrestricted one.

For any bounded continuous test of the normalized vector, restrict
first to a finite union in that approximation. By (1) on each
progression the limit is the corresponding frequency times the
same Gaussian expectation. Pass to the limit in the approximation
and subtract adjacent threshold tests. This proves joint convergence
to the product of the discrete error law and (1), including after
conditioning on any fixed error value of positive limiting frequency.
For example, the $E=0$ and $E\ne0$ populations have the **same**
limiting Gaussian on this scale, despite very different frequencies.

## 6. Comparisons

For related digit-sum central limit theorems see
[Drmota and Krattenthaler (2018), Theorem 1](https://arxiv.org/abs/1803.02178).
The linear-argument hypotheses there do not supply (1). For the
carry chain compare [Diaconis and Fulman, *Carries, Shuffling, and
an Amazing Matrix*](https://sites.math.washington.edu/~billey/classes/561.fall.2021/past.articles/diaconis.fulman.pdf).
The new work here concerns the stated three statistics of the
nonlinear 2-adic pair and the transfer to the single bracket. It
does not use an external claim about the fastest Fourier circuit.

[Precision and exceptional depths](precision.md) ·
[integer census](census.md) · [moment checks](moments.py).
