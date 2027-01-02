# What two separated binary scales force

**Yuta Shibahara (corcondor) × AI**, 2 January 2027. Unrefereed. We
use exactly the single word $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$
and the normalization of [Hamming bits](../hamming/bits/README.md).
Shibahara proposed the Hamming comparison, the question about carries
after addition and the use of several tests on critical words. The AI
worked out the two-scale estimates and verification.

The square root, reference words and **three**-point separation are
already in [Critical words](../hamming/escape/README.md). We use that
work, and look at the extra digits *above* the reference word.
The statements in this file are about the actual sum, even when its
valuation is much higher than the valuations of its summands.

## 1. Input and notation

Write $v=\nu_2$, $v(0)=+\infty$, and $s(n)$ for binary weight. Use

$$
S_m=\frac{L_m}{4^{m-1}(m-1)!},\qquad h_m=\frac{mL_m}{8^{m-1}},
\qquad v(h_m)=v(S_m)+1-s(m).
$$

We use the following facts from the preceding papers.

1. The [moving residue](../binaryresidue/radius.md) $R(x)=\sum r_jx^j$
   is restricted over $\mathbb Z_2$, $8v(r_j)\ge 7j+18$ for $j>0$.
   Put $P(x)=(1+x)R(x)/4=\sum p_j x^j$. The [small jet](jets.py)
   gives $r_0\equiv20\bmod32$, $v(r_1)=6$, $v(r_2)=5$, so
   $p_0\equiv5\bmod8$, $p_1$ odd, $v(p_2)=3$. In particular
   $\Lambda(m)=8m^2P(m)$.
2. If $b=v(m(m+1))\ge7$ and $T_b=b-2+2^b/20$, put
   $B_m=\binom{2m-1-\Lambda(m)}{m-1}$. The
   [binomial criterion](../hamming/dyadic.md#4-the-binomial-criterion)
   gives $v(S_m)=v(B_m)$ if $v(B_m)< T_b$. Its proof gives equality
   **after truncation** at $T_b$: all error terms have valuation at
   least $T_b$, or strictly larger than $v(B_m)$. There is no assertion
   of an untruncated identity in the other direction.

Let $b\ge9$, $D=2^b$, $1\le r<4D$ odd, $k=20D+r$, $m=Dk$. Then

$$
\min\{v(h_m),2b\}=\min\{v(k^2P(m)-5)-1,2b\}.                 \tag{1}
$$

Indeed $v(\Lambda)=2b+3$. For every power up to $8D^2$ the numerator
of $B_m$ has the same divisibility counts as the unshifted product.
Its three multiples of $8D^2$ before shifting are $3,4,5$ times that
number. Dividing by $8D^2$ subtracts $k^2P(m)\equiv5\bmod8$ from
their multipliers. The original extra valuation is 2 and the new one
is $1+v(5-k^2P(m))$. The unshifted valuation equals $s(m)-1$
by the central binomial coefficient. Finally
$s(m)-1\le b+3$ and $3b+3< T_b$ for $b\ge9$.
This also works if one factor vanishes.

## 2. The two constants and the curvature

Choose $\epsilon\in\{1,-1\}$ so $Y=\epsilon k\equiv1\bmod4$ and set
$X=\epsilon D$. Let $c^2=5/p_0$, $c\equiv1\bmod4$ in $\mathbb Z_2$
(the $g$ in Critical words), and set

$$
U=-5p_1/p_0^2.
$$

There is a single series $\psi$ with constant term $c$ satisfying
$\psi(X)^2P(X\psi(X))=5$. It obeys

$$
\begin{split}
\psi(X)&=c+\tfrac12 U X+\psi_2 X^2+\cdots,\\
\psi_2&=c^3\left(\frac58(p_1/p_0)^2-\frac{p_2}{2p_0}\right),\\
v(U)&=0,\qquad v(\psi_2)=-3,\qquad v(\psi_n)\ge-2n .
\end{split}                                                    \tag{2}
$$

Use $\psi=c(P(X\psi)/p_0)^{-1/2}$, solving coefficient by
coefficient. Replacing $X$ by $4z$ gives integral coefficients since
$\binom{-1/2}{n}=(-1)^n\binom{2n}{n}/4^n$. This proves convergence
on our arguments. Comparing $Y^2P(XY)$ with $\psi^2P(X\psi)$ gives

$$
\min(v(h_m),2b)=\min(v(Y-\psi(X)),2b).                         \tag{3}
$$

Indeed $v(Y+\psi)=1$ and the term from varying $P$ has valuation
at least $b+v(Y-\psi)$. For $n\ge3$, $n(b-2)>2b-3$. It follows
in particular that

$$
v(h_m)\ge2b-2\quad\Longrightarrow\quad
v(Y-c-UX/2)=2b-3.                                               \tag{4}
$$

The equality here is a useful extra digit. It is still exact if
$L_m=0$.

## 3. Which bits control longer cancellation?

At threshold $b+2$ the two reference words are
$r_\epsilon=[\epsilon c+UD/2]_{4D}$ by (3). Brackets denote the
least nonnegative residue. Since $U\equiv15\bmod64$, this agrees
with $[\epsilon c-D/2]_{4D}$.

**At most one word per scale has $v(h_m)\ge b+6$.** In fact the
sum of the two $k$'s is $A D$ with $A=43$ or $47$: their two
remainders sum to $3D\bmod4D$ and the sum is strictly between 0
and $8D$. The sum of the target values for $k$ is
$\psi(D)-\psi(-D)=UD+O(2^{3b-6})$ in the 2-adic norm.
As $v(43-U)=2$, $v(47-U)=5$, the valuation of the sum of errors
is exactly $b+2$ or $b+5$, respectively. In particular, if the two
valuations are unequal, the smaller equals this number.

Here is a finite word test. For $2\le g\le b-3$, put

$$
N_b=\left\lfloor[c]_{2^{b+g}}/2^{b-1}\right\rfloor .
$$

The $+$ reference has $v(h_m)\ge b+g$ precisely when

$$
N_b \in \{40-U,\ldots,47-U\}\pmod {2^{g+1}}.                   \tag{5}
$$

For the $-$ reference use $-1-N_b$ instead. Indeed (3) reduces to
$k\equiv\epsilon c+UD/2\bmod 2^{b+g}$. The desired integer $k$
lies strictly between $40(D/2)$ and $48(D/2)$, and the bottom
$b-1$ bits of either sign of $c$ do not vanish. This gives (5)
including the exact complement rule. For $g=2$ use the complete
residue set of size eight.

Thus **if** $c$ is binary normal, then for every fixed $g\ge2$ the
limiting proportion of both reference words, counted with their
multiplicity over scales, meeting this threshold is $2^{2-g}$.
This conditional law is about the value of the sum; the earlier
normality criterion concerns missed tests at odd primes. Neither
normality nor even irrationality of $c$ is assumed in our certificates.

## 4. Two-point test

Consider two points with scales $b$ and $b+t$, $t\ge1$. Put
$Q=X_2/X_1=\pm 2^t$,

$$
A=Y_2-QY_1,\qquad B=\frac{2(Y_2-Y_1)}{X_1}.
$$

Suppose both satisfy $v(h_{m_i})\ge b_i+g$, $g\ge2$. Write
$N=\min(b-2,g+1)$. Then $A,B$ are ordinary integers, and

$$
\begin{aligned}
B&\equiv(Q-1)U\bmod 2^N,\\
\min(40Q,48Q)-48&< B <\max(40Q,48Q)-40.                       \tag{6}
\end{aligned}
$$

The congruence and integrality follow by subtraction in (3), (2).
For the real bounds use $20< Y_i/X_i<24$.
More precisely, if $v(h_{m_i})\ge 2b_i-2$ at both points then

$$
\boxed{v(A-(1-Q)c)=2b+t-3,\qquad v(B-(Q-1)U)=b-2.}             \tag{7}
$$

The valuations in each difference of the errors in (4) are distinct.
Here $|A|<4\cdot2^{b+t}$ and $|B|<48(2^t+1)$ in the usual absolute
value. These are simultaneous approximations to two constants with
the same signed power $Q$.

For fixed $Q$ and $b\ge t+6$, the width in (6) is
$8(2^t+1)<2^{t+4}$, so at the stronger threshold the permitted
$B$, if any, is unique modulo $2^{t+4}$ **and as an integer**.
Its exact valuation in (7) determines $b$. Thus among all such
$b$ a given signed scale ratio occurs at most once. In particular
the gaps between successive strong occurrences on any infinite
sequence tend to infinity. See [the finite proof](certificate.md)
for uniform lower bounds on the gaps and [the Diophantine
consequences](subspace.md) for a different use of (7).
