# Predicting the valuation from a partial index

**Yuta Shibahara (corcondor) × AI**, 1 January 2027.
Unrefereed proof built on Shibahara's question about the information
remaining after addition. We give the observer **any number of low
bits**, and even allow disclosure of the exact cancellation error.

## 1. Prediction and conditional entropy

Use the [same sampling](local.md) in any fixed arithmetic progression,
$1\le m\le X$, $L=\lceil\log_2 X\rceil$. Write
$$
 \begin{gathered}
 D=\nu_2(L_m)-3(m-1),\qquad E=\nu_2(c_m)-\nu_2(B_m),\\
 U_k=[m]_k,\qquad j=L-k,\qquad
 P_k=s_2([s]_k)-s_2([s+r]_k),\qquad
 r=m-1,\qquad s=m-\Lambda(m).
 \end{gathered}
$$
Thus $P_k$ is determined by $U_k$, even for $k=0$ where $P_0=0$.
A word of $L$ bits represents $m$ modulo $2^L$, with the all-zero
word denoting $2^L$ when present. Let $0\le k\le L$ be arbitrary
and vary with $X$, subject only to $j\to\infty$. Let $T$ denote
**either** $U_k$ **or** $(U_k,E)$. Undefined values receive the
[separate symbols](local.md).

**Theorem.** The following conditional local limit holds in mean:
$$
 \boxed{\,
 \mathbb E\sup_{a\in\mathbb Z}
 \left|\sqrt{\pi j}\Pr(D=P_k+a\mid T)-e^{-a^2/j}\right|\to0 .\ } \tag{1}
$$
The supremum is inside the expectation. This gives, with no
computational restriction on the predictor $g$,
$$
 \boxed{\quad
   \Pr(D=P_k)\sim\sup_g\Pr(D=g(T))\sim \frac1{\sqrt{\pi j}},
   \qquad H_2(D\mid T)=\tfrac12\log_2(\pi e j)+o(1).
 \quad}                                                         \tag{2}
$$
In particular $H_2(D)=\tfrac12\log_2(\pi e L)+o(1)$, and
$$
 I_2(D\,;\,U_k)=\tfrac12\log_2(L/j)+o(1),\qquad
 I_2(D\,;\,E\mid U_k)=o(1).                                    \tag{3}
$$
For any fixed known fraction $k/L\to\alpha<1$, the information is
$\tfrac12\log_2(1/(1-\alpha))$ bits in the limit. In particular the
low half contributes **one half bit**. These are results about a
randomly sampled depth and a centered integer. They are not uniform
over individual prefixes or estimates for a fixed adversarial depth.
With all bits known $D$ is deterministic. The limit does not
cover a bounded number of unknown bits.

## 2. Central approximation above a moving cut

Write $\Delta_i=s_2([s]_i)-s_2([s+r]_i)$ and $Y=\Delta_L-P_k$.
We first prove that for each real $v$
$$
 \mathbb E\left|
   \mathbb E(e(vY/\sqrt j)\mid U_k)-e^{-\pi^2v^2}
 \right|\longrightarrow0,\qquad
               \mathbb E Y^2/j\longrightarrow1/2.               \tag{4}
$$
Here $e(t)=\exp(2\pi i t)$. The two strings above the cut have a
conditional joint moment comparison with two *independent* strings.
It is important to average over the low word, since the slope at
a fixed low word can be exceptional.

Let $n>k$ and $A,B$ be integers, not both even. The key bound is
$$
 \mathbb E\left|\mathbb E\left(
       e((A s+B(s+r))/2^n)\mid U_k\right)\right|
  \ll_d 2^{-(n-k)/4}+2^{n-L},\qquad n\le L .                    \tag{5}
$$
Refine to $U_h$ with $h=\max(k,\lceil n/2\rceil)$ by conditional
Jensen. On $m=u+2^h x$ the phase is affine in $x$ modulo one,
with slope $((A+B)s'(u)+B)/2^{n-h}$. The allowed $x$ form an
interval in a progression of step $d/\gcd(2^h,d)$ when the fiber
is nonempty. A nonresonant geometric sum has modulus $O(2^{n-h})$.
Summing over at most $2^h$ fibers and dividing by the number of
sample points gives $O_d(2^{n-L})$.

If $n-h$ is large in terms of $d$, resonance requires
$(A+B)s'(u)+B\equiv0$ modulo $2^{n-h-\nu_2(d)}$. Thus $A+B$ is
odd (otherwise $B$ is odd, impossible) and $f'(u)$ is fixed
modulo $2^{n-h-\nu_2(d)-3}$. The second divided difference bound
in [the joint proof](gaussian.md) puts the solutions in at most
two classes modulo $2^{\lceil(n-h-\nu_2(d)-3)/2\rceil}$. Since
$h\ge n-h$, full-interval counting followed by restriction costs
$O_d(2^{-(n-h)/2})$. This proves (5), using
$n-h\ge(n-k-1)/2$ and absorbing bounded cases.

For completeness take the bit positions
$k+D_j\le i\le L-D_j$, where $D_j=\lceil(\log_2 j)^2\rceil$.
Consider any product of at most $p$ bit indicators from $s$ and
$s+r$ at such positions (first position numbered 1). Replace
each indicator on the circle by its Fejér convolution of degree
below $\lceil j^{2M+8}\rceil$. The **mean absolute** cost, even
after conditional expectation, is $O_{d,p,M}(j^{-M})$: each bit
uses a half interval, the boundary strips have probability
$O_d(j^{-M-4}+2^{-i})$ by uniformity on the full or odd grid, and
the kernel tail has the bound in [§3 of the joint proof](gaussian.md).
Expand the product. In either of the two coordinates a nonintegral
combined frequency has exact denominator $2^a$ with
$$
 k+D_j-O_{p,M}(\log j)\ \le a\le L-D_j
$$
by the size of the frequency and the original denominators.
Each nonconstant term is negligible to every fixed power by (5).
The polynomial number of terms is harmless. The constant terms
match independent uniform strings of $L$ bits. Their conditional
comparison error in mean absolute value is therefore $O_{d,p,M}(j^{-M})$.

Sum over at most $(2j)^p$ tuples and choose $M>p+1$.
This proves conditional moment convergence in $L^1$ for the
interior sum divided by $\sqrt j$, to the moments of a centered
normal of variance $1/2$ (a difference of independent fair bits
per position). The discarded bits have total normalized size
$O(D_j/\sqrt j)=o(1)$. All fixed even moments of the normalized
interior sum are bounded after averaging, so Hölder gives the
same conclusion with the ends included. For characteristic
functions take any subsequence and then a further subsequence
on which all conditional moments converge almost surely: one may
realize the low words on a common unit interval and extract a
diagonal subsequence by the $L^1$ bounds. The normal is moment
determinate. Bounded convergence gives (4) on this further
subsequence, hence on the original sequence.

The finite carry identity is
$$
                 D-P_k=Y+E+U-C_L,                              \tag{6}
$$
where $U$ counts extra carries beyond $L$ and $C_L$ is the carry
out of bit $L$. It holds when the valuations are finite. The sign
of $C_L$ follows by subtracting the output bit above position $L$
when computing the digit sum with truncated inputs. By
[the tail estimate](precision.md) and
[the limiting law](../binaryresidue/law.md), $U,E$ are tight
and undefined events have exponentially small probability.
Thus (4)'s characteristic function assertion holds for $D-P_k$.

It also holds on conditioning on $(U_k,E)$. In dual form, for
every bounded test of modulus at most one of these data, the
expectation of the test times $e(v(D-P_k)/\sqrt j)-e^{-\pi^2v^2}$
tends to zero **uniformly in the test**. Indeed approximate $E$
outside arbitrarily small probability by a function of a fixed
number $b$ of low bits as in [§5](gaussian.md) (truncate first
to finitely many values). Refine to $\max(k,b)$. If this changed
the cut it moved at most $b$ places, and the shift in the center
is bounded by $b$, with the new length asymptotic to $j$.
Apply (4) there, using tightness to account for the new scale.
Then let the approximation error tend to zero.

## 3. Inversion, including a moving cutoff

We need the following version of (5) of [the local proof](local.md):
$$
 \mathbb E\left|\mathbb E(e(\theta(D-P_k))\mid T)\right|
                         \ll_d 2^{-c j\theta^2}
            \qquad(|\theta|\le1/2).                             \tag{7}
$$
The expression is the supremum of a weighted expectation over
tests of modulus at most one on $T$. Choose a working cut
$b=L-\lfloor j/3\rfloor\ge\max(k,\lceil2L/3\rceil)$ in place of
$\lceil2L/3\rceil$ in §§3–4 of that proof. Use
$K=1+\lfloor\epsilon j\theta^2\rfloor$ and
$n=L+K-b=\lfloor j/3\rfloor+K$. For small fixed $\epsilon$ and
large $j$ we have $n\le b$, $K\le\lfloor j/3\rfloor$ and
$K\le L/10$. Thus the same affine expansion and slope average
apply. All low weights including $e(-\theta P_k)$ are fixed
after replacing $E$ as there. Completion with $2^{L-b}$ in place
of $2^{L-\lceil2L/3\rceil}$ costs at most
$O_d(2^{3K/2-c_3 n\theta^2}+2^{-K}+2^{-cL})$, which proves (7).

For $\theta=v/\sqrt j$ the expected absolute difference between
the conditional characteristic function and $e^{-\pi^2v^2}$ tends
to zero by §2. On $|v|\le\sqrt j/2$ it is dominated in mean by
$O_d(2^{-cv^2}+e^{-\pi^2v^2})$ by (7). Extend the characteristic
function by zero beyond this interval. Dominated convergence,
Tonelli and the Fourier inversion bound by the integral of the
absolute difference prove (1). Taking $a=0$ and then optimizing over
$a$ for each observation proves the probability assertions in (2).
Predicting the extra symbol changes nothing at this scale.

## 4. Conditional entropy

Use nats temporarily. Set $h_T=\max_a\Pr(D=a\mid T)$ including
the extra symbol, so $\mathbb E(\sqrt j\,h_T)=O_d(1)$ by (2).
On a fixed window $|a|\le M\sqrt j$, the normalized masses
$\sqrt j\Pr(D=P_k+a\mid T)$ converge uniformly in probability
to $\phi(a/\sqrt j)$, $\phi(x)=\pi^{-1/2}e^{-x^2}$. To see the
entropy lower bound without any uniform integrability assumption
on $D$, retain observations for which the normalized maximum is
at most one and the error in (1) tends uniformly to zero. Such
sets have probability tending to one by (1) and the exponential
bound for the undefined event (choose a shrinking tolerance by
Markov). On this set every summand in the entropy less its
$\tfrac12\log j$ normalization,
$-p_a\log(\sqrt j\,p_a)$, is nonnegative. The window contributes
in the limit $-\int_{-M}^M \phi\log\phi$. On the omitted set of
probability $p$, the normalized entropy contributes at least
$$
                -p\log(\mathbb E(\sqrt j\,h_T)/p)
$$
by Jensen applied to $-\log(\sqrt j\,h_T)$. This tends to zero
as $p\to0$. Letting $M\to\infty$ gives the lower bound
$\tfrac12\log(\pi e)$ after normalization.

For the upper bound it suffices to condition only on $U_k$.
If $k\ge\lfloor L/4\rfloor$, subtract $P_k$ and the prediction
of $E$ from the low word in [§2 of the local proof](local.md).
Discard its exponentially rare failures and $U\ge\lfloor L/10\rfloor$.
By (6) the residual is $Y+U-C_L$. The truncated second moment of
$U$ is bounded by summing the tail estimate (1) of
[precision.md](precision.md) to $L/10$. If $k<\lfloor L/4\rfloor$
then $j>3L/4$ and we subtract only $P_k$. By (3) of that same
proof, outside a set of probability $O_d(L^{-4})$, the residual
differs from $Y$ by $O_d(\log L(1+\log^*L))=o(\sqrt j)$.
In both cases include the undefined events among the exceptions.
By (4) and the mean-square triangle inequality the residual on
the good set has second moment at most $(1/2+o(1))j$.

The binary entropy of the exception flag plus the exceptional
contribution is $o(1)$, since there are at most $2^L+1$ possible
symbols for $D$. On the good set conditioning reduces entropy,
and the residual is an integer. Adding an independent uniform on
$[-1/2,1/2]$ gives differential entropy equal to its discrete
entropy by disjoint interiors and increases variance by $1/12$.
Nonnegative relative entropy against the normal with that variance
bounds the entropy by $\tfrac12\log(\pi e j)+o(1)$. This proves the
matching upper bound. Converting to bits and using the chain rule
proves (2)–(3). No assumption on the entropy of $E$ is needed.

[Finite census and prediction game](census.md) ·
[Fourier proof](local.md) · [joint central limit](gaussian.md).
