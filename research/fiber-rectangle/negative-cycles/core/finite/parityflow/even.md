# The even subalgebra and a half step per bracket

**Yuta Shibahara (corcondor) × AI.** 1 January 2027. Unrefereed.
The point of departure is Shibahara's question about the actual
generation rule. The estimate below uses the rule at every depth.

## 1. A bound on the original series

Write $t=m-1$, $v=\nu_2$, and use the normalization
of [the two branches](../rankflow/binary.md). For $m\ge2$ put
$$
  q_m=t+\lfloor t/2\rfloor+\mathbf1_{m\ \mathrm{odd}}.
$$
Then the **entire series at the principal branch** satisfies
$$
   \boxed{\displaystyle v([R^n]f_m)\ \ge\ \lceil n/2\rceil+q_m .}   \tag{1}
$$
In particular the first degree at which the fixed single bracket
detects an equally weighted empirical moment satisfies
$$
 \boxed{\quad 4m+2\le j_*\le
 \begin{cases}
    5m+2-2v(m) &m\ \mathrm{even},\\
    5m-1       &m\ \mathrm{odd},\quad m\ge3 .
 \end{cases}\quad}                                                 \tag{2}
$$
Depth one has $j_*=6$. The proof uses no averaging in the marks
and no replacement of the Lie element. The conjecture asks for
equality on the left at every depth.

For reference $Y_i=(1-\sqrt{1-4iR(1-R)})/2$, all radicals with
constant 1, $Q_{ij}=((Y_j-Y_i)/R)^2$. On any cyclic list $I$
put $H(i,j)=Q_{ij}^2$ and
$$
 H(I)=\sum_{i\in I}(Q_{i^-i}-Q_{ii^+})H(I\setminus i),\qquad
 f_m=H(0,\ldots,m).
$$
At zero the order is $d_m\ge t$, with $[R^t] f_m=L_m$.
At one the order is exactly $t$ and the coefficient of $(1-R)^t$
has valuation $3t-v(m)$ by the [alternating theorem](../rankflow/alternating.md).
Modulo $2^{3t-v(m)+1}$ the series in (1) is a polynomial of degree
at most $2(3t-v(m)-q_m)$. Its reductions are divisible by $R^{d_m}$
and $(1-R)^t$, hence by their product, which has unit leading
coefficient. The reduction is nonzero at order $t$ at one.
Consequently
$$
        d_m\le 5t-2v(m)-2q_m.
$$
Using [the detection identity](../rankflow/detection.md)
$j_*=3m+3+d_m$ gives (2).

## 2. Finite differences of the original diagonal multiplier

The integral ring, shifts and scale are
$$
 \mathcal A=\big\{\textstyle\sum a_i R^i:v(a_i)\ge i/2\big\},
 \quad \gamma_i=(Y_{i+1}-Y_i)/R,\quad
 T_i F=F\big(R\gamma_i/(1-2Y_i), b\gamma_i^2\big)
$$
on $\mathcal A[b]$. Here $v_*=\inf_i(v(a_i)-i/2)$.
By [the shift calculation](../rankflow/binary.md),
$T_i=T^i,\ T=T_1\equiv1\bmod2$, and
$T_i(b Q_{0j})=b Q_{i,i+j}$. The same calculation applies at
negative $i$, using $i=a+2j$ with $a\in\{0,1\}$ and integral $j$.
Thus $T$ is invertible.

For $a=0,1$ define $q_a(j)=b Q_{0,a+2j}$. Its forward differences
at zero satisfy
$$
   \Delta^l q_a(0)=2^l c_{a,l},\qquad c_{a,l}\in\mathcal A[b].
                                                                   \tag{3}
$$
In particular $c_{0,0}=0,\ c_{1,0}=b$.
Here is a proof retaining the full power $l$. Set
$\sigma_a=1-2aR$, $X_a=2R(1-R)/\sigma_a^2$ and
$C(u)=\sum_{n\ge1}\operatorname{Cat}_{n-1}u^n$. We have
$$
 Y_{a+2j}=aR+\sigma_a C(jX_a),\qquad
 q_a(j)=ba+\frac b{R^2}
        \big(\sigma_a C(jX_a)-2jR(1-R)\big).                       \tag{4}
$$
The second identity follows from $Y_i^2=Y_i-iR(1-R)$.
If $s(n)$ denotes binary digit sum, then
$v(\operatorname{Cat}_{n-1})=s(n)-1$ by the factorial formula.
For $n\ge l\ge1$, inclusion and exclusion gives
$$
  \Delta^l j^n\big|_{j=0}
    =\sum_{\substack{n_i>0\\ n_1+\cdots+n_l=n}}
                   \binom{n}{n_1,\ldots,n_l}.
$$
Each summand has valuation $\sum_i s(n_i)-s(n)\ge l-s(n)$.
Since $v_*(X_a)\ge0$ and $v_*(R^{-2})=1$, every Catalan term
in (4) has the claimed divisibility after differencing. For the
linear subtraction use $v_*(2(1-R)/R)\ge1$. The pole cancels
in (4) and only finitely many terms contribute at each ordinary
degree. This proves (3). In particular
$$
    q_a(j)=\sum_{l=0}^j 2^l c_{a,l}\binom jl,\qquad j\ge0 .
$$

## 3. An integral algebra of even symbols

Use the noncommuting product
$(F p^i)(G p^j)=F T_i(G)p^{i+j}$ throughout. Formal Laurent
series are bounded below in $p$. Let $A$ be the linear map
$A(Fp^i)=b Q_{0i}F p^i$. Write
$\{X,Y\}=[X,Y]/2$ on all symbols and
$$
                         [X,Y]_0=[X,Y]/4
$$
on **even** symbols (only even powers). Both are integral since
$T\equiv1\bmod2$ and $T^2\equiv1\bmod4$. On reduction modulo 2
the even product is commutative and $[\, ,\, ]_0$ is a
biderivation. Let $H_l$ multiply displacement $2i+a$ by
$\binom il$. For a product whose factors include at most one
odd factor the product rule is
$H_l(XY)=\sum_{j=0}^l(H_jX)(H_{l-j}Y)$.

Take $U=V+Z$, where $V$ is even, has positive order and $Z$
is odd with leading term $p$. The latter is invertible in the
Laurent algebra. All differentiations below are along
$\partial U=\{AU,U\}$, so the leading term stays $p$. They may
be performed over the rationals before the integrality check.
Define even symbols and operations on even inputs by
$$
 W=Z^2,\qquad B_l=2^l(H_l Z)Z^{-1},\qquad
 \Lambda X=ZXZ^{-1},\qquad \delta X=(\Lambda X-X)/2 .
$$
In particular $B_0=1$, $B_l$ has order at least $2l$ and
$\delta$ is integral by the first commutator bound. Define
$B X=A(X)/2$ on even symbols and
$\mathcal A_o X=A(XZ)Z^{-1}$. Then
$$
 \begin{aligned}
 B X &= \sum_{l\ge1} 2^{l-1} c_{0,l} H_l X,\\
 \mathcal A_o X&=\sum_{l\ge0}c_{1,l}
                \sum_{i=0}^l 2^i (H_i X) B_{l-i},\\
 \alpha&=\mathcal A_o 1=\sum_{l\ge0} c_{1,l}B_l,\qquad
 M X=(\mathcal A_o X-\alpha X)/2 .
 \end{aligned}                                                    \tag{5}
$$
These formulas are needed on nonnegative even displacements.
The last operation is integral **in the displayed variables**:
its $i=0$ difference uses $[X,B_l]/2=2[X,B_l]_0$.
All sums are finite at each displacement. In particular on
reduction modulo 2,
$$
 M X=\beta H_1 X,\qquad \beta=\sum_{l\ge0}c_{1,l+1}B_l.              \tag{6}
$$
Only (3) made it possible to absorb each $2^l$ into $B_l$.

## 4. Rescaling the actual evolution

Adjoin a formal $\pi$ with $\pi^2=2$ to work algebraically.
Use
$$
       x=\pi V,\quad D=\partial/\pi,\quad
       J=(\partial Z)Z^{-1},\quad j=\pi J
                =\alpha\delta x+2([\alpha,x]_0-\delta Bx).
$$
The evolution on even symbols is
$$
 \begin{aligned}
 D x&=2[Bx,x]_0-(\delta\alpha)W,\\
 D W&=(j+\delta j)W,\\
 D B_l&=\sum_{i=1}^l 2^{i-1}(H_i j)B_{l-i}+2[j,B_l]_0,\\
 D(\delta X)&=\delta(DX)+[j,\Lambda X]_0,\qquad
                         \Lambda X=X+2\delta X .
 \end{aligned}                                                    \tag{7}
$$
For example $\partial V=\{AV,V\}+\{AZ,Z\}$,
$AZ=\alpha Z$ and $\{AZ,Z\}=-(\delta\alpha)W$.
Also $\partial W=(J+\Lambda J)W$.
Differentiating $2^l(H_l Z)Z^{-1}$ gives the product rule in
(7), and differentiating the conjugation gives the last line.

The crucial fact is that (7) now has no cost in powers of two.
Form expressions from $x,W,B_l$, constant coefficients and
the operations of even multiplication, $H_i,[\, ,\, ]_0,\delta$.
The operation $D$ preserves such integral expressions, by (7)
and the ordinary rules for a derivative of a product or a
bracket. It kills fixed coefficients and commutes with $H_i$.
Finite displacement truncation suffices: none of these operations
drops the even order of its argument, and $D B_l$ still starts at
displacement at least $2l$. This is a statement about expressions
before substituting $U=p$.

## 5. Rescaling the gradient as well

Use the [trace derivative rule](../rankflow/flow.md) with
commutators divided by 2:
$$
 C_1=A^2 U,\qquad C_{n+1}=\partial C_n-A\{C_n,U\}+\{C_n,AU\},
 \qquad C_m(p)=2^{1-m} b^{m+1} f_m p^m .                          \tag{8}
$$
It is essential to control the gradient, since the scalar trace
alone would allow cyclic cancellations. Write
$$
              C_n=\pi^{n-1}(e/\pi+oZ).
$$
The initial pair is $e=4B^2x,\ o=\mathcal A_o\alpha$.
Each application of (8) replaces the pair by
$$
 \begin{aligned}
 e_+={}&De-2B\big([e,x]_0-(\delta o)W\big)+2[e,Bx]_0\\
       &\quad+(2[o,\alpha]_0+o\delta\alpha-\alpha\delta o)W,\\
 o_+={}&Do+M(\delta e-o\delta x)-\mathcal A_o([o,x]_0)
             +[e,\alpha]_0\\
       &\quad+2[o,Bx]_0+o[\alpha,x]_0+2[o,\alpha]_0\delta x .
 \end{aligned}                                                     \tag{9}
$$
For an explicit check, the odd equation before collecting terms is
$$
 2(o_+-Do)=o j-\mathcal A_o(-\delta e+2[o,x]_0+o\delta x)
       +2[e,\alpha]_0-\alpha\delta e+4[o,Bx]_0+2o\delta Bx .
$$
Insert the formula for $j$ and use (5). The last half-step
of divisibility here depends on the factor 4 in an even
commutator.

At $U=p$ the quantities $x,B_l$ for $l\ge1$ are zero,
$W=p^2$ and $\delta$ on coefficients is $(T-1)/2$. No $\pi$
remains in either of the integral expressions $e,o$.
For even $m$ use the term $\pi^{m-2}e$, for odd $m$ use
$\pi^{m-1}oZ$. Equation (8) gives (1) except for the extra one
when $m$ is odd. The remaining step follows from an invariant
subspace of the **reduced** rescaled recursion.

## 6. The extra cancellation at odd depths

Reduce (7) and (9) modulo 2. Now $H=H_1$ on even symbols,
$\delta$ and $D$ are derivations for the ordinary reduced product.
For $\delta$ use
$\delta(XY)=(\delta X)Y+X\delta Y+2(\delta X)(\delta Y)$.
In particular all three annihilate squares. We have
$$
 \begin{aligned}
 Dx&=F=(\delta\alpha)W,\quad j=\alpha\delta x,\\
 e_+&=D e+ W\delta(\alpha o),\\
 o_+&=D o+\beta H(\delta e+o\delta x)
                            +[e,\alpha]_0+[\alpha o,x]_0.
 \end{aligned}                                                      \tag{10}
$$
Here setting $x=0$ means the zero symbol, including its $H_i$
and shift operations. We use reductions of expressions: let $I$
be the additive subspace spanned by terms containing $x$, allowing
all products and the fixed linear and bilinear operations on such
a term. Equivalently replace $x$ by $s x$ with $s$ a scalar
indeterminate and keep the terms of positive degree in $s$.

The square $D^2$ preserves $I$. Indeed $D^2$ acts by the ordinary
derivation rule on products and brackets. We have $D^2 x=D F\in I$
since the derivatives of $W,B_l,\alpha,\beta$ and the commutator
$[D,\delta]$ all involve $j$. On a term $\delta Y$,
$[D^2,\delta]Y=[D j,Y]_0$ modulo 2 by (7). Thus $I$ is still
preserved, even though $D j$ itself need not be zero at $x=0$.
These verifications are identities of integral expressions modulo 2,
so they still hold when differentiated in the calculus.

Write the last two lines of (10) as $D+\mathsf M$, with
$\mathsf M$ a two-by-two matrix of linear operations.
Its square as an evolution is
$D^2+[D,\mathsf M]+\mathsf M^2$. All off-diagonal entries of the
last two terms have image in $I$: a derivative on an off-diagonal
operation introduces $j$, and $\mathsf M$ itself has diagonal zero
modulo $I$. The diagonal entries preserve $I$ (for the commutator,
differentiate only the coefficients and operations).
In particular **$o\in I$ implies $o_{++}\in I$**, with no
assumption on $e$.

The first pair reduces to $(0,\alpha^2)$, and the second to
$$
   e_2=\alpha^2 F,\qquad
   o_2=\alpha^2\big(\beta H\delta x+[\alpha,x]_0\big).
$$
In the third odd component the terms outside $I$ add to
$$
   \alpha^2\big(\beta H\delta F+[\alpha,F]_0\big)
     +\alpha^2\big(\beta H\delta F+[F,\alpha]_0\big)=0 .
$$
It follows that all the odd components at odd depths from three
on vanish at $x=0$ modulo 2. This proves the remaining factor
and completes (1).

No division by the value of $L_m$ occurs anywhere. The invertible
quantity $Z$ is an odd shift with leading term $p$ independently
of the truth of the conjecture.
