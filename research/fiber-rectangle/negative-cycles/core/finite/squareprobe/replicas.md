# Recovering the equal bracket from independent antipodal pairs

**Yuta Shibahara (corcondor) × AI.** Unrefereed proof, 1 January 2027.
Shibahara's question is how far one can carry positivity from T-joins
to the specified coefficient. Here we keep the independently variable
column pairs of [Odd forests, pp. 7–9](../hamming/Odd_forests_and_brackets.pdf#page=7).
The first derivative in the **number of pairs** was already used for
copies of a shared sign column in [the earlier §4](../momenttransfer/centered.md).
We realize the same polynomial using independent columns, describe a
single positive joint measure, and eliminate the last pair at even depth.
The derivative refers to algebraic interpolation of projected quantities.

## 1. One positive measure and an equal-weight identity

Let $m\ge2$, $k=m+1$, $h=4m+2=2d$. Use the standard parity background
with one all-negative column and enough pairs of opposite constant columns,
and insert $k$ independently variable antipodal pairs. With the positions
of [spin.md](spin.md), write $\lambda_i=(X_{2i-1}-X_{2i})/N$,
$x_i=\tanh^2\lambda_i$, and let $B_0$ be the exponential argument from
the background. Define a measure $\mu_N$ on $[0,1]^k$ by
$$
    \int f(x)\,d\mu_N
       =\mathbb E_{s,X}\left[e^{B_0}
                   \prod_{i=1}^k\cosh^h\lambda_i\, f(x)\right].       \tag{1}
$$
It is positive, invariant under permutations of the pairs and has full
support. Its mass is finite by the finite spin formula, on averaging the
signs without a character. A nonzero real polynomial square therefore
has strictly positive integral. If $|\alpha|=d$, its moment on
$x^\alpha$ is the positive Walsh response for the partition into row
groups of sizes $2\alpha_i$ as in [pairs.md](pairs.md), allowing groups
of size zero. One perfect matching covers the rows, with each edge
assigned one of the $k$ observed columns. A zero group means that the
variable pair is averaged without observing its signs.

For $1\le b\le k$ define
$$
 \begin{split}
 p_b(x)&=\sum_{\alpha_1+\cdots+\alpha_b=d,\ \alpha_i\ge0}
            \binom{h}{2\alpha_1,\ldots,2\alpha_b}x^\alpha,\\
 q_b(x)&=\sum_{\alpha_1+\cdots+\alpha_b=d,\ \alpha_i>0}
            \binom{h}{2\alpha_1,\ldots,2\alpha_b}x^\alpha,\\
 F(b)&=\mathscr D_m \int p_b\,d\mu_N,\qquad
 Q_b=\mathscr D_m \int q_b\,d\mu_N ,
 \end{split}
$$
with $p_0=q_0=0$. Here $\mathscr D_m$ is the specified weight-$3m+2$,
depth-$m$ test at order $N^{-(5m+2)}$.

**Theorem.** The values $F(b)$ interpolate a polynomial of degree at most
$k$ with
$$
 \boxed{\displaystyle
   L_m=-\frac{k}{16m\,m!\,h!}[b]F(b)
       =\frac{k}{16m\,m!\,h!}
          \sum_{b=\lceil k/2\rceil}^{k}\frac{(-1)^b}{b}Q_b .}         \tag{2}
$$
No division by a measured component occurs. The polynomial identity
also holds when the number of variable pairs is allowed to exceed $k$,
with the background size adjusted as in §2. The count $b$ is used in
the coefficient extraction only **after** taking each asymptotic
projection.

### Proof

By the support rules of [spin.md, §4](spin.md), for any multi-index of
degree $d$ the projected moment is the internal test of
$\prod U_i^{2\alpha_i}$, with $U_i=X_{2i-1}-X_{2i}$. Reflection of each
pair kills odd powers of $U_i$. Thus $F(b)=\Lambda_m(U_1+\cdots+U_b)^h$.
Only monomials with exactly $k$ distinct labels survive. On selecting
$j$ positive and $k-j$ negative labels, exchangeability gives
$$
       F(b)=\sum_{j=0}^k\binom bj\binom b{k-j}
           \Lambda_m(X_1+\cdots+X_j-X_{j+1}-\cdots-X_k)^h .       \tag{3}
$$
For each selected set, extending from full-support monomials to the
whole power adds only zero terms. All terms with $0<j<k$ are divisible
by $b^2$ as polynomials. The two endpoints agree since $h$ is even.
As $[b]\binom bk=(-1)^{k-1}/k$, the first coefficient is
$$
    \frac{2(-1)^{k-1}}k\Lambda_m(X_1+\cdots+X_k)^h
      =-\frac{16m\,m!\,h!}{k}\,L_m
$$
by [kernel.md, (1)](kernel.md). This step uses homogeneity,
exchangeability, exact support size and the equal-mark normalization.
It does not require the mixed-derivative identity. Grouping the monomials
of $p_b$ by occupied pairs yields $F(b)=\sum_{r=1}^k\binom br Q_r$.
At least $\lceil k/2\rceil$ pairs are needed, since each one supplies at
most two labels. Taking the linear coefficient proves (2). $\square$

For example at $m=3$ the computed entries are
$(Q_2,Q_3,Q_4)/(D_3\,14!)=(-132,-360,0)$. In the residual normalization
$L_3/16=2(-132/2+360/3+0/4)=108$. The last integral is strictly
positive and its projection is exactly zero. A single positive integral need not have a positive
projection. At $m=2$ the middle value at opposite marks in [pairs.md](pairs.md)
vanishes, but there are still surviving assignments with two pairs.

## 2. A background-only implementation

For the test of $p_b$ one can also use just $b$ variable pairs, padding
the other positions with pairs of opposite **constant** columns. In
degree $h$ those changes do not affect any test. At every fixed integer
$b\ge0$ the same argument gives (3) with sufficiently large $N$.
There is another exact way to read the moments using measurements on a
single variable pair, while changing the other background columns.

If $w$ is a uniform sign column, define the normalized character sum
$$
   W_r(w)=\frac{(-1)^r}{\binom dr}
                     \sum_{|A|=2r}\prod_{i\in A}w_i,\qquad 0\le r\le d.
$$
This is a function only of the number of minus signs of $w$. Conditional
on any balanced $s$,
$$
 \mathbb E_w[W_r(w)e^{-\lambda s\cdot w}]
        =\cosh^h\lambda\,\tanh^{2r}\lambda.                      \tag{4}
$$
Indeed average each sign independently, and use
$\prod_i(1+ts_i)=(1-t^2)^d$. In particular, holding every other column
fixed, the moment on the first variable pair is recovered by averaging
its triangle characters over all boundaries of size $2r$, with the
normalization above. For the other pairs use (4) successively, now as
signed weights on choices of **backgrounds**. Each integral in §1 is a
finite rational combination of the original one-pair moments on prescribed
backgrounds. This does not make the moments for a single fixed background
sufficient.

## 3. Two strictly positive integrands with opposite projections

Define the homogeneous polynomial
$$
          K(x)=\sum_{b=\lceil k/2\rceil}^k \frac{(-1)^b}{b}q_b(x),
          \qquad C=1+\sum_{b=\lceil k/2\rceil}^k q_b(\mathbf1)/b.
$$
Because $x^\alpha\le\max_i x_i^d\le\sum_i x_i^d$ for $|\alpha|=d$ on
the positive orthant, one has
$$
          C\sum_i x_i^d\ \pm K(x)\ \ge \sum_i x_i^d.
$$
The added terms all have zero projection, since one pair supplies only
two labels. It follows from (2) that
$$
  \boxed{\displaystyle
       \mathscr D_m\int \left(C\sum_i x_i^d\ \pm K(x)\right)d\mu_N
                    =\pm\frac{16m\,m!\,h!}{k}\,L_m .}               \tag{5}
$$
Both polynomials are strictly positive away from the origin. There is
no need to know the sign of $L_m$ or even that it is nonzero to construct
them. For guaranteed nonzero opposite projections substitute the single
monomial $x_1^{m+1}x_2\cdots x_k$ for $K$ and use $C=2$ instead, by the
$b=k$ case of [pairs.md](pairs.md). This is an obstruction on **one and
the same** positive moment measure. Positivity survives integration at
finite $N$. A subsequent asymptotic and Lie projection is a separate
operation which need not preserve positivity.

## 4. Reading the other mixed signs

Put $A_j=\Lambda_m(X_1+\cdots+X_j-X_{j+1}-\cdots-X_k)^h$. All
$A_j=A_{k-j}$ follow from the same observations: in
$b=\lceil k/2\rceil,\ldots,k$ the first nonzero entry of the column for
$j\le k/2$ is at $b=k-j$ with coefficient
$(2-\mathbf1_{2j=k})\binom{k-j}{j}\ne0$.
The pure-sign value uses the final column of this triangular system.
In particular, at fixed weight $L_m=0$ is equivalent to $b^2\mid F(b)$.
The known roots $0,\ldots,\lceil k/2\rceil-1$ alone cannot rule this out.
The nonzero $A_0$ problem remains the single-bracket conjecture.

The [exact check](replicas.py) first treats each exponent pattern as an
independent variable, then evaluates the projected responses on unequal
grids. The [one-dimensional construction](scalar.md) gives a different
interpretation in terms of the moment of a positive measure on $(0,1)$.


## 5. At every even depth even the last pair can be omitted

Assume now that $m$ is even and $r=m/2$, so $k=2r+1$ is odd.
An extra consequence of the Lie recursion is
$$
       \boxed{\displaystyle
           Q_k+\sum_{\ell=1}^r
             \frac{(-4)^\ell\binom r\ell}{\binom{k-\ell}\ell}
                    Q_{k-\ell}=0 .}                             \tag{6}
$$
Thus the measurements at $r+1,\ldots,2r$ pairs suffice in (2). This
eliminates $Q_k$ without using any unknown bracket value. The assertion
applies to reconstruction of the equal mark, a stronger requirement
than detecting a nonzero component for some partition.

To prove it, put $S=\sum c_i$. Each term of $S\mathcal P_m(c)$ omits
an input, by [hooks.md, (1)](hooks.md). Its full Walsh coefficient at
sign inputs is zero. On the sign cube the product of square factors
removed from the endpoint formula is one. Thus
$$
         0=\sum_{j=0}^k(-1)^j\binom kj(k-2j) A_j .
$$
We count $j$ negative signs rather than positive here, with the same
$A_j$ by reflection. Regard $A_j$ as the values of a linear functional
on $u^{k-j}v^j$. The last sum is its value on
$k(u+v)(u-v)^{k-1}$. Also $Q_{k-\ell}$ is its value on
$\binom{k-\ell}\ell(uv)^\ell(u+v)^{k-2\ell}$: choose the $\ell$ pairs
supplying both labels, then one of the two signs in each remaining pair.
This derivation may equivalently be made by expanding
$[z^k]\,(1+zu)^b(1+zv)^b$ in the basis $\binom b j$.
Expanding $(u-v)^{k-1}=((u+v)^2-4uv)^r$ proves (6).
When $k$ is even the sign average is automatically zero by reflection,
and this proof gives no relation among the $Q_b$.

Equivalently, for even $m$,
$$
 L_m=\frac{(-1)^k}{16m\,m!\,h!}
       \sum_{\ell=1}^r(-1)^\ell
        \left(\frac{k}{k-\ell}-
              4^\ell\frac{\binom r\ell}{\binom{k-\ell}\ell}\right) Q_{k-\ell}.
$$
For $m=2$ this reads $L_2=-Q_2/(128\cdot10!)$.
The first [numerical check](replicas.txt) has $Q_2=16\,721\,510\,400$
and recovers $-36$.

### How many sample counts are needed for this interpolation?

Treat $A_j=A_{k-j}$ as independent formal coordinates first. The
triangularity in §4 gives independent $Q_b$ for
$\lceil k/2\rceil\le b\le k$. Thus (2) needs all of these counts in
that abstract setting. For odd $k$ imposing just (6) removes one
dimension. All coefficients in the reduced formula are nonzero. Indeed
$$
     \frac{4^\ell\binom r\ell}{\binom{k-\ell}\ell}
          \frac{k-\ell}{k}
     =\frac{k-\ell}{k}\prod_{i=0}^{\ell-1}
                 \frac{4(r-i)}{2r+1-\ell-i}>1 .
$$
For $0\le i<\ell$ each factor is at least 2, and $(k-\ell)/k>1/2$.
This is a sharp count for that interpolation problem only. We do not
assert independence of the actual bracket entries.
