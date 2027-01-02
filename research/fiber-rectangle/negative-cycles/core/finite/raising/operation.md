# An operation raising depth by nine

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed proof with a finite integer calculation. Shibahara proposed
studying information lost by the equal-weight sum, testing several
observables and using the Lie recurrence itself. AI developed the
zero-value construction, the proof and the two calculations here.
Motivic notation is as in the [fourth paper](../fourth/fourth.tex).
No assumptions on numerical periods, large primes, or the
Broadhurst–Kreimer conjecture enter this file.

## 1. What is proved

Grade a depth-graded motivic Lie element $G$ by depth $s\ge1$ and
weight $w$. Write $d=w-3s$ for the excess. Use $A=\sigma_3$,
$B=\sigma_5$, $E$ the exceptional weight-twelve, depth-four element
specified below and $\operatorname{ad}_X Y=\{X,Y\}$, the Ihara
bracket. Set
$$
 X=\operatorname{ad}_A^5 E,\qquad Y=\{E,\{A,E\}\},\qquad
 \boxed{\,O=12005723569\,X-29341464528\,Y.\,}                \tag{1}
$$
Each term has depth 9 and weight 27. It is the **same element** in all
the assertions. The operation on $G$ will be a right bracket.

**Theorem.** For the original equal-weight evaluation on the
quadratic grid,
$$
 L_O=0,\qquad
 \boxed{\displaystyle
 L_{\{G,O\}}=147456\,s(s+10)(4s+d-2)\,P(s,d)\,L_G.}          \tag{2}
$$
Here $P$ is the [explicit polynomial](polynomial.csv) with integer
coefficients. For every $s\ge1$ and every even $d\ge0$ the multiplier
is nonzero. It is positive except at $(s,d)=(1,0),(2,0)$, where it
is negative. More precisely, $P(s,d)>0$ throughout the real region
$s\ge3,\ d\ge0$, and $P(1,d),P(2,d)>0$ for $d\ge2$.
Formula (2) holds even if $G$ is any homogeneous ordinary Lie
polynomial of positive depth (with the same bracket convention).
The positivity ranges in the assertion suffice for the application.

In particular
$$
     L_{\{G,O\}}\ne0 \quad\Longleftrightarrow\quad L_G\ne0
       \qquad(s\ge1,\ d=0,2,\ldots).
$$
A vanishing observation on $O$ makes the right bracket a
**scalar operation** on the single equal-weight observable.
There is no denominator depending on the depth. The observation on
$O$ alone gives no evidence for the sign of this multiplier. We
need its first variation.

**Corollary.** In every bidegree
$$
 \begin{array}{ll}
 w=3r+d & (r\ge1,\quad d=2,4,6,\ldots),\\
 w=3r   & (r=1\text{ or }r\ge4)
 \end{array}                                                     \tag{3}
$$
there is a depth-graded **motivic** Lie element $F$ with $L_F\ne0$.
For positive excess it is enough to start with one of only nine
short words and repeat the *same* operation $(\,\cdot\,,O)$.
See [initial strip](initial.md) for the full proof and the signs.
This suffices for a simultaneous family of spin coefficients in
[the transfer theorem](../pathlength/transfer.md). At $d=0$ the
fourth paper already gave existence for $r\ge4$ by a different method,
and the fixed combination in the fifth paper treated $d=2$.

This does **not** say that $L_{\operatorname{ad}_A^{r-1}B}$ is
always nonzero. The new word at depth $s+9$ involves $E$, even if
the starting word has only depth-one letters. Nor do we assert that
there are no classes below $w=3r$. The proof applies without such a
vanishing assertion.

## 2. Normalization and the first variation

Let $T=e_0$, $U=e_1$, $\partial V=[V,T]$. In the associative word
in gap letters $\partial^jU$, interpret each letter as the next gap
to the power $j$. Ordinary brackets are commutators. Use
$$
 D_H T=0,\quad D_H U=[H,U],\qquad
 \{G,H\}=D_G H-D_H G+[H,G].                                   \tag{4}
$$
For $G$ of depth $s$, put $A_i+x A_i(s+1-A_i)=i$ with $A_i(0)=i$,
and $L_G=[x^{s-1}]P_G(A_1,\ldots,A_s)$ for $A_0=0$. The polynomial
$P_G$ is in the cumulative variables, so that the gap variables are
their consecutive differences. For instance $\sigma_{3+d}=\partial^{2+d}U$
in this grading, with $L_{\sigma_{3+d}}=1$.

In the same convention define $E$ by
$$
 P_E=\sum_{\rm cyc}
   \{uv(v^2-u^2)^3-(a-b)cu(c-u)^2(c+u)^3\}.                     \tag{5}
$$
In (5) cycle $(a,b,l,j,e)$ through the rotations of $(0,y_1,y_2,y_3,y_4)$
and use $u=e-j$, $v=l-b$, $c=l-j$. This fixes the sign by
$[y_3 y_4^7]P_E=1$.
See [Brown, (8.5) and Example 8.4](https://arxiv.org/pdf/1301.3053#page=24)
for the exceptional element up to sign and the one-dimensional
motivic case in weight 12. We do **not** use a motivicity assertion
for all exceptional elements.

Let $y(t)=(1-\sqrt{1-4t})/2$, $v=y'$, $p$ the shift by $\lambda$,
and represent $T$ by multiplication by $y(t)/\lambda$. Work first
with $U=p$. Then at $t=0$ the grid for the gaps is
$Y_i=y(i\lambda)/\lambda$. Indeed $\partial$ multiplies a term
of frequency $n$ by $(y(t+n\lambda)-y(t))/\lambda$.
To relate the two grids, $A_i=Y_i/(1+(s+1)x)$ with
$\lambda=x/(1+(s+1)x)^2$. Thus the first possible coefficient,
of order $s-1$, is identical.

Here is the symbol calculation justifying the order and the
variation. More generally allow sums of inputs $v^{4n-4+q}p^n$
with scalar amplitudes. The two leading rules are
$$
 \partial(v^{4m+a}p^m)\ \leadsto\ m v^{4m+a+1}p^m,\qquad
 [v^{4m+a}p^m,v^{4n+b}p^n]\ \leadsto\
  (mb-na)v^{4(m+n)+a+b+2}p^{m+n}.                            \tag{6}
$$
The second rule removes one factor $2\lambda$. In fact the two
translations cancel at order zero, and $v'=2v^3$. These rules still
compute the indicated coefficient when it is zero. Every homogeneous
Lie word of positive depth can be written using just the gap
letters: induct on ordinary brackets, using Jacobi to distribute a
bracket with $T$. There are $s-1$ brackets of gap letters, so that
the leading rule uses the coefficient of $(2\lambda)^{s-1}$.
Its frequency is the sum $m$ of the input frequencies. Its remaining
power of $v$ is $4m+d-2+\sum q_i$, since the sum of letter exponents
is $w-s$. This proves the asserted minimum order.

Set all inputs to $p$ and write the coefficient for $G$ as
$f_G v^{4s+d-2}p^s$. Thus $f_G=2^{1-s}L_G$.
Let $J(s,d)$ be the scalar coefficient linear in $\eta$ in the
leading rule for $O$ at
$$
                 U=p+\eta v^{4s+d}p^{s+1}.                    \tag{7}
$$
The exponent in (7) is important: $[G,U]$ at $U=p$ has leading
term at $(2\lambda)^s$ given by
$-(4s+d-2)f_G v^{4s+d}p^{s+1}$. Replacing one $U$ at a time
in $O$ computes $D_GO$. Higher terms of the inserted letter cannot
enter, since (6) still costs one power of $\lambda$ for each
ordinary bracket of gap letters of $O$. Thus
$$
           f_{D_G O}=-(4s+d-2)f_G J(s,d).                      \tag{8}
$$
By the same rule, $f_{D_O G}$ and $f_{[O,G]}$ both vanish when
$f_O=0$. Vanishing holds as a function of $t$ at leading order,
because there is just the one monomial of frequency 9 and the
fixed offset. This last point would fail for a general linear
combination in different bidegrees.

## 3. Finite polynomial calculation

The calculation to be verified consists exactly of
$$
 \begin{split}
 f_X&=-72109583224012800, \qquad f_Y=-29505266243174400,\\
 \gcd(|f_X|,|f_Y|)&=2457600,\\
 J(s,d)&=-288\,s(s+10)P(s,d).                                 \tag{9}
 \end{split}
$$
The first two values give $f_O=0$ by (1). Combining (4), (8), (9)
gives (2), with $288\cdot 2^9=147456$ to restore the normalization.

For reproducibility, here is an exact algorithm independent of rule
(6) for (9). Keep arrays of length nine, representing polynomials
modulo $\lambda^9$. The entries for $Y_l$ are
$\binom{2i}{i}l^{i+1}/(i+1)$ for $i=0,\ldots,8$. Starting with
an ordered list $t=(t_0,\ldots,t_m)$ of grid indices, use the
squared gap for $A$ and (5) on the selected $Y$'s for $E$.
For $D_H K$ with $H$ of depth $n$ and $K$ of depth $m-n$, take
the sum for $i=0,\ldots,m-n-1$ of
$$
 \left(H(t_i,\ldots,t_{i+n})-H(t_{i+1},\ldots,t_{i+n+1})\right)
 K(t_0,\ldots,t_i,t_{i+n+1},\ldots,t_m).
$$
This follows by replacing the next gap letter in $K$ by
$\partial^j[H,U]$. The total gap of that segment supplies power $j$.
An ordinary product just splits the list at the common endpoint.
Thus (4) determines everything. On the unmarked list $0,\ldots,9$
the coefficient of $\lambda^8$ divided by $2^8$ gives $f_X,f_Y$.

For (7) and each $i=0,\ldots,8$ replace the list by
$t_l=l+s\mathbf1_{l>i}$. Multiply the computed $O$ by
$(1-4i\lambda)^{-(4s+d)/2}$, sum the nine results and divide the
coefficient of $\lambda^8$ by $2^8$. Indeed every associative
word on nine gap letters has the same ordered shifts for a given
marked slot $i$. The marked factor is evaluated at $t=i\lambda$.
Take $s=0,\ldots,26$ and $d=0,\ldots,8$. These 243 samples determine
the entire bivariate polynomial. The sum of gap powers is 18.
At order $j$ each gap power of exponent $a$ has degree at most $a+j$
in $s$. The marked factor at order $j$ has total degree at most $j$
in $(s,d)$. Thus $\deg_s\le26,\ \deg_d\le8$. No bound on the size
of either input is implicit here.

[grid.py](grid.py) implements these steps using only Python integers
and binomial coefficients. Successive forward differences at zero
divided by the corresponding factorial recover the coefficients in the
falling-factorial basis. Division is checked at each step. It verifies
(9) and obtains 116 nonzero coefficients in $P$, of bidegree $(16,8)$.
[The output](grid.txt) gives additional checks.
[symbol.py](symbol.py) uses (6) directly with multiset coefficients
and a symbolic marked letter. It obtains the same 116 coefficients
without interpolation. The two methods share only the final output
format and a redundant sign check. The second expands (5) in gaps,
uses the length-four Dynkin formula and verifies that expansion over
the rationals. See [the result](symbol.txt).

The remaining sign check is small. For every coefficient $p_{ij}$
of $P$, use the binomial theorem to translate $s$ by 3:
$$
            q_{ij}=\sum_{l\ge i} \binom li 3^{l-i}p_{lj}.
$$
There are 117 nonzero $q_{ij}$, all positive, with
$$
 \min_{q_{ij}\ne0}q_{ij}=6289055474767,\qquad
 q_{00}=343146757764313923624950759424.
$$
For $s=1,2$, both $P(s,d+2)$ have all nine coefficients positive,
and $P(s,0)<0$. This completes the sign proof in the theorem.

## 4. What this does to lost information

At each bidegree the linear form $L$ has at most a one-dimensional
image. In the range of the theorem right bracketing with $O$ maps its
kernel into the next kernel and induces an isomorphism on the images
whenever they are nonzero. Conversely, $O$ itself lies in the kernel
but $\{B,O\}$ does not. Thus the direct sum of these kernels is **not**
an Ihara ideal. A test discarded before bracketing can change the
equal-weight answer after bracketing. This is why the order of a
vanishing test and a Lie operation matters here.

This result addresses propagation of one scalar observation. It
does not give injectivity of right bracketing on whole Lie spaces,
and a zero of a specified word stays zero under (2).
