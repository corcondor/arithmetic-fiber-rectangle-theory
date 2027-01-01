# How many extra spin measurements remove an equal-weight collision?

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 1 January 2027.
Shibahara's questions concern the information discarded at equal
weights, spin correlations and extra tests. The construction and
checks below are AI contributions. This is an unrefereed argument.
Use the normalization, marked-variable identities (2)–(3), and
specified lift of [the marked-spin manuscript](../rectangleperiods/marked/audit.md).
No new assertion about the remainder of that asymptotic expansion
is needed here.

## 1. Square matrix with an exact determinant valuation

Let $m\ge3$ be arbitrary, $r=m-1$, $k=\lfloor m/2\rfloor$.
Choose any $n\ge1$. Set
$$
 S=4\cdot 2^{\nu_2(k)},\quad P=S(n-1)+2,\quad
 p_j=P+4j\quad(0\le j<n),\quad u=\lceil m/2\rceil.
$$
Take any $D>mp_{n-1}$ satisfying
$$
 2^{\max(2,\lfloor\log_2m\rfloor)}\ \mid\ D+2r.
$$
Put $h=D+2m$, $w=D+m$, $q_j=D-rp_j$,
$H_j=\operatorname{ad}_{\sigma_{p_j+1}}^r\sigma_{q_j+1}$.
Thus all $H_j$ have the **same** weight $w$ and depth $m$. They
are linearly independent by [the binary ordering](ordered.md).
Let $N_m=2^{2m-1}(h-2)m!$. For the given projection put
$$
 Q_j(t)=\frac1{h!}\Pi_{H_j}\mathbb E
       (t X_1+X_2+\cdots+X_{m+1})^h.
$$
We give an exact test of an unknown rational linear combination of
these brackets. In the following matrix each row corresponds to a
bracket. The first column measures equal weights, and the others
are coefficients of the polynomial in one marked variable:
$$
  A_{j0}=Q_j(1)/N_m,\qquad
  A_{ji}=[t^{u+Si}]Q_j(t)/N_m\quad(1\le i<n).
$$
In particular, the $i$th new measurement uses the moment with powers
$u+Si$ on $X_1$ and $h-u-Si$ on the **sum** of the remaining variables,
divided by the corresponding two factorials.

**Theorem.** $A$ is integral and
$$
 \boxed{\nu_2(\det A)=r-\nu_2(m).}                         \tag{1}
$$
The loss at equal weights is exactly $n-1$ rational dimensions.
Exactly $n-1$ further scalar linear observations suffice, the least
possible number. In particular a nonzero element of this kernel
has a nonzero polynomial with a root of multiplicity at least two
at $1$. This supplies genuine superpositions of the original Lie
elements. There is no change to the generating recursion.

**Proof.** By the cited identities, $Q_j(t)/N_m=t^2V_j(t)$ with
$V_j$ integral and $V_j(1)=(-1)^{m+1}L_{H_j}/4^r$.
The [row theorem](../rectangleperiods/rows/README.md) gives
$\nu_2(A_{j0})=r-\nu_2(m)$ on **every** row. Divide just this column
by that power of two. It reduces to all ones.

Now work in $\mathbb F_2[[t]]$ and suppress $j$ in $p,q$.
We have $p\equiv2,\ q\equiv0\bmod4$, $q>p\ge P$. Set
$$
 E=(t^p+t)((1+t)^p+1+t)+t(t+1),\qquad
 J=(t^p+t)(1+t)^q+t^{q+1}+t^p .
$$
Then $E/t\equiv(1+t)^p$ and $J/t\equiv(1+t)^q$ modulo $t^P$.
For example the extra term of $E/t$ is
$t^{p-1}((1+t)^p+1+t)$, with zero constant in the second factor.
The marked formula gives
$$
 t^{-u}Q_j(t)/N_m=
 \begin{cases}
 (E/t)^k(1+t^q)/(1+t),&m=2k+1,\\
 (E/t)^{k-1}(J/t),&m=2k.
 \end{cases}
$$
Thus up to and including degree $S(n-1)$ these rows are
$B(t)U(t)^j$ with $B(0)=1$, where
$$
 \begin{array}{c|cc}
       &B(t)&U(t)\\\hline
 2k+1 &(1+t)^{kP-1}&(1+t)^{4k}\\
 2k   &(1+t)^{D-kP}&(1+t)^{-4k}.
 \end{array}
$$
The missing constant column is precisely the reduced first column.
Replace row $j$ by its $j$th forward difference at zero, using rows
$0,\ldots,j$. This lower unitriangular operation replaces $U^j$
by $(U-1)^j$. By Frobenius, $\operatorname{ord}_t(U-1)=S$ and its
first coefficient is one. At degrees $0,S,\ldots,S(n-1)$ we have
an upper triangular matrix with unit diagonal. This proves (1).

Finally $(m+1)Q_j'(1)=hQ_j(1)$ by symmetry and homogeneity, so both
values vanish on the same kernel. The determinant excludes the zero
polynomial on any nonzero vector. The lower bound on the number of
extra observations follows by dimension. The statement concerns
recovery in characteristic zero. For a binary computation the
exact first-column scaling matters.

**Only point evaluations available?** There exist $n-1$ distinct
integers in $2,\ldots,D-1$ which, together with $1$, also separate
the brackets. Indeed $V_j$ have degree at most $D-2$, and a
polynomial vanishing on $1,\ldots,D-1$ is zero. Keep the first
column and extend greedily by rational elimination. This corollary
does not prescribe the determinant valuation in (1).

## 2. Joint separation with the ordered product

Choose any additional $\ell\ge0$ distinct even numbers $d$
satisfying
$$
 d\equiv2\pmod4,\qquad r(d-p_{n-1})\ge d,\qquad md<D .
$$
One may choose these first and then increase $D$ in the specified
progression. Add the corresponding rows $H_d$ and one column
$-C_d$ for each such $d$, with the notation of
[the ordered matrix](ordered.md). The upper right block vanishes
by (2) there. The lower right block has odd determinant by binary
ordering. Thus the enlarged matrix still has valuation (1).

For example take $m=3$, $p=6,10$, $D=68$, $h=74$, $d=22$.
The three outer and terminal weight pairs are $(7,57)$, $(11,49)$,
$(23,25)$. Use equal spin weights, the coefficient of $t^6$, and
the negative ordered coefficient with letters of weights $23,25$.
The last column is $(0,0,275)^t$. The upper left determinant divided
by four is odd. The whole test is nonsingular in weight $71$.
Without the ordered column $D=32$ and $h=38$ already work for the
first two pairs.

**Arithmetic corollary.** On each of the first $n$ spin columns
take the **full** $[N^{-m}]$ coefficient of the corresponding
normalized moment, before applying the motivic Lie functional. For
example the first is
$$
 [N^{-m}]\frac{\mathbb E(X_1+\cdots+X_{m+1})^h}{N_m h!}.
$$
The $n+\ell$ numbers, lifted as prescribed, are jointly algebraically
independent over the field of single motivic zetas with algebraic
coefficients. One can take the union of one such choice for each
distinct $(m,D)$.

Here are the conditions in this deduction. Use the
[fixed-order depth bound](../third/depth.md), the
[marked endpoint computation](../rectangleperiods/marked/audit.md)
and its spin normalization. For the specified moments the depth
modulo products is at most $m$, and the tests of that depth on the
pure degree-$h$ moment are supported at $w=h-m$. More explicitly,
on a test of weight $w'$ the two endpoint differences have gap degree
$w'-m$, or $w'-m-1$ after the division by the total frequency.
The common initial factor has degree $m+1$, and symmetrization
starts at order $m$ in $z/N$. Thus the total degree is $w'+m$.
All statements pass to coefficients of $t$ by linearity. On the
ordered columns the depth bound follows directly from grouping
equal indices and the support by homogeneity in weight. In a finite
relation modulo products, choose maximal depth, then test each
weight separately. The block computation eliminates all the top
terms, and one descends. Apply the polynomial-algebra argument
of [the prior note, §§3–4](../squareprobe/periods.md), including
the single-zeta variables and subtracting constants first.

For the actual numbers, the same conclusion over
$\overline{\mathbb Q}(\pi,\zeta(3),\zeta(5),\ldots)$ uses the
Hoffman independence input H. With S as well, every nonconstant
rational function of finitely many such numbers over the real
part of this field has irrationality exponent two, as explained in
[the period note](../crossings/periods.md). The use of the external
inputs is separate from the integer proof of (1). In particular
the integers in the test matrix are coordinates of periods. They
are not themselves the periods or the finite-size splitting energies.

## 3. Checks and limits

[spinbasis.py](spinbasis.py) uses direct integer symbols,
an independent gap-grid check in the smaller depths, the scalar
recurrence, and the binary product separately. It checks the
examples in [spinbasis.txt](spinbasis.txt) and 490 binary matrices.
The population of depth-$m$ observations can be made arbitrarily
large at fixed $m$ by increasing the common weight. The theorem
does not prove that every fixed list at every common weight has
the same property, or that the single scalar for $(3,5)$ cannot
vanish. In particular the $n>1$ construction has $p_0>2$.
