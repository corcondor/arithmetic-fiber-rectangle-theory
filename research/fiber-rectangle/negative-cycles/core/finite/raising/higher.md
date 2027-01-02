# The original quadratic grid alone, with extra Lie tests

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027.
Research draft. The motivation is Shibahara's question about
preserving equal weights. AI derived the filtration and the
finite interpolation on one grid.

It is possible to give up the ability to set the independent modes of
[the selector theorem](orders.md) directly. Keep the quadratic grid,
vary the *Lie operation* on the target and read more Taylor coefficients.
The bound must then refer to order **relative to depth**, since each
probe changes the depth. Throughout, $F$ is a homogeneous target of
weight $w$, depth $r\ge1$. Let
$$
 b_j(H)=[x^{R-1+2j}]P_H(A_1,\ldots,A_R),
 \qquad A_i+xA_i(R+1-A_i)=i,\qquad R=\operatorname{depth}(H).
$$
Thus $b_0(H)=L_H$. The notation $b_j(H)$ here is a Taylor
coefficient, distinct from counts of negative cycles.

## A complete finite test

Let $\mathcal K_j$ be the ideals in [§3 of the order proof](orders.md).
For $j\ge0$ and $F\in\mathcal K_j$ we have
$$
 F\in\mathcal K_{j+1}\quad\Longleftrightarrow\quad
 b_j(\operatorname{ad}_{G_k}\cdots\operatorname{ad}_{G_1}F)=0
 \text{ for the entire finite list below}.                      \tag{1}
$$
Use $0\le k\le r-1$, and independently at each step use a
[constructed probe](initial.md) of depth $s=1,\ldots,w+2j$ and
excess $2,4,\ldots,2(r+2j)$. The forward implication even allows
**arbitrary** depth-graded Lie probes.

Consequently the combined linear observations for $0\le j\le J_r$,
where
$$
                 J_r=\left\lfloor\frac{(r-1)(r-2)}4\right\rfloor ,
$$
have zero common kernel. They suffice for exact reconstruction of
the gap polynomial on the original quadratic grid. Indeed apply
(1) to the difference of two proposed answers, beginning with
$\mathcal K_0$. Through this last $j$ the centered coefficients
of the selector theorem determine every ordering. The gap
polynomial has finitely many unknowns. Evaluating the linear
tests in an ordinary Lie basis and solving the full-column-rank
system gives one implementation. The argument works for any
ordinary Lie polynomial in the letters $\partial^i U$ of the
indicated degree and depth. The auxiliary probes can all be
chosen motivic even in this more general setting.

The first level $j$ at which *any* nested test can give a nonzero
answer is exactly the first $j$ with $F\notin\mathcal K_{j+1}$.
At that level the **minimum number of probes** is the vanishing
order at the unit input of the symbol defined below.
There is no implied bound of $r-1$ on the *sum of the depths* of
the probes. This result concerns the deformed coefficient at
relative order $2j$, not the persistence of nonzero $L$.

## Proof

### 1. The higher symbol

Fix $F\in\mathcal K_j$ and put $\ell=r-1+2j$.
In the representation $T=y(t)/\lambda$,
$y(t)=(1-\sqrt{1-4t})/2$, $v=y'$, take the coefficient of
$(2\lambda)^\ell$ at an arbitrary finite mode input $U$. Call
the resulting map $\mathcal S_{F,j}$. Its restriction to
$U=p$ has scalar $b_j(F)/2^\ell$: lower coefficients vanish,
so neither $\lambda=x/(1+(r+1)x)^2$ nor the factor
$(1+(r+1)x)^{-(w-r)}$ changes this first coefficient.

Here is a careful justification that lower coefficients vanish and
that the order-$\ell$ test loses no directions from the universal
symbol. Change coordinate to $u=y(t)$. A mode $a(t)p^n$ becomes
the normal symbol
$$
 a(t)\exp\!\left(\eta\,\frac{y(t+n\lambda)-y(t)}{\lambda}\right)
 \quad (t=y^{-1}(u)).
$$
Multiplying two such expressions with the normal product gives
exactly the mode composition rule by Taylor translation of the
second factor. The same identity works for any formal amplitude
$a$ with no negative powers, and the action of $T$ is the flat one.
Thus all orders below $\ell$ vanish by universality. At order
$\ell$ only the **constant** part of each transformed input can
matter, namely $a(t)\exp(nv(t)\eta)$. Similarly, just the leading
coordinate change acts on the output since all lower terms are
zero. The substitution $(t,\xi)\leftrightarrow(u,\eta)$ with
$\xi=v(t)\eta$ is invertible and the modes span arbitrary finite
jets, as in [the leading case](orders.md). Hence
$$
 \mathcal S_{F,j}\equiv0
 \quad\Longleftrightarrow\quad[\lambda^\ell]\Psi_F=0
 \quad\Longleftrightarrow\quad F\in\mathcal K_{j+1}.
$$
For the last equivalence use centered parity.

### 2. Frequency and offset

For this paragraph write the modes as $v^{a_i}p^{n_i}$, with
$a_i$ treated independently of $n_i$. Polarize with $r$ labelled
slots. Set $N=\sum n_i$. The output has frequency $N$ and factor
$v^{\sum a_i+w-r+2\ell}$. Indeed for a slot starting after frequency
$h$ use the two series
$$
 v(t+h\lambda)^{a_i}
 =v(t)^{a_i}(1-4h\lambda v(t)^2)^{-a_i/2},\qquad
 \frac{y(t+(h+n_i)\lambda)-y(t+h\lambda)}{\lambda}.
$$
The second series at index $b$ contributes a constant times
$((h+n_i)^{b+1}-h^{b+1})v(t)^{2b+1}$. The first contributes a
degree-$b$ polynomial in $a_i$ times $h^b v(t)^{a_i+2b}$.
Thus, after removing the output mode, the coefficient polynomial
is homogeneous of degree $w-r+\ell=w-1+2j$ in the frequencies and
degree at most $\ell$ in the exponents $a_i$.

This polynomial is unchanged by the shear $a_i\mapsto a_i+c n_i$.
Conjugate all shifts by multiplication, on the left by
$\exp(-\varphi(t)/\lambda)$ and on the right by its inverse, with
$\varphi'=c\log v$. Only the analytic difference quotient appears
in the induced automorphism: a mode of frequency $n$ acquires
$\exp((\varphi(t+n\lambda)-\varphi(t))/\lambda)=v^{cn}+O(\lambda)$.
$T$ is fixed. Higher changes to the input cannot affect the first
possible coefficient. The output acquires exactly $v^{cN}$,
proving the shear assertion. Equivalently one can define the
automorphism by these quotients without introducing either of
the two singular multipliers.

If the symbol is nonzero one can fix one slot at $(n_1,a_1)=(1,0)$
without making it identically zero, by the shear and homogeneity
on $n_1\ne0$. Therefore the order of vanishing at the unit mode is
at most $r-1$.

### 3. Differentiating by a probe

For $G$ a depth-$s$ probe the order calculation in
[(2) of the probe theorem](probes.md) becomes
$$
 \mathcal S_{\{G,F\},j}=
 d\mathcal S_{F,j}[V_G]-
 d\mathcal S_{G,0}[[\mathcal S_{F,j},U]_0]+
              [\mathcal S_{F,j},\mathcal S_{G,0}]_0 .          \tag{2}
$$
In the first term $D_G U$ begins at power $s$, in the second
$D_F U$ begins at $\ell+1$, and the last commutator costs one
power. They all use the same $s+\ell$ factors of $2\lambda$.
The new output is again a finite sum of modes. At $U=p$,
$V_G$ is a nonzero multiple of the direction
$(n,a)=(s+1,4s+d_G)$ for the specified probes.

Exactly as at level zero, only the first term in (2) can lower
vanishing order, by one. At the minimum possible step count the
result is a polarized derivative evaluated on those directions.
The finite choices suffice: **first** fix each frequency and
interpolate each $a$ on its $\ell+1$ choices. Then interpolate in
each independent $n$ on $w+2j$ choices. Although the available
exponents depend on $n$, this order of interpolation preserves the
degree bounds just proved. This gives a nonzero evaluation whenever
the symbol is nonzero, completing (1).

## Limits

The statement rules out a *joint* cancellation for a finite family
of added tests. It leaves completely open whether the one unaltered
scalar for $\operatorname{ad}_A^{r-1}B$ ever vanishes. Nor does the
coefficient of a shifted power by itself assert a nonzero physical
term at order $r+2j$. The spin transfer in
[the associated note](../pathlength/transfer.md) uses level zero only.
