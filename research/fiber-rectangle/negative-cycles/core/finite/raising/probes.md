# How many brackets can recover a zero at equal weights?

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed supplement to [raising by nine](operation.md).
Shibahara asked how much information survives equal-weight addition
and whether more tests can recover the loss. AI derived this criterion.
It is a statement about algebraic observations, not the complexity of
estimating a small physical gap.

## 1. The exact criterion

Use $r$ for the depth of the target $F$, $w$ for its weight and
$d=w-3r$ for its excess. All spaces are over $\mathbb Q$. A probe
chooses a homogeneous depth-graded motivic Lie element $G$ and acts by
$F\mapsto\{G,F\}$. After finitely many probes read the old scalar $L$.
Zero probes means $L_F$. Let $\kappa(F)$ be the fewest probes giving
a nonzero answer, or infinity if there are none. The probes may have
arbitrarily high weights. In fact a bounded list will suffice.

Represent $U$ by a finite formal linear combination of modes
$$
 b_{n,q}=v^{4n-4+q}p^n,\quad n\ge1,\quad q\in\mathbb Z,
 \qquad e=b_{1,0}.
$$
Apply the two leading rules [(6)](operation.md) on this input to
define the homogeneous polynomial map $\mathcal S_F(U)$ of degree
$r$. This is the coefficient after removing $(2\lambda)^{r-1}$.
Its value on $e$ has scalar $f_F=2^{1-r}L_F$.
Write $\nu_e(\mathcal S_F)$ for the first nonzero homogeneous degree
in $\mathcal S_F(e+V)$ as a polynomial in $V$, and set it to infinity
for the zero map on all finite inputs.

**Theorem.**
$$
 \boxed{\quad\kappa(F)=\nu_e(\mathcal S_F)
       \in\{0,1,\ldots,r-1\}\cup\{\infty\}.\quad}             \tag{1}
$$
If finite, this minimum can be achieved using only the probes from
[the nine starting words](initial.md) with depths $1\le s\le w$
and excesses $2,4,\ldots,2r$. Thus the complete decision whether
any nested Lie test detects $F$ admits a **finite** test. No
conjecture on the nonvanishing of a chosen single bracket is used.

In particular the largest bigraded Ihara ideal annihilated by the
linear form in each bidegree is precisely
$$
                    \mathcal K_1=\{F:\mathcal S_F\equiv0\}.
$$
The subscript 1 counts the first vanishing order of the deformation
in [higher terms](orders.md). The element $O$ of (1) in the operation
proof satisfies $\kappa(O)=1$. In contrast, in high weights almost
all dimensions are in $\mathcal K_1$. See [counting](dimension.md).
These are two different sources of a zero scalar.

## 2. Why the first variation gives an exact minimum

Use $[\, ,\,]_0$ for the commutator rule with one factor $2\lambda$
removed. For arbitrary finite $U$ let
$V_G(U)=[\mathcal S_G(U),U]_0$. Inserting a letter as in
[(8)](operation.md) gives
$$
 \mathcal S_{\{G,F\}}=
 d\mathcal S_F[V_G]-d\mathcal S_G[V_F]+[\mathcal S_F,\mathcal S_G]_0 .
                                                               \tag{2}
$$
Derivatives are ordinary polynomial derivatives with respect to
amplitudes. The identity includes inputs with additional exponents.
It proves ideal closure at once. At the pure input
$$
   V_G(e)=-(4s+d_G-2) f_G\, b_{s+1,d_G}
$$
if $G$ has depth $s$ and excess $d_G$.

Suppose $\nu_e(\mathcal S_F)=k>0$. In (2) only the first term
can lower the order, and only by one. For *any* sequence of $k$
probes $G_1,\ldots,G_k$ with $F_0=F$ and $F_i=\{G_i,F_{i-1}\}$,
$$
 \mathcal S_{F_k}(e)
   =d^k\mathcal S_F(e)[V_{G_1}(e),\ldots,V_{G_k}(e)].           \tag{3}
$$
To see this, retain only degree $k-1$ after the first step, then
$k-2$ and so on. Each time a derivative of a probe field is used,
the original vanishing order cannot drop enough. This works also
if an intermediate directional derivative is zero. It proves the
lower bound and shows that at the *first possible* test the order
of these probes does not matter. Later tests can depend on order.

## 3. Which directions can be used

Polarize by inserting $r$ independent labelled modes, keeping the
coefficient of the product of the $r$ amplitudes. It is one output
monomial of frequency $\sum n_i$ and offset $d-2+\sum q_i$, times a
polynomial $P_F^{\rm pol}(\mathbf n,\mathbf q)$ symmetric under
simultaneous permutation of the pairs. Indeed a letter of exponent
$a$ contributes $n_i^a$ with offset $q_i-4+a$. Every ordinary
commutator multiplies by the frequency of one block times the
offset of the other, minus its reverse. Consequently
$$
 \deg_{\mathbf n}P_F^{\rm pol}=w-1\text{ (homogeneous if nonzero)},
 \qquad\deg_{\mathbf q} P_F^{\rm pol}\le r-1 .
$$
The polynomial is unchanged by $q_i\mapsto q_i+c n_i$ simultaneously.
Each block's offset increases by $c$ times its frequency, which
cancels in the next determinant.

If this polynomial is nonzero, its restriction to $(n_1,q_1)=(1,0)$
is nonzero. On the dense set $n_1\ne0$ first translate the offsets
as just described and then rescale the frequencies by $1/n_1$.
This proves $k\le r-1$: the $(r-1)$-st derivative at $e$ is the
polarization with one mode fixed at $e$. For $r=1$ it is simply the
value at $e$. The converse, that zero polarization forces the map
to vanish, uses characteristic zero.

At the least degree $k$, insert $r-k$ copies of $e$ in the
polarization and leave $k$ arguments free. This gives the $k$-th
derivative times $(r-k)!$. A nonzero polynomial with the stated
degree bounds cannot vanish on the entire Cartesian product
$$
      n_i\in\{2,3,\ldots,w+1\},\qquad
      q_i\in\{2,4,\ldots,2r\}.
$$
Each required direction occurs up to a nonzero scalar in (3) by
the [raising theorem](operation.md), taking $s_i=n_i-1$ and
$d_{G_i}=q_i$. This gives a nonzero scalar and proves (1).
At $\kappa=0$ no interpolation is needed. Finally an ideal
annihilated in every bidegree has all its iterated probes zero.
This proves maximality. The assertion does not depend on any
choice of lift of a depth-graded class.
