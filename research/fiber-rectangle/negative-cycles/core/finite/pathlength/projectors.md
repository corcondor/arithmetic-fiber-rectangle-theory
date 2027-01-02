# A spectral decomposition over the integers

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
This is a calculation for the endpoint reduction, prompted by the
spectrum and information loss questions in the
[rectangle project](../rectangleperiods/README.md). The operators
below are not the terminal-weight shift with eigenvalues $j^2$.

## 1. Partition matrices

In [ordinary.md](ordinary.md) hold a mask of zeros fixed and append
a marker to the $d$ nonzero positions. Write $\pi\le\sigma$ if $\sigma$
is a refinement of $\pi$. Use $k(\pi)=|\pi|-1$ free blocks. For a
positive integer $N$, the map $x=u^N$ lifts each nonzero occurrence
independently to $N$ roots, keeping the marker at 1. The transition
matrix, with rows indexed by parent patterns, is
$$
    D_N(\pi,\sigma)=
    \begin{cases}
     \displaystyle\frac1N\prod_{B\in\pi} (N)_{\underline{b_B}},
                                      &\pi\le\sigma,\\
     0,&\text{otherwise}.
    \end{cases}
$$
Here $b_B$ counts child blocks in $B$ and
$(X)_{\underline b}=X(X-1)\cdots(X-b+1)$. The division removes
the choice of the marker's root. Its own block contributes
$(N-1)_{\underline{b_B-1}}$. Every entry is in $\mathbb Z[N]$.
The diagonal entry is $N^{k(\pi)}$.

Let $U_{\pi,\sigma}=\mathbf 1_{\pi\le\sigma}$ be the incidence
matrix with diagonal ones, in any linear extension of this order.
Then
$$
 \boxed{\quad D_X U=U\,\operatorname{diag}(X^{k(\sigma)}).\quad}
 \tag{1}
$$
Indeed the $(\pi,\sigma)$ entry on the left counts assignments to
the blocks of $\sigma$ respecting the parent and marker but **allowing**
blocks from the same parent to have equal labels. If $\pi\le\sigma$
there are $N^{k(\sigma)}$ assignments. The kernels of those assignments
are precisely the intermediate partitions on the left. Equality at
all positive integers gives the polynomial identity. In particular
$D_XD_Y=D_{XY}$ and $U^{-1}$ is integral Möbius inversion. The
columns in (1) give an integer eigenbasis even at a prime where
several eigenvalues coincide.

The polynomial projectors $P_j=[X^j]D_X$ are pairwise orthogonal
idempotents, sum to the identity, and have ranks
$\left\{\begin{smallmatrix}d+1\\j+1\end{smallmatrix}\right\}$,
the Stirling numbers of the second kind. They act on **equality
patterns**, irrespective of the weight of the zero runs. This is
one source of Stirling numbers in the analysis that needs no
congruence condition on an outer Lie weight.

## 2. Inversion, information loss and prime-adic precision

Put $F_\pi=I(A_\pi)$ for the canonical words, $z=w-d$. Define
$E_N$ by the endpoint correction in (4) of [ordinary.md](ordinary.md)
with $\log N$ in place of $\log2$, **minus** $N^z$ times the sum
over lifts of their changes from canonical representatives. For
$N>2$ use the [algebraic-pole version](integral.md). Then
$$
             E_N=(N^z D_N-I)F .
$$
The entries of $E_N$ are lower-length values times ordinary
integrals. For $z>0$ and $N\ge2$ the solution is
$$
 F=\sum_{j=0}^d \frac{P_j E_N}{N^{z+j}-1}.
 \tag{2}
$$
When $z=0$ the pattern with no free block is known (a pure 1 word
for $w>0$). Remove that row and column before solving. Equation
(1) still holds on the remaining block because all matrices are
upper triangular and the removed row and column come first. In
this formula use only $1\le j\le d$ and the restricted matrices.
The constant mode in the full projector decomposition need not be
the value at the one-block pattern. The discarded equation is a
consistency check. Supply the empty word separately.

For the original MZV row with $z>0$ one can read (2) without any
matrix operations. The entry of $P_j$ in that row and column
$\sigma$ is the coefficient of $X^j$ in
$(X-1)_{\underline{k(\sigma)}}$. Thus patterns with the same number
of free blocks enter via **their sum**. With $N=2$, the integer
divisors of the last step are all odd. They depend on $z$ and $k$,
not on a count of all longer words.

Over $\mathbb Z_p$ the losses in the differencing map have an
exact description. With $\ell_j=\nu_p(N^{z+j}-1)$ in the retained
modes, the elementary divisors are $p^{\ell_j}$ with multiplicities
$\left\{\begin{smallmatrix}d+1\\j+1\end{smallmatrix}\right\}$.
In particular the kernel modulo $p^s$ has size
$$
 p^{\sum_j \min(s,\ell_j)
       \left\{\begin{smallmatrix}d+1\\j+1\end{smallmatrix}\right\}}.
$$
This follows directly from the two integral unimodular changes of
basis. For $p\mid N$ there is no loss at any precision. With $N=2$
and odd $p$ only $j$ with $\operatorname{ord}_p(2)\mid z+j$
lose a digit. At such a $j$ the exact loss is
$\nu_p(2^{\operatorname{ord}_p(2)}-1)+\nu_p(z+j)$ by the usual
odd-prime binomial lifting formula. These are statements about the
integer **matrix** acting on arbitrary coefficient vectors. They do
not define a reduction modulo $p$ of a complex period.

For $\zeta(5,3)$ we have $z=6,d=2$. The diagonal of the difference
operator for $N=2$ consists of 63 once, 127 three times, 255 once.
Thus at 2 every observation is retained. At 3 the kernel modulo
$3^s$ has size $3^{\min(s,2)+\min(s,1)}$. In particular it has
order 27 for all $s\ge2$. Taking $N=3$ removes that loss.

## 3. Two power maps suffice to avoid all integer denominators

Consider the finite positive set of exponents $J=\{z+j\}$ retained
in (2), and put $M=\operatorname{lcm}_{a\in J}(2^a-1)$.
If $M=1$ only the square map is needed. Otherwise, for $a=z+j$,
$$
 \frac{M^a}{2^a-1}\,(2^a-1) - (M^a-1)=1.
$$
Consequently
$$
 F=\sum_{j}\left(\frac{M^{z+j}}{2^{z+j}-1}P_j E_2-P_j E_M\right).
 \tag{3}
$$
All entries of this operator are integers. It is a finite construction,
not a recommendation for efficient numerical evaluation. One may also
work separately in each mode, with its own smaller second power.
The trade-off is explicit: a single rational-pole alphabet costs
odd denominators here, while integral coefficients can use more
algebraic poles. There is no lower bound here on the number of
ordinary paths for integral recovery.
