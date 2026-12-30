# Two polynomial coefficients from one differential operator

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

## 1. Varying the nonlinear term

Use the [ODE](../ninth/period.md) with a formal multiplier $t$,
$$
 W_t=x+t\{W_t^2 W_t'-2x W_t(W_tW_t')'\}=W(tx)/t .
$$
Keep $D=x\partial_x$, $f(i)=2i^2(i+1)$, and the triangular operators of [the ordinary discrepancy](../thirteenth/curvature.md) fixed as functions of their input $W_t$. This particular choice gives
$$
 K_t=W_t^3/x^2=K(tx)/t=\sum_{n\ge1} k_n t^{n-1}x^n,\qquad
 (k_1,k_2,k_3,k_4,k_5)=(1,-3,33,-748,28386).
$$
Write $\delta_j(t)=[x^{jp}]U_t-[x^j]U_t$ with $U_t$ defined by that note using $K_t$. At $t=1$ these are the original differences. We use $p\ge5$ prime and $1\le r\le p-2$.

**Proposition.** The first difference is a polynomial of degree at most $p-1$ and
$$
 \boxed{\quad
 \delta_1(t)=\frac{33}{4r}t^2+
       \frac{11(49r+308)}{32r}t^3+O(t^4).
 \quad} \tag{1}
$$
Its order at zero is exactly two for every $p\ne11$, and exactly four at 11, for **every** allowed $r$. In particular the polynomial never vanishes identically.

**Proof.** Use the [reversed recurrence](../eighth/method.md) or the determinant proof in Section 2. A composition of $p$ has weight $\prod k_d t^{d-1}$ over its parts and one factor $f(r-i)/i$ at each proper partial sum $i$. The sum of the weights is $\delta_1(t)$. A surviving path must skip the vertices $r,r+1$. Each skipped vertex adds one power of $t$. The unique minimal path uses one part 3, and the product of the vertex factors is
$$
 \frac{\prod_{j\ne0,-1,r}f(j)}{\prod_{i\ne0,r,r+1}i}
  =\frac{r(r+1)}{2f(r)}=\frac1{4r},
$$
since $\prod_{j\ne0,-1} f(j)=-1/2$ in the field. This proves the quadratic coefficient.

Skipping one more vertex $i$ multiplies the vertex factor by $b_i=i/f(r-i)$. Across eligible vertices
$$
 \sum b_i=\frac12\sum_{j\ne0,-1}
 \left(\frac r{j^2}-(r+1)\left(\frac1j-\frac1{j+1}\right)\right)
 =-\frac{3r+2}2.
$$
Here the inserted summand $j=r$ is zero. If the extra omission is adjacent to the original pair, the two parts of sizes 3 and 2 coalesce into size 4. For the adjacent possibilities $b_{r-1}+b_{r+2}=(r-4)/8$, counting a nonexistent endpoint as zero. Thus the next coefficient times $4r$ is
$$
 k_2k_3\sum b_i+(k_4-k_2k_3)(r-4)/8,
$$
as claimed.

At 11 both $k_3$ and $k_4$ vanish. Four omissions can contribute only if they are consecutive, so the part traversing the forbidden pair has size 5. The three possible pairs of additional omissions are $(r-2,r-1),(r-1,r+2),(r+2,r+3)$. Their respective products of $b_i$ sum to
$$
 \frac{(r-2)(r-1)}{96}-\frac{(r-1)(r+2)}{32}
 +\frac{(r+2)(r+3)}{288}
 =\frac{-5r^2-13r+30}{288}.
$$
A pair outside the eligible interval gives zero by the same formula. The numerator has discriminant $769\equiv-1\bmod11$, a nonsquare. Multiplying by $k_5/(4r)$ is invertible at 11. This proves the precise exception.

## 2. The second difference at the roots of the first

The following matrix is smaller than a direct two-block calculation. It also measures the second difference on every zero of the first in the nonzero prime field. Work over $\mathbb F_p[[Z]]$, $Z=x^p$. Let $C$ be multiplication by **the original** $K(x)$ on the basis $1,x,\ldots,x^{p-1}$. Delete rows and columns 0 and $-1$ and put
$$
 S=\{1,\ldots,p-2\},\qquad
 M(t,Z)=C_{S,S}-t\,\operatorname{diag}_{i\in S}\left(\frac{r-i}{f(i)}\right),
 \qquad P=[Z]\det M,\quad Q=[Z^2]\det M.
$$
Each of $P,Q$ has degree at most $p-3$ since the $r$th diagonal perturbation is zero. The constant term in $Z$ vanishes by triangularity. We have
$$
 \boxed{\quad t^2P(t)=4r\,\delta_1(t),\qquad
 P(0)=33,\quad Q(0)=6A_{p+1}+24 A_p-A_{p+2}-99,\quad}
 \tag{2}
$$
where $A_n=[x^n](x/W)^3$. The first equality is polynomial in $t$. For any $t\in\mathbb F_p^\times$,
$$
 \boxed{P(t)=0\quad\Longrightarrow\quad t^{p+2}Q(t)=4r\,\delta_2(t).} \tag{3}
$$
In particular
$$
 \boxed{p^2\mid L_{2p+1}\iff (t-1)\mid\gcd(P,Q)\ \text{at }r=1.} \tag{4}
$$
This is [the square criterion](../fourteenth/sampling.md) with a new polynomial test. Since $P$ never vanishes identically, at most $p-3$ nonzero field values of the deformation can exhibit simultaneous vanishing, at most $p-5$ at $p=11$.

**Proof.** For indeterminate $t$ consider $R_t=D-f(r-D)K_t$ on the same basis. By the triangular determinant factorization of [the curvature note, Section 1](../thirteenth/curvature.md), its determinant equals $f(r)\sum_{j\ge1}\delta_j(t)Z^j$ times a unit of constant term one for $t$ in the prime field. For indeterminate $t$ this still holds at the first power of $Z$, since $[x]U_t=1$ and the $p$th power in the factorization replaces only that coefficient by its Frobenius at this order. Indeed $(D-f(r)U_t)^p-(D-f(r)U_t)$ equals
$f(r)(U_t-D^{p-1}U_t-U_t^p)$.
Equivalently, replace the first column of $R_t$ by its value on the triangular solution $z_0=1,z_{jp}=0$ for $j>0$, $z_i=f(r-i)[x^i](K_t z)/i$ otherwise. Only the first row survives in that column and the complementary minor has constant term $-1$. This proves the path formula used in (1).

Changing variable to $tx$ gives the determinant of $tD-f(r-D)K$ evaluated at $t^p Z$, divided by $t^p$. Conjugating this last operator by $x^r$ and taking the adjoint in the constant-component pairing replaces it by $t(r-D)-K f(D)$. Deleting the two diagonal-only columns 0 and $-1$ produces $t^2r(r+1)$, and the product of the factors $-f(i)$ in the remaining columns is $1/2$. Hence
$$
 \det R_t=\frac{r(r+1)}2 t^{2-p}\det M(t,t^p Z).
$$
Comparing the first coefficient, then the second when the first vanishes, proves the polynomial and conditional identities.

At $t=0$ the complementary minor identity yields
$$
 \det M(0,Z)=K(Z)
 \left(\big(\sum_{j\ge0}A_{jp+1}Z^j\big)^2-
 \big(\sum_{j\ge0}A_{jp}Z^j\big)\big(\sum_{j\ge0}A_{jp+2}Z^j\big)\right).
$$
Indeed $\det C=K(Z)$ by the field norm. Its inverse is multiplication by $x^{-1}(x/W)^3$. Use $x^{-1}$ in place of $x^{p-1}$ on the omitted pair of indices to read off the complementary $2$ by $2$ determinant. The constant coefficients $A_0,A_1,A_2=1,3,-24$ and $k_2=-3$ now give (2).

## 3. Computation

[The checker](pencils.py) computes both polynomials by evaluation at every nonzero element and interpolation. To verify the second computation, for $t\ne0$ set $b_i=f(r-i)/(it)$ on $1\le i\le p-1$, $b_0=0$, extended periodically. Form $z_0=1$, $c_i=[x^i]Kz$, $z_i=b_i c_i$ for $1\le i\le2p$. In the determinant of $tD-f(r-D)K$ the first-column operation above leaves the complementary minor
$$
 -t^{p-1}\det(1-B(C_0+ZC_1+\cdots)),\qquad B=\operatorname{diag}(b_i),
$$
where the $C_i$ are the coefficients of $Z^i$ in $C$ restricted to indices $1,\dots,p-1$. The strictly lower triangular $BC_0$ gives unit determinant for $1-BC_0$. Thus, writing $T=\operatorname{Tr}((1-BC_0)^{-1} B C_1)$,
$$
 (P(t),Q(t))=4r\,t^{p-3}(c_p,c_{2p}-Tc_p).
$$
Interpolation recovers the polynomials exactly because their degrees are below $p-1$. The code checks (1) by separate polynomial paths, (2) by series inversion and (3) using $U_t$ directly. Run `python3 -B pencils.py` and compare [the output](pencils.txt).

The identity does not force $P(1)$ or $Q(1)$ to be nonzero. Even common roots in the prime field need not be the original parameter. For example $(p,r)=(7,4)$ gives $t=2$, whereas $(7,1)$ gives $t=1,3$. The exceptional first coefficient at 11 and the modular change of parameters at 41 are compared in [the cusp calculation](pullback.md).
