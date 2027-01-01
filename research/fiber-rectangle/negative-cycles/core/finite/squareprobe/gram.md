# The equal-weight square lies in a nonsingular two-dimensional restriction

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
Shibahara's question concerns one bracket and the equal-weight observation.
We keep that square as one diagonal entry. We change the observable inside
the square and determine the other entries without knowing $L_m$.

## 1. A transverse correlation with a fixed sign

Continue [the notation of the positive kernel](kernel.md). Write
$B(f,g)=\Lambda(fg)$ on forms of degree $d=2m+1$ and put
$$
 Y_c=(c\cdot X)^d,\qquad U_i=X_i^d,\qquad
 R_m=(2m^3-3m^2+2m-4)(2m-5)!!,\qquad (-1)!!=1.
$$
For all $m\ge2$, $R_m>0$. The following is the equal-mark result:
$$
 \boxed{
 \left.B\right|_{Y_{\mathbf1},U_i}
    =\sigma D_m(d!)^2
       \begin{pmatrix}
         \binom{2d}{d} a_m & R_m\\
         R_m & 0
       \end{pmatrix}.}                                         \tag{1}
$$
Thus the determinant is strictly negative, even if $a_m=0$. The ordinary
finite-$N$ Gram matrix before extraction is positive definite for $N>k$.
A zero would make the vector $Y_{\mathbf1}$ *isotropic*, meaning that its
self-pairing vanishes. It cannot be in the radical, which would also
require vanishing of every cross-pairing. The inertia statement applies
to the displayed restriction, without any assumption on the other entries
of the full matrix.

For example, with $m=3$ we get $R_3=29$, $a_3=108$, and the normalized
matrix is
$$
            \begin{pmatrix}370656&29\\29&0\end{pmatrix}.
$$
The unique zero of $\Lambda\big((Y_{\mathbf1}+tU_i)^2\big)$ is
$-185328/29$. A zero of the old statistic at $t=0$, should one occur
at some depth, would be simple in this new parameter. This does not
assert that $V_m$ has a simple zero at its equal-weight argument.

## 2. Deriving the coefficient from the original recursion

Let
$$
  J_m=2m^3-7m^2+4m+2,\qquad
  p_m=[x^{2m-1}]\mathcal P_m(x,1,0^{m-1}).
$$
This $p_m$ denotes a coefficient, not the value $P_m(2)$ used in the
adjacent-depth note. We claim
$$
        m p_m=J_m(2m-5)!!,\qquad (2m+2)C_m+m p_m=R_m.           \tag{2}
$$
By symmetry and degree, $m p_m$ is the coefficient of $x^{2m-1}$ in
$P_m(x)=\mathcal P_m(x,1^m)$. To compute it use the first variation at
$U=p$ in [trace reciprocity, §§2 and 4](../adjacent/reflection.md).
Write the variation on $e(x,q)$ as $f_m(x,q)$ with its final basis
symbol suppressed. The two leading coefficients satisfy
$$
 \begin{aligned}
    x(x+m)P_m(x)&=x a_m+f_m(x,0),\\
    f_m(x,q)&=C_m x^{2m+2}+T_m(q)x^{2m+1}+O(x^{2m}),\\
    T_{m+1}(q)&=(q+2m)T_m(q)-(q+1)T_m(q+2)
                       +(4m^2-2m-2-2q) C_m .
 \end{aligned}
$$
Here $T_m$ is a temporary notation for the subleading coefficient.
Starting at $C_1=1,T_1=0$, induction gives
$$
    T_m(q)=(2m-5)!!\{2m^3-5m^2+m+2-2(m-1)q\}\quad (m\ge2).
$$
Indeed $T_2(q)=-2q$, and substituting the affine expression gives the
next one after removing the factor $2m-3$. Comparing at $x^{2m+1}$
gives $m p_m=T_m(0)-m C_m$, hence (2).

For general $c$ take the coefficient of $z^d$ in $Q_m(c+ze_i)$, where
$e_i$ is a coordinate vector. Only the leading and subleading powers in
the $i$-th variable contribute since the individual degree is $d+1$.
The factorial factor is $(d!)^2$ by the binomial theorem. We obtain
$$
 \boxed{\displaystyle
 \frac{B(Y_c,U_i)}{\sigma D_m(d!)^2}
    =\left(\prod_{j\ne i} c_j^2\right)
           \left((d+1)C_m c_i+p_m\sum_{j\ne i}c_j\right).}       \tag{3}
$$
All $B(U_i,U_j)$ vanish by the missing label in (2) of the kernel note
since $k\ge3$. Use (2) and (3) at $\mathbf1$ and the self-pairing from
(1) of that note to conclude (1).

## 3. Simultaneous readout at every fully marked input

Let $A$ be the $k\times k$ matrix with diagonal $(d+1)C_m$ and off-diagonal
$p_m$. Equation (3) gives, when all $c_i\ne0$,
$$
   \left(\frac{c_i^2 B(Y_c,U_i)}
          {\sigma D_m(d!)^2\prod_j c_j^2}\right)_{i=1}^k=A c .
$$
Its two eigenvalues are $R_m$ on constants and $(d+1)C_m-p_m$ on their
orthogonal complement. They are strictly positive: $2m^3-3m^2+2m-4
=m^2(2m-3)+2(m-2)>0$, and
$$
 \frac{m((d+1)C_m-p_m)}{(2m-5)!!}
         =2m^3+5m^2-10m-2>0   \quad(m\ge2).
$$
Thus none of these $Y_c$ belongs to the radical. There is a single
symmetric prescription to witness this even for signed $c$. With
$c^{[d-2]}=(c_i^{d-2})_i$ put
$$
     T_c=\sum_i c_i^2 (A^{-1}c^{[d-2]})_i U_i.
$$
This has degree $d$ in the marks. Then
$$
 \boxed{\displaystyle
 \frac{\Lambda\big((Y_c+tT_c)^2\big)}
      {\sigma D_m (d!)^2\prod_i c_i^2}
        =\binom{2d}{d}\mathcal P_m(c)+2t\sum_i c_i^{2m}.}        \tag{4}
$$
Indeed $B(T_c,T_c)=0$ and symmetry of $A$ cancels the inverse in the
mixed term. In particular the extra slope in (4) has a known strict
sign independent of the unknown constant term. At equal marks,
$T_{\mathbf1}=\sum U_i/R_m$, so the slope is $2(m+1)$ in this
normalization.

The deformed probe is a square of a polynomial, not generally a power
of one linear form. In contrast, varying a **linear** mark gives
$(m+1)P'_m(1)=2mP_m(1)$, which forces a double root at a hypothetical
zero. The detector avoids that degeneracy by a change of observable.
It also gives a way to reconstruct $a_m$ from the zero of an affine
function of $t$, without claiming that the zero cannot be $t=0$.

## 4. An exponentially large nonsingular block

Set $I=\{0,1,2\}^m$, $M=3^m$, and let
$$
     U_\alpha=X_1^{d-|\alpha|}\prod_{j=1}^m X_{j+1}^{\alpha_j},
 \quad H_{\alpha\beta}=B(U_\alpha,U_\beta),\qquad
     A_*=\sigma 2^{2m+2}m^2(2m-2)!(2m+2)! .
$$
These are $M$ different monomials of degree $d$, all divisible by $X_1$.
If some coordinate of $\alpha+\beta$ is below 2 then $H_{\alpha\beta}=0$.
When $\alpha+\beta=\mathbf2$, its value is $A_*$ by the mixed moment
of the [previous paper, Theorem 4](../momenttransfer/Positive_moments.pdf#page=11),
or by extracting the leading coefficient from (1) of the kernel note.

Let $J$ permute indices by $\alpha\mapsto\mathbf2-\alpha$. In any order
refining total degree, $JH/A_*$ is upper triangular with diagonal 1:
a possibly nonzero entry requires $\beta\ge\alpha$ coordinatewise.
The permutation has one fixed point and $(M-1)/2$ transpositions. Therefore
$$
 \boxed{
   \det H=(-1)^{(M-1)/2} A_*^M,\qquad
   (n_+,n_-)=\left(\frac{M+\sigma}{2},\frac{M-\sigma}{2}\right).
 }                                                               \tag{5}
$$
For the inertia continuously turn off all entries other than the complement
pairs. The triangular argument keeps the determinant constant, so no
eigenvalue crosses zero. At the endpoint the matrix is $A_* J$.
Alternatively $Z=JH/A_*-I$ is nilpotent, $Z^\top J=JZ$, and the terminating
rational series $S=(I+Z)^{1/2}$ gives $H=A_*S^\top JS$.
In fact $Z^{2m+1}=0$ since a strict step increases total degree.

Before projection, the Gram matrix is positive definite by full support.
After projection (5) gives at least $(3^m-1)/2$ independent directions
of each sign on the full space, without knowing whether $L_m$ vanishes.
The calculation makes no assertion that this block exhausts the rank.
The earlier one-variable Hankel example required a nonzero equal-weight
value. The two restrictions here do not.
