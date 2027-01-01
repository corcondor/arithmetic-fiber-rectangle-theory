# Two independent measurements in a fixed weight and depth

**Yuta Shibahara (corcondor) × AI.** Working proof, 1 January 2027.
The starting point is Shibahara's choice of a single bracket and of row
groups in a signed graph. This extension changes the generator, or inserts
the weight-twelve element, to see how much the observation distinguishes.
The proof uses one finite symbolic identity for that element. We make no
prediction for the full dimension of the depth-graded Lie algebra.

## 1. Result and ranges

Write
$$
 w=3m+2a,\quad \delta=w-m=2m+2a,\quad b=2m+a-1,\quad
 k=m+1,\quad d=b+1,\quad h=w+m=2d,\quad a\in\mathbb Z_{\ge0}.
$$
Use $A=\partial^2 U$, $E$ as in
[the fourth note, (3)](../fourth/fourth.pdf), and the Ihara bracket
$\{F,H\}=D_FH-D_HF+[H,F]$ where $D_FU=[F,U]$ and $D_FT=0$.
The elements we use are
$$
 \begin{split}
 F_{m,a}&=\operatorname{ad}_A^{m-1}\partial^{2a+2} U
                      &&(a\ge1,\ m\ge1),\\
 F_{m,0}&=\operatorname{ad}_A^{m-4}E &&(m\ge4),\\
 H_{m,a}&=\{E,F_{m-4,a}\} &&(\text{when defined}).
 \end{split}                                                    \tag{1}
$$
Here the depth-one initial element is $\sigma_{2a+3}$.
The motivic inputs are the odd generators and the single element $E$
of [Brown, Example 8.4](https://arxiv.org/pdf/1301.3053#page=24).
The argument does not assume that all exceptional elements are motivic.

For a fixed pair $(m,a)$ define
$$
          Y=X_1^{m+a}X_2\cdots X_k,\qquad
          Z=X_1^{m+a-1}X_2^2X_3\cdots X_k .
$$
Let $\Lambda_F$ denote the order-$m$ expectation cut of
[kernel.md](kernel.md) with test $F$ of weight $w$ and depth $m$.
The following results concern the indicated two-by-two evaluation, not
all possible tests.

* For $m\ge2,a\ge1$ or $m\ge4,a=0$, the square $Y^2$ has
  $\Lambda_{F_{m,a}}Y^2\ne0$.
* For $m\ge5,a\ge1$ or $m\ge9,a=0$,
  $$
  \boxed{\displaystyle
  \det\begin{pmatrix}
    \Lambda_{F_{m,a}} Y^2&\Lambda_{F_{m,a}} YZ\\
    \Lambda_{H_{m,a}} Y^2&\Lambda_{H_{m,a}} YZ
  \end{pmatrix}\ne0 .}                                          \tag{2}
  $$
  At $(m,a)=(8,0)$ the second row vanishes because $\{E,E\}=0$.
* In (2) the second column can be replaced by the response on
  $(Y+\theta Z)^2$, for any real algebraic $\theta$ of degree at least
  two. In particular one may use $\theta=2^{-1/3}$ for all pairs above.
  The determinant is $2\theta$ times a nonzero rational plus a rational
  multiple of $\theta^2$. Thus two **squares** suffice.

For $a=1$ the first row uses precisely $G_m$. By
[the fifth note, Theorem 1](../fifth/fifth.pdf), the equal-mark column
on these two rows is nonzero for $m\ge5$: $F_{m,1}+H_{m,1}$ detects it.
For $a=1$ and
$m\ge5$ we can replace $Y^2$ in the last bullet by the equal-mark
measurement and still use $\theta=2^{-1/3}$. Indeed the new determinant
is rational-polynomial in $\theta$ of degree at most two, and its constant
and linear coefficients cannot both vanish by (2). This comparison does
not establish that $G_m$ by itself detects the equal mark.

## 2. Normalization from the endpoint formula

We recall the dependence on weight to justify use of the
[unequal-mark proof, pp. 7–9](../momenttransfer/Positive_moments.pdf#page=7)
outside its original $a=1$ case. Use the half-bracket on symbols
$$
 \partial e(x,q)=x e(x,q+1/2),\qquad
 [e(x,q),e(y,r)]=(xr-yq)e(x+y,q+r+1).
$$
Write $\mathcal F$ for the polarization of $F$ on $m$ inputs in this
convention, i.e. the coefficient of the product of $m$ distinct formal
labels. On $e(c_i,0)$ the output charge is $\delta/2+m-1=b$.
For arbitrary rational marks put $C=\sum c_i$, $\sigma=(-1)^{m+1}$ and
$D=2^{2m}b\,m!$. Then
$$
 \frac{\Lambda_F(c\cdot X)^h}{h!}
  =\sigma D\left(\prod_i c_i^2\right)\mathcal P_F(c),\qquad
 C\mathcal P_F(c)=\frac{1}{m!}\sum_{i=1}^k
  \frac{\mathcal F((c_j,0)_{j\ne i})}{\prod_{j\ne i}c_j}.         \tag{3}
$$
The residual polynomial has degree $\delta-2$.

Here are the details of the extension. The companion
$K_F=(F(x_1,\ldots,x_m)-F(x_2,\ldots,x_k))/\sum x_i$ in gap variables
is an ordinary Lie element with $\partial K_F=[F,U]$. For
$\partial^{2l}U$ one may use
$\sum_{i=0}^{l-1}(-1)^i[\partial^{2l-1-i}U,\partial^i U]$.
For $E$ this is the exact calculation in
[symbols.py](symbols.py), using [seeds.py](../fourth/seeds.py).
For a bracket use $K_{\{F,H\}}=D_FK_H-D_HK_F$. Both the endpoint
reversal and the contraction sum of the unequal-mark proof are unchanged:
the gap degree $\delta$ is even, and the contraction sum is independent
of $F$. The ordering sum of the companion starts at order $m$ because
it has $m+1$ letters. The initial endpoint factor $z^{\delta-1}$,
the zero-order contraction $z^k\prod c_i$, and the shift term
$(\varepsilon z)^m$ require exactly degree $h=w+m$. The same argument
yields **zero** if the observed degree differs from $w+m$.

The unhalved symbol of the companion contributes $(-1)^m2^m\prod c_i$ times
its scalar. The identity $\partial K_F=[F,U]$ multiplies the sum over
omissions by $-2b/C$ in unhalved symbols, with each omitted mark contributing
$c_i$. Passing to the half-bracket on $F$ contributes $2^{m-1}$. This gives
(3). A zero-frequency, zero-charge input is central and killed by
$\partial$; hence $\prod c_j$ divides each polarized numerator even for
$E$. As $C$ is coprime to each coordinate, (3) is a polynomial identity.
In particular the value at $\mathbf1$ is the scalar of $F(p)$ for
$p=e(1,0)$, namely $L_F/4^{m-1}$ by the shift computation in the fourth
note. The normalization uses neither a sign nor a nonvanishing assumption
on this value.

## 3. The leading two coefficients

Write $F(p)=a_F e(m,b)$ and
$$
  F'(p)[e(x,q)]=f_F(x,q)e(x+m-1,q+b),\quad
  f_F=C_F x^\delta+T_F(q)x^{\delta-1}+\cdots.
$$
From (3),
$$
    x(x+m)\mathcal P_F(x,1^m)=x a_F+f_F(x,0).                    \tag{4}
$$
Thus the leading and next coefficients of $\mathcal P_F(x,1^m)$ are
$C_F$ and $T_F(0)-m C_F$. In the multivariate form the next coefficient
with one specified other label is divided by $m$ by symmetry. Explicitly
$$
 \begin{aligned}
 \Lambda_F(Y^2)&=\sigma D\,\delta!\,2^m C_F,\\
 \Lambda_F(YZ)&=\sigma D\,(\delta-1)!\,6\,2^{m-1}
                               \frac{T_F(0)-m C_F}{m}.            \tag{5}
 \end{aligned}
$$
It suffices to compute the two rows of $(C,T(0))$.

### A degree bound allowing bare letters

For the $F_{n,a}$ in (1) with gap degree $D_n=2n+2a$, the entire
polarized scalar has partial total degree at most $D_n$ in **each**
pair $(x_i,q_i)$, even with arbitrary other inputs. For a depth-one
element this follows from its definition. For $E$ we use the finite
verification in [symbols.py](symbols.py). In the 142 gap monomials of
degree 8 replace every word by one quarter its left-normed bracket
(the Dynkin identity, checked by reexpansion). A slot numbered
$j=0,1,2,3$ with exponent $l_j$ can contribute degree at most
$l_j+3-\max(j-1,0)$ in its two variables. Of the 568 choices only
11 exceed 8. Summing them over all six orders of the other independent
inputs gives zero in degrees above 8. The same computation gives
$$
         C_E=2,\qquad T_E(q)=-111-45q,\qquad a_E=-430 .           \tag{6}
$$
This finite calculation can be repeated using only addition and
multiplication of rational polynomials. It does not assert that every
letter of $E$ is differentiated.

For the induction use
$F_{n+1,a}=F'_{n,a}[[A,U]]-\partial^2[F_{n,a},U]+[F_{n,a},A]$.
Scale one input $(x,q)$ as a pair. In the insertion where the large
input is in $A$ and the other is $(y,r)$ the prefactor is
$x^2(xr-y(q+1))$. Its cubic part cancels the cubic part of the term
in $-\partial^2[F_{n,a},U]$ with that same other label external.
Indeed the new input in the insertion is $(x+y,q+r+2)$ and translation
does not change its top homogeneous part. The coefficient of the
external term for this part is $-x^2(xr-yq)$. The multiplicities
coincide because the labels are distinct. If the large input is instead
in $U$ of the insertion, its prefactor has degree at most one. If it
is outside the inner $F$ in the two other terms the degree is at most
three, and all remaining terms are bounded by $D_n+2$ directly.
This proves the bound at $n+1$.

### Induction with a weight-three outer letter

Suppress the index $a$ and put $b_n=2n+a-1$. Variations with two background
inputs merged have degree at most $D_n$ by the preceding bound. Hence
$$
 \begin{split}
 f_{n+1}(x,q)={}&(q-x-(q+1)x^2) f_n(x+1,q+2)\\
    &+\{(b_n+q)(x+n)^2+x+n-1-b_n-q\} f_n(x,q)
                      +O(x^{D_n}).
 \end{split}
$$
Here the last term indicates a polynomial of degree at most $D_n$.
Consequently $C_{n+1}=(b_n-1)C_n$ and
$$
 T_{n+1}(q)=(b_n+q)T_n(q)-(q+1)T_n(q+2)
                        +\{2n(b_n+q)-D_n(q+1)\}C_n.
$$
The seed values give the following solutions by substitution:
$$
 \begin{array}{ll}
 a\ge1:& C_n=\displaystyle\prod_{j=0}^{n-2}(a+2j),\qquad
 u_n(q)=\dfrac{T_n(q)}{C_n}
       =n(n-1)-\dfrac{2a(n-1)(q+1)}{2n+a-4}\quad(n\ge2),\\[6pt]
 a=0:& C_n=2\displaystyle\prod_{j=4}^{n-1}(2j-2),\qquad
 u_n(q)=n(n-1)-45-\dfrac{45(q+1)}{n-2}\quad(n\ge4).
 \end{array}                                                     \tag{7}
$$
At $n=1,a\ge1$ use $C_1=1$, $u_1=0$ with no division. In particular
all these $C_n$ are positive.

## 4. Insert the exceptional element

Set $n=m-4$ and $v(q)=T_E(q)/2$. In $H=\{E,F_{n,a}\}$ only the following
terms can affect the two highest powers:
$$
 \begin{aligned}
 f_H(x,q)={}&(b_n+q) f_n(x,q)f_E(x+n,q+b_n+1)\\
 &-(7+q) f_E(x,q)f_n(x+4,q+8)+O(x^{D_n+6}).
 \end{aligned}                                                   \tag{8}
$$
Indeed the terms with a second variation of one element and a fixed
background bracket have degree at most the gap degree of that element.
Terms where only the outside $U$ varies and the variation of the ordinary
bracket have degree at most $1+\max(8,D_n)$. All are below the two powers
in (8) since $D_n\ge4$. The displayed terms arise by varying the inside
element and using $[e(x,r),p]=-r e(x+1,r+1)$.

It follows that $C_H=2C_n(b_n-7)$, possibly zero. Put
$$
 \begin{aligned}
 \Delta(q)&=\frac{T_H(q)-C_H u_{n+4}(q)}{2C_n}\\
   &=(b_n+q)\big(u_n(q)+v(q+b_n+1)+8n\big)\\
   &\quad -(7+q)\big(v(q)+u_n(q+8)+4D_n\big)-(b_n-7)u_{n+4}(q).
 \end{aligned}
$$
The determinant in the two columns $C,T(0)$ is
$2C_nC_{n+4}\Delta(0)$. For $a\ge1,n\ge2$, substitution gives
$$
 \Delta(q)=-\frac{3(a+2q+2n+6)}{2(a+2n-4)(a+2n+4)}
 \left(\begin{aligned}
  &15a^3+(90n-28)a^2\\
  &+(180n^2-240n-304)a\\
  &+120(n-2)^2(n+2)
 \end{aligned}\right).                                         \tag{9}
$$
The parenthesis at $n=2+j$ is
$15a^3+(90j+152)a^2+(180j^2+480j-64)a+120j^2(j+4)>0$
for $j\ge0$, $a\ge1$. For $a\ge1,n=1$ use the seed directly:
$$
   \Delta(q)=-\frac{3(a+2q+8)(15a^2+92a-180)}{2(a+6)}.
$$
The quadratic is negative at 1, positive at 2 and increases thereafter.
Finally for $a=0,n\ge4$ one obtains
$$
    \Delta(q)=-\frac{90(n-4)(q+n+3)(n^2+2n+4)}{(n-2)(n+2)} .
$$
These calculations prove (2), including the exceptional zero at $n=4,a=0$.

As a check, at $(m,a)=(5,1)$ the two univariate rows of (4), after
removing $x(x+m)$ and reading the two highest coefficients, are
$(105,1455)$ and $(-10,143)$. Their determinant is $29565$.
The two equal evaluations are $138672,1174068$. The combination
$10871F_{5,1}-1284H_{5,1}$ annihilates the equal evaluation but gives
$1154295$ on the leading coefficient. This is precisely the kernel
example from the fifth note.

[Direct ordered-grid check](two_grids.py) and [output](two_grids.txt) use
the full cyclic polynomial and both endpoint orders, including tests
where the leading coefficient vanishes. There is no symbolic Poisson
recursion in the grid evaluation.
