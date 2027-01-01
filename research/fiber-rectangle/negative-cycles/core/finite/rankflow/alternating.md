# The alternating branch has the expected order at every depth

**Yuta Shibahara (corcondor) × AI.** Unrefereed proof, 1 January 2027.
Here we obtain a trigonometric solution of an interval recurrence with
the **same deletion bracket** and a different choice of signs.
This solves an auxiliary all-depth problem and distinguishes two
branches that are related arithmetically. It does not prove
nonvanishing on the original branch.

## 1. Conventions and theorem

Set $s_i=(-1)^i$, $R_i=\sqrt{1-4iz}$ with $R_i(0)=1$, and
$$
       q_{ij}=\tfrac14(s_iR_i-s_jR_j)^2.
$$
Use the [cyclic deletion recurrence (1)](flow.md) with seed
$q_{ij}^2$. Here $z=\tau/2$. Let $P_m^-(z)$ denote its value on
$0,\ldots,m$. The superscript refers to flipping all odd slots.
Write $P_m^+$ for the same expression with **all** signs positive.
Their natural orders refer to the same normalization of the squared
gaps; in particular $[z^{3m+1}]P_m^+=L_m$ and all earlier terms
of $P_m^+$ vanish by [the grid theorem](../eighteenth/moment.md).

**Theorem.** For all $m\ge2$,
$$
 \begin{split}
 P_m^-(z)&=a_m z^{m-1}+O(z^m),\\
 C_m&=(m-1)!\,[w^{m-1}]\cos w\,(\sec w+\tan w)^m,\\
 \boxed{\displaystyle
 a_m=4^{m-1}C_m
       \begin{cases} 1/m&m\ {\rm even},\\ -1/(m-1)&m\ {\rm odd}.
       \end{cases}}\\[-2pt]
 &\hspace{6mm}(-1)^m a_m>0,\qquad
 \boxed{\displaystyle \nu_2(a_m)=3m-3-\nu_2(m).}
 \end{split}                                                     \tag{1}
$$
At $m=1$ the value at zero is 1. For instance the first terms for
$m=2,\ldots,7$ are $4,-64,896,-36864,1327104,-88342528$.
The original branch has $L_2=-36$ and $L_3=1728$. Moreover
$\nu_2(L_9)=26$ while $\nu_2(a_9)=24$. Neither the sign nor this
exact valuation transfers automatically.

## 2. The parity recurrence

Use the [interval construction, §2](../fourth/intervals.md) for
general symmetric $q_{ij}$ and seed $q_{ij}^2$.
For convenience here are both recurrences. On a translated list
$[a,a+m]$ write $G_m$ for the open interval value, $G_1=1$,
and $H_{n,p}$ for the iterated closed value of total length $n+p$,
$H_{1,p}=q_{a,a+p+1}^2G_{p+1}$. With the superscript $a$
denoting the starting slot:
$$
 G_m^a=\sum_{i+l=m}\binom{m-2}{i-1}
   (q_{a,a+i}-q_{a+i,a+m})G_i^a G_l^{a+i}.
$$
For $m=n+1+p$, $i=n+j,\ l=p+1-j$, $d=a+m$,
$$
\begin{split}
 H_{n+1,p}^a=H_{n,p+1}^a+\sum_{j=0}^p\binom pj
 \big[ &H_{n,j}^a G_l^{a+i}(q_{a+i,d}-q_{a,d})\\
       &+G_l^a H_{n,j}^{a+l}(q_{a,d}-q_{a,a+l})\big].
\end{split}
$$
In particular $H_{m,0}^0=P_m^-$. This follows by Leibniz applied
to the gradient formula (3) of [flow.md](flow.md), keeping the
number $p$ of further flow derivatives separate.

Let $\chi_j$ be 1 for odd $j$, 0 otherwise. At total length $m$
all $G,H$ begin in degree at least $m-1$. Write the degree $m-1$
coefficients as $4^{m-1}g_m,4^{m-1}h_{n,p}$. To justify this, first
observe that the squared gaps on a translated interval are obtained
by replacing $z$ with $z/(1-4az)$ and multiplying by $1-4az$.
The change of all signs together does nothing. The homogeneities
in the $q$'s are $m-1$ and $m+1$ respectively. Thus, once the
bound holds, the first coefficients are translation independent.
The next ones have translation increments zero for $G$ and $-8a$
times the leading coefficient for $H$.

Now induct in length for $G$, and then in $n$ for all $p$ for $H$.
The provisional degree $m-2$ terms cancel by exchanging $i,l$ for
$G$ and by pairing the two products at each $j$ for $H$. The seed
case for $H$ follows from $G$. This proves the stated lower bound.
Use
$q_{a,a+l}=\chi_l(1-2(2a+l)z)+O(z^2)$
and the indicated translation increments. In the $G$ formula,
averaging a summand and its reversal gives the linear multiplier
$2(l\chi_i+i\chi_l)$. In the $H$ formula the two derivatives
of $q$ together give $-4i\chi_l$, and the translation of the
second $H$ contributes $8l(\chi_l-\chi_m)$. Terms independent of
translation in the next coefficients cancel as before. Division
by the powers of four gives
$$
 \begin{split}
 g_m&=\sum_{i+l=m}\binom{m-2}{i-1}\chi_i\,l\,g_i g_l,\qquad g_1=1,\\
 h_{1,p}&=\chi_{p+1}g_{p+1},\\
 h_{n+1,p}&=h_{n,p+1}+\sum_{j=0}^p\binom pj
      \big((2l-i)\chi_l-2l\chi_m\big)h_{n,j}g_l .
 \end{split}                                                     \tag{2}
$$

## 3. A change of variable

Put $D=x\,d/dx$ and let $E,O$ be the even and odd parts of
$G=\sum_{m\ge1}g_m x^m/(m-1)!$. Equation (2) says
$(1-O)DG=G$. Thus
$$
        DE=E+O\,DO,\qquad DO=O+O\,DE.                           \tag{3}
$$
Define $w=x+O(x^3)$ by $w^2=O^2-E^2$ and write
$O=w\cosh\theta,\ E=w\sinh\theta$ with $\theta(0)=0$.
Equation (3) gives
$$
 Dw=\frac{w}{1-O^2},\qquad
 \frac{d\theta}{dw}=\cosh\theta.
$$
Integration therefore gives
$$
   e^\theta=\sec w+\tan w,\qquad
   O=w\sec w,\qquad E=w\tan w,\qquad x=O e^{-E}.                \tag{4}
$$
The last identity follows also from $D\log(O/x)=DE$.

Set $f_n=\sum_{p\ge0}h_{n,p}x^{n+p}/p!$. Then $f_1=O$ and
$f_{n+1}=(P-n)f_n$ with
$$
      P f=(1-O)D f+2(DO)f-2\,{\rm odd}\big((DG)f\big).
$$
On the column of even and odd parts of $f$ this is equivalent to
$$
       M P=w\partial_w+B,\quad
       M=\begin{pmatrix}1&O\\O&1\end{pmatrix},\qquad
       B=\begin{pmatrix}0&2O\\0&-2E\end{pmatrix}.                \tag{5}
$$
Indeed in $x$ the diagonal entries of $P$ are $D,D-2DE$ and
the off-diagonal entries are $-OD+2DO,-OD$, with $DO$ here
denoting multiplication by the derivative. Multiplication by
$M$ and use of (3) give (5).

## 4. A left eigenfunctional

For $m\ge2$ define a row $(u,v)$ by
$$
 u=\cos w\,K(\theta),\qquad
 v=\frac{\cos w}{m}\big(\sin w\,K(\theta)-K'(\theta)\big),
\quad
 K(\theta)=
 \begin{cases}
 \cosh((m-1)\theta)&m\ {\rm even},\\
 -\dfrac{m}{m-1}\sinh((m-1)\theta)&m\ {\rm odd}.
 \end{cases}
$$
It solves $u_\theta=-mv$, $v_\theta=-(m-2)u-2\tanh\theta\,v$.
Indeed $K''=(m-1)^2K$ and $\tanh\theta=\sin w$. By (5) and
coefficientwise integration by parts the functional
$$
     \Lambda_m(f)=[w^m]\,(u,v) M\binom{f_{\rm even}}{f_{\rm odd}}
$$
satisfies $\Lambda_m(Pf)=m\Lambda_m(f)$: equivalently
$w\partial_w(u,v)=(u,v)(B+mI-mM)$. It reads the leading coefficient
on $f=x^m+O(x^{m+1})$ since $w=x+O(x^3)$ and the constant row
is $(1,0)$ or $(0,1)$ according to parity. Hence
$$
  h_{m,0}=\Lambda_m(f_m)=(m-1)!\Lambda_m(O).
$$
With $n=m-1$, $\Lambda_m(O)$ equals the coefficient of $w^n$ in
$(w\sec w+\sin w/m)K-K'/m$. By parity the hyperbolic function
in $K$ can be replaced by $e^{n\theta}$ with the same prefactor.
At this coefficient $w\sec w\,e^{n\theta}$ contributes the same
as $e^{n\theta}$ by differentiating the latter. What remains is
the prefactor times $[w^n](1+\sin w)e^{n\theta}/m$. As
$1+\sin w=\cos w\,e^\theta$, (1) follows for $a_m$.

## 5. Positivity and the exact 2-adic valuation

Write $t=\tan w$. At the required parity, the trigonometric
expression for $C_m$ has the following two finite forms:
$$
 \begin{split}
 {\rm odd}\big(\cos w\, e^{2l\theta}\big)
   &=2\sum_{j=0}^{l-1}4^j\binom{l+j}{2j+1}t^{2j+1},\\
 {\rm even}\big(\cos w\, e^{(2l+1)\theta}\big)
   &=\sum_{j=0}^l4^j\binom{l+j}{2j}t^{2j}.
 \end{split}                                                      \tag{6}
$$
Both sides have the recurrence $u_{l+2}=(2+4t^2)u_{l+1}-u_l$
by $\cosh(2\theta)=1+2t^2$ and Pascal's identity, with matching
values at $l=0,1$. Since all odd Taylor coefficients of $\tan w$
are positive, $C_m>0$.

Let $v=\nu_2$ and $s(j)$ be the binary digit sum. The tangent
numbers $T_{2b-1}=(2b-1)![w^{2b-1}]\tan w$ satisfy
$$
 v(T_{2b-1})=2b-2-v(b),\qquad
 v([w^{2b-1}]\tan w)=s(b)-1.                                   \tag{7}
$$
For a quick proof use
$T_{2b-1}=(-1)^{b-1}2^{2b}(2^{2b}-1)B_{2b}/(2b)$ from
$\tan w=\cot w-2\cot(2w)$ and the Bernoulli generating function.
The recurrence $\sum_{j=0}^n\binom{n+1}jB_j=0$ for even $n>0$
shows by induction that $2B_n$ is a 2-adic unit: after multiplying
by 2 the term $j=1$ is odd, and the intermediate even binomial
sum is $2^n-1-(n+1)$, even. The odd Bernoulli numbers above 1
vanish by reflection. Now use $v(n!)=n-s(n)$.

For a power $t^a$ at degree $n$, put $B=(n+a)/2$. A multiset
of $a$ positive indices $b_i$ with sum $B$ and multiplicities
$d_j$ contributes to $n![w^n]t^a$ with valuation
$$
     n-s(n)+\sum_i s(b_i)-a+v(a!)-\sum_j v(d_j!)
        \ \ge\ n-s(n)+s(B)-a+v(a!).                           \tag{8}
$$
Indeed $s(B)\le\sum_j s(d_j)s(j)$ and
$\sum_i s(b_i)-s(B)\ge\sum_j(d_j-s(d_j))$.
Use (8) inside (6). When $m=2l$, $n=2l-1$, the $j$th term
including its scalar has valuation at least
$$
       n+v\binom{l-1}{j}+v((2j+1)!).
$$
Thus all $j\ge1$ have valuation greater than $n$, while the term
$2l T_{2l-1}$ has valuation exactly $n$.

When $m=2l+1$, $n=2l$, the corresponding lower bound is
$n+v\binom lj+v((2j)!)$. For $j\ge2$ we have
$v\binom lj\ge v(l)-v(j)$ and $v((2j)!)-v(j)\ge2$.
The constant term contributes nothing. Since $t^2=t'-1$,
the term $j=1$ is $2l(l+1)T_{2l+1}$ with valuation exactly
$n+1+v(l)$. We have proved
$$
    v(C_m)=
    \begin{cases}m-1&m\ {\rm even},\\ m-1+v(m-1)&m\ {\rm odd}.
    \end{cases}
$$
Inserting the displayed prefactors proves the last claim of (1).
This is an exact all-depth valuation before any comparison with
the unflipped branch.
