# A two-adic binomial formula on both families

This note concerns Yuta Shibahara's original single iterated bracket $L_m$. The argument was developed by ChatGPT, unrefereed. It uses the [exponential formula](../eleventh/layers.md), the [static coefficient estimate](../sixth/unit.md), and a change of seed before integration. We prove eventual nonvanishing where the earlier [one-block](../sixth/next.md) and [two-block](../sixth/quadratic.md) results gave convergence. These results leave all-orders nonvanishing open.

## 1. Results

Write $v=v_2$, $v(0)=+\infty$, and
$$
 S_m=L_m/(4^{m-1}(m-1)!),\qquad \mathcal U_m=mL_m/8^{m-1}.
$$

**Theorem.** For every fixed integer $M\ge0$ and every fixed positive odd $J$ the two indices
$$
 m=M4^a+J2^a,\qquad m=J2^a-1
$$
have $L_m\ne0$ for all sufficiently large $a$. Each $v(\mathcal U_m)$ is eventually of the form $c+ea$ with integer $c$ and $e\in\{0,1\}$. In particular this statement permits convergence to zero in $\mathbb Q_2$.

For every integer $M\ge0$ and every $a\ge10$, among **all** odd $J$ with $1\le J<2^a$, the number of zeros at $m=M4^a+J2^a$ is at most
$$
 2\#\{d:M<d\le 2M,\ d\equiv40\bmod64\}.
$$
For instance the bound is zero for $M=0,\ldots,19$ and $M=40,\ldots,51$. Moreover for fixed $M,J$ there is at most one exceptional $a\ge10$ with $M<2^{a+3}$ and $J<2^a$.

If two distinct odd indices $m=J2^a-1$, $n=J'2^{a'}-1$ are zeros, with $J,J'$ odd and $a,a'\ge10$, then $JJ'\ge 2^{\min(a,a')+4}$. Moreover, for each fixed odd $J$, at most one $a\ge10$ satisfying $J<2^{a+4}$ can yield zero.

## 2. A different seed for the moving exponential

Use $D=x\partial_x$, $K=W^3/x^2$, $B=(W\partial_x)^3W$, $\beta=(D+1)^{-1}B$, and $f(m)=2m^2(m+1)$ as in the exponential formula. Let
$$
 C+2\partial_x(W^3\partial_x C)=B,\qquad
 G=1+\phi_m(D+f(m)U)U,\qquad U=KG,
$$
where $\phi_m(d)=-2(3m^2+2m-(3m+1)d+d^2)$. Write $F=f(m)\int U\,d\log x$ with zero constant term, and $Z=G\exp F$. Then
$$
 \boxed{S_m=[x^m]C\,\big(1-2m(m+1)U\big)\exp F.} \tag{1}
$$

Indeed $S_m=(m+1)[x^m]\beta Z$, $DZ=f(m-D)(KZ)$ and $Z=\exp F+\phi_m(D)(KZ)$. For the pairing extracting $x^m$ from a product, $D$ on the left acts on the right as $m-D$. Write $Y=(m+1-D)^{-1}Z$ through degree $m$, where the inverse exists. Then
$$
 (m+1)Y=Z+2(m-D)^2(KZ)
$$
by the equation for $DZ$. Since $B=C+2(D+1)KDC$, we have
$$
 S_m=[x^m]C\big(Z+2(m-D)(2m+1-D)(KZ)\big).
$$
Now $\phi_m(d)+2(m-d)(2m+1-d)=-2m(m+1)$, giving (1).

## 3. A single analytic residue

Use
$$
 x=z(1-z),\quad y=1-z,\quad w=W(x)/z,\quad
 A(z)=(1-2z)C(x)/z=\sum_{j\ge0}a_jz^j .
$$
We use the static coefficient estimate in the form $a_0=1$ and
$$
 v(a_j)\ge\max(j/5,\ 1+\lfloor\log_2 j\rfloor)\quad(j\ge1).
$$
The same proof gives $\deg w\le5r$ modulo $2^{r+1}$ for every $r\ge0$. All the Laurent polynomials in $y$ used below have a unique meaning at each finite precision. Expansion at $z=0$ is injective by clearing powers of $y=1-z$.

Define
$$
 H\,d\log y=U\,d\log x,\quad
 H=-(1-2z)w^3G\,y^{-2},\quad
 R(m)=[y^0]H,\quad \Lambda(m)=f(m)R(m).
$$
Then $R$ is a restricted power series in $m$ over $\mathbb Z_2$, that is, its coefficients are integral and tend to zero. More precisely modulo $2^{r+1}$ the powers of $y$ in $G,U,H$ lie respectively in
$$
 [-2r,5r],\qquad [-2r-2,5r-1],\qquad [-2r-2,5r-2].
$$
To see this, $K=zw^3y^{-2}$ and $D=-zy(1-2z)^{-1}\partial_y$ does not lower the least exponent and costs at most $1+i$ in the top exponent at digit $i$ of its multiplier. Use the expression
$$
 G=1-2\big((3m^2+2m)U-(3m+1)(DU+fU^2)
             +D^2U+3fU DU+f^2U^3\big).
$$
Here $f=f(m)$. A product of $l=1,2,3$ factors of $U$ with derivatives costs at least $l$ digits from its scalar factors and involves at most $3-l$ differentiations. Thus at digit $r$ its least exponent is at least $-2(r-l)-2l=-2r$ and the top exponent is at most $5(r-l)-l+3-l\le 5r$. This inductively gives the stated bounds, with coefficients polynomial in $m$ at each precision.

For $H=\sum H_jy^j$ set
$$
 I=\sum_{j\ne0}H_j(y^j-1)/j,\qquad F=\Lambda(m)\log y+ f(m)I .
$$
The second identity follows by formal differentiation in $z$ at zero and equality of the constants there. All coefficients $I_j$ are integral up to a factor two and satisfy
$$
 v(I_j)\ge\max(-1,|j|/10-3).
$$
Indeed for $n=|j|\ge1$ the lower bound before division is $(n-2)/5$. For the unweighted bound check $n=1,\ldots,15$ using $\lceil(n-2)/5\rceil-v(n)\ge-1$, and for $n\ge16$ use $(n-2)/5-\log_2n>-2$. For the weighted bound $n/10-2/5-\log_2 n>-3$ by minimizing over the positive reals. The constant term is covered by summation.

Let $a=v(m)$ or $a=v(m+1)$, whichever is positive, and take $a\ge7$. Write
$$
 A(1-y)\big((1-2m(m+1)U)\exp(f(m)I)-1\big)
       =\sum_{j\in\mathbb Z} E_j y^j .
$$
Then
$$
 v(E_j)\ge a,\qquad v(E_j)\ge a-2+|j|/10. \tag{2}
$$
In fact the ordinary minimum valuation and the weighted minimum $\inf_j(v(E_j)-|j|/10)$ are both superadditive under multiplication. The factor $A(1-y)$ has both minima nonnegative by its degree bounds. The minima of $U$ are at least $0,-1$ and $v(f(m))\ge a+1$. For the exponential use $v(k!)\le k-1$ at $k\ge1$, giving minima at least $a,a-2$ after removing 1. This also proves convergence of the operations. They give the claimed formal series after expansion at $z=0$ since $I$ has zero constant there.


## 4. The binomial criterion

Put $a=v(m(m+1))\ge7$, $J_0=2^{a-1}$, $\lambda=\Lambda(m)$, and
$$
 C_0=\binom{2m-1-\lambda}{m-1}.
$$
**Criterion.** If $v(C_0)<a-2+J_0/10$ then $v(S_m)=v(C_0)$, so $L_m\ne0$.

To prove it, (1) and the change of variable in the coefficient residue give
$$
 S_m=[z^{m-1}] y^{-m-1+\lambda}
              \left(A(z)+\sum_j E_jy^j\right).
$$
All generalized binomial coefficients with upper entry in $\mathbb Z_2$ are integral by continuity. Thus (2) permits termwise coefficient extraction. The contributions with $|j|\ge J_0$ in each sum are negligible at the precision of the criterion by (2) and $J_0/5\ge a-2+J_0/10$.

For $1\le j<J_0$ the ratio of the binomial at $a_j$ to $C_0$ is
$$
 \prod_{i=1}^j\frac{m-i}{2m-\lambda-i}.
$$
If $2^a\mid m$ its valuation is zero. If $2^a\mid m+1$ it is $1-v(j+2)$ by telescoping valuations. These evaluations use $v(\lambda)\ge a+1$. In both cases the bound for $a_j$ gives a strictly positive total relative valuation.

For $1\le j<J_0$ the binomials at $E_j,E_{-j}$ divided by $C_0$ are respectively
$$
 \prod_{i=1}^j\frac{m+1-\lambda-i}{2m-\lambda-i},\qquad
 \prod_{i=1}^j\frac{2m-1-\lambda+i}{m-\lambda+i}.
$$
In the even case the valuations are $a-v(j),a+1-v(j)$ because $v(\lambda)\ge2a+1$. In the odd case the first valuation is $1-v(j+1)-v(j+2)$. For the second it is $1-a$ for $j=1,2$ and at least $2-v(j-1)-v(j-2)$ for $j\ge3$, using $v(2m+2-\lambda)\ge a+1$. All these bounds exceed $-a$ since consecutive integers cannot both be even. Hence (2) shows that only the term $a_0 C_0$ survives at the asserted valuation.

For application write $s(m)$ for the binary digit sum. The identity $v(\mathcal U_m)=v(S_m)+1-s(m)$ and $v\binom{2m-1}{m-1}=s(m)-1$ show that the answer in the criterion is
$$
 v(\mathcal U_m)=\sum_{i=m+1}^{2m-1}\big(v(i-\lambda)-v(i)\big). \tag{3}
$$
To bound $v(C_0)$, note that $v(C_0)\le\max_{m+1\le i\le2m-1}v(i-\lambda)$. Indeed counting integers in the numerator interval in a prescribed residue class modulo $2^b$ differs from $\lfloor(m-1)/2^b\rfloor$ by at most one for every $b$.

## 5. Nonvanishing along two kinds of sequences

First put $m=M4^a+J2^a$ with $M\ge0$ fixed and $J$ positive odd, $J<2^{a-1}$. In (3) only multiples of $4^a$ are relevant because $v(\lambda)\ge 2a+1$. These multiples are $d4^a$ for $M<d\le 2M$. For fixed $J$ and each such $d$, the series
$$
 \Lambda(MY^2+JY)-dY^2
$$
is restricted over $\mathbb Z_2$ and not identically zero. Otherwise the analytic series in $m$
$$
 (dm-M\Lambda(m))^2-dJ^2\Lambda(m)
$$
would vanish identically by substituting $m=MY^2+JY$ and using its invertible linear term. But its value at $m=-1$ is $d^2$, since $\Lambda(-1)=0$. At $Y=2^a$ the valuation is therefore eventually a finite affine function of $a$ with slope at least two, by retaining the first nonzero Taylor coefficient. All the other $i$ have $v(i-\lambda)<2a$. This proves the criterion for all sufficiently large $a$, and (3) gives
$$
 v(\mathcal U_m)=\sum_{M<d\le2M}
 \big(v(d-\Lambda(m)/4^a)-v(d)\big). \tag{4}
$$
This proves the eventual affine formula with nonnegative slope, also for $M=0$ with an empty sum.

For $m=J2^a-1$ with $J$ fixed positive odd, the only relevant terms are $d2^a$ with $J\le d\le2J-1$. The series
$$
 \Lambda(JY-1)-dY
$$
is nonzero since its value at $Y=1/J$ is $-d/J$ by $\Lambda(0)=0$. The same argument now gives the criterion and
$$
 v(\mathcal U_m)=\sum_{J\le d<2J}
 \big(v(d-\Lambda(m)/2^a)-v(d)\big) \tag{5}
$$
for all sufficiently large $a$. Each slope in (5) is nonnegative.

## 6. A bound uniform in the lower block

The [finite Laurent polynomial calculation](residue.py) gives $R(0)\equiv20\bmod32$. To reproduce it, solve for $w=W/z$ with $V=W\partial_x W$ by the fixed point equation $w=y+wV-2yW\partial_x V$ and start at 1. Modulo two its linearized right side is $L(H)=zH+z^2\partial_zH$ with $L^2=0$. Two iterations gain at least one digit by Taylor expansion. The equation for $G$ gains one digit per iteration from its factor 2. Substituting in $H$ gives the stated residue. This computation is used only in this section and the next.

Take $m=M4^a+J2^a$ and allow $1\le J<2^a$ odd. To include the entire lower block, for $v(i)\ge2a$ the possible $i=d4^a$ now have $M<d\le2M+1$. Put $k=M2^a+J$. Then
$$
 \lambda/4^a=2 k^2(1+2^a k)R(2^a k)\equiv40\bmod64.
$$
The extra candidate $2M+1$ is odd, hence cannot match. For odd $k,l$ in the same residue class modulo 4 the values of this function $F(k),F(l)$ satisfy
$$
 v(F(k)-F(l))=4+v(k-l)
$$
for $k\ne l$. In fact the change from $k^2$ has this valuation since $v(k+l)=1$ and $v(R(2^a k))=2$. The remaining variation has valuation at least $1+a+v(k-l)$ by integrality of the restricted series.

If $L_m=0$, the criterion fails, so some $i$ has
$v(i-\lambda)\ge a-2+2^{a-1}/10$. For every $a\ge10$ this bound exceeds $3a+4$. Therefore $i=d4^a$, $M<d\le2M$, $d\equiv40\bmod64$ and $v(d-F(k))>a+4$. Each $d$ permits at most one $J$ in each odd residue class modulo 4, by the exact distance formula and $|J_1-J_2|<2^a$. This proves the asserted uniform bound, even if $M$ varies with $a$.

For fixed $M,J$ put
$$
 Q(Y)=2(J+MY)^2(1+JY+MY^2)R(JY+MY^2),
 \qquad Q(2^a)=F(k).
$$
The same calculation gives $R(0)\equiv33940$ and $R(256)\equiv50324$ modulo $2^{16}$. Taylor expansion gives $R'(0)\equiv64\bmod256$. In particular
$$
 Q'(0)=4JM R(0)+2J^3(R(0)+R'(0)),\qquad v(Q'(0))=3.
$$
Thus $v(Q(2^a)-Q(0))=a+3$ for $a\ge10$, and a zero requires
$$
 v(d-2J^2R(0))=a+3.
$$
For $M<2^{a+3}$ this determines at most one $a$ in the stated range. Indeed, in two such instances the corresponding $d$'s are congruent modulo $2^{\min(a,a')+3}>M$ and both lie in $(M,2M]$, so they coincide. For fixed $M,J$, (4) also shows that the eventual slope is zero unless a $d$ in that interval equals $Q(0)$, in which case it is one.

## 7. Separation for odd indices

Write $P(T)=2(T-1)^2R(T-1)$, so that $\Lambda(T-1)=TP(T)$. The same [calculation](residue.py) yields
$$
 R(-1)\equiv36468,\qquad R(63)\equiv28276\pmod{2^{16}}.
$$
Since $R$ is restricted over $\mathbb Z_2$, Taylor expansion at $-1$ modulo $2^{12}$ shows $R'(-1)\equiv0\bmod64$. Thus $v(P'(0))=4$ by $P'(0)=-4R(-1)+2R'(-1)$. For unequal $T,T'$ divisible by $32$, the divided difference is $P'(0)$ modulo $32$, giving
$$
 v(P(T)-P(T'))=4+v(T-T').
$$

Suppose $T=J2^a$, $J$ odd, $a\ge10$, and $L_{T-1}=0$. By the binomial criterion some $i$ satisfies
$$
 v(i-\Lambda(T-1))\ge a-2+2^{a-1}/10>3a+8 .
$$
Hence $i=d2^a$ with $J\le d<2J$ and $v(d/J-P(T))>2a+8$. Comparing with $P(0)$ gives
$$
 v(d/J-P(0))=a+4. \tag{6}
$$
In particular $(2R(-1)-1)J\bmod 2^{14}$ is smaller than $J$, which already forces $J\ge485$ by the calculation above. When $J<2^{a+4}$ and $b=\lfloor\log_2 J\rfloor$, $d-J$ equals the least residue of $(P(0)-1)J$ modulo $2^{b+1}$. Thus (6) determines at most one $a$ in that range. For fixed $J$, $v(P(J2^a)-P(0))=a+4$ shows from (5) that the eventual slope is zero unless some $d$ in $[J,2J)$ equals $JP(0)$, when it is one.

For two such zeros suppose $JJ'<2^{\min(a,a')+4}$. By (6), $dJ'-d'J$ is divisible by $2^{\min(a,a')+4}$, yet its absolute value is less than $JJ'$. Thus $d/J=d'/J'$ and (6) forces $a=a'$. The stronger approximation to $P(T)$ gives $v(P(T)-P(T'))>2a+8$, so if $J\ne J'$ then $v(J-J')>a+4$. This contradicts $|J-J'|<2^{a+4}$. We obtain the claimed separation.

For example, at each $a\ge10$ there is at most one zero with $J<2^{(a+4)/2}$. In the region $J\le 2^{\theta a}$, $0<\theta<1/2$, there are only $O_\theta(1+\log\log X)$ zeros up to depth $X\ge3$, since two successive exponents satisfy $a'>(1/\theta-1)a$.

The argument leaves open zeros where the shifted binomial coefficient is exceptionally small in the two-adic norm. The criterion has no converse.

