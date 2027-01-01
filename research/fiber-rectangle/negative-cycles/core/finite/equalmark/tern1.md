# A ternary digit criterion for the original equal-weight scalar on the disc m = 1 mod 3

Yuta Shibahara proposed the single-bracket problem and the investigation of the equal-weight point. This unrefereed derivation and its exact Laurent-polynomial check were prepared by ChatGPT. We use the [reversed series](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/eleventh/layers.md) and the [3-adic substitution and height estimates](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/hamming/rays.md). The latter treats the disc at $-1$ where $f(m)$ is divisible by 3. Here $f(m)$ is a unit, so integrality **after** integration requires a different calculation.

## The theorem

For all $m=1+3n$, $n\ge0$, the original scalar satisfies

$$
 \boxed{
 S_m=\frac{L_m}{4^{m-1}(m-1)!}\in\mathbb Z_3,\qquad
 S_m\equiv\binom{\delta(n)}{n}\pmod3 .} \tag{1}
$$

The explicit restricted analytic function $\delta(n)$ is defined in (4) below. If each ternary digit of $n$ is at most the corresponding digit of $\delta(n)$, then $v_3(L_m)=v_3((m-1)!)$. This digit test is **equivalent** to attaining that valuation. It only requires the first $1+\lfloor\log_3 n\rfloor$ digits when $n>0$. By the marked-moment identity $V_m(1)=(-1)^{m+1}L_m/4^{m-1}$ it excludes a root at $1$ for this entire set. Failing the test only implies a higher valuation.

Here is an infinite family with no condition to check. Define $A(q)=\delta(3q)/3$. Then $A(0)\equiv26\bmod27$ and

$$
 A(q)=A(0)+9q+27H(q),\qquad H\in\mathbb Z_3\langle q\rangle.
$$

For each $h\ge0$ let $r_h$ be the **unique** integer in $[0,3^h)$ satisfying $A(r_h)\equiv-1\bmod3^{h+2}$. Then

$$
 \boxed{m=1+9(r_h+u\,3^h),\quad 1\le u\le8
       \quad\Longrightarrow\quad S_m\in\mathbb Z_3^\times.} \tag{2}
$$

Indeed $(A(q)+1)/9$ preserves 3-adic distances, since the remaining term after its linear part is three times an integral restricted series. It permutes the residue classes modulo each $3^h$, so $r_h$ can be found by testing one ternary digit at a time. The first $r_h$ are $0,0,6,24$. For $q=r_h+u3^h$ one has $q<3^{h+2}$ and the first $h+2$ digits of $A(q)$ are all 2. Consequently $n=3q$ passes the digit test. This produces nonzero equal-weight values at unbounded depths.

## 1. Reversed equation

Let $D=x\partial_x$ and denote $\partial_x$ by a prime. Set

$$
 W=x+W^2W'-2xW(WW')',\qquad
 V=WW',\qquad \beta=(W^2V'-V^2/2)/x,\qquad K=W^3/x^2 .
$$

The solution $W=x+O(x^2)$ is unique by degree. Use $f=2m^2(m+1)$, $a=3m^2+2m$, $b=3m+1$, and the unique solution $U=O(x)$ of

$$
 U=KG,\qquad G=1-2\{aU-b(DU+fU^2)+D^2U+3fU\,DU+f^2U^3\}.
$$

Then the reversed-equation identity is

$$
 S_m=(m+1)[x^m]\beta G\exp\left(f\int_0^x U\,d\log x\right).
 \tag{3}
$$

For example, this follows by setting $Y=Z-\phi(D)(KZ)$ in the reversed equation $DZ=f(m-D)(KZ)$, where $f(u)=2u^2(u+1)$, $\phi(v)=(f(m-v)-f(m))/v$, $Z(0)=1$. Then $DY=fKZ$, $G=Z/Y$ and (3) follows from the coefficient formula $(m+1)[x^m]\beta Z$.

Put $w=1+z$, $d=1+z^3$, $x=zd$, $h_z=1+4z^3$. Use the 3-adic completion of the Laurent polynomials in $w$. This ring embeds in series at $z=0$ digit by digit, by clearing powers of $1+z$. In that ring put

$$
 R_m=\frac{h_z}{d}\frac{U}{z},\quad
 r_m=[w^{-1}]R_m,\qquad
 \delta(n)=\frac{f r_m-3m-4}{3},\qquad m=1+3n .
 \tag{4}
$$

The integral in (3) is $\int_0^z R_m\,dz$ before multiplication by $f$. We will establish $R_m\equiv w^{-1}\bmod3$ and

$$
 v_3([w^i]R_m)>v_3(i+1)\quad(i\ne-1).
 \tag{5}
$$

## 2. Laurent lifts and integrability

In characteristic three $W=zw^2$, $V=z$, $K=z$, $D=z\partial_z$ and $U=z/w$. The first solution follows by substitution, as does the second using $a=2,b=f=1$ in $\mathbb F_3$. In particular $G=1/w$ and $R_m\equiv1/w$. This gives integrality of $\delta$ since $4\equiv1\bmod3$.

We write a Laurent series digitwise as $\sum_{j\ge0}3^j P_j(w)$, using height to mean the maximum absolute exponent of a Laurent polynomial. Representatives need not be canonical. By the estimates in [hamming/rays.md, §2](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/hamming/rays.md), the bounds for the parameters independent of $m$ are

* $K$ has height at most $100j+22$ at digit $j$.
* $D$ increases the height by at most $8+3i$ at additional digit cost $i$.
* $h_z/d$ has height at most $6+2i$ at digit $i$.

For completeness $W$ is lifted with the inverse linearization in [sixth/lift.md, §2](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/sixth/lift.md), with basis $1,z,z^2$ over $\mathbb F_3[w^3,w^{-3}]$. The inverse costs at most 7 in height. Since the equation is cubic with at most two derivatives, the induction there as sharpened in hamming/rays.md gives $100j-40$ for the positive digits of $W$. The powers of $h_z^{-1}$ or $d^{-1}$ are expanded by a geometric series around $w^{-3}$.

For the new disc the linearization of $U-KG$ at the above solution, with $m\equiv1\bmod3$, is

$$
 \mathcal L=1-z(D^2-D-1/w).
$$

Multiplication on $1,w,w^2$ over $\mathbb F_3[w^3,w^{-3}]$ gives, with $l=w^3$,

$$
 [\mathcal L]=\begin{pmatrix}-1&-1&l-1\\0&-1&-1\\-1/l&0&-1\end{pmatrix},
 \qquad [\mathcal L]^{-1}=
 \begin{pmatrix}1&-1&l\\1/l&(2l-1)/l&-1\\-1/l&1/l&1\end{pmatrix}.
$$

The inverse costs at most 5 in height. Cancel the residual at each digit with this inverse. The positive digits of $U$ can be taken of height at most $300j-80$. In detail, a term in the residual using only the zeroth digit of $U$ costs at most $100j+22+16+3$ in height before inversion. A term using a single positive digit $j-i$ has $i\ge1$ at the step that constructs digit $j$. Its height is bounded by $300(j-i)-80+100i+22+16+2$. With two or more positive digits the extra saving of 80 absorbs the constant costs even for $i=0$. Lower digits carried through division of the residual by $3^j$ fit the same bounds. Every representative for $U$ may be chosen to vanish at $z=0$, since the correction there vanishes modulo 3. Division by $z=w-1$ then does not increase the height. Thus $300j+8$ bounds the height for $R_m$.

All lifts may be carried out over $\mathbb Z_3\langle n\rangle$ for $m=1+3n$. More precisely a coefficient of $n^j$ carries $3^j$ because the Taylor expansion of the defining equation in $m-1$ has integral coefficients, the linearization is invertible at every digit and $m-1=3n$. Equivalently lift with $m-1$ as formal variable using the same inverse degree by degree, then substitute. These operations agree with the unique triangular solution in $x$.

If $[w^i]R_m$ has valuation $j\ge7$, then $|i+1|\le300j+9<3^j$, proving (5) in this range. For lower valuations [tern1.py](tern1.py) gives an exact finite Laurent check at $n=0,\ldots,6$ modulo $3^7$. These seven checks suffice since at this precision the degree in $n$ is at most 6. For each fixed $i\ne-1$ the requirement is divisibility by $3^{\min(7,1+v_3(i+1))}$. Newton interpolation on the seven consecutive points expresses the polynomial using forward differences times integral binomial values, so this divisibility holds for every integer $n\ge0$. No division by a possibly nonunit interpolation determinant is used.

## 3. Extraction

Write $R_m=\sum_i R_i w^i$. From (5) the series

$$
 I=\sum_{i\ne-1}\frac{R_i}{i+1}(w^{i+1}-1)
$$

is divisible by 3 in the completed Laurent ring. It converges there by the linear height bound, since the loss from dividing by $i+1$ is logarithmic in its absolute size. Hence $\exp(fI)\equiv1\bmod3$. The omitted term in the integral supplies exactly $w^{fr_m}$, expanded at $z=0$. In (3) the differential for coefficient extraction changes by $h_z/d$ and the factor $x^{-m}$ contributes $z^{-m}d^{-m}$. In characteristic three $\beta=z(w+1)/w^3$, $h_z/d=1$, $d=w^3$. We obtain

$$
 S_m\equiv 2[z^{m-1}](w+1)w^{fr_m-3m-4}
          =2[z^{3n}](2+z)w^{3\delta(n)}
          \equiv\binom{\delta(n)}{n}\pmod3 .
$$

This also proves $S_m\in\mathbb Z_3$. The digit test is the expansion of $(1+z)^{\delta(n)}$ as a product of $(1+z^{3^j})^{\delta_j}$ over its ternary digits.

Finally the seven values of $\delta(n)$ modulo $729$ from the certificate are $564,474,348,105,150,645,51$. The coefficients of $n^j$ for $j\ge1$ in $\delta$ are divisible by $3^{j-1}$, as seen above. Therefore $A(q)=\delta(3q)/3$ is integral and its coefficients from degree three on vanish modulo 27. The three values $A(0),A(1),A(2)$ modulo 27 are $26,8,17$. Interpolation of a quadratic at these three points uses only unit denominators. This proves the formula for $A$ and completes the proof of (2).

Run the finite verification with assertions enabled.

~~~sh
python3 -B tern1.py | diff -u tern1.txt -
~~~

The [output](tern1.txt) also lists the first four levels of (2). The theorem covers every level without a cutoff. The unresolved portion of the equal-weight conjecture includes failures of the ternary digit criterion and other residue classes.
