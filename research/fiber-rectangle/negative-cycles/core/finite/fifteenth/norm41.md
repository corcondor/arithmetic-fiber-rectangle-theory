# A norm identity for the cubic bracket, the Fourier coefficient and the two residue signs

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

This calculation uses the nonlinear term of the given equation, the class group of the field selected by the [three-shift test](selector.md), and the alternating sum of its singular moduli. The norm identity is a polynomial identity in characteristic 41. We also give the exact integral difference prior to reduction.

## 1. The integer identity

Let $W_t=x+t\{W_t^2 W_t'-2xW_t(W_t W_t')'\}$. Write $L_3(t)$ for the degree-three bracket evaluation with the triangular seed and operator kept fixed as functions of $W_t$. The original equation is at $t=1$. By rescaling the equation, $W_t=W(tx)/t=x-tx^2+10t^2x^3+\cdots$. The [degree-three formula](../ninth/grid.md), or direct application of the two triangular factors to $(W_t\partial_x)^3W_t$, gives

$$
L_3(t)=16(192-984t+900t^2)=192(16-82t+75t^2).
$$

In particular $L_3(0)=3072$ and $L_3(1)=1728$. The [two inverse parameters](pullback.md) of the actual trajectory give

$$
-\frac{L_3'(0)}{16}=c_q-c_X=[q]\frac{E_4^2}{E_6}=984=24\cdot41.
$$

Thus 41 is the unique prime greater than 3 at which this polynomial becomes even. The derivative is at the linear input $W_0=x$, not at $W_1$.

Put $D=-32231$, $\omega=(1+\sqrt D)/2$ and $g(s)=s^2-s+(1-D)/4$. The common residue $c_q\equiv c_X\equiv18\bmod41$ satisfies $g(18)=204\cdot41$. The simple factor $m+1$ in $f(m)$ motivates the shift $m=-1-c$ in the [two-root comparison](pullback.md). Thus $m-1=-2-c$. Set

$$
N=N_{K/\mathbb Q}(-2-\omega)=g(-2)=8064 .
$$

The equality $g(18)-g(-2)=(18+2)(18-2-1)=300$ is independent of the discriminant. This is exactly $900/3$, the rescaled quadratic coefficient of $L_3(t)$. Comparing the linear and quadratic terms gives the **integer identity**

$$
\boxed{\frac{L_3(t)}{48}=64-Nt^2+41t(204t-8).} \tag{1}
$$

Here $41\cdot8=984/3$ is the rescaled Fourier term, and $41\cdot204$ is the value of the minimal polynomial at the chosen root representative.

### The exact quadratic field of the deformation

The quadratic polynomial itself determines a real quadratic field. Set
$
 E=\mathbb Q(\sqrt{481}),\qquad 481=13\cdot37,\qquad
 \theta=(41+\sqrt{481})/16 .
$
Indeed the discriminant of $16-82t+75t^2$ is $4\cdot481$. Direct trace and norm give an identity **over the rationals**:
$
 \boxed{
 \frac{L_3(t)}{L_3(0)}=N_{E/\mathbb Q}(1-\theta t),\qquad
 192\operatorname{Tr}_{E/\mathbb Q}\theta=984=[q]E_4^2/E_6 .
 }
$
Here $\operatorname{Tr}\theta=41/8$ and $N\theta=75/16$. Thus the original $L_3(1)=3072\cdot(9/16)=1728$ follows by specialization. The two conjugate parameters become negatives of one another exactly at 41 among odd primes. Since $481/256\equiv3\bmod41$ is a nonsquare, 41 is inert in $E$. In contrast it splits in $K$.

## 2. The class-group contribution

In the [class-field convention](orbit41.md) let $j_k$ correspond to $\mathfrak p^k$ for $\mathfrak p=(41,\omega-18)$ and $0\le k<242$. Define

$$
A=\sum_{k=0}^{241}(-1)^k(j_k-1728)=C\sqrt{193},\qquad
\Omega=\overline A=\sum_{k=0}^{241}(-1)^k\beta^{41^k},\qquad
\beta=\overline{j_0-1728}.
$$

We reduce at a prime above $\mathfrak p$ in the Hilbert class field. Either direction of the Frobenius orbit gives the same sum. Changing the starting label can change the sign. The restriction to the alternating component is natural: there is a unique nontrivial quadratic character of this cyclic class group, and Frobenius acts by $-1$ there. Thus $\Omega^{41}=-\Omega$ and $\Omega$ lies in $\mathbb F_{41^2}$. It is nonzero by the following exact computation.

From the [certified real integer](genus41.txt), $C\equiv25\bmod41$, and hence $193C^2\equiv3$. Independently [norm41.py](norm41.py) computes the entire square of the alternating sum in the power basis modulo the [shifted Hilbert polynomial](hilbert41.txt). The constant coefficient is 3 and every higher coefficient is zero. Therefore

$$
\boxed{\Omega^2=3=\frac{N}{64}\quad\text{in }\mathbb F_{41}.} \tag{2}
$$

The right equality also follows directly from $N=8064=64\cdot126$. The left equality uses this particular CM orbit. It is a finite arithmetic certificate for its alternating sum, not a general rule assigning CM values to ODEs.

Combining (1) and (2), the norm of a polynomial means multiplying by its coefficientwise conjugate, which fixes $t$:

$$
\boxed{
\frac{L_3(t)}{L_3(0)}=1-3t^2
=N_{\mathbb F_{41^2}/\mathbb F_{41}}(1+t\Omega)
\quad \text{in }\mathbb F_{41}[t].} \tag{3}
$$

In the common algebraic closure of the residue fields this also reads $\bar\theta=\pm\Omega$, since both squares equal 3. In particular the two norms come from the same conjugate pair after reduction. The real quadratic fields $E=\mathbb Q(\sqrt{481})$ and $\mathbb Q(\sqrt{193})$ are distinct. The latter is the real quadratic component of the class field of $K$. The specialization at $t=1$ gives $L_3(1)/48\equiv64(1-\Omega^2)\equiv36\equiv D\bmod41$. This congruence does not determine the integer 1728 uniquely. The direct polynomial calculation does give the integer.

## 3. Why the signs differ

By Euler's criterion $3^{20}\equiv-1\bmod41$. Thus (3) is a unit for every $t\in\mathbb F_{41}$. On the other hand, the two possible values $c=18,24$ of $\omega$ in the two residue fields give

$$
(-2-18)(-2-24)\equiv N\equiv 8^2\Omega^2\bmod41 .
$$

Their product is a nonsquare for the very same reason. At 18 the shifted value is $21\equiv12^2$, so only 18 gives the square. The associated $m=22$ also has $M(m)=0$ for the [actual ODE multiplier](selector.md). The conjugate $m=16$ fails both tests. The other multiplier roots must still be checked to conclude that every possible zero satisfies $(\frac{m-1}{41})=+1$.

## 4. Sharpness and scope

The [computed defects](norm41.txt) satisfy

$$
\frac{N-64\cdot193C^2}{41}\equiv2,\qquad
\frac{L_3(1)/48-D}{41}\equiv8\pmod{41}.
$$

Also $(256\cdot193C^2-481)/41\equiv29\bmod41$, and $\operatorname{Tr}\theta=41/8$ is nonzero modulo $41^2$. In particular the natural integer lifts of these equalities already disagree modulo $41^2$. The norm from $K$ in (1) is distinct from the finite-field norm in (3). The latter comes from the quadratic component of the class orbit. The field $K$ itself splits at 41. The deformation is the one specified above, and the statement concerns depth three. It supplies neither an all-depth norm formula nor the missing assertion about every inert prime.
