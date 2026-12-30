# The quadratic field of the prime condition and a generator above 41

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Yuta Shibahara proposed studying the link between 41 and imaginary quadratic fields after noticing the exceptional index $m_{41}=2$ in Part XIII. This note investigates the field attached to the separate quadratic sign condition.

The [first quadratic certificate](../thirteenth/upgrade.txt) uses 167 and 193. Its product of two signs is a single Kronecker character. The associated field is different from the [square lattice field](fourier41.md). We give an explicit ideal-class calculation for this particular certificate and an equivalent modular test for its conjecture. The test still requires a nonvanishing proof.

## 1. Why the sign is an inertness condition

Write
$$
 D=-167\cdot193=-32231,\qquad K=\mathbb Q(\sqrt D),\qquad
 \chi(n)=\left(\frac{n}{167}\right)\left(\frac{n}{193}\right).
$$
Since $167$ is $3\bmod4$ and $193$ is $1\bmod4$, quadratic reciprocity gives $\chi(n)=(D/n)$ on odd primes. At 2 both signs are positive and $D\equiv1\bmod8$. This proves the equality for all positive integers. The squarefree integer $D\equiv1\bmod4$ is the field discriminant. For primes away from $167,193$,
$$
 \chi(p)=-1\quad\Longleftrightarrow\quad p\text{ is inert in }K .
$$
This follows by testing the roots of $T^2-T+8058$, the equation of $\omega=(1+\sqrt D)/2$.

The signs at $11$ are $+1,-1$. The signs at $41$ are $-1,-1$. Thus **11 is inert, and 41 splits**. In particular 41 is outside the negative-sign set. At $41$ the discriminant is $36\bmod41$, and the two roots are $18,24$.

## 2. A cyclic class group of order $2\cdot11^2$

**Proposition.** Set $\mathfrak p=(41,\omega-18)$. Then
$$
 \boxed{\quad \operatorname{Cl}(K)=\langle[\mathfrak p]\rangle
       \simeq\mathbb Z/242\mathbb Z.\quad}
$$

**Exact finite proof.** Use the classical correspondence of primitive positive forms and ideal classes, taking $(a,b,c)$ to the class of $(a,(-b+\sqrt D)/2)$. For reduction see [the Hamburg notes, Theorem 5.5](https://www.math.uni-hamburg.de/personen/charlton/teaching/primes_17/primes.pdf#page=36). One representative of each proper class is obtained by enumerating
$$
 1\le a\le\lfloor\sqrt{|D|/3}\rfloor=103,\qquad
 -a<b\le a,\qquad c=(b^2-D)/(4a)\in\mathbb Z,\qquad c\ge a,
$$
retaining $\gcd(a,b,c)=1$ and $b\ge0$ if $a=c$. There are 242 forms.

Lift the root $r_1=18$ of $g(T)=T^2-T+8058$ to $r_k\bmod41^k$ by
$$
 r_{k+1}=r_k+41^k\left(-\frac{g(r_k)}{41^k}(2r_k-1)^{-1}\bmod41\right).
$$
The ideal $(41^k,\omega-r_k)$ has quotient of size $41^k$ and only $\mathfrak p$ lies above it, so it equals $\mathfrak p^k$. Reduce
$$
 \left(41^k,\ 2r_k-1,\ g(r_k)/41^k\right)
$$
by translating the middle coefficient into $(-a,a]$ modulo $2a$, updating $c$ by the discriminant equation, and replacing $(a,b,c)$ by $(c,-b,a)$ when $c<a$. Each swap decreases the positive leading coefficient. If $a=c$, the swap can fix the final sign. The [checker](fields41.py) verifies that the 242 successive reduced forms equal the entire enumerated set. In particular:

| $k$ | $a$ | $b$ | $c$ |
|---:|---:|---:|---:|
|1|41|35|204|
|2|48|−37|175|
|11|51|35|164|
|22|31|3|260|
|121|90|13|90|
|242|1|1|8058|

Since $242=2\cdot11^2$, even just the nonprincipal rows $22,121$ and the principal row $242$ prove the claimed order. Conjugating the choice of prime at 41 gives the inverse generator.

For comparison, the same enumeration gives $h(-167)=11$, $h(-164)=8$ and $h(-4)=1$. The discriminant of $\mathbb Q(\sqrt{-41})$ is $-164$. It is not the discriminant defined by the two signs. The number 41 here is a **norm** of an ideal in $K$. The character was chosen from a finite certificate, and the group computation does not show it to be canonical for the original differential equation.

## 3. A weight-one CM eigenform and a sharp congruence at 11

Let $\zeta=\zeta_{121}$ be a primitive root of unity, and take the ideal class character $\psi([\mathfrak p])=\zeta$. It is well defined by the proposition. With $q=e^{2\pi i\tau}$ define
$$
 f_\psi=\sum_{\mathfrak a\ne0}\psi([\mathfrak a])q^{N\mathfrak a}
       =\sum_{n\ge1}a_n q^n,\qquad
 E=121+\sum_{n\ge1}\left(\sum_{d\mid n}\chi(d)\right)q^n .
$$
The sum is over integral ideals. These are weight-one forms on $\Gamma_0(32231)$ with character $\chi$. The first is a normalized CM cusp eigenform and the second is Eisenstein. This is the classical binary theta construction, see [E. Kani, *The Space of Binary Theta Series*, Theorem 1 and Corollary 29](https://mast.queensu.ca/~kani/papers/2013K.pdf). The discriminant is fundamental and $\psi$ has order 121, so it is nonreal and primitive.

Indeed, for an ideal $I$ of class $C$ its norm form is $Q_I(z)=N(z)/N(I)$ on $I$. Nonzero $z$ correspond, up to the two units, to integral ideals $(z)I^{-1}$ of class $C^{-1}$. Thus one half the sum of the 242 binary theta series weighted by $\psi(C)^{-1}$ is exactly $f_\psi$, including the zero constant term. The unweighted half sum has constant term $242/2=121$. Its positive coefficients count ideals of each norm, hence are the indicated divisor sums by prime factorization.

For unramified primes the formula is particularly simple:
$$
 a_p=\begin{cases}
 0 & \chi(p)=-1,\\
 \zeta^k+\zeta^{-k} & \chi(p)=1,\quad [\mathfrak q]=[\mathfrak p]^k,\quad N\mathfrak q=p.
 \end{cases}
$$
The second expression cannot vanish, as $\zeta^{2k}$ has odd order. At any prime of the coefficient field above an odd $p$ it still cannot vanish on reduction, since $-1$ has order two. In particular $a_{11}=0$ and $a_{41}=\zeta+\zeta^{-1}$.

Let $\Pi=\zeta+\zeta^{-1}-2=(\zeta-1)^2/\zeta$ and normalize $\nu_{11}(11)=1$. As $\Phi_{121}(1+X)$ is Eisenstein at 11 (its reduction is $X^{110}$ and the constant is 11),
$$
 \nu_{11}(\Pi)=1/55,\qquad
 \boxed{\quad f_\psi\equiv E\pmod{\Pi},\qquad [q^{41}](f_\psi-E)=\Pi.\quad}
$$
The congruence is coefficientwise in the valuation ring. Conjugate ideals pair, and $\zeta^k+\zeta^{-k}-2=(\zeta^k-1)^2/\zeta^k$ is divisible by $\Pi$. A self-conjugate ideal has character 1. The constant term $121$ is divisible by $\Pi$ as well. The coefficient at 41 proves the valuation is sharp. In particular this is a congruence modulo the uniformizer of the real cyclotomic field at 11. The stronger congruence modulo the rational integer 11 fails.

The positive coefficients of $(f_\psi-E)/\Pi$ reduce to
$$
 B_n=\frac12\sum_{N\mathfrak a=n} k(\mathfrak a)^2\bmod11,
 \qquad [\mathfrak a]=[\mathfrak p]^{k(\mathfrak a)} .
$$
For each conjugate pair the quotient reduces to $k^2$ by the geometric sum for $(\zeta^k-1)/(\zeta-1)$. The sign of $k$ has no effect. For split $p$ with $11\nmid k$, the difference $a_p-2$ has valuation $1/55$. It has valuation $1/5$ if $11\mid k$ but $121\nmid k$, using a primitive eleventh root. It vanishes when $121\mid k$.

## 4. What this does to the desired discrepancy test

For the ordinary layer $r=1$ let $U$ and $\delta_j$ be as in [the definition](../thirteenth/scan.md). Put $x=1/(j-1728)$, $V=E_4^2/E_6$, and
$$
 \mathcal G_p=V\sum_{n=1}^{2p} [z^n]U(z;1)\,x^n.
$$
This meromorphic form has weight two and level one. By [the preceding Hecke calculation, equation (7)](../thirteenth/trace.md), for $p>32000$ the first two Fourier coefficients of $(T_p-I)\mathcal G_p$ reduce to
$$
 \delta_1,\qquad\delta_2+1968\delta_1\pmod p.
$$
Indeed $x=q+984q^2+\cdots$, $V=1+984q+\cdots$. With the weight-one eigenvalue above, the restricted conjecture is therefore **equivalent** to nonvanishing of the vector
$$
 \left(a_p,\ [q](T_p-I)\mathcal G_p,\ [q^2](T_p-I)\mathcal G_p\right)
 \quad\bmod\mathfrak P,\qquad \mathfrak P\mid p ,
$$
for every $p>32000$. No comparison of different residue characteristics is needed here.

One can even put the sign restriction into a single meromorphic weight-two test. Write $\mathcal G_p=\sum g_n q^n$ and set
$$
 \mathcal G_p^-=\frac12\sum (1-\chi(n))g_nq^n.
$$
This is a meromorphic form with trivial character on $\Gamma_0(32231^2)$. For the twist, take the linear combination of translates $\mathcal G_p(\tau+b/32231)$ weighted by $\chi(b)$ and divide by the quadratic Gauss sum. The Gauss sum identity follows by permuting the units for coprime $n$ and by cancellation at a prime dividing both $n$ and the squarefree modulus otherwise. For $M=32231$, $\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\in\Gamma_0(M^2)$, move the translation $u/M$ through $\gamma$ on the right as $v/M$ with $av\equiv du\bmod M$. The remaining matrix is integral of determinant one. The permutation $u\mapsto v$ preserves $\chi$ because $d/a$ is a square modulo $M$. Rational translations preserve meromorphy at cusps. Consequently the usual weight-two $T_p$ away from $M$ applies. Since $\chi(2)=1$, for inert $p$ the coefficients at $p,2p$ survive, and for split $p$ both vanish. As $g_1=1$,
$$
 \boxed{\quad T_p\mathcal G_p^- -\mathcal G_p\equiv0\bmod(p,q^3)
 \quad\Longleftrightarrow\quad
 \chi(p)=-1,\ \delta_1(p,1)=\delta_2(p,1)=0.\quad}
$$
Here $p>32000$ and the congruence is at the cusp. This is a reformulation. The form varies with $p$ and is meromorphic, so the agreement through two coefficients gives no global equality. For any fixed 11-adic prefix of $t$, the integers $16+22t$ can still take every residue modulo $32231$ by the Chinese remainder theorem. Neither the congruence at 11 nor this twist alone proves the desired exclusion or nonintegrality.

## 5. Checks

Run `python3 -B fields41.py` and compare [fields41.txt](fields41.txt). The checker enumerates the reduced classes and all norm representations through 100000. It verifies the divisor sums and cancellation of the first powers of class exponents modulo 121. For the 9592 primes in that range it checks the sign by reciprocity, the inverse pairs of classes and $B_p$. It finds 3014 inert primes above 32000 through 100000. This last count concerns the sign alone, without testing the discrepancies.

