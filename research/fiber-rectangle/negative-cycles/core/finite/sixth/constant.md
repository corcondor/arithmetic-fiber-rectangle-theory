# A common 3-adic limit

Keep the notation and hypotheses on $k$ from [the lifting argument](lift.md). Define $q=k3^{a-1}$, $n=3q$ and

$$
 Z_{k,a}=\frac{S_{k3^a}}{(-1)^k\binom{4q}{q}}.
$$

**Theorem.** There is a single $\mathcal C\in\mathbb Z_3$ independent of $k$, with $\mathcal C\equiv18\pmod{27}$, such that $Z_{k,a}\to\mathcal C$ as $a\to\infty$. More precisely, take $M\ge3$, $v=v_3\binom{4k}k$, $b=\lfloor\log_3 k\rfloor$. Then

$$
 a\ge M+v+\max(b,M+2)
 \quad\Longrightarrow\quad
 Z_{k,a}\equiv\mathcal C\pmod{3^M}.
$$

**Proof.** At any precision $m\ge3$ define the projected Laurent polynomial of Section 3 of the lifting argument by $R_m(d)=\sum_\ell c_{m,\ell}d^{-\ell}$. Coefficients at successive precisions are compatible because of the injective embedding into series in $z$. The coefficient sum is zero modulo $3^m$, by $C(0)=0$ and $d(0)=1$. Therefore the compatible residues

$$
 \mathcal C\equiv\tfrac14\sum_{\ell\ge1}c_{m,\ell}\pmod{3^m}
$$

define a 3-adic integer. At $m=3$ the explicit formula for $R_3$ gives $-9/4\equiv18\pmod{27}$.

Put $m=M+v$. The hypothesis gives $a-b\ge m$, so $S_n$ is computed by the same residue formula modulo $3^m$. Dividing by the displayed binomial loses precisely $v$ digits of absolute precision. The index bound $|\ell|\le3\cdot 3^m+1$ implies $v_3(j)\le m+1$ for all positive indices $j$ appearing in the quotient products in Section 3. Thus $v_3(q/j)\ge a-m-2\ge M$. The binomial quotient is congruent to one when $\ell\ge1$ and to $3/4$ otherwise, now modulo $3^M$. Since $q$ has the same parity as $k$, summing and using the zero coefficient sum gives the asserted congruence.

In fact the binomial normalization itself converges to a nonzero $\mathcal B_k\in\mathbb Z_3$ of valuation $v$, since

$$
 \frac{\binom{12q}{3q}}{\binom{4q}{q}}
 = \prod_{1\le j\le 3q,\ 3\nmid j}(1+9q/j)
 \equiv1\pmod{3^{a+1}}.
$$

Consequently $S_{k3^a}\to(-1)^k\mathcal C\mathcal B_k$. Both convergence statements are 3-adic. They concern the leading coefficients of the specified Lie words.

## Verification

Run `python -B constant.py` with Python 3.10+ for a direct implementation of the Laurent lifts. It checks the defining equations at each precision, the bounds on Laurent exponents, and consistency of reduction. The [saved output](constant.txt) gives

$$
 \mathcal C\equiv12545217\pmod{43046721},\qquad 43046721=3^{16}.
$$
