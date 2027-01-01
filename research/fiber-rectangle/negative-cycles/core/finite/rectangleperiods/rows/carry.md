# A stronger row-count test from binary carries and the formal adjoint

This supplement extends the [basic criterion](README.md). Keep all its notation and assume $a\equiv3,\ b\equiv1\bmod4$. Put

$$
 \ell=\lfloor\log_2m\rfloor,\qquad u=\nu_2(h-2)-1,\qquad
 s=\min(u,\nu_2(m(m+1))).
$$

**Theorem.** If $s\ge2$ and $u+s\ge\ell$ then $\nu_2 L_m^{(a,b)}=3(m-1)-\nu_2(m)$.

For example, when $\ell\ge4$ and $\nu_2(m(m+1))\ge\lceil\ell/2\rceil$, it is enough to require $2^{1+\lceil\ell/2\rceil}\mid h-2$. Thus with $a=3$ one can achieve a provably nonzero equal-weight value by adding fewer than $2^{1+\lceil\ell/2\rceil}$ rows to $4m+2$, keeping the total of the form $4m+2+4k$ by varying the terminal generator to $\sigma_{5+4k}$. At $m=20$, for example, $h=90$ works with $a=3,b=13$, although $16\nmid h-2$. This assertion does not change the terminal weight of the original conjecture.

## 1. Divisibility of normal derivative coefficients

Work in the divided-power coordinates of the basic proof, with $\partial=\partial_t$. Write

$$
 K=(I+C\mathcal A)^{-1}\mathcal A
   =\sum_{r\ge1}(-C)^{r-1}\mathcal A^r
   =\sum_{k\ge1}J_k(t)\partial^k.
$$

The absence of a zeroth derivative follows from $K(1)=0$. The contribution of the $r$th power to $J_k$ has order at least $k+r$. Indeed, after the factor $(-C)^{r-1}/2^r$ is removed, each coefficient is a sum of integer multiples of monomials containing $r(d+1)$ factors $f$ with a total of $rd-k$ derivatives distributed among them. At least $k+r$ factors are undifferentiated. For zero-constant $f$ the divided coefficients of $f^n$ are divisible by $n!$. In the multinomial expansion a labelled set is partitioned into $n$ ordered nonempty blocks with a product of weights depending only on their sizes. Permuting the blocks leaves the product unchanged and acts freely. Consequently the contribution has valuation at least $\nu_2((k+r)!)-1$. These arguments also justify the locally finite normal expansion.

We claim for $l>0$ divisible by four that

$$
 \nu_2\left([t^{[k+l]}]J_k\right)\ge 1+\nu_2 k,\qquad k\ge1. \tag{A}
$$

For $k=1,2$, use the basic certificate, which gives divisibility by four of those normal coefficients of $\mathcal A$, and $K\equiv\mathcal A\bmod4$. An operator congruence on the divided-power ring implies the same congruence for its normal coefficients by applying it in turn to $1,t,t^{[2]},\ldots$ and subtracting terms already known. For $k=3$ or $k\ge5$ the factorial bound suffices, since $\nu_2((k+1)!)-1=\nu_2(k)+\nu_2((k-1)!)+\nu_2(k+1)-1$. The same holds for $k=4,r\ge2$.

For $k=4,r=1$ the [additional certificate](carry.py) tests the $H_4$ of the basic proof **before** dividing by two. Its coefficients at indices divisible by four are zero modulo 16. In this test $d\ge6$ is reduced to $6+((d-6)\bmod16)$, the same exponent as for the equation of $f$, and $d=2$ contributes no fourth derivative. The normal coefficient of order four is unchanged modulo 16 under this operator congruence. Although the template supplies $f$ only modulo eight, changing it by $8g$ in any monomial for $H_4$ leaves the result unchanged modulo 16 since every linear term in $8g$ has at least four remaining undifferentiated $f$ factors. Use the same finite period proof as in the basic certificate with at most 20 factors. This proves (A).

## 2. Carries at either end

For $j>i\ge1$ let $p=\min(\nu_2(j-i),\nu_2(i(i+1)))$ and put $w(0)=0$, $w(1)=1$, $w(p)=p+1$ for $p\ge2$. We show

$$
 \nu_2 K_{ji}\ge w(p). \tag{B}
$$

The first two cases are contained in the basic proof. Take $p\ge2$. If $2^p\mid i$, the $k$th summand of $K_{ji}$ is

$$
 \binom{j}{i-k}\,[t^{[j-i+k]}]J_k .
$$

The binomial has valuation at least $p-\nu_2k$ by the identity $b\binom jb=j\binom{j-1}{b-1}$ with $b=i-k$ when $\nu_2 k<p$. The bound is automatic for $\nu_2 k\ge p$. Use (A).

If $2^p\mid i+1$, use the formal adjoint for $dt$. We have $V^*=-f^{-1}V f$, with $f$ acting by multiplication. Thus $(V^d\circ f)^*=V^d\circ f$ for even $d$, and $\mathcal A^*=\mathcal A$. The same holds for every power and for $K$ since the adjoint expansion preserves the order gain $r$. The alternative expression for the summand is

$$
 (-1)^k\binom{j+k}{i}\,[t^{[j-i+k]}]J_k .
$$

Since $2^p\mid j+1$ and $2^p\mid j-i$, the two summands $i$ and $j-i+k$ in the binomial have low $p$ bits equal to those of $-1$ and $k$ respectively. If $\nu_2 k<p$, the carry starting at bit $\nu_2 k$ continues through bit $p-1$. This gives at least $p-\nu_2 k$ carries, which bound the binomial valuation from below by the binary factorial formula. This proves (B).

## 3. Descending induction

Let $t_i=\nu_2(m-i)$ for $i<m$. In the recurrence for $\gamma$ in the basic proof we claim

$$
 \nu_2\gamma_i\ge u-t_i+w(\min(s,t_i))\ge1 .
$$

The final inequality follows from $u\ge s\ge2$ and $\ell\le u+s$. For $t_i=0$ the bound is $u$, improved to $u+1$ when $i$ is even by the parity of $K$. Proceed by descending induction. The term at $j=m$ has gain $w(\min(s,t_i))$ by (B). For $i<j<m$ with $t_j\ge\min(s,t_i)$, (B) gives this same gain on $K_{ji}$ since both $i$ and $j$ agree with $m$ modulo $2^{\min(s,t_i)}$.

It remains to consider $t_j<\min(s,t_i)$. The induction bound on $\gamma_j$ is at least $u$. If $t_j\ge1$, $K_{ji}$ is even, giving a total gain at least $u+1$. If $t_j=0$, the difference $j-i$ is odd. Either $i$ is even and $K_{ji}$ is even, or $j$ is even and $\gamma_j$ gains the extra digit from the case $t_j=0$. Thus the total gain is again at least $u+1\ge s+1$. This proves the claimed induction and the theorem by the final projection argument of the basic proof.

## Checks

~~~sh
python3 -B carry.py | diff -u carry.txt -
~~~

The program also checks 702 specializations of the integer recurrence, including 225 outside the basic test. These samples are separate from the finite periodic proof.

