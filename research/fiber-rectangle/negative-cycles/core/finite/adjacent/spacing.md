# A spacing rule between even depths

Supplement to [the adjacent-depth valuation test](edges.md), with the same notation, origin and conventions. The following assertion controls neighboring **odd multipliers** at the same dyadic scale. In particular it applies to the exact scalar, without changing the weights.

**Theorem.** Put $a\ge7$, $q=2^a$, $c=3q/8$. Among odd $k$ in any interval of diameter $3q$, at most one can have a witness (3) of [the preceding note](edges.md) for $n=qk$ with $j<q/2$.

Consequently if two distinct $qk,qk'$ in such a window both fail the binomial valuation formula, at least one requires $j\ge q/2+1$. In particular some integer $b$ strictly between this depth $n$ and $2n$ must satisfy

$$
 v\big(b-\Lambda(n)\big)\ \ge\ a-5+\frac{3q}{8}\left(\frac q2+1\right).
$$

For odd $k$ in any fixed odd-modulus progression, the upper relative density of windows $k,k+2,\ldots,k+3q$ with two or more valuation failures is at most

$$
 256(3q/2+1)\,2^{-(3q/8)(q/2+1)}.
$$

This bound follows by counting the two possible ends at each starting point with the tail estimate of §5 of the previous note. It does not assert that a candidate with the indicated large witness is a zero.

**Proof.** Suppose distinct $k,k'$ have witnesses $(e,j)$ and $(o,l)$ with $j,l<q/2$. The earlier identities give

$$
 F_{0,e}(k)=k-qk^2 A_e(qk),\qquad A_e(T)=2(1+T)R(T)/e.
$$

Here $v(A_e(T))=3-v(e)$ for $T$ divisible by $q$, where $v(e)$ means $v_2(e)$. Thus $F_{0,e}(k)\equiv k\bmod 4q$. As $c-6>3a$, the congruences imply

$$
 k'-k\equiv\sigma_o l-\sigma_e j\pmod{4q}.
$$

The two sides have absolute values at most $3q$ and strictly less than $q$ respectively. They must be equal as integers. Subtracting the original approximations now forces

$$
 v\big(q(k'^2 A_o(qk')-k^2 A_e(qk))\big)\ge c-6.
$$

If $e\ne o$, the left side is $a+2$ since the valuations of the two summands differ. Hence $e=o$. Because $|\sigma_e(l-j)|<q/2$ and $k'+k\equiv \sigma_e(l+j)\bmod 4q$ with $0<l+j<q$, we have

$$
 v(k'-k)\le a-2,\qquad v(k'+k)\le a-1 .
$$

The [residue calculation](../hamming/residue.py) gives $R'(0)\equiv64\bmod256$, so $v(A_e'(0))=3-v(e)$. The same valuation holds for the divided difference between distinct arguments in $q\mathbb Z_2$, by the integral Taylor expansion. Therefore

$$
 v\big(A_e(qk')-A_e(qk)\big)=3-v(e)+a+v(k'-k).
$$

This is strictly greater than $v((k'^2-k^2)A_e(qk))$. The forced valuation of the difference including the leading $q$ is exactly $a+3-v(e)+v(k'-k)+v(k'+k)\le3a$, a contradiction.

