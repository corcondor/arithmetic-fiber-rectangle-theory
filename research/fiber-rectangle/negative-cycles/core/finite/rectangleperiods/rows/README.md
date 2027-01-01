# A row-count criterion for the actual equal-weight scalar

The question about information loss at equal weights and the proposed information-theoretic viewpoint come from Yuta Shibahara. ChatGPT derived this extension and wrote the certificate. This is an unrefereed proof, conditional only on the preceding bracket-to-operator formula stated explicitly below. It concerns the scalar itself and uses no inference from a nonzero coefficient of a polynomial to its value at a point.

## Theorem

Let $m\ge2$, let $a,b\ge3$ be odd, and let $a\equiv3\pmod4$. Denote by $h=(a+1)m+b-a$ the number of rows. Then

$$
 \boxed{\ 2^{\max(2,\lfloor\log_2 m\rfloor)}\mid h-2
  \quad\Longrightarrow\quad
 \nu_2 L_m^{(a,b)}=3(m-1)-\nu_2(m).\ } \tag{1}
$$

At each depth this tests all the indicated pairs on a common row count. In particular $b\equiv1\bmod4$ follows from the hypothesis, so the two generators are different. Since the physical equal-weight projection multiplies $L$ by $(-1)^{m+1}2(h-2)m!$, it is also nonzero, with valuation obtained by adding $1+\nu_2(h-2)+\nu_2(m!)$.

For each $m$ take $a=3$, set $\ell=\lfloor\log_2 m\rfloor$, and take $k$ to be the least nonnegative residue of $-m$ modulo $2^{\max(0,\ell-2)}$. Then $b=5+4k$ works. The row count is in $[4m+2,5m+2)$, and $b\le m+1$ for $m\ge4$. For the prescribed pair $(3,5)$ the sufficient condition itself covers precisely the depths with odd part $1,3,5,7$. Dropping one more bit from this condition would already make **the valuation equality** false at $m=9$ for that pair. It does not make the value zero.

## 1. Rescaling the entire operator

Use $a=2A+1$, $b=2B+1$, $d=2A$, $e=2B$, $C=A+1$, $E=B-C$. In particular $C$ and $B$ are even. The input equations in the previous general-bracket manuscript are

$$
 \begin{aligned}
 W&=x+W V^{d-1}W-CxV^d W,\qquad V=W\partial_x,\quad D=x\partial_x,\\
 \mathcal A u&=V^d(Wu)-(V^dW)u,\qquad P=D+\mathcal A(CD+E),\\
 L_m^{(a,b)}&=4^{m-1}[x^m]\prod_{r=1}^{m-1}(P-r)V^e x .
 \end{aligned}
$$

Change variables to $t=2x$ and use the basis $t^{[n]}=t^n/n!$. A coefficient indexed by $n$ below always refers to this basis. Its multiplication law is $t^{[i]}t^{[j]}=\binom{i+j}i t^{[i+j]}$. Differentiation shifts the coefficient sequence by one. Let $f=2W(t/2)$ and $V=f\partial_t$ in the new variable. Then

$$
 2f=2t+f V^{d-1}f-Ct V^d f,\qquad
 2\mathcal A u=V^d(fu)-(V^d f)u. \tag{2}
$$

The coefficients of $f$ are 2-adic integers. Indeed, in characteristic two the square of **any** divided-power series of zero constant term is zero, since every positive central binomial coefficient is even and cross terms cancel. Hence $f V^{d-1}f$ is even because the first $V$ supplies another $f$. This proves integrality recursively, as the order $n$ nonlinear terms require only indices below $n$. To see that the recursion is well-defined modulo $2^s$ after division by two, write $f V^{d-1}f=f^2\partial_t V^{d-2}f$. The map $f\mapsto f^2/2$ respects the congruence on zero-constant series, by expanding $(f+2^s w)^2/2$ for $s\ge1$.

## 2. Three integral identities for the matrix

Let $M_{ji}$ be the coefficient at $j$ of $\mathcal A t^{[i]}$. It vanishes for $j\le i$ by order. We need the following assertions for **all** indices.

1. All the positive coefficients of $V^e t$ are odd.
2. For $j>i$ the $M_{ji}$ are integral with $\nu_2(M_{ji})\ge\min(2,\nu_2(j-i))$.
3. A nonzero entry modulo two can occur only from an odd $i$ to an even $j$.

Here is a finite proof of these assertions with [proof.py](proof.py). Over the divided-power ring, $V^2=f' V\bmod2$, and $V^3=V\bmod2$ because $(f')^2=1\bmod2$. Thus $V^e t\equiv V(f)\bmod2$ for every even $e>0$. More generally, for $q\ge s$,

$$
 V^{q+2^s}\equiv V^q\pmod {2^s}.
$$

Expand $(1+(V^2-1))^{2^{s-1}}-1$ and multiply by $V^q$. The $j$th term gains $\min(q,j)$ powers from $V(V^2-1)$ and at least $\max(0,s-1-\nu_2(j))$ from the binomial coefficient.

The template in the code specifies $f\bmod 8$ with initial entries $0,1,u,v$ and a repeating block of length eight from index four. For the first equation of (2), work modulo 16 with these representatives. This suffices by congruence compatibility of division as shown above. Keep $A=1$ separate and replace every odd $A\ge3$ by its representative in $3,5,\ldots,17$ modulo 16. For the exponent $d\ge6$ use the representative $q=6+((d-6)\bmod 16)$ so $q\le18$. The replacement works for both $V^{d-1}$ and $V^d$ since $q-1\ge5$. The code verifies (2) and the odd coefficients of $V(f)$. Uniqueness by order proves the template.

For the second equation of (2), now reducing modulo 8, use $q=6+((d-6)\bmod8)$ if $d\ge6$ and $q=2$ otherwise. Expand $V^q(fu)=\sum_k H_k\partial_t^k u$. Starting with $H_0=f$, each iteration replaces $H_k$ by $f(H_k'+H_{k-1})$ with missing terms zero. Removing $k=0$ gives $2\mathcal A$. At index $k+l$ of $H_k$ for $k\ge1$ the verified residues are

| Index difference $l$ | Residue |
|---|---|
| $l\le0$ | $0\bmod 8$ |
| $l>0$ odd | $2\mathbf1_{k\le2}\bmod4$ |
| $l\equiv2\bmod4$ | $0\bmod4$ |
| $l>0$ divisible by four | $0\bmod8$ |

For $j>i$ the contribution at $l=j-i$ is multiplied by $\binom j{i-k}$, with a negative lower index giving zero. Thus the first valuation bound follows on dividing by two. When $l$ is odd, $M_{ji}\equiv\binom j{i-1}+\binom j{i-2}=\binom{j+1}{i-1}\bmod2$. If $i$ is even then $j$ is odd and the binomial coefficient is even. This proves the third assertion as well.

### Why the 640 coefficient checks suffice

In the expressions just tested each monomial uses factors consisting of $t$, $f$ and their derivatives. Even for $tV^{18}f$ or $fV^{17}f$ there are at most **20** factors, which we use as the bound. Split each factor into a divided-power polynomial of degree at most three and a series periodic from index zero of period eight. Products of polynomial parts have degree at most 60.

For $r>0$ periodic factors the coefficient of their product at index $n$ is a fixed linear functional of $(X_1+\cdots+X_r)^n$ in $(\mathbb Z/16)[X_1,\ldots,X_r]/(X_i^8-1)$, by the multinomial expansion. The eighth power is congruent to $r$ modulo two. If $r$ is even the powers vanish starting at 32. If $r$ is odd the 64th power is one modulo 16 by three squarings. With $r=0$ only the polynomial part remains. Multiplying by $t^{[u]}$ for $u\le60$ shifts the index and introduces $\binom n u$, periodic modulo 16 with period 512 by Vandermonde's identity and $\nu_2\binom{512}j\ge9-\nu_2(j)$ for $1\le j\le60$. Thus from index $92$ all expressions have period 512 modulo 16. The tests run from 0 through 639. The conditions on $l$ repeat in this range after the initial segment. The finite truncation of differentiation is safe because it is always followed by multiplication by $f$ of order one.

## 3. Equal-weight specialization

Work up to degree $m$. Write $T=I+C\mathcal A$, $K=T^{-1}\mathcal A$, $\rho=Cm+E=(h-2)/2$. The inverse is integral since $\mathcal A$ strictly raises order. By assertion 3, $\mathcal A^2=0\bmod2$. Therefore $K\equiv\mathcal A\bmod4$ and both assertions 2 and 3 also hold for $K$. We have

$$
 P-m=T(D-m)+\rho\mathcal A.
$$

Let $\beta P=m\beta$ be the unique left eigenvector with $\beta_m=1$ on positive indices. Define $\gamma=\beta T$. Then

$$
 \gamma_m=1,\qquad (m-i)\gamma_i=\rho\sum_{j>i}\gamma_j K_{ji}.
$$

We claim that $\gamma_i$ is even for every $i<m$. Indeed, let $\ell=\lfloor\log_2m\rfloor$, $u=\nu_2\rho\ge\max(1,\ell-1)$ and $v_i=\nu_2(m-i)\le\ell$. Use descending induction. For $v_i=0$ the valuation of $\gamma_i$ is at least $u$, and at least $u+1$ if $i$ is even by assertion 3. For $1\le v_i\le \ell-1$ the sum gains one digit. The final term gains it from $K_{mi}$ and the intermediate terms from $\gamma_j$. Consequently $\nu_2\gamma_i\ge u+1-v_i\ge1$.

If $v_i=\ell=1$, the same one digit suffices. If $v_i=\ell\ge2$, the sum gains two digits. The final term gains two from $K_{mi}$. Intermediate terms with $j-i$ even gain one digit from each factor. When $j-i$ is odd, $v_j=0$. Either $i$ is even and $K_{ji}$ is even, or $j$ is even and $\gamma_j$ has valuation at least $u+1$. This finishes the induction.

It follows that $\beta=\gamma T^{-1}$ reduces to the last coordinate projection modulo two. By triangularity, the product $\prod_{r=1}^{m-1}(P-r)$ on this space equals $(m-1)!\,t^{[m]}\beta$. Changing from $x$ to $t$ therefore gives

$$
 \frac{m L_m^{(a,b)}}{8^{m-1}}=\beta(V^e t)\equiv1\pmod2.
$$

This is the stated valuation. The last projection identity also shows that replacing $V^e t$ by **any** integral seed in this basis leaves the parity equal to that of its $m$th coefficient under the same row-count hypothesis. This conclusion relies on the actual operator.

## Verification and limits

Run Python 3.10 or later, with assertions enabled. The two programs have no external dependencies. The first certifies the infinite congruences using the period bound. The second checks examples directly by the integer recurrence. The finite examples are independent of the period argument.

~~~sh
python3 -B proof.py | diff -u proof.txt -
python3 -B examples.py | diff -u examples.txt -
~~~

The argument proves a family uniform in depth with varying terminal weight. It leaves arbitrary depth at fixed $(3,5)$ open. In particular the ability to pick another weight does not settle the first rectangle of the fixed-weight sequence.

