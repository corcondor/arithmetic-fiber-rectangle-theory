# Fourteen distinct primes for one zero, with four consecutive tests

This proof for Yuta Shibahara's question combines the cubic, the two isolated roots, and the shifted curvature test. Developed by ChatGPT, unrefereed. Its bounds have no unspecified lower cutoff on the hypothetical zero.

## 1. Statement

Let $\mathcal A=\{1,2,\ldots,13,29\}$. For **every** positive integer $m$ with $L_m=0$ there are pairwise distinct primes $p_a$, one for each $a\in\mathcal A$, such that
$$
 \begin{gathered}
 p_a\ge1543,\qquad \nu_{p_a}(m-a)>0\text{ is odd},\qquad p_a\nmid L_a,\\
 \delta_1(p_a,a)=\cdots=\delta_{b_a}(p_a,a)=0,\quad
 b_a=\max\{j\in\{1,2,3,4\}:\operatorname{lcm}(1,\ldots,j)\mid m-a\}.
 \end{gathered} \tag{1}
$$
In particular at least 14 primes give the first test, at least six give both first tests, at least two give three tests, and at least one gives four. These counts are nested. The last three follow already by taking a full period $a=1,\ldots,12$ modulo 2, 6, 12, respectively.

By the [winding cubic](cubic.md), [curvature formula](../thirteenth/curvature.md) and [polynomial estimate](polygon.md), each of these same primes satisfies, with $p=p_a$, $b=b_a$ and $A=\operatorname{lcm}(1,\ldots,b)$,
$$
 \begin{aligned}
 \operatorname{ord}_X(j^{\rm cyc}_{p,a}(X,1)-1728)&\ge 2b+3,\\
 \operatorname{ord}_{z=0}\det\Psi_a&\ge(2b+3)p,\\
 p^{A-\lfloor A/(b+1)\rfloor}&\mid L_{a+Ap}.
 \end{aligned} \tag{2}
$$
For $b=4$ this is contact at least 11 and $p^{10}\mid L_{a+12p}$. The contact is **finite** here. Indeed $p>6a+1$ puts $a$ outside the triple of the [cusp theorem](../cusp/README.md). The latter input is needed only for this last finiteness assertion.

## 2. Proof

The prime 59 in the [joint test](sieve.md) forces $m\ge58$, so every $m-a$ here is positive. For each shift use the product of Legendre symbols from Section 3 of that test with the further requirement that the product be $+1$ on **every prime divisor of $L_a$** outside $P_a$. Primes in $P_a$ cannot divide $m-a$ in the first place. The [script](anchors.py) computes the fourteen fixed seeds by the triangular operator of [the residue test](../eighth/method.md). It checks every listed divisor for primality and verifies that removing all its powers leaves 1. It finds a product character with the additional requirement and checks its signs directly. The lower thresholds in the [certificate](anchors.txt), in the order $1,\ldots,13,29$, are
$$
 \begin{gathered}
 1873,\ 1861,\ 1871,\ 1621,\ 1747,\ 1741,\ 1861,\\
 1747,\ 1613,\ 1627,\ 1637,\ 1619,\ 1571,\ 1543 .
 \end{gathered}
$$
Thus the value $-1$ of the character on $m-a$ supplies the required prime of odd exponent, prime to $L_a$. Two such primes for different shifts cannot coincide since they would divide a nonzero difference of size at most 28.

If the first nonzero discrepancy occurs at $j\le b_a$, then $jp\mid m-a$, $1\le a\le p-2$ and $p>3j+1$. The [offset-zero interpolation](../theta/extension/moments/README.md), as used in the [individual shift estimate](../zetabridge/shifts.md), is constant modulo $p$ on the progression $a+jp q$. Its value at $q=0$ is $L_a/(4^{a-1}(a-1)!(a+1))$, a unit. This contradicts its vanishing at $q=(m-a)/(jp)$. This proves (1). In the polynomial estimate applied to the sample index $a+Ap$, the quotient $A$ is at most 12 and hence below $p$. The constant term estimate there gives the last assertion of (2).

## 3. Exact derivative differences at the isolated roots

Suppose $\kappa_r$ is a nonnegative integer, $r=13$ or 29. Then $m=r+49\kappa_r$ is an integer zero. For $a=r$, the prime just found divides $\kappa_r$ to odd order and $p_r\nmid L_r$. Write $J(n)=j'_n(0)=235224(n+1)^2/n$ for the first variation of the original elliptic invariant. Then
$$
 \boxed{\nu_7(J(m)-J(r))=3,\qquad
 \nu_{p_r}(J(m)-J(r))=\nu_{p_r}(\kappa_r)\text{ is positive and odd}.}
$$
Indeed $J(m)-J(r)=235224(m-r)(mr-1)/(mr)$. The constant has prime divisors only 2, 3 and 11. At 7 the first factor $m-r$ has valuation two by the reduction $\kappa_r\equiv-1\bmod7$, and the second has valuation one since $\nu_7(r^2-1)=1$. At $p_r$ the second factor is a unit since $p_r>r+1$. More generally the same equality of valuations at $p_a$ with $m-a$ holds for all $a\ge2$ in (1).

These restrictions are simultaneous. The character argument does not give a prime at which one of the required discrepancies is proved nonzero. This is the missing contradiction.
