# What the choice of a quadratic field can prove

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Here $m$ denotes an index of the [original unmodified bracket](../fourth/intervals.md). This result replaces a prescribed quadratic character by a linear-span test. It explains the role, and the non-uniqueness, of the field with a class generator over 41.

## Three neighboring integers

Let $Q$ be the good primes $5\le q\le10000$ at which both 2 and 3 are quadratic residues. A prime is good here if both root sets in the [prime tables](../eighth/method.md) are empty. There are 32 such primes, including 167, 193 and 311. Define
$$
 v(x)_q=\frac{1-(x/q)}{2}\bmod 2\quad(q\in Q),\qquad b=v(-1),
$$
where $(x/q)$ denotes the Legendre symbol and $x$ is a unit at the chosen primes. If $L_m=0$, then $m>10^{740}$ by the [finite result](../twelfth/parity.md), and $m\bmod q\in\{0,-1\}$ by the [prime-step theorem](../fifth/scalar.md). Since 1 through 4 are all squares at these primes,
$$
                 v(m-1)=v(m-2)=v(m-3)=b.
$$
All three positive integers are units at every $q\in Q$.

For the following statement put $T=32000$ (or the larger bound justified by [the new computation](scan.md)). Define
$$
 \mathcal B_r(T)=\{p>T:\ p\text{ prime},\ p^2\mid L_{2p+r}\},\qquad
 E_1=\{7\},\ E_2=\varnothing,\ E_3=\{5\}.
$$

**Necessary condition.** If $L_m=0$, then for **each** $r\in\{1,2,3\}$ of the same parity as $m$,
$$
 \boxed{b\in\operatorname{span}_{\mathbb F_2}
       \{v(p):p\in E_r\cup\mathcal B_r(T)\}.}
 \tag{1}
$$
In fact the primes used outside $E_r$ may be restricted to those dividing $m-r$ to an odd power.

**Proof.** Suppose $p\ge5$ divides $m-r$. The integer $m-r$ is even, so $2p\mid m-r$. Also $p\nmid L_r$ for $r=1,2,3$. If either of the first two differences is nonzero, [the sampling theorem, (5)](sampling.md) applied with $a=(m-r)/p$ gives a finite valuation of $L_m$, which is impossible. Thus necessarily $p^2\mid L_{2p+r}$ by the same theorem.

For $p\le10000$, the lists with zero first discrepancy in rows $1,2,3$ are respectively
$$
 \{7,9043\},\qquad\{443\},\qquad\{5,43,349,619\}.
$$
From the [second-discrepancy table](../thirteenth/discrepancies.txt) only the sets $E_r$ survive. For $10000<p\le32000$ the [previous scan](../thirteenth/scan.md) has no first failure in these rows. The [current scan](scan.md) specifies the further range checked on all primes. Since $v(2)=v(3)=0$, additivity of $v$ now proves (1).

In particular, for each such $r$, if $m-r=c z^2$ with $c$ positive and $T$-smooth (all primes at most $T$), then $L_m\ne0$. The size and prime factors of $z$ are arbitrary. More generally this conclusion holds if $c$ is $T$-smooth times a norm of an integral ideal of $K=\mathbb Q(\sqrt{-32231})$, since all inert primes occur to even powers in that norm. For this last claim apply the linear functional at coordinates 167 and 193 to (1). The two coordinates sum to 1 on $b$ and to 0 on both $v(5),v(7)$. The ideal norm property follows directly from the residue degree two at an inert prime. The conclusion for $m=r$ follows independently from $L_1,L_2,L_3$.

## How many fields give the same type of test?

For a subset $I\subset Q$ use the product character $\chi_I(x)=\prod_{q\in I}(x/q)$. If $\chi_I(-1)=-1$ then
$$
       D_I=\prod_{q\in I}(-1)^{(q-1)/2}q=-\prod_{q\in I}q
$$
is a negative fundamental discriminant. Reciprocity gives $\chi_I(p)=(D_I/p)$, using the Kronecker symbol also at 2. For $p>T$ this is negative precisely for inert primes of $\mathbb Q(\sqrt{D_I})$.

An $I$ with $\chi_I(-1)=-1$ and $\chi_I(p)=1$ for every $p\in E_r$ gives an obstruction. If **no** prime of $\mathcal B_r(T)$ is inert in that field, then (1) is impossible. Conversely if (1) fails there is a linear functional zero on the span and nonzero on $b$, obtained by extending a basis. Every such functional is the sum of coordinates on some subset $I$. Thus allowing the field to vary is exactly the span test.

The vectors $b,v(5),v(7),v(11),v(41)$ are linearly independent by [explicit elimination](characters.py). For the individual rows $1,2,3$, the affine equations on $I$ therefore admit $2^{30},2^{31},2^{30}$ solutions respectively. There are $2^{29}$ choices simultaneously annihilating $v(5),v(7)$ and taking the value 1 on $b$. For this **common set**, every prescribed pair of signs at 11 and 41 occurs exactly $2^{27}$ times. The fields and signs are different. The tests of the same $m$ need not give different prime divisors when the field varies.

| Field discriminant | Applicable rows using parity | Class number | Sign at 11 | Sign at 41 |
|---:|---|---:|---:|---:|
| $-167$ |1, 2|11|$+1$|$-1$|
| $-311$ |1, 2, 3|19|$-1$|$-1$|
| $-32231$ |1, 2, 3|242|$-1$|$+1$|

For example, 167 alone works in the first two rows once parity excludes the multiplier root at 443 on the second row and the unnecessary small prime 5 is removed. The earlier character also has a minimality property. Among subsets of $Q$ of size **two** annihilating $v(5),v(7),v(9043),v(443)$ and taking value 1 on $b$, it has the smallest conductor, 32231. There are 17 such pairs, with the next conductor 611231. These stronger conditions describe the earlier use of the first discrepancy, before the parity refinement.

The sign choice does not force a link between the 11-adic root and a generator at 41. In the particular field from the question both the class group calculation and the weight-one congruence in [the field note](fields41.md) hold. The other choices demonstrate why such a link, if used in a general proof, would need additional input from the differential equation.

## Consequences for the proof objective

It suffices to disprove (1) for $r=2$ and for **one** of $r=1,3$ to obtain $L_m\ne0$ in every positive degree. Disproving it for either odd row alone would give $\alpha\notin\mathbb Z_{\ge0}$ by the [exceptional branch](../eleventh/exception.md). These sufficient conditions are open. Even exclusion of all nonnegative integers would not on its own exclude negative integers as possible values of $\alpha$.

Run `python3 -B characters.py` and compare [the sign vectors, ranks and conductor lists](characters.txt). The calculation inherits the initial prime tables, and uses the [reduced-form enumerator](fields41.py) for the small class numbers.
