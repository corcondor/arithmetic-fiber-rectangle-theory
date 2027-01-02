# A necessary simultaneous vanishing test at twenty-four distinct large primes

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Let $L_m$ be the integer attached to the original single repeated bracket. The test here applies **uniformly** to $m$ divisible by an arbitrarily high power of 11, to $m+1$ divisible by such a power, and to the candidate coming from the [exceptional 11-adic root](root.md).

Use $D=x\,d/dx$, $f(m)=2m^2(m+1)$, $K=W^3/x^2$ and the integer series $U=U(x;m)$ of [(2) in the previous interpolation proof](../eleventh/layers.md). In particular

$$
U=K(1+\phi_m(D+f(m)U)U),\qquad
\phi_m(t)=(f(m-t)-f(m))/t.
$$

Each coefficient is a polynomial over the integers in $m$. For a prime $p$ and a positive integer $r$ put

$$
\delta_j(p,r)=[x^{jp}]U(x;r)-[x^j]U(x;r)\pmod p.
$$

**Theorem.** If $m$ is a positive integer with $L_m=0$, there exist 24 distinct primes $p_r>10000$, $1\le r\le24$, with

$$
p_r\mid m-r,\quad \nu_{p_r}(m-r)\text{ odd},\quad p_r\nmid L_r,
\qquad \delta_1(p_r,r)=\dots=\delta_{b_r}(p_r,r)=0,
$$

where $b_r$ is the largest $b\le4$ for which $\mathrm{lcm}(1,\dots,b)$ divides $m-r$. The required multiplicities of simultaneous failures are therefore

| Number of initial discrepancies required to vanish | At least this many distinct primes |
|---|---:|
| 1 | 24 |
| 2 | 12 |
| 3 | 4 |
| 4 | 2 |

These sets are nested. Moreover, the primes can be required to satisfy the quadratic character restrictions specified in Section 2. No distribution law for these discrepancies is assumed.

## 1. From a short residue to an exact valuation

Suppose $p>10000$, $1\le r\le24$, $p\nmid L_r$, and the first nonzero $\delta_j(p,r)$ occurs at $k\le4$. For every $q\ge0$ set $n=r+kpq$. Then

$$
\boxed{\nu_p(L_n)=\nu_p((n-1)!)-q-\nu_p(q!).}
$$

Indeed $s=0$ in the interpolation proof cited above. With $a=kp$, use the progression $q=b+pT$ there. The series $F(T)$ equals the sum of terms

$$
p^l q_{\underline l}\sigma^{-l}[x^{r+al}]R .
$$

All terms $l\ge1$ have valuation at least $(1-\theta)l-\theta r/a>0$. The bound of that proof gives $\theta\le0.801$ and $r/a\le24/10001$. At $l=0$ one has $[x^r]R=[x^r]\beta z$ because the removed exponential starts at degree $a>r$. Modulo $p$ the latter coefficient is the one computed with $n=r$ since the denominators in $z$ up to this point are units and $n\equiv r\bmod p$. It equals $L_r/(4^{r-1}(r-1)!(r+1))$ modulo $p$, a unit. The valuation formula now follows from (5) of that proof.

Since $p>4$, if $p\mid m-r$ and $\mathrm{lcm}(1,\dots,b)\mid m-r$ then $kp\mid m-r$ for each $1\le k\le b$. In particular, if $m>r$ is a zero, all the discrepancies listed in the theorem must vanish at every such $p\nmid L_r$.

## 2. How a finite character certificate forces an unbounded prime

The [prime-step formula](../seventh/deformation.md) gives necessary conditions on $m$ modulo each $5\le p\le10000$. Write $U_p$ for the initial roots and $W_p$ for the multiplier roots on $1,\ldots,p-2$ in the [prime table convention](../eighth/method.md). For a hypothetical zero $m>10000$ one must have

$$
m\bmod p\in\{0,-1\}\cup U_p\cup W_p .
$$

A good prime has $U_p=W_p=\varnothing$. That any zero has $m>10000$ follows already from the [earlier finite bound](../eleventh/sieve.md).

For each $r=1,\ldots,24$ take the finite set

$$
S_r=\{p:p\mid210r(r+1)L_r\}\cup
\{5\le p\le10000\text{ prime}: r\bmod p\in\{0,-1\}\cup U_p\cup W_p\}.
$$

Every prime factor of $m-r$ outside $S_r$ exceeds 10000 and does not divide $L_r$.

For good $q$ outside $S_r$ with $q>r+1$ keep only those with equal Legendre symbols at $-r$ and $-r-1$. Select a subset $J_r$ of these good primes, displayed row by row in [anchors.txt](anchors.txt), and put

$$
\chi_r(x)=\prod_{q\in J_r}\left(\frac{x}{q}\right).
$$

The finite certificate states that

$$
\chi_r(p)=1\quad(p\in S_r),\qquad
\chi_r(-r)=-1.
$$

To find the subset, encode $1,-1$ by $0,1$ in $\mathbb F_2$ and eliminate columns indexed by $S_r$. A dependency whose signs at $-r$ multiply to $-1$ suffices. Each resulting product is checked directly by modular powering.

At each selected $q$ the integer $m$ is congruent to $0$ or $-1$. Hence $\chi_r(m-r)=\chi_r(-r)=-1$. The factorization of the **positive** integer $m-r$ must contain some $p_r\notin S_r$ with $\chi_r(p_r)=-1$ to an odd exponent. In particular $p_r>10000$. The same prime cannot divide two different $m-r$ since their nonzero difference has absolute value less than 24. This proves the theorem by Section 1 and by counting residues in a complete set of 24 consecutive integers modulo 1, 2, 6 and 12.

For example $S_1=\{2,3,5,7,9043\}$ and $J_1=\{167,193\}$. The product of the two symbols is $+1$ on all five small exceptions and $-1$ at both $-1,-2$. Any odd zero would have a prime divisor of $m-1$ exceeding 10000, with this negative sign and both $\delta_1(p,1)=\delta_2(p,1)=0$.

## 3. A finite family of sufficient conjectures

It would suffice to show that for each $b\in\{1,\ldots,12\}$, at least one $r\in\{b,b+12\}$ admits no prime $p>10000$ with $p\nmid L_r$, $\chi_r(p)=-1$ and all first four discrepancies zero. For the exceptional 11-adic root it suffices to handle the six **odd** values of $b$. Stronger still, a proof excluding the first two simultaneous failures at $r=1$ alone under its sign condition would settle the nonintegrality of that root. These universal prime assertions are open here. The theorem does not promote the observed scarcity of failures to a proof.

## 4. Exact reproducibility

Run `python3 -B anchors.py` from this directory. The [script](anchors.py) uses only Python 3.10+ and earlier tables. It recomputes $L_r$ by [integer intervals](../fourth/intervals.py), checks [the prime factors](anchorparts.txt) of $210r(r+1)L_r$ and reads the full previous tables through 10000. For the table construction see [the prime computation](../eighth/method.md).

The [primality witnesses](Pock.txt) are checked recursively. A row gives $n,g$ and a list of already proved primes $q\mid n-1$. Let $F$ be the product of their full powers in $n-1$. The tests are $F^2>n$, $g^{n-1}=1\bmod n$ and $\gcd(g^{(n-1)/q}-1,n)=1$ for each listed $q$. For any prime $l\mid n$ the order of $g\bmod l$ must be divisible by $F$, hence $l>\sqrt n$. This proves primality. Small primes through 97 are tested by division. The verifier does not need to factor any large integer.
