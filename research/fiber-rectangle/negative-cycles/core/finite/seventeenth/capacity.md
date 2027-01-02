# Ordinary zeros, multiplicities and an interval certificate

Original idea by Yuta Shibahara (corcondor). Joint work of Yuta Shibahara and AI. 31 December 2026. Unrefereed.

We use $L_m(t)$ and $C_m$ of [Part XVI](../sixteenth/norms.md), with $L_m=L_m(1)$ for the original bracket. The main finite result is

$$
L_m\ne0\quad (1\le m\le10^{1153}).
$$

For odd indices the exponent is 1159. For $11\nmid m(m+1)$ it is 1413. We also give bounds in intervals of arbitrary location, and rule out a **multiple** eigenvalue at 1 up to $10^{2147}$. No equidistribution assumption enters.

## 1. Local input for an unbounded index

Use all primes $11\le p\le10000$ and also 14407. For the initial table use the [prime-step data](../eighth/method.md), [second discrepancies](../thirteenth/scan.py) and [additional good prime](../eleventh/sieve.md). The ordinary classes are $m=r+pq$, $1\le r\le p-2$. Write $U_p$ for those $r$ with $L_r\equiv0$, and $W_p$ for those with multiplier $M_{p,r}\equiv0$. Since $L_m\equiv L_r M_{p,r}^q\bmod p$, an ordinary zero must be on one of these rows. In this note omit the **entire primes** 13, 19, 509 when combining local conditions. This leaves 1223 primes, denoted by $\mathcal P$.

Use $t=1+pZ$, $f(v)=2v^2(v+1)$ and

$$
K=W_t^3/x^2,\quad V=W_tW_t',\quad
\beta=(W_t^2V'-V^2/2)/x,\quad
S=\frac{L_m(t)}{4^{m-1}(m-1)!(m+1)} .
$$

The [reversed recursion and interpolation](../sixteenth/eleven.md) give

$$
z_0=1,\quad i z_i=f(m-i)[x^i]Kz,\qquad S=[x^m]\beta z.
$$

For clarity, our $S$ includes the division by $m+1$. Write $\delta_j$ for the discrepancies of [Part XIII](../thirteenth/curvature.md), so $M_{p,r}=-4f(r)\delta_1$ in the residue field. The two normalizations below give restricted integral power series $A(T,Z)$, with the same zeros and multiplicities in $Z$ as $L_m(1+pZ)$ for every nonnegative integer $T$.

* Type 1 has $r\in U_p\setminus W_p$, $q=T$. Use $A=S/(p z_{pT})$. The ratio $S/z_{pT}$ has coefficients of total degree $j$ in $p^j\mathbb Z_p$ and constant divisible by $p$. Its denominator after removal of the fixed valuation is a unit.
* Type 2 has $r\in W_p\setminus U_p$ and $\delta_2\ne0$. Even $q$ gives a unit after normalization, so take $q=1+2T$. Use $A=p^T T!\sigma^{-T}S$, with $\sigma$ the unit series of [Part XVI, §2](../sixteenth/eleven.md), $\bar\sigma=f(r)\delta_2/2$. In that proof $k=2$, $e=1$, $a=2p$. All estimates apply for $p>9$. In particular the loss parameter is $\theta=2p/(3(p-1))$ and $(1-\theta)\ell-\theta(r+p)/(2p)>0$ for $\ell\ge3$. In the other terms precisely $\ell$ expensive factors of degree at least $3p$ are needed to survive reduction. This leaves at most $1-\ell$ factors linear in $T,Z$ in addition to the falling factorial of degree $\ell$. For even $q$ the same proof with $e=0$ gives the nonzero seed.

Thus in both cases

$$
A(T,Z)\equiv x_0+bT+cZ\pmod p
$$

coefficientwise. This use of [the full interpolation proof](../sixteenth/eleven.md) requires no restriction to the two primes treated numerically there. If $b\ne0$, differences at fixed $Z$ factor as $T-T'$ times a unit. Successive lifting gives exactly one $p$-adic root and **at most one** nonnegative integer root. If $c\ne0$ then any such root is simple as a function of $t$ and the root in $T$ depends isometrically and bijectively on $Z$. A row with $b=0$ and $x_0\ne0$ is impossible at $Z=0$.

## 2. Computing the three coefficients modulo a prime

The following derives the short evaluations used by [cells.cpp](cells.cpp). At a starting multiple $v$ of $p$, let $u_0=1$, and for $i>0$ set $u_i=0$ if $p\mid i$, otherwise

$$
u_i=\frac{f(m-v-i)}{v+i}[x^i]Ku .
$$

A path can cross a multiple but may not visit one internally. Define

$$
A_j(v)=f(m-v-jp)[x^{jp}]Ku,\quad
C(v)=[x^r]\beta u,\quad B(v)=[x^{p+r}]\beta u .
$$

Write $y_j=z_{jp}$. Cutting at the last visited multiple gives

$$
jp\,y_j=\sum_{i<j}A_{j-i}(ip)y_i,\qquad y_0=1 .
$$

All displayed block entries are integral, and modulo $p$ they depend on $r,t$ only for a given type of entry. The [composition identity](../fifteenth/pencils.md) gives $A_1\equiv f(r)\delta_1$ at $t=1$. For type 2, $p y_2\equiv A_2(0)/2\equiv\bar\sigma$. To see the last equality directly, apply the exponential factorization of §1 to $z=G\exp(\sum N_i x^i/i)$ at $m=r+2p$. The part below $2p$ factors as an integral Artin–Hasse product times an exponential with integral coefficients through degree $2p$ after removing the term at $2p$ (the difference at $p$ is divisible by $p$). Its constant term is 1. The coefficient of the removed exponent multiplied by $p$ reduces to $f(r)\delta_2/2$, the only contribution to $p y_2$.

For type 1 evaluate $S/z_{pT}$ at $T=0,1$ as $C(0)$ and $C(p)+pB(0)/A_1(0)$ respectively, always using the matching $m$. Divide by $p$ and take their difference to get $b$. The first divided value gives $x_0$ and $c=\partial_t C(0)\bmod p$ at $T=0,t=1$.

For type 2 compute

$$
\begin{aligned}
x_0&=B(0)+C(0)A_1(0)/p &&(q=1),\\
p y_3&=\big(A_3(0)+A_2(0)y_1+\bar\sigma A_1(2p)/p\big)/3 &&(q=3),\\
x_0+b&= B(0)+C(0)p y_3/\bar\sigma &&(q=3)
\end{aligned}
\quad\bmod p .
$$

Indeed the terminal contributions with $y_0,y_1$ disappear after multiplication by $p$ at $q=3$. Differentiating the first formula before reduction in $Z$ gives $c=C(0)\partial_t A_1(0)\bmod p$. The coefficients of degree $j$ in $K,\beta$ scale as $t^{j-1}$, so all three entries need only modulo $p^2$ arithmetic. The code uses signed centered residues below $5\cdot10^7$ in absolute value. Sums of 2048 products fit signed 64-bit integers.

The [rows](cells.txt) are $p,r,k,x_0,b,c$. Type 0 instead records $C(0),A_2(0),\partial_t A_1(0)$ modulo $p$ for diagnostics. Including the rows at the omitted primes there are 1214 of type 1, 1220 of type 2, and three of type 0 at $(13,5),(19,8),(509,56)$. The only vanishing index slopes among types 1 and 2 have $(p,r,x_0)=(37,33,19),(43,3,33),(109,34,39)$. The only vanishing parameter slopes are at $(83,65),(5113,3788)$. The [second-digit check](transverse.md) proves simplicity there too. Therefore

$$
L_m=L'_m(1)=0\quad\Longrightarrow\quad\prod_{p\in\mathcal P}p\mid m(m+1).
$$

This rules out multiplicity at least two through $10^{2147}$ by integer comparison. It leaves open the possibility of a simple eigenvalue at 1 above the zero-free range.


## 3. Three integer certificates

For a prescribed parity of $m$ retain the possible ordinary rows with $b\ne0$ and for type 2 require parity opposite to $r$. Each gives

$$
m\equiv w=r+p(k-1+kT_0)\pmod {p^2},\qquad T_0=-x_0/b\bmod p .
$$

Use precision $B=2$ here, upgraded on the 445 previously lifted rows by [the earlier nodes](../eleventh/sieve.md). Their reductions are checked against §2. Write $m=a+My$ as in the table below. In the last case use $u=\alpha\bmod 11^{768}$ in its least nonnegative representative from the [768-digit proof](../fifteenth/integer.md). By the [11-adic classification](../sixteenth/eleven.md), every zero with $11\nmid m(m+1)$ belongs to that progression. In particular $0\le a< M$ and $y\ge0$.

For each case take $D(y)=\sum_{i=0}^d c_i y^i$ with signed integer coefficients stored in ascending order. Set $K_0=6$. For $p\in\mathcal P$ not dividing $M$, choose the **least** maximizer $k_p$ over $0\le k\le K_0$ of

$$
(d+1)k-\sum_{\text{retained rows at }p}\sum_{jB<k,\ j\ge0}(k-jB).
$$

Put $Q=\prod_{p\nmid M,\ p\in\mathcal P}p^{k_p}$. For each retained row with $p\nmid M$ take $z=(w-a)/M\bmod p^B$ and check

$$
\sum_{i\ge j}\binom ij c_i z^{i-j}\equiv0\bmod p^{k_p-jB}
\qquad(0\le jB<k_p).
$$

This Taylor test ensures divisibility of $D(y)$ by $p^{k_p}$ on $y\equiv z\bmod p^B$. In the other two classes $p\mid m(m+1)$, so the power $K_0$ supplies the required factors. A zero would therefore imply

$$
Q\mid (m(m+1))^{K_0}D(y).
$$

For each certificate the column $l$ gives a small modulus on which the polynomial has **no** root. For $X=10^N$ the exact upper bound

$$
(X(X+1))^{K_0}\sum |c_i|\lfloor X/M\rfloor^i<Q
$$

then gives a contradiction. All comparisons use integers.

| indices | $(a,M)$ | coefficients | $d$ | $l$ | checks | digits of $Q$ | digits of upper bound | $N$ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| even | $(0,1)$ | [00](aux00.txt) |9|5|4449|25207|25196|1153|
| odd | $(0,1)$ | [10](aux10.txt) |9|3|4368|25137|25128|1159|
| ordinary at 11 | $(17+22u,22\cdot11^{768})$ | [11](aux11.txt) |14|2|4687|25667|25661|1413|

The selection score weighs available modulus against the number of linear conditions on coefficients counted with multiplicity. It is a search heuristic. The proof uses only the displayed congruences and inequalities. The certificates suffice without reproducing the coefficient search.


## 4. Multiple distinct indices

Let $R_p$ be the number of retained rows at $p$ without a parity restriction, and let $m_1< \cdots< m_s$ be distinct positive integer zeros. By uniqueness in §1 at most $R_p$ of them are ordinary at $p$, **even when they are far apart**. Put $h_p=(s-R_p)_+$. Then

$$
\prod_p p^{h_p}\mid\prod_i m_i(m_i+1),\qquad
\prod_p p^{\lfloor((h_p-1)_+)^2/4\rfloor}\mid\prod_{i<j}(m_j-m_i).
$$

Indeed distributing at least $h_p$ indices into two classes $0,-1$ forces at least $\binom{\lfloor h_p/2\rfloor}2+\binom{\lceil h_p/2\rceil}2$ pairs in the same class. The products here run over $\mathcal P$. If $m_s\le10^A$, the first right side is at most $(10^A(10^A+1))^s$. If $m_s-m_1\le10^B$, the second is at most $10^{B\binom s2}$. In each column below the corresponding upper bound is strictly smaller than its divisor. Each entry therefore permits **at most $s-1$** indices. The last two columns count only one parity, using its own $R_p$.

| $s$ | $A$ | $B$ in any interval | even $A$ | odd $A$ |
|---:|---:|---:|---:|---:|
|4|1114|382|1350|1358|
|5|1300|578|1504|1511|
|10|1720|1206|1825|1828|
|20|1933|1643|1986|1987|
|50|2061|1938|2082|2083|
|100|2104|2041|2115|2115|

For the interval column the verifier uses $p^{8192}\ge 2^{e_p}$ with $e_p$ one below the binary digit count and $2^{1000000}>10^{301029}$. For two zeros of the same parity with difference $d\ge2$, all primes with $R_p=0$ for that parity divide $d(d^2-1)$. Thus two even indices differ by more than $10^{299}$, two odd ones by more than $10^{296}$. The unrestricted version with exponent 178 requires $d\ne1$.

## 5. Reproduction

Run `python3 -B capacity.py full` to rebuild the entire [local table](cells.txt) from the prior prime data with C++17 and OpenMP, then check [the output](capacity.txt). Without the argument, the script reads the stored table. Both modes perform 124 independent evaluations of the original $L_m(t)$ modulo $p^3$ using [the complete polynomial recursion](../sixteenth/lift16.py) for all type 1 and 2 rows through 71 at $T,Z=0,1$. For type 1 these evaluations remove the unit part of the factorial and $A_1^T$ and divide by $p$. For type 2 they remove the same factorial unit and $\bar\sigma^T$ and divide by $p^{q-T}$. Both remove $4^{m-1}(m+1)$. Only $T=0,1$ occur, so no $T!$ correction is needed. This tests the samples separately from the proof of interpolation. The derivative exceptions have their own [check](transverse.py).

