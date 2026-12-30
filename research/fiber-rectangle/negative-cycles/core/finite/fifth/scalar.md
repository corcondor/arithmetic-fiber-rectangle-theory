# A scalar congruence for the repeated bracket

Consider $G_n=\operatorname{ad}_A^{n-1}B$ with seed weights 3 and 5. Write $L_n=L_{G_n}$ for its unscaled integer leading coefficient, so $L_1=1$, $L_2=-36$, $L_3=1728$. All congruences here are taken **before** applying the rational factor in the projection.

## Theorem

For every prime $p$ there are $\lambda_p(j)\in\mathbb F_p$ for $j\in\mathbb Z/p\mathbb Z$ such that

$$
 L_{n+p}\equiv \lambda_p(n\bmod p)L_n\pmod p\qquad(n\ge1).
$$

In particular, $L_{p+j}\not\equiv0$ for $1\le j<p$ proves $L_n\ne0$ for **every** positive $n\equiv j\pmod p$, even in the initial block. No cycle search is needed. The exceptional class $0$ always has $\lambda_p(0)=0$.

## Proof

Work in the polynomial ring $R=\mathbb F_p[x_i:i\in\mathbb Z/p\mathbb Z]$ with a derivation $D$ and a matrix of multiplication operators $M$ given by

$$
 D x_m=-2m\sum_{i+\ell=m}(i\ell+2(i-\ell)^2)x_i x_\ell,
 \qquad
 M_{mi}=4i(2m^2-(m-i)^2)x_{m-i}.
$$

Use cyclic indices. Let $T=D+M$, with $D$ acting entrywise. Set $(u_1)_i=i^4 x_i$, $u_{n+1}=T u_n$ and evaluate at $e$ with only $x_1=1$, all other coordinates zero. Every entry $(u_n)_m$ is homogeneous of degree $n$ and of frequency $m$, where the frequency of a monomial is the sum of its variable indices modulo $p$. The derivation increases the degree by one and preserves frequency. Thus $D^t(u_n)_m(e)$ vanishes unless $m=n+t$ in the field. The same argument gives $D^t x_m(e)=0$ unless $m=1+t$.

Write $g_{t+1}=D^t x_{t+1}(e)$ and $h_{n,t}=D^t(u_n)_{n+t}(e)$ modulo $p$. The Leibniz rule gives

$$
\begin{aligned}
g_1&=1,\\
g_s&=-2s\sum_{i=1}^{s-1}\binom{s-2}{i-1}
 g_i g_{s-i}\big(i(s-i)+2(2i-s)^2\big),\\
h_{1,t}&=(t+1)^4g_{t+1},\\
h_{n+1,t}&=h_{n,t+1}+4\sum_{a=0}^t\binom ta
(n+a)\big(2(n+t+1)^2-(t-a+1)^2\big)h_{n,a}g_{t-a+1}.
\end{aligned}
$$

This reproduces the integer recurrence reduced modulo $p$, hence $(u_n)_n(e)=h_{n,0}=L_n$. The cyclic indexing introduces no additional multiplicity. In each Leibniz summand the derivative orders uniquely determine the surviving indices, even when they coincide modulo $p$.

For any $f\in R$ and column $v$, we have $T(fv)=(Df)v+fTv$. Iterating this identity $p$ times makes every interior binomial coefficient zero. Therefore $T^p-D^p$ is $R$-linear, given by a matrix $P$ of polynomials. Apply $T^p$ to each constant basis vector. Entry $P_{mi}$ has degree $p$ and frequency $m-i$. At $e$ only frequency zero survives, so $P(e)$ is diagonal. Also $D^p$ is a derivation whose value at $e$ is $g_{p+1}\partial_{x_1}$ by the frequency rule above. Since $u_n$ is homogeneous of degree $n$,

$$
 L_{n+p}=\big(n g_{p+1}+P_{jj}(e)\big)L_n\quad\text{in }\mathbb F_p,\qquad j=n\bmod p.
$$

This proves the theorem. The zeroth column of $M$ vanishes and $D$ kills constants, so $P_{00}=0$. Finally $L_{p+j}\not\equiv0$ implies both $L_j\not\equiv0$ and $\lambda_p(j)\ne0$, proving the assertion for the full class.

## Finite bound and density

For each of the 237 primes $5\le p\le1499$, define

$$
 B_p=\{0\}\cup\{1\le j<p : L_{p+j}\equiv0\pmod p\}.
$$

The file [classes.txt](classes.txt) lists $p$ followed by $B_p$. A zero must lie in all these sets of classes. The Chinese remainder theorem gives the exact natural density $\prod_p |B_p|/p$ of this intersection. The product bounded in [sieve.txt](sieve.txt) is less than $10^{-498}$, an upper bound on the **upper natural density** of possible zeros. These are counting densities, with no distributional assumption.

For a separate finite bound we choose 38 base primes above 60, favoring small $|B_p|$ and then large $p$. Write $Q$ for their product. It exceeds $10^{100}$. Split the primes into two groups and form all sums of admissible residues times the Chinese remainder idempotents $(Q/p)((Q/p)^{-1}\bmod p)$ for each group, reducing each sum to $[0,Q)$. Each group yields 2,654,208 sums. Every admissible $n\in[2,10^{100}]$ must have $n=x+y$ or $x+y-Q$ for one sum from each group. To test all 7,044,820,107,264 pairs, iterate through $x$ in descending order. For $s=0,Q$ keep a window on the sorted second list

$$
 2+s-x\le y\le 10^{100}+s-x.
$$

Both endpoints increase monotonically, so scanning the list once per shift suffices. There are 13,927 survivors. Testing them with prime 1499 leaves 41, and prime 1493 leaves zero. Consequently

$$
 \boxed{L_n\ne0\quad(1\le n\le10^{100}).}
$$

The prime calculation takes $O(p^3)$ arithmetic operations and $O(p^2)$ storage per prime. The largest sum in the C++ code is bounded by $2p^5$ for the $g$ recurrence and $p+6p^4$ for the $h$ recurrence. Both are below $2^{63}-1$ even at the program limit $p=1500$. The unreduced quadratic $j(i-j)+2(2j-i)^2$ is below $9p^2$ for $i\le 2p$. The Chinese remainder calculations use Python integers throughout.

## Reproduction

Use a C++17 compiler with 32-bit int and at least 64-bit long long, and Python 3.10 or later with assertions enabled. Run in the directory containing these files.

~~~sh
c++ -std=c++17 -O3 certify.cpp -o certify
./certify 1500 > classes.check && diff -u classes.txt classes.check
python -B sieve.py > sieve.check && diff -u sieve.txt sieve.check
~~~

The bound on the first possible zero is finite. In particular, every multiple of $Q$ that is also divisible by the remaining primes passes the residue sieve. No finite collection of these tests suffices to prove nonvanishing at all depths.

## Two unavoidable residues and a sufficient condition for all orders

The residue $0$ in the sieve is structural. The same holds for $-1$ when $p$ is odd. On columns set $I(v)=\sum_i i x_{-i}v_i$. The identity $I(Mv)=(DI)v$ (where $D$ differentiates just the row coefficients on the right) follows by pairing $j,k$ with $j+k=-i$ and using

$$
 -j(2j^2-k^2)-k(2k^2-j^2)=-(j+k)(2j^2+2k^2-3jk).
$$

Consequently $I(Tv)=D(Iv)$. The initial value $I(u_1)=\sum_i i^5x_i x_{-i}=0$ implies $L_n\equiv0\pmod p$ for every $n\equiv-1\pmod p$ by evaluation at $e$. Moreover take $v$ supported just at $-1$ with component $x_1^{p-1}$. Then $I(v)=-x_1^p$ and $I(T^p v)=0$. The same diagonal formula for $T^p$ applied to this column gives $\lambda_p(-1)=0$.

The stored list contains 32 primes for which $B_p=\{0,p-1\}$. Each such prime would have to divide $n(n+1)$ for any positive integer $n$ with $L_n=0$. Infinitude of these primes alone would therefore prove the unmodified conjecture. This is a sufficient condition. Its infinitude is open here.
