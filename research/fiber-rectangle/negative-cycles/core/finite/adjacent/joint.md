# An 84-column determinant for the two neighboring depths

Yuta Shibahara proposed testing adjacent values of the actual repeated bracket. ChatGPT derived the following argument and certificate. Unrefereed. Inputs are the [two-end test](edges.md) and the [finite Taylor calculation for the single-depth determinant](../momenttransfer/dyadic_window/README.md). In particular the latter supplies the 140 independently regenerable samples of $R$ and the interpolation precision. Write $v=\nu_2$.

**Theorem.** For every integer $A\ge16$, at most 82 distinct positive integers $m$ with

$$
2^A\mid m,\qquad m\le 2^{83A/9+15}
$$

fail the valuation formula (1) of the two-end test at **both** $m$ and $m-1$. In particular there are at most 82 pairs with $L_m=L_{m-1}=0$ in this region.

The threshold uses all multiples of $2^A$, not only those with exact valuation $A$. For each $0< \theta<74/9$ the number of simultaneous failures up to $X\ge3$ among $m=2^a k$, $k$ odd, $a\ge1$, $1\le k\le2^{\theta a}$ is $O_\theta(1+\log\log X)$. Indeed choose $1< \rho<83/(9(1+\theta))$ and group $a$ in consecutive intervals $A\le a\le\lfloor\rho A\rfloor$ starting at $16$. Each interval is covered by one application of the theorem, and the smaller exponents contribute a constant.

## 1. Two analytic functions on the same disk

Use $\Lambda(x)=2x^2(x+1)R(x)$. The two functions

$$
B(x)=\Lambda(x)/8,\qquad C(x)=\Lambda(x-1)/8
$$

are integral restricted power series. Indeed the parameter degree bound of the earlier Taylor calculation gives $v([x^j]R)\ge\lceil(3j+2)/5\rceil$ and the constant and linear coefficients are divisible by four as well by the [residue calculation](../hamming/residue.py). In particular $B(0)=C(0)=0$. Dividing the previous precision of 84 bits for $R$ by four leaves 82 bits for both functions.

For every $n\ge0$ define the column

$$
t_n=\big([x^n]\,x^i B(x)^j C(x)^k\big)_{i+j+k\le6}
$$

over the 84 nonnegative triples. Write $T=(t_0,\ldots,t_{83})$. The finite certificate gives

$$
v(\det T)=2510,\qquad 2^{77} T^{-1}\text{ integral},\qquad
2^{2(n-83)-1}T^{-1}t_n\text{ integral }\ (n\ge84). \tag{1}
$$

The first two facts use pivoting on entries of smallest valuation as in the earlier proof. The sum of the pivot valuations is 2510 and their maximum is 77. To check the last statement, only $84\le n\le121$ need computation, since the exponent is at least 77 for $n\ge122$. Append the 38 scaled columns to $T$. At each elimination step, test that the chosen pivot divides the entry in its row of each appended column. This ensures integral triangular substitution after elimination. Entries are known modulo $2^{82}$ throughout. Indeed a pivot division by a power $2^e$ is followed in the Schur complement by multiplication by an entry divisible by $2^e$, and all pivot valuations are below 82. Hence the divisibility checks apply to the exact matrix. The code uses only the common 140-sample input and elementary operations over the finite ring.

## 2. From jets to all evaluation points

Suppose there were 83 simultaneous failures. Take those $m_i$ and add the point $m_0=0$. Put $H=2^{83A/9+15}$. Let $V$ be the Vandermonde matrix with entries $m_i^n$ in rows $i$ and columns $0\le n<84$. Let $Q$ have rows evaluating all the monomials above at the analytic points $(m_i,B(m_i),C(m_i))$.

For $n\ge84$, the polynomial $x^n$ reduced modulo $\prod_i(x-m_i)$ has coefficient at $x^j$ divisible by $2^{A(n-j)}$. This follows by induction from the elementary symmetric coefficients of the monic divisor. Consequently entry $j$ of the column $V^{-1}(m_i^n)_i$ has this divisibility. Using (1) gives

$$
V^{-1} Q (T^{\mathsf T})^{-1}\equiv I_{84}\pmod2.
$$

Indeed every tail term carries at least $A(n-83)$ bits before multiplication by $T^{-1}$, and (1) costs at most $2(n-83)-1$ bits. This argument even works for the analytic comparison on $4\mathbb Z_2$.

For each nonzero $m_i$ select the two integers supplied by the two-end test at $m_i$ and $m_i-1$, respectively, and divide each by eight to obtain $b_i,c_i$. These are integers because the corresponding values of $\Lambda$ are divisible by eight and the approximations have higher precision. They satisfy

$$
|b_i|,|c_i|\le H/4,\qquad
v(b_i-B(m_i)),\ v(c_i-C(m_i))\ge A-8+3\cdot 2^A/8.
$$

Use the exact origin $(0,0,0)$ for the additional row. Replace $Q$ by the integer evaluation matrix $P$ on these triples. Each entry of the difference has the same lower bound in valuation. By Lagrange interpolation multiplication by $V^{-1}$ loses at most $83\log_2 H$ bits, as each denominator is a product of 83 nonzero differences of magnitude at most $H$. The last inverse costs at most 77 bits. For $A\ge16$,

$$
A-8+3\cdot 2^A/8>83(83A/9+15)+77.
$$

It holds at 16 and the left side has larger first differences thereafter. Hence the congruence remains valid for $P$.

## 3. A nonzero integer too small for its valuation

We obtain

$$
v(\det P)=2510+v(\det V)\ge2510+3486A+3234 .
$$

Here $\binom{84}{2}=3486$. After extracting the common $2^A$ from all differences, the Vandermonde determinant on integer coordinates is still divisible by $\prod_{i=0}^{83}i!$, of valuation 3234. This is the change of basis from powers to integer-valued binomial polynomials.

On the other hand $\sum(i+j+k)=378$ and $\sum(j+k)=252$ over the 84 monomials. Thus

$$
0<|\det P|\le84!\,H^{378}\,2^{-504}
<2^{3486A+2510+3234}.
$$

The strict inequality uses $378\cdot83/9=3486$ and $84!\,2^{378\cdot15-504}<2^{2510+3234}$. This contradiction proves the bound. The argument allows a nonempty set of simultaneous failures, and an individual failure need not be a zero.

## Reproduction

Run Python 3.10 or later with assertions enabled, from this directory. The script imports the [earlier interpolation code](../momenttransfer/dyadic_window/check.py), whose directory includes the exact input and its C++ generator.

~~~sh
python3 -B joint.py | diff -u joint.txt -
~~~

