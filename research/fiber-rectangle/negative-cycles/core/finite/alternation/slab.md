# A fixed rank cut for all block sizes at once

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

Use $F_q(z)$ as in [the insertion cut](contract.md). Write $E$ and $O$ for the charge lists with even and odd $j$ respectively, including the common zero padding. They do **not** designate the parity of $N$. We prove

$$
 \boxed{\frac{N^h}{2^h h!}\frac{F_E(z)-F_O(z)}{z^h}>\frac1{10}\qquad(0<z\le1,\ N\ge m)}
$$

for the following five sets of parameters. All bounds are uniform in the integer $N$. The number $D$ truncates the degree in $z$, $J$ bounds a falling factorial expansion, and $R$ is the number of retained coefficients in $x=m/N$.

| $h$ | $m$ | $D$ | $J$ | $R$ |
|---:|---:|---:|---:|---:|
|6|512|12|112|12|
|8|512|16|128|12|
|10|512|18|128|12|
|12|2048|22|144|12|
|14|8192|26|156|12|

[Program](slab.cpp) · [rational comparison](slab.py) · [certificate summary](slab.txt) · [reproduction](check_slab.sh). The smaller cases in rows 6 and 8 are treated by [a separate calculation](contract.md).

## 1. A prefix polynomial and its falling factorial expansion

Write $\varepsilon=1/N=x/m$ and set $z=Ny$. Use the first $t$ factors of the path, including the one after the last label of this prefix. Average the order of a fixed $t$-set, treating its charges as independent indeterminates. Each factor is now $(1-y S_i/[i(1-i\varepsilon)])^{-1}$. For a partition $\lambda$ of $d$ with $\ell$ positive parts, $a_\lambda(t)$ denotes the coefficient of $y^d$ times a **particular** monomial on distinct labels with exponents $\lambda$. The sum of these monomials is $D_\lambda/\operatorname{aut}\lambda$ in the notation of [Section 2](contract.md), where $\operatorname{aut}\lambda$ is the product of the factorials of the multiplicities of equal parts. Use $a_\varnothing=1$.

For $t\ge\ell>0$ conditioning on the last label gives
$$
 t a_\lambda(t)-(t-\ell)a_\lambda(t-1)
   =(1-t\varepsilon)^{-1}\sum_{i=1}^\ell a_{\lambda-e_i}(t). \tag{1}
$$
Delete zeros and reorder parts, retaining multiplicity in the sum. Indeed, multiply the prefix expectation by the inverse of the final factor. Deleting a uniform label preserves a specified monomial with probability $(t-\ell)/t$. At $t=\ell$ the previous value is unused.

For falling factorials $(t)_j$ expand
$$
 a_\lambda(t)=\sum_{j=0}^{t-\ell}(t-\ell)_j (2\varepsilon)^j C_{\lambda,j}(x).
$$
Put $C_{\varnothing,0}=1$, $C_{\varnothing,j}=0$ for $j>0$ and use zero at negative indices. Then, with $\nu_i=\lambda-e_i$,
$$
\begin{aligned}
 (\ell+j)(1-(\ell+j)\varepsilon) C_{\lambda,j}
 &=\tfrac{\ell+j-1}{2} C_{\lambda,j-1}\\
 &\quad+\sum_{i=1}^\ell
  \big(C_{\nu_i,j}+\mathbf 1_{\lambda_i=1}\,2\varepsilon(j+1) C_{\nu_i,j+1}\big).
\end{aligned} \tag{2}
$$
The left operator of (1) on $(t-\ell)_j$ is diagonal with eigenvalue $\ell+j$. Now multiply (1) by $1-t\varepsilon$ and use
$$
 t(t-\ell)_j=(\ell+j)(t-\ell)_j+(t-\ell)_{j+1},
 \quad (t-\ell+1)_j=(t-\ell)_j+j(t-\ell)_{j-1}.
$$
This verifies the expansion by substitution and uniqueness in (1). One can first work formally in $\varepsilon$. Only denominators $1-i\varepsilon$ with $i\le\ell+j\le t$ are required for any contributing term, so the identities hold at the specified sizes. The series of each $C$ has nonnegative coefficients. The indices $j\le J-d$ form a closed calculation through degree $D$.

At $\varepsilon=0$ one has $a_\lambda(t)=1$ by (1). For each term in the original degree-$d$ expansion, its inflation from $\varepsilon=0$ is a product of $d$ factors $(1-i\varepsilon)^{-1}$, each $i\le t$, with repetitions allowed. All weights are nonnegative. For $t\le N/2$, dropping $j>J-d$ from the falling factorial sum therefore drops at most
$$
 \sum_{p\ge p_0}\binom{p+d-1}{d-1}2^{-p}
 \le 2^{-p_0}\binom{p_0+d-1}{d-1}\frac{2(p_0+1)}{p_0+2-d},
 \qquad p_0=J-d+1. \tag{3}
$$
Indeed, the dropped terms have order at least $p_0$ in $\varepsilon$ at fixed $t$. The consecutive term ratio in the bound decreases. This is a uniform absolute bound for $d\ge1$.

## 2. Multiply two disjoint prefixes

Let $b=0,1$ according as $N$ is even or odd. Use $t=(N-b)/2$ labels at the beginning, $N-1-t=(N-(2-b))/2$ in reverse order at the end and one unused pivot label between them. The two prefixes account for all $N-1$ factors exactly once. Put
$$
 W_{\lambda,b}=\frac{(t)_\ell}{N^\ell} a_\lambda(t)
 =2^{-\ell}\sum_{j=0}^{t-\ell} C_{\lambda,j}(x)
   \prod_{i=0}^{\ell+j-1}\left(1-\frac{(2i+b)x}{m}\right).
$$
Use the same definition with $2-b$ in the second prefix. Since total charge is zero, the second prefix uses $-y$. On averaging over the two disjoint label sets, any ordered selection of $s=\ell(\lambda)+\ell(\mu)$ distinct labels is uniform. Thus
$$
 N^d[z^d]F_q(z)=\sum_{|\lambda|+|\mu|=d}
 \frac{(-1)^{|\mu|}D_{\lambda\cup\mu}(q)\, W_{\lambda,b} W_{\mu,2-b}}
 {\operatorname{aut}\lambda\operatorname{aut}\mu\prod_{i=0}^{s-1}(1-i\varepsilon)} . \tag{4}
$$
In our ranges each prefix has room for every partition used. The distinct sums on the full list are independent of $N$ because added labels have charge zero. The collision subtraction in [Section 3](contract.md) computes them exactly. Lower degrees $d<h$ cancel by the binomial difference of the power sums. Odd degrees vanish by reversal. At even $d$, $(-1)^{|\mu|}=(-1)^{|\lambda|}$.

## 3. A uniform polynomial enclosure

All unsigned arithmetic in [slab.cpp](slab.cpp) uses GMP integers in units of $2^{-224}$ with separate passes rounding each division down and up. In particular, the ceiling in a binary shift uses the negative of the floor on the negated integer. The two factors $W$ and the absolute rational multiplier in (4) are multiplied as integers, then two scale factors are removed before the geometric divisions. The two signs are accumulated separately.

For the nonnegative series in (2), retain coefficients 0 through $R-1$ in $x$, putting the entire remaining mass at $x=1$ in bin $R$. For division by $1-jx/m$ update bins in increasing order by adding $j/m$ times the **updated** preceding bin, then multiply bin $R$ by $m/(m-j)$. This sums all further powers. For each retained $j$, $j+\ell\le J\le m/2$.

For the product in $W$, compute the unsigned elementary symmetric functions $e_i$ of $(2i'+b)/m$ for $0\le i'<\ell+j$. With a term of degree $r<R$ of $C$, keep through degree $R-1-r$ in this product, with alternating signs. The absolute remainder is bounded by $e_{R-r}$ since $0\le x\le1$. Indeed, group all subsets of size at least $R-r$ by their first $R-r$ indices. Summing over the remaining indices gives a product of factors in $[0,1]$. For $r=R$ use the bound 1 for the whole product. Add (3) before multiplying by $2^{-\ell}$. In particular the last bin now bounds a **uniform absolute error**, with no assumption of a factor $x^R$.

Multiply two such enclosures by convolution, sending all terms with index sum at least $R$ to the absolute error bin. Geometric divisions still work as above, because the absolute error is inflated by at most $m/(m-j)$. The sign label of an error term no longer matters. Both upper error bins are added in [slab.py](slab.py).

## 4. Close the infinite tail

For each even degree $h\le d\le D$ the output encloses
$$
 H_d(x)=\frac{N^d[z^d]\,(F_E-F_O)}{2^h h!\,m^{d-h}},
$$
and the last row encloses $H_D^O$ defined with $F_O$ alone. Form signed coefficient intervals $[l_i,u_i]$ by subtracting the opposite endpoints. Write $e$ for both upper error bins combined. Then
$$
 l_0-e+\sum_{i=1}^{R-1}\min(0,l_i)\ \le H_d(x)\le\
 u_0+e+\sum_{i=1}^{R-1}\max(0,u_i).
$$

Use the moment ratio argument of [Section 5](contract.md) with **unrounded** majorants from the sorted charges. One has $U\le2h/m$ by bounding the smaller side of each cut. The same descending order maximizes all partial sums in absolute value by symmetry. Thus, with $X_{(i)}$ the ordered positions of [the spacing representation](tail.md),
$$
 M_1=\frac1N\sum_i q_i^\downarrow\,\mathbb E X_{(i)}
 \le \sqrt{\frac{\sum_i q_i^2}N\,\mathbb E X_1^2}<2\sqrt h,\qquad M_2\le U M_1 .
$$
Here the first identity follows by summing the mean spacings against the sorted partial sums. Also $\sum_iq_i^2=h2^{h-1}$ and $\mathbb E X_1^2=2\sum_{j<N}j^{-2}<4$. These identities use no lower bound of 32768 on $N$. With $B=\lfloor2\sqrt h\rfloor+1,\ U_*=2h/m$, each parameter set satisfies
$$
 \frac{0.71B+2BU_*}{D+1}+2U_*^2<1/2 .
$$
As $0.71>\sqrt{1/2}$, the ratio test gives $\rho=1/2$. The negative contribution of all degrees above $D$ is bounded in magnitude by the normalized degree-$D$ term of $F_O$, since $\rho/(1-\rho)=1$. Each row carries a remaining factor $(xz)^{d-h}\le1$. Consequently a lower bound for the claimed quantity is
$$
 H_{h,\rm low}+\sum_{d=h+2,h+4,\ldots,D}\min(0,H_{d,\rm low})-H^O_{D,\rm high}.
$$
The [rational check](slab.txt) gives strictly more than $1/10$ for both parities in all five rows. Printed lower bounds are rounded down and upper bounds up after the exact comparisons.
