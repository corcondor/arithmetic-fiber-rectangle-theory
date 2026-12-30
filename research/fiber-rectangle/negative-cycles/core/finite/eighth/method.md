# A single reversed recurrence for both prime tests

Original idea by Yuta Shibahara. Research developed jointly with AI.

For a prime $p\ge5$ use the original series in [the seventh note, §2](../seventh/deformation.md). Set $\partial=d/dx$, $D=x\partial$,

$$
 W=x+W^2\partial W-2xW\partial(W\partial W),\quad
 B=(W\partial)^3 W,\quad
 P=D+2\partial(W^3\partial D),
$$

$$
 k_d=[x^{d+2}]W^3,\quad b_i=[x^i]B,\qquad f(i)=2i^2(i+1).
$$

Writing $w_i=[x^i]W$, $y_n=[x^n]W\partial W$, we compute the series through degree $p$ by

$$
 w_1=1,\quad w_n=\sum_{i=1}^{n-1}w_i(1-2(n-i))y_{n-i}\quad(n\ge2),
 \qquad y_n=\tfrac{n+1}2\sum_{i=1}^n w_i w_{n+1-i}.
$$

## Two tests from one vector

Fix $1\le j\le p-2$. Starting at $z_0=1$ compute in $\mathbb F_p$

$$
 c_d=\sum_{s=0}^{d-1}z_s k_{d-s}\quad(1\le d\le p),\qquad
 z_d=\frac{f(j-d)}{d}c_d\quad(1\le d<p).
$$

**Claim.** The two required quantities are

$$
 \frac{L_j}{4^{j-1}(j-1)!}
 = (j+1)\sum_{i=1}^j\frac{z_{j-i} b_i}{i+1},
 \qquad \lambda_p(j)=-4 f(j)c_p .
$$

**Proof for the initial term.** In the monomial basis of degrees 1 through $j$, $P$ has diagonal $1,\ldots,j$ and entry $2(m+1)i^2 k_{m-i}$ at $(m,i)$ for $m>i$. The row $\ell_i=(j+1)z_{j-i}/(i+1)$ has $\ell_j=1$. The recurrence gives

$$
 (j-i)\ell_i=2i^2\sum_{m=i+1}^j(m+1)\ell_m k_{m-i}.
$$

Thus $\ell P=j\ell$. Apply this row to $(P-j+1)\cdots(P-1)B$. The result is $(j-1)!\ell B$. The series starts in degree at least $j$, so the row extracts its degree $j$ coefficient $L_j/4^{j-1}$.

**Proof for the multiplier.** The composition formula (2) in the seventh note has a factor $-f(j+t)/t$ at each proper partial sum $t$ in a composition of $p$. Reverse the composition. The corresponding partial sum becomes $d=p-t$ and the factor is $f(j-d)/d$ in the field. The product of all $k$ factors is unchanged. Summing over reversed paths yields $c_p$ before multiplication by $-4f(j)$. This proves the multiplier identity even when $L_j$ vanishes.

## Interpolation and cost

For this $W$, the degree of $\lambda_p$ is at most $D_p=p-\lceil(p-1)/3\rceil$ by [the trace argument](../sixth/sixth.pdf#page=3). Use its values at $-i$, $0\le i\le D_p$. The values at $0,-1$ vanish. Hence only $p-D_p\le j\le p-2$ require the full computation through $c_p$. For smaller $j$, stop after $z_{j-1}$. Extend the table from its endpoint by adding finite differences, which terminate at order $D_p$. The $D_p$th difference multiplied by $(-1)^{D_p}/D_p!$ is the coefficient of $X^{D_p}$ in $\lambda_p(X)$. The program checks separately that this coefficient is nonzero for each prime tested.

The total length of the dot products computing $c_d$ is

$$
 (D_p-1)\frac{p(p+1)}2+
 \sum_{1\le j<p-D_p}\frac{j(j-1)}2
 =\frac{55}{162}p^3+O(p^2).
$$

The other work, including the original $g_{p+1}$ column and the finite differences, costs $O(p^2)$ field operations. Storage is linear. The two triangular calculations in [the previous code](../seventh/spectrum.cpp) have combined dot-product length $\frac43p^3+O(p^2)$ counting their two kernels.

An asymptotically faster variant is available. For each $j$ recursively divide the indices $0,\ldots,p$ into consecutive halves. Solve the left half $[l,m)$ first. Transfer its contributions to the accumulated $c_d$ in the right half $[m,r)$ with one polynomial product

$$
 \left(\sum_{s=l}^{m-1}z_s u^{s-l}\right)
 \left(\sum_{i=1}^{r-l-1}k_i u^i\right).
$$

Read coefficients of degrees $d-l$. Then solve the right half. At a leaf compute $z_d$ from the accumulated $c_d$, with the stated initial and terminal rules. Every pair $s<d$ is included once at the unique node separating those indices. For polynomial multiplication cost $M(n)$ with $M(n)/n$ nondecreasing, this takes $O(pM(p)\log p+p^2)$ field operations over all $j$. The published calculation uses direct dot products.

## Integer arithmetic and reproduction

[exact.cpp](exact.cpp) uses centered residues in its dot products. With AVX-512 VNNI, a block of $B_0$ signed words has at most $B_0/16$ products per 32-bit lane, including the sum over the four unrolled accumulators. The choices $B_0=2048,1024,512$ for $p\le8192$, $8192<p\le11584$, and $11584<p\le16000$ respectively give $\lfloor p/2\rfloor^2 B_0/16<2^{31}$ for every prime in range.

Each block is sign-extended to 64 bits before summing. At most 31 extra words are read within allocated memory, with zeros on the kernel side. The scalar fallback uses 64-bit sums. All accumulated products, including the final factors, are bounded by $4p^4<2^{63}$. In the original recurrence the unreduced quadratic $i(n-i)+2(2i-n)^2$ is at most $2n^2$ by convexity on $[0,n]$, so it fits in a signed 32-bit integer for $n\le16001$.

To test one prime in the same table format, run with GCC or Clang and assertions enabled.

~~~sh
c++ -O3 -std=c++17 -march=native exact.cpp -o exact
./exact 4999 4999
~~~

The two arguments are inclusive limits. The expected line for that prime is

~~~text
4999 2885 3333 2004 1244 | 1903 4404
~~~
