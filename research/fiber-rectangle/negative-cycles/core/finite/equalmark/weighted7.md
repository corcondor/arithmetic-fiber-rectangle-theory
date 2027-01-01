# An all-depth unit for the actual mark and its growing multiplicity at equal weights

Yuta Shibahara's question concerns the information retained by the Hamming-based moment of the standard model at equal weights. ChatGPT developed the proof and the finite certificate here. Unrefereed.

Use the [mixed-moment paper, §§8–12](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/momenttransfer/Positive_moments.pdf#page=9) and its integer polynomial $V_m(t)$, with $V_m(1)=(-1)^{m+1}L_m/4^{m-1}$. The mark $t$ changes frequency with exponent zero in that paper. In particular, at $t=5$ the marked term is $p^5$, whereas the perturbation in the [earlier first-variation theorem](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/f24254752a00d6df6659bd18573edad6dc30443b/research/fiber-rectangle/negative-cycles/core/finite/kernel/jet.md) is $v^{16}p^5$. The distinction matters modulo seven.

## 1. Two results

**Theorem.** For every $m\ge2$ and every $t\in 3+7\mathbb Z_7$, one has $V_m(t)\in\mathbb Z_7^\times$. This is the only residue class with that property for all $m\ge2$. In particular the same *integer* mark $t=3$ works at every depth.

Write $W_m(x)=V_m(1+x)\bmod 7$ in $\mathbb F_7[x]$. No $W_m$ vanishes identically. Its exact order at zero is

| $m$ | $\operatorname{ord}_x W_m$ |
|---|---:|
| $m=6+7n$ | $n+1$ |
| $m=8+7n$ | $n+2$ |
| $m=14+7n$ | $n+2$ |
| all remaining $m\ge2$ | $0$ |

Here $n\ge0$. In particular $m=7$ is on the last line. Every possible rational zero of $L_m$ must be in a line with order at least two. In those lines, divisibility of $W_m$ by $x^2$ already holds identically, even though this need not lift to a double root over $\mathbb Q_7$. A first variation nonzero modulo seven in a different input direction cannot be used to conclude simplicity in $t$.

For any rational or 7-adic $t\in3+7\mathbb Z_7$ the valuation of the paper's normalized moment $q_m(t)$ is therefore $2\nu_7(m)+\nu_7((m-1)!)$. In the intersection with rational marks $a/b$ in lowest terms, $b$ positive even, its 2-adic valuation is simultaneously $\nu_2(2^{2m+1}m^2(m-1)!)-(2m+2)\nu_2(b)$. For instance $t=1+2^{-n}$ works simultaneously whenever $n\equiv2\pmod3$ is positive. This joint statement concerns nearby weighted moments only.

## 2. The two kinds of labels

Use the leading symbols with one factor $2\lambda$ stripped at each ordinary commutator, as in (7) of the mixed-moment paper. A basic input with $i$ original labels has exponent $4i-4$ in $v$. Give it frequency $i+rx$, where $r\in\{0,1\}$ indicates whether the unique mark was used. In the initial input this is the replacement $p\mapsto p+\eta p^{1+x}$ with $\eta^2=0$. All shift rules are polynomial in $x$, so this notation needs only a formal frequency.

In forming $D_AU=[A,U]$, $A=\partial^2 U$, the rule for an ordered pair of inputs $i,j$ is to multiply by

$$
 a_{rs}(i,j)=u^2\{u(4j-4)-v_1(4i-2)\},
 \qquad u=i+rx,\quad v_1=j+sx .
$$

Here $r+s\le1$. The coefficient of $G_m$ on a group of $i$ labels has exponent $4i$ (including labels inserted by $D_A$). The coefficient in $[G_m,A]-D_{G_m}A$ for the pair $G_m$ on $i$ labels and $U$ on $j$ labels is

$$
 b_{rs}(i,j)=v_1^2\{u(4j-2)-4i v_1\}
 -(u+v_1)^2\{u(4j-4)-4i v_1\}.
$$

This follows by applying the commutator rule to $[G_m,A]-\partial^2[G_m,U]$. Neither exponent is shifted by $x$. In particular $a_{00}(i,j)=i^2(2j-4i)$ and $b_{00}(i,j)=2i(2(i+j)^2-j^2)$.

For clarity let $f_m,g_m$ denote the value and the first variation of the leading symbol of $G_m$ on this input. In labelled notation

$$
 f_m=\mathcal F_m(1,\ldots,1)/m!,\qquad
 g_m(x)=\mathcal F_m(1+x,1,\ldots,1)/(m-1)!.
$$

Both are integral as sums over *unlabelled* choices of the single marked input. They are computed directly, before reduction. Do not divide by the displayed factorials over the residue field. By the normalized identity in §12 of the paper, with $s_m=(-1)^{m+1}2^{1-m}$,

$$
 u_m=W_m(0)=s_m f_m,\qquad
 T_m(x)=(1+x)(m+1+x)W_m(x)
 = s_m\big(g_m(x)+(1+x)f_m\big) \quad\text{in }\mathbb F_7[x].
 \tag{1}
$$

These are polynomial identities, also when $7\mid m+1$.

## 3. Why seven steps close

Work over $\mathbb F_7[x]$ with variables $Z_i^0,Z_i^1$ indexed by $i\in\mathbb Z/7$. The shift by $x$ is recorded separately from the residue index. Define a derivation $D$ killing $x$ by

$$
 D Z_h^e=\sum_{i+j=h,\ r+s=e} a_{rs}(i,j)Z_i^r Z_j^s .
$$

Use the same indexing for a column $H$ and define a matrix $M$ by

$$
 (MH)_h^e=\sum_{i+j=h,\ r+s=e} b_{rs}(i,j)H_i^r Z_j^s .
$$

The initial column has entries $(H_1)_i^r=(i+rx)^4 Z_i^r$. Thus $H_{m+1}=(D+M)H_m$ by the Ihara recurrence. Every coefficient depends on the underlying label counts only through their residues, so collecting indices commutes with the operations. At the point $E$ with $Z_1^0=Z_1^1=1$ and all other entries zero, the only potentially nonzero components are $(H_m)_m^0(E)=f_m$, $(H_m)_m^1(E)=g_m$. Indeed the polynomial degree is $m$, total index is the row index, and the number of marked variables is the row superscript.

Put $Q=(D+M)^7-D^7$. It is a polynomial matrix: expand $(D+M)^7(aH)$ by the Leibniz rule, and only the two endpoint terms survive in characteristic seven. Similarly $D^7$ is a derivation. At $E$, $D^7 Z_i^r$ can be nonzero only for $i=1$, since each term has degree eight and total index $i$. Write the two values as $\gamma,\delta(x)$ for $r=0,1$. Each entry of $Q$ has polynomial degree seven in the $Z$ variables and total index equal to the output index minus the input index. Hence at $E$ it connects only equal residue indices and is triangular with respect to the mark. Also

$$
 (D^7 H_m)_m^0(E)=m\gamma f_m,\qquad
 (D^7 H_m)_m^1(E)=((m-1)\gamma+\delta(x))g_m.
$$

Consequently for each residue of $m$ there is a fixed triangular recurrence

$$
 f_{m+7}=\lambda f_m,\qquad
 g_{m+7}=a(x)g_m+b(x)f_m.
$$

As $s_{m+7}/s_m$ is constant, (1) yields fixed $c\in\mathbb F_7$, $A,J\in\mathbb F_7[x]$ for that residue such that

$$
 u_{m+7}=cu_m,\qquad T_{m+7}=A T_m+J u_m. \tag{2}
$$

When the seed $u_r$ is a unit, $J$ is divisible by $(1+x)(r+1+x)$ by (1) at $r,r+7$. When the seed vanishes, $u_{r+7n}=0$ throughout. In either case one can write

$$
 W_{m+7}=A W_m+B u_m,\qquad m=r+7n,\quad n\ge0. \tag{3}
$$

Take $B=0$ in the zero-seed case. This passage uses cancellation of a nonzero polynomial in an integral domain and involves no rational specialization at a pole.

## 4. Finite certificate

Use the following triangular computation for each seed. Let $F^e_{m,\ell}$ be the coefficient with $e$ marks in $D^\ell G_m$ at $E$, and use $G_0=U$ only for this recursion. Then $F^e_{0,0}=1$ for $e=0,1$ and $F^e_{1,\ell}=(1+\ell+ex)^4 F^e_{0,\ell}$. For $\ell\ge1$ use

$$
 F^e_{0,\ell}=\sum_{k=0}^{\ell-1}\binom{\ell-1}k
 \sum_{r+s=e} a_{rs}(1+k,\ell-k)F^r_{0,k} F^s_{0,\ell-1-k}.
$$

For $m\ge2$ use

$$
 F^e_{m,\ell}=F^e_{m-1,\ell+1}+
 \sum_{k=0}^{\ell}\binom\ell k\sum_{r+s=e}
 b_{rs}(m-1+k,1+\ell-k) F^r_{m-1,k} F^s_{0,\ell-k}.
$$

These are direct Leibniz expansions. At $\ell=0$ one obtains $f_m,g_m$ and hence $W_m$ via (1). For $r=2,3,4,5$ one recovers $c=u_{r+7}/u_r$ and

$$
 A=\frac{W_{r+14}-cW_{r+7}}{W_{r+7}-cW_r},\qquad
 B=(W_{r+7}-A W_r)/u_r .
$$

The denominators are nonzero in the polynomial ring, and the first quotient is exact by (3). For $r=6,8,14$ take $A=W_{r+7}/W_r$, again an exact quotient. Depth 7 is checked separately. In the zero-seed rows the leading data are

| $r$ | first nonzero term of $W_r$ | first nonzero term of $A$ |
|---|---|---|
| 6 | $x$ | $x$ |
| 8 | $2x^2$ | $x$ |
| 14 | $2x^2$ | $3x$ |

As $W_{r+7n}=A^n W_r$ in these rows, the orders in §1 follow. In the other rows $u_r c^n\ne0$. Evaluating the same recurrences at $x=2$ gives the table below. The cycle entries are repeated in order starting at $n=0$. A dash indicates that the second coordinate $u_{r+7n}$ vanishes throughout.

| $r$ | $u_r$ | $c$ | $A(2)$ | $B(2)$ | $W_{r+7n}(2)$ |
|---|---:|---:|---:|---:|---|
| 2 | 2 | 1 | 2 | 4 | 4, 2, 5 |
| 3 | 3 | 1 | 4 | 5 | 3, 6, 4 |
| 4 | 4 | 4 | 4 | 0 | 5, 6, 3 |
| 5 | 2 | 1 | 4 | 0 | 4, 2, 1 |
| 6 | 0 | — | 4 | — | 3, 5, 6 |
| 8 | 0 | — | 6 | — | 4, 3 |
| 14 | 0 | — | 4 | — | 2, 1, 4 |

The exceptional depth has $W_7(0)=3$, $W_7(2)=5$. All entries at $x=2$ are nonzero. For $t=0,1,2,4,5,6\pmod7$, a zero modulo seven occurs at depth $9,6,15,8,2,5$ respectively. This proves uniqueness of the residue class.

[weighted7.py](weighted7.py) carries out the polynomial arithmetic in this proof through depth 21 and checks the first three depths against the independently computed quadratic grids. [weighted7.txt](weighted7.txt) lists complete coefficient strings from low to high degree. The infinite conclusion follows from (2)–(3).

~~~sh
python3 -B weighted7.py | diff -u weighted7.txt -
~~~
