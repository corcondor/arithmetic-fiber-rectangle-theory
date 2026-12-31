# Recovering the entire finite determinant from high odd weights

Yuta Shibahara (corcondor) proposed joining the zeta variation and the 7-adic roots. This combinatorial derivation and its check were developed by ChatGPT. Unrefereed.

## 1. The finite identity

Use the determinant of [Part XVI](../sixteenth/norms.md), the walk coefficients of [Part XVII](../seventeenth/spectrum.md) and the [first variation](../oscillation/zeros.md) of the normalized interpolation. For $m\ge1$ put
$$
\begin{gathered}
 R_m(t)=L_m(t)/L_m(0),\quad r_j=[t^j]R_m(t),\quad a=3m/2,\\
 E_j(s)=[t^j]\mathcal R(s,t),\qquad \mathcal R(s,t)=\mathcal D(s,t)/T(s,t).
\end{gathered}
$$
Thus $E_j(m)=r_j$. For integer $n>j\ge0$ set
$$
 Z_{n,j}=-\frac{[\zeta(2n+1)]E'_{n+j}(m)}{2a^n}.
$$
Brackets around a zeta value refer exclusively to the coefficient assigned by the paired partial fractions in the first variation. This is a rational invariant of the calculation. No coefficient extraction is made from a real number and no linear independence hypothesis is needed.

**Theorem.** There is a polynomial $Z_j(X)\in\mathbb Q[X]$ of degree exactly $2j$ with
$$
 \boxed{\quad Z_j(n)=Z_{n,j}\ (n>j),\qquad
 Z_j(0)=r_j,\qquad
 [X^{2j}]Z_j=\frac1{(2j)!}
 \left(\frac{121(m+1)^2}{6m}\right)^j .\quad} \tag{1}
$$
In particular a full reconstruction uses only arbitrarily high odd weights. Define
$$
 \mathcal H_m(X,t)= L_m(0)\sum_{j=0}^{m-1} Z_j(X)t^j.
$$
For **every** integer $b\ge m$ one has, with $d=2m-2$,
$$
 L_m(t)=\mathcal H_m(0,t)
 =\sum_{i=0}^{d}(-1)^i
   \binom{b+i-1}{i}\binom{b+d}{d-i}\mathcal H_m(b+i,t).
 \tag{2}
$$
Indeed this is interpolation of a polynomial of degree at most $d$ at $b,b+1,\ldots,b+d$, evaluated at zero. Each summand on the right uses only one weight $2(b+i)+1$. Thus the weights may start beyond any fixed cutoff. All steps use finite sums. In particular (2) does not evaluate an infinite zeta expansion at $t=1$ term by term. Compare [the cubic proof](cubic.md) using low weights.

## 2. Proof by rooted walks

Let $B_{q,k}(m)$ denote the sum of the order-$k$ pole coefficients of the uncorrected length-$q$ walk trace in Part XVII. The indexed pole at $x=-d$ is translated to zero by subtracting $d$ from each vertex of the walk. Summing the pole coefficients therefore counts all closed walks on $\mathbb Z$ with edge weight
$$
  A_{i+1-j}\,d_j(x)\quad (j\to i),\qquad
 A_i=[y^i](y/W(y))^3,\quad d_j(x)=\frac{m-j-x}{2(j+x)^2(j+x+1)} .
$$
Here $A_i=0$ for negative $i$, $A_0=1,A_1=3,A_2=-24$. Extract $[x^{-k}]$ after taking the product along the walk. Walks carry their starting site, as in an ordinary trace. This follows directly by grouping each walk by its minimum before translation. There are only finitely many contributing walks since they must visit $-1$ or $0$ and have width at most $q-1$. The correction to the first column in Part XVII contributes only rational terms to the logarithmic variation.

By the logarithmic derivative formula in the first variation,
$$
 Z_{n,j}=\sum_{\ell=0}^j r_{j-\ell}\,P_\ell(n),\qquad
 P_\ell(n)=\frac{n}{n+\ell}\,a^{-n} B_{n+\ell,2n}(m). \tag{3}
$$
The only poles of the edge factors at the origin are the double pole at vertex $0$ and the simple pole at vertex $-1$. Fix $q=n+\ell$ with $n>\ell$. Since $2n>q$, a contributing walk must visit $0$. Write $h$ for the number of visits to $0$ and $e=q-h$ for the number of off-zero vertices, counted with multiplicity. The pole order is at most $2h+e$, so $e\le 2\ell$.

Start each walk at $0$ and compensate with the factor $q/h$. Indeed, summing over marked starting times at zero counts $h$ per original walk, and rotation to the mark with its time retained counts $q$ per walk rooted at zero. This applies to periodic walks as well. Split the rooted walk at visits to $0$ into $h$ ordered pieces. A self-loop contributes
$$
 F(x)=A_1d_0(x)=a x^{-2}u(x),\qquad u(x)=\frac{1-x/m}{1+x}.
$$
A nontrivial excursion with $b\ge1$ internal vertices contributes $F(x)x^{-b}g(x)$, where $g$ is regular at zero. Indeed its first edge contributes $d_0$ times a constant, and each off-zero vertex has at most a simple pole. Let $G_{e,p}(x)$ be the sum of products of $g$ over ordered lists of $p$ nontrivial excursions having $e$ internal vertices in all. These depend on $m,e,p$, but not on $h$.

For $e\ge1$ and $1\le p\le e$ choose the locations of the $p$ excursions among the $h$ pieces. Their total contribution to $P_\ell(n)$ is
$$
 \frac{n}{p}\binom{n+\ell-e-1}{p-1}
 a^{\ell-e}[x^{2\ell-e}]u(x)^{n+\ell-e}G_{e,p}(x). \tag{4}
$$
This uses $(n/h)\binom hp=(n/p)\binom{h-1}{p-1}$ and includes zero when $p>h$. Replace $n$ by $X$ using the binomial series for $u^H=(1+(u-1))^H$. Formula (4) has degree at most $p+2\ell-e\le 2\ell$ and is divisible by $X$.

For $e=0$ the contribution is
$$
 \frac X{X+\ell}\, a^\ell [x^{2\ell}]u(x)^{X+\ell}.
$$
For $\ell>0$ the coefficient after extraction is divisible by $X+\ell$, since the exponent zero gives the series 1. The quotient thus yields a polynomial of degree at most $2\ell$ divisible by $X$. At $\ell=0$ we get $P_0=1$. This proves the constant-term assertion of (1) by (3).

Only $p=e$ can contribute to the leading power in (4). Each excursion then has one internal vertex, and only the choice $-1$ has nonzero constant term in $g$. Its value is
$$
 \gamma=\frac{A_0 A_2}{A_1}\frac{m+1}{2}=-4(m+1).
$$
Writing $\delta=[x]u=-(m+1)/m$, the highest possible coefficient in $P_\ell$ is
$$
 \sum_{e=0}^{2\ell}
 a^{\ell-e}\frac{\delta^{2\ell-e}\gamma^e}{(2\ell-e)!\,e!}
 =\frac{a^\ell}{(2\ell)!}(\delta+\gamma/a)^{2\ell}
 =\frac{1}{(2\ell)!}\left(\frac{121(m+1)^2}{6m}\right)^\ell.
$$
This is nonzero. Since $r_0=1$, the coefficient in $Z_j$ is obtained from $\ell=j$ alone. This proves (1). The factor $11^2$ comes from the same adjacent-vertex computation as the second-highest pole in Part XVII.

## 3. Effective 7-adic convergence and isometry

Write $v=\nu_7$, using minimum coefficient valuation for a polynomial. Put
$$
 N=m-1,\qquad A=\lfloor\log_7(2N+1)\rfloor,\qquad
 \Lambda_m=2NA+Nv(m)+v((2N)!).
$$
Then
$$
 v\!\left(\frac{\mathcal H_m(X,t)-L_m(t)}X\right)\ge-\Lambda_m. \tag{5}
$$
The zero polynomial is allowed and has valuation $+\infty$.

To see this, each internal vertex $i$ satisfies $|i|\le e$ since the walk returns to zero in each piece and its downward steps have size at most one. For $i=-1$ the series $xd_i(x)$ is 7-integral. For all other nonzero vertices, the coefficient of degree $s$ in $xd_i(x)$ has valuation at least $-(s+1)A$ if $s\ge1$ and vanishes at degree zero. Indeed $i$ and $i+1$ are nonzero consecutive integers of absolute value at most $2N+1$, so only one denominator factor can lose precision and its exponent is at most $2+s-1$. Thus $[x^s]G_{e,p}$ loses at most $(s+e)A$ digits, including division by $A_1=3$ for each piece.

For $[x^b]u^H$ the coefficient loss as a polynomial in $X$, for $H=X+\ell-e$, is at most $b v(m)+v(b!)$ by the binomial expansion. In (4) after removing $X$, the other combinatorial factor loses at most $v(p!)$. Since $s+b=2\ell-e$, $p\le e$ and $a^{\ell-e}$ has valuation $(\ell-e)v(m)$, the total loss is at most
$$
 2\ell A+\ell v(m)+v((2\ell)!).
$$
The same estimate holds for $e=0,\ell>0$, since dividing by $X+\ell$ is exact division by a monic integral polynomial. Finally $L_m(0)r_{j-\ell}$ are integers, proving (5).

In particular, for $7^b>m-1$,
$$
 \mathcal H_m(7^b,t)\equiv L_m(t)\pmod{7^{b-\Lambda_m}}
$$
coefficientwise, and the same estimate holds after any number of $t$ derivatives. The limit takes high **weight** in the variation at the very same index $m$, with no passage from real zeta values to 7-adic zeta values.

For $m=r+49k$, $r=13,29$, write $q=\lfloor(m-1)/7\rfloor$, $w=v(m+1)$ and $e_{13}=1,e_{29}=2$. By the [two-variable root theorem](../kernel/roots/README.md), for any $D\ge1$ choose $b\ge \Lambda_m+q+w+1+D$ with $7^b>m-1$. Then
$$
 \boxed{\quad
 \mathcal H_m(7^b,1)\equiv0\pmod{7^{q+w+1+D}}
 \ \Longleftrightarrow\ 
 k\equiv\kappa_r\pmod{7^D} .\quad}
$$
The same single weight satisfies $v(\partial_t\mathcal H_m(7^b,1))=q+w+1-e_r$. In fact for $z\in\mathbb Z_7$ the test at $1+7^{e_r}z$ is equivalent to $z\equiv u_r(k)\bmod7^D$, with the same threshold. Therefore the complete sequence of branch digits is present in the projected first variation. At the two other families $7\mid m$ or $49\mid m+1$ the [integral normalization](../kernel/residual.md) gives the corresponding finite test for $T_m$ by taking $b\ge \Lambda_m+v((m-1)!)+v(m+1)+D$.

## 4. What this says about a potential integer zero

Let $P(X)=\mathcal H_m(X,1)$. It has exact degree $2m-2$. If $h$ is the least exponent with nonzero coefficient, then for sufficiently large $b$
$$
 v(P(7^b))=bh+v([X^h]P)
$$
by strict separation from the other finitely many powers. Thus a genuine zero at $m$ is equivalent to a strictly positive eventual slope in $b$. Away from the 7-adic center the slope is zero in the two isometric classes. On the center, the derivative in $t$ still has finite stable valuation, which does not force the slope for $P$ to be zero. The argument gives an exact reformulation and a uniform reconstruction. It does not rule out a nonnegative integer center or a zero in either exceptional family.

The [independent finite check](diagonal.py) uses centered interval determinants and Newton identities instead of the excursion expansion. See [output](diagonal.txt). Its purpose is to test the normalizations in (1) and (2), not to extend the search for nonvanishing.
