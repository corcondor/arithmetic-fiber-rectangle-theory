# One integer of the original bracket detects the order of the curvature

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Write $L_m$ for the integer of the single bracket $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ in the [interval convention](../fourth/intervals.md). Let $p\ge5$ be prime, $1\le r\le p-2$, and $p\nmid L_r$. We use the ordinary discrepancies of [the curvature computation](../thirteenth/curvature.md), at exponent layer zero. There are no assumptions about the distribution of primes.

**Two-discrepancy test.** Let $\Psi_r$ denote the rank-three $p$-curvature, with variable $s$ as in that computation. Let $H_m$ be the meromorphic form of weight two in [the level-one trace construction](../thirteenth/trace.md). Put $\eta_p=1$ except for $\eta_{41}=2$. Then
$$
 \boxed{\begin{aligned}
  \delta_1(p,r)=\delta_2(p,r)=0
  &\iff \operatorname{ord}_s\det\Psi_r\ge7p\\
  &\iff p^2\mid L_{r+2p}\\
  &\iff [q^{\eta_p p^4}]H_{r+2p}\equiv0\pmod{p^2}.
 \end{aligned}}
 \tag{1}
$$
Here the zero series has order infinity. In particular at $r=1$ the first digit of the same integer detects whether the first discrepancy vanishes. If it does, the next digit gives the second discrepancy:
$$
 L_{2p+1}\equiv256\delta_1^2\pmod p,\qquad
 \delta_1=0\ \Longrightarrow\
 \frac{L_{2p+1}}p\equiv64\delta_2\pmod p.
 \tag{2}
$$
The second digit matters here. A test solely modulo $p$ loses the second discrepancy. For $p=9043$ the first one vanishes and the second equals $7134$. Independently evaluating the original integer gives $L_{18087}\equiv40024318=9043\cdot4426\bmod 9043^2$, in agreement with (2).

**Four-discrepancy test.** For $p>32000$ and $1\le r\le24$, still assuming $p\nmid L_r$,
$$
 \boxed{\begin{aligned}
  \delta_1=\delta_2=\delta_3=\delta_4=0
  &\iff \operatorname{ord}_s\det\Psi_r\ge11p\\
  &\iff p^{10}\mid L_{r+12p}\\
  &\iff [q^{p^{12}}]H_{r+12p}\equiv0\pmod{p^{10}}.
 \end{aligned}}
 \tag{3}
$$
If one of the four is nonzero, the possible valuations of this integer are $0,6,8,9$ according as the first nonzero discrepancy occurs at $1,2,3,4$.

These are exact equivalences. They allow one to evaluate the vanishing condition on an original-bracket form whose index varies with $p$. For $p>32000$ with $(\frac{p}{167})(\frac{p}{193})=-1$, excluding $p^2\mid L_{2p+1}$ is exactly the desired $r=1$ assertion. See [the signed-prime tests](scan.md) for the roles of $r=1$ and $r=2$. The identities do not prove that such divisibility is impossible. The signed-prime restriction is imposed by the global argument, and does not occur in the local identities.

## 1. A general valuation formula

Write $v=\nu_p$, $v(0)=+\infty$. Choose $1\le k\le(p-1)/2$ and any positive multiple $a$ of $\operatorname{lcm}(1,\ldots,k)$. Set $m=r+ap$ and $A=v((m-1)!)$. Then
$$
 \boxed{
 \delta_1=\cdots=\delta_k=0
 \quad\Longleftrightarrow\quad
 v(L_m)\ge A-a/k+1 .
 }
 \tag{4}
$$
If the first nonzero discrepancy is $\delta_j$, $1\le j\le k$, put $t=a/j$. Then
$$
 v(L_m)=A-t-v(t!).
 \tag{5}
$$
For a positive integer $b$ write $b^\circ=b/p^{v(b)}$. In the case of (5), the leading digit is
$$
 \frac{L_m}{p^{A-t-v(t!)}}\equiv
 4^{m-r}\frac{((m-1)!)^\circ}{(r-1)!(t!)^\circ}\,L_r
 \left(\frac{f(r)\delta_j}{j}\right)^t\pmod p,
 \qquad f(r)=2r^2(r+1).
 \tag{6}
$$
For $a<p$, the threshold on the right of (4) may be strengthened to $a-\lfloor a/(k+1)\rfloor$ without changing the equivalence. Formula (5) and (6) for a known first $j$ need only $j\mid a$ and $j\le(p-1)/2$.

### Proof

We recall the precise series involved. Write $D=x\,d/dx$ and $\phi_m(z)=(f(m-z)-f(m))/z$. Let
$$
\begin{aligned}
 W&=x+W^2W'-2xW(WW')',\quad W(0)=0,\qquad K=W^3/x^2,\\
 V&=WW',\qquad \beta=(W^2 V'-V^2/2)/x,\\
 G&=1+\phi_m(D+f(m)U)U,\qquad U=KG,\qquad N_i=f(m)[x^i]U .
\end{aligned}
$$
The multiplication operators in $\phi_m$ act by composition. By [the integral factorization, equations (1) and (2)](../eleventh/layers.md), $G,U$ are integral series with coefficients polynomial in $m$, $\beta\in x\mathbb Z_p[[x]]$, and
$$
 \frac{L_m}{4^{m-1}(m-1)!(m+1)}
 = [x^m]\beta G\exp\left(\sum_{i\ge1}N_i x^i/i\right).
 \tag{7}
$$
Thus $N_{ip}-N_i\equiv f(r)\delta_i(p,r)\bmod p$ for $m\equiv r\bmod p$.

Use $\mathcal A(X)=\exp(\sum_{h\ge0}X^{p^h}/p^h)$. The identity
$$
 \mathcal A(X)=\prod_{p\nmid d}(1-X^d)^{-\mu(d)/d}
$$
follows by comparing logarithms and using the divisor sum of the Möbius function. All factors are $p$-integral by the binomial expansion, since the binomial coefficients of a $p$-adic integer are limits of integral binomial coefficients. Hence the right side in (7) is
$$
 [x^m]B(x)\exp\left(\sum_{i\ge1} R_i x^{ip}\right),
 \quad B=\beta G\prod_{p\nmid d}\mathcal A(x^d)^{N_d/d},
 \quad R_i=\frac{N_{ip}-N_{i^\circ}}{ip}.
 \tag{8}
$$
The factor $B$ is integral, begins in degree one, and satisfies
$$
 [x^r]B\equiv\frac{L_r}{4^{r-1}(r-1)!(r+1)}\pmod p.
 \tag{9}
$$
Indeed up to $r<p$ the remaining exponential contributes only its constant term, and the original expression in (7) has the same reduction with $m$ replaced by $r$.

For $i\le k$, $v(R_i)\ge0$ if and only if $\delta_i=0$. In all cases $v(R_i)\ge-1-v(i)$. Put
$$
 c=\frac1{p-1},\qquad
 \theta_k=\max\left(c,\frac{1+c}{k+1},\frac{2+c}{p}\right).
$$
Then $k\theta_k<1$. Suppose that all $R_i$ for $i\le k$ are integral, allowing any such factors to be omitted. In the exponential in (8), every product contributing to degree $bp$ has valuation at least $-\theta_k b$. Indeed $R_i^e/e!$ has loss in valuation at most $ec$ for integral $R_i$, and at most $e(1+v(i)+c)$ otherwise. For $i>k$ with $p\nmid i$ the latter divided by $ei$ is at most $(1+c)/(k+1)$. For $p\mid i$ use $(1+h+c)/p^h\le(2+c)/p$ at $h=v(i)\ge1$.

Since $r<p$, a contribution from exponential degree $bp$ in (8) requires $b\le a$. Thus if all first $k$ discrepancies vanish, the coefficient in (7) has valuation strictly greater than $-a/k$. This gives the forward implication of (4). When $a<p$, all multiplicities are below $p$ and all contributing $i$ are below $p$. Each loss of one digit then uses an index at least $k+1$, giving the stronger threshold.

Suppose instead that $\delta_j$ is first and nonzero. Remove the factor $\exp(R_j x^{jp})$ from (8). The remaining product has the preceding bound with $\theta_j$. As $a=jt$, at most $t$ copies of $R_j$ fit. The term with $t$ copies is
$$
 [x^r]B\cdot R_j^t/t!,
$$
with valuation $-t-v(t!)$ by (9). If there are $t-h$ copies, $1\le h\le t$, the other factors of the exponential have total degree at most $jhp$ since all further exponential indices are multiples of $p$. The loss from the other factors is at most $\theta_j jh<h$. This contribution therefore has strictly larger valuation. There is no cancellation of the unique leading term. Now $pR_j\equiv f(r)\delta_j/j$ gives (5) and (6). As $t\ge a/k$, the converse of (4) follows. This proof treats all the stated steps and all nonstructural residues without a restriction on $a$ from above.

### Additional triangular test up to $p-1$

For every $1\le j<p$, if $\delta_1,\ldots,\delta_{j-1}$ vanish, then $p^{j-1}\mid L_{r+jp}$ and
$$
 \frac{L_{r+jp}}{p^{j-1}}\equiv
 (-4)^j(j-1)!\,f(r)L_r\delta_j\pmod p.
 \tag{10}
$$
This congruence also holds if $p\mid L_r$. Indeed (8) at $a=j$ has no nonintegral factors except possibly $R_j$, which can appear only once. Multiplying by $p$ leaves just $[x^r]B\cdot pR_j$ modulo $p$. The unit part of $(r+jp-1)!$ reduces to $(-1)^j j!(r-1)!$ by Wilson's theorem. Equation (10) follows. Consequently for any $1\le k<p$ and $p\nmid L_r$, the vanishing of the first $k$ differences is equivalent to $p^j\mid L_{r+jp}$ for every $1\le j\le k$.

## 2. Curvature and Fourier interpretation

Apply (4) with $k=a=2$ and with $k=4,a=12$. In the second case $p>32000$ gives $A=12$. For $r=1$ the first congruence of (2) follows from (6) with $j=1,t=2$ when $\delta_1\ne0$, and from (10) with $j=2$ otherwise. Equation (10) gives the second congruence. The curvature equivalences in (1) and (3) follow from [the leading determinant term](../thirteenth/curvature.md), whose order is $(2j+1)p$ for the first nonzero $\delta_j$ and infinity when none exists.

For any $m\ge5$ let $d_m=\lfloor(K_m+1)/3\rfloor$ with
$$
 2K_m=(2m+2)(m-2)-m+1+((m-1)\bmod2),\qquad
 h_n=[q^n]H_m,\quad v_n=[q^n](E_4^2/E_6) .
$$
By [the level-one trace, equations (3) and (5)](../thirteenth/trace.md),
$$
 v_p(h_n-L_m v_n)\ge v_p(n)-\lfloor\log_p d_m\rfloor
 \quad(n>0,\ p\ge5).
$$
Here $v_{\eta_p p^b}$ is a $p$-adic unit. This follows because the difference of the two forms is the derivative of a polynomial in $j$ whose coefficients have denominators costing at most $\lfloor\log_p d_m\rfloor$ digits. The choice of $\eta_p$ uses the separate unit test on $E_4^2/E_6$. For $m=r+2p$ we have $p^2\le d_m<p^3$ since $2p+1\le m<3p$. The same inequalities hold for $m=r+12p$, $1\le r\le24$ and $p>32000$. Thus $h_{\eta_p p^{b+2}}\equiv L_m v_{\eta_p p^{b+2}}\pmod{p^b}$ at $b=2,10$ respectively. This proves both Fourier equivalences.

### Removing the auxiliary exception at 41

Let $V=E_4^2/E_6$ as above and use [the uniform Hecke combination](fourier41.md). For any Fourier series $B$ write
$$
 \mathcal D_N(B)=3503[q^N]B-6[q^{2N}]B .
$$
The first two positive coefficients of $V$ are $984,574488$, and $3503\cdot984-6\cdot574488=24$. As $v_{pn}\equiv v_n\bmod p$, we have $\mathcal D_{p^e}(V)\equiv24\bmod p$ at **every** prime $p\ge5$. Consequently both tests may use $\mathcal D_{p^{b+2}}(H_m)$ at the corresponding values of $m,b$ without any exceptional choice. For odd $N$, this equals $24[q^N]\mathcal B(B)$ with the operator in that note. The same ratio $\mathcal D_{p^e}(H_m)/\mathcal D_{p^e}(V)$ tends $p$-adically to $L_m$ at every prime, including $2,3$. Indeed the [divisor expansion](../thirteenth/trace.md) gives $v_{p^e n}/24\equiv v_n/24\bmod p$ at 2 and 3 by the sums of third and fifth powers of divisors. Thus the denominator always has valuation $\nu_p(24)$, and the fixed coefficient denominators of the primitive of $H_m-L_m V$ have bounded valuation.

### Putting the sign into one coefficient

Use the quadratic character $\chi(n)=(\frac n{167})(\frac n{193})$ of conductor $M=32231$. For a weight-two meromorphic level-one form $B=\sum b_nq^n$ let $B^\chi=\sum\chi(n)b_nq^n$ and define
$$
 J_m=\frac{H_m-H_m^\chi+V+V^\chi}{2}.
$$
The [translation argument for the quadratic twist](fields41.md) also applies with a finite principal part. Thus $J_m$ is a meromorphic modular form of weight two with trivial character on $\Gamma_0(M^2)$. At $p>32000$ and $m=r+2p$ use the **odd** index exponent 5 in place of 4. At $p^5$ the projection selects $H_m$ for $\chi(p)=-1$ and $V$ for $\chi(p)=1$. Assume $p\nmid L_r$ as above. As $v_{p^5}$ is a unit, we obtain the single-coefficient criterion
$$
 \boxed{\quad
 [q^{p^5}]J_{r+2p}\equiv0\bmod p^2
 \quad\Longleftrightarrow\quad
 \chi(p)=-1,\quad\operatorname{ord}_s\det\Psi_r\ge7p .
 \quad}
$$
In particular this combines the field restriction and the actual bracket integer, with $r=1$ or $2$ as in [the global test](scan.md). The form varies with $p$. Meromorphy and variation of the index are obstacles to deducing an all-prime nonvanishing theorem from this equivalence.

## 3. Reproduction

Run `python3 -B sampling.py` with assertions, Python 3.10+ and a C++17 compiler supporting unsigned 128-bit integers. Compare [the output](sampling.txt). The [checker](sampling.py) uses the original interval recursion through index 180, compares (4) through (6) and (10) with direct series $U$, and checks the curvature determinants at small primes. It reconstructs $H_m$ at $(p,r)=(5,1),(5,3),(7,1)$ by the full grid recursion and an independent Laurent expansion up to $q^{p^4}$.

The [separate C++ computation](square.cpp) evaluates $L_{r+2p}$ directly modulo $p^2$ by [the reversed triangular equation](../eighth/method.md). For $m=r+2p<p^2$ it stores $\widetilde z_i=p^{\lfloor i/p\rfloor}z_i$. The needed entry of the convolution at step $j$ is multiplied by $p^{\lfloor(j-1)/p\rfloor-\lfloor i/p\rfloor}$, so a difference of two blocks can be discarded modulo $p^2$. Division uses the unit part of $j$. The final factor of $(m-1)!$ is treated in the same way. For $p\le65535$, the modulus $p^2$ is below $2^{32}$, dot products before an extra factor of $p$ use fewer than $2^{18}$ terms, and signed negative coefficients are represented by nonnegative residues. Products of two residues fit into 64 bits and the sums including the additional factor of $p$ fit into 128 bits. This gives checks at $(509,56)$ and $(9043,1)$ without presupposing any discrepancy value.
