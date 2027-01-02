# A fourth prime in every layer and a smaller exponent for the zero count

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Use the [integer normalization](../fourth/intervals.md) $L_m=L_{G_m}$ for the single repeated bracket $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$. Write $Z(X)=\#\{1\le m\le X:L_m=0\}$.

**Theorem.** We have

$$
\boxed{Z(X)=O\left(X^{3/7}(\log(2X))^{4/7}\right).}
$$

On every unbounded sequence of distinct integer zeros,

$$
\min_{p\in\{11,13,17,19\}}\nu_p\big(m(m+1)\big)\longrightarrow\infty.
$$

In particular the series $\sum_{m\ge1,\ L_m=0} m^{-\sigma}$ converges absolutely for $\operatorname{Re}\sigma>3/7$, by summing over dyadic intervals. These bounds allow isolated zeros. No conclusion about the integrality of the single 11-adic root follows from this asymptotic estimate.

The [previous three-prime bound](../twelfth/joint.md) had exponent $1/2$. Here we extend the analytic interpolation to every first nonzero discrepancy with index $k\le p-1$ and verify all layers at 19 by finite-dimensional linear algebra. We avoid a search through the period of a recurrence with a factor of degree ten.

## 1. Interpolation with a change of step

For every prime $p\ge5$ use the [integral exponent formula](../eleventh/layers.md),

$$
S_m=\frac{L_m}{4^{m-1}(m-1)!},\qquad
\frac{S_m}{m+1}=[x^m]\beta G(m)\exp\left(\sum_{i\ge1}N_i(m)x^i/i\right),
\qquad N_i(m)=f(m)[x^i]U(m),
$$

where $f(m)=2m^2(m+1)$, $\beta$ is integral at $p$ and $G,U$ have integral polynomial coefficients in $m$. Fix $m\bmod p$ and $s=\nu_p(f(m))$. Write $P=p^{s+1}$ and put

$$
\delta_j=[x^{jP}]U(m)-[x^{jP/p}]U(m)\pmod p,\qquad
\epsilon=[x^{pP}]U(m)-[x^P]U(m)\pmod p .
$$

Let $k$ be the least $j\ge1$ with $\delta_j\ne0$ and assume $k\le p-1$. Choose the step $a$ and an exponent $w$ as follows.

| Condition | $a$ | $w$ |
|---|---:|---:|
| $k\le(p-1)/2$ or $\epsilon=0$ | $kP$ | 1 |
| $k\ge(p+1)/2$ and $\epsilon\ne0$ | $pP$ | 2 |

Consider the progressions

$$
m=r+a q,\qquad q=b+pT,\qquad 1\le r<a,\quad 0\le b<p,\quad T\ge0 .
$$

They cover the layer because $p^{s+1}\mid m$ is impossible. Take just $r$ with the fixed residue and valuation. The entire progression stays in that layer. We will construct a unit $\sigma(T)$ and an analytic series $F(T)$ on $\mathbb Z_p$ with

$$
\boxed{F(T)=p^{wq}q!\,\sigma(T)^{-q}\frac{S_m}{m+1}
\quad(T\in\mathbb Z_{\ge0}),\qquad
\nu_p([T^j]F)\ge j/2-3 .}
\tag{1}
$$

Write $m_0=r+ab$, and $v_*(A)=\inf_j(\nu_p([T^j]A)-j/2)$. As in the previous interpolation proof, $v_*(N_i(m))\ge s$ and $v_*(N_i(m)-N_i(m_0))\ge s+w+1/2$ by polynomial integrality. In **both** cases use the cutoff $kP$ in the Artin–Hasse product

$$
C(x)=\prod_{1\le i<kP}\mathcal A(x^i)^{(N_i(m_0)-N_{i/p}(m_0))/i},
\quad \mathcal A(z)=\exp\left(\sum_{u\ge0}z^{p^u}/p^u\right)
$$

with $N_{i/p}=0$ for nonintegral indices. Its exponents are integral because $\delta_j=0$ for $j< k$ and $k< p$. Therefore $C$ is integral, by the product formula of the previous proof. For $h_i=[x^i]x C'/C$, telescoping gives

$$
h_i=N_i(m_0)\ (i<kP),\qquad
h_{kP}=N_{kP/p}(m_0),\qquad
h_{pP}=N_P(m_0)\ (k>1).
$$

All $h_i$ are divisible by $p^s$. Set $e_i=(N_i(m)-h_i)/i$ and $\sigma(T)=p^w e_a$. Then $\sigma(0)$ is a unit by $\delta_k\ne0$ in the first case and by $\epsilon\ne0$ in the second. Its nonconstant part has $v_*\ge w+1/2$, so $\sigma,\sigma^{-1}$ have $v_*=0$.

For $R=\beta G(m) C\exp(\sum_{i\ne a} e_i x^i)$ we claim

$$
v_*([x^n]R)\ge-\theta n/a,\qquad
\theta=1\ (w=1),\qquad \theta=2+\frac2{p^2-1}\ (w=2).
$$

Indeed put $c=1/(p-1)$, so $\nu_p(l!)\le cl$. For $i< kP$ we have $v_*(e_i)\ge1/2$ and $\exp(e_i x^i)$ introduces no loss. For $i\ge kP$, $i\ne a$, we bound the possible loss per degree times $a$, namely $(c-v_*(e_i))a/i$, using $v_*(e_i)\ge s-\nu_p(i)$.

* If $w=1$ and $\nu_p(i)\le s$, the bound is $c$. For $\nu_p(i)=s+1$ it is $(1+c)k/(k+1)\le1$. For $\nu_p(i)=s+2$ and $i\ge2pP$ it is $(2+c)k/(2p)<1$. At $i=pP$, if $k\le(p-1)/2$ we have $(2+c)k/p<1$. Otherwise $k>1$, $\epsilon=0$ and $h_{pP}=N_P(m_0)$ imply $v_*(e_{pP})\ge-1$, giving $(1+c)k/p\le1$. For $\nu_p(i)=s+j$ with $j\ge3$ the bound $(j+c)k/p^{j-1}$ is decreasing and strictly below 1.
* If $w=2$ and $\nu_p(i)\le s+1$, the bound is $(1+c)p/k\le 2+2/(p^2-1)$. At valuation $s+2$ the selected degree $pP$ was removed, giving the bound $(2+c)/2$. At valuation $s+j$ with $j\ge3$ the bound is $(j+c)/p^{j-2}<1$.

Multiplying the exponentials proves the claim. Now put

$$
F(T)=\sum_{l\ge0}p^{wl} q_{\underline l}\sigma(T)^{-l}[x^{r+al}]R.
$$

Here $q_{\underline l}$ is the falling factorial. In each group of $p$ consecutive factors one has constant coefficient divisible by $p$, hence $v_*\ge 1/2$. The other factors have $v_*\ge0$. Thus the $l$th term has weighted valuation at least

$$
(w-\theta)l+\tfrac12\lfloor l/p\rfloor-\theta r/a
\ \ge\ \left(\frac1{2p}-\frac2{p^2-1}\right)l-\frac12-\theta .
$$

The slope is strictly positive for $p\ge5$. This proves convergence and the bound in (1). Extracting the coefficient of $x^m$ after restoring $\exp(\sigma x^a/p^w)$ proves the value in (1), since the sum stops at $l=q$ on nonnegative integers.


## 2. A finite linear-algebra certificate at 19

For $p=19$ the ordinary layer $s=0$ has $k=1$ except at $m\equiv8\bmod19$, where $k=2$ and $\delta_2=16$. This follows by the [direct coefficient computation](../thirteenth/curvature.py) recorded [here](../thirteenth/curvature.txt). For positive $s$ write $t=0,-1$ according to $m\bmod p$. Use

$$
D=x\,d/dx,\qquad W=x+W^2W'-2xW(WW')',\quad W(0)=0,\qquad K=W^3/x^2,
$$

$$
H_t=K-2K(D+t)(D+2t+1)H_t,\qquad
v_n=\big([x^{jp^n}]H_t\big)_{j=1}^{12},\quad z_n=v_{n+1}-v_n\qquad(n\ge1).
$$

By [composition reversal](../twelfth/joint.md) the first twelve $\delta_j$ equal the entries of $z_s$. We will prove $z_n\ne0$ for **every** $n\ge1$ on both sides. In particular this covers all even $s$ needed at $t=0$.

### Algebraic equations and recurrences

The certificates for [zero](p19t0.txt) and [minus one](p19t1.txt) give polynomials $P_0,Q,R_0,\ldots,R_{18},S_0,\ldots,S_{18}$ in $X,Y$ over $\mathbb F_{19}$. The degrees of $P_0$ are bounded by $(57,74)$, those of the others by $(57,73)$. As in [the earlier algebraic proof](../twelfth/joint.md), put $X=x^p$, $R=\sum x^iR_i$ and $S=\sum x^iS_i$. The [verifier](nineteen.cpp) checks $P_0(0,0)=R(0,0)=S(0,0)=0$, $(P_0)_Y(0,0)Q(0,0)\ne0$ and $[x]R(x,0)=Q(0,0)$. It proves divisibility by $P_0(x^p,Y)$ of

$$
\begin{aligned}
&S_0-YQ,\\
&Q^2(R-xQ)-R\big(RR'-2x(RR')'\big),\\
&x^2Q^3 S-R^3\big(Q-2(D+t)(D+2t+1)S\big).
\end{aligned}
$$

Thus on the unique branch $Y(X)$ with zero constant term the quotients $R/Q,S/Q$ solve the triangular equations of $W,H_t$, respectively. Differentiation kills both $X$ and $Y(X)$ after the substitution $X=x^p$. The first identity gives $Y(X)=\sum_{j\ge0}[x^{pj}]H_t X^j$.

Set $B=P_0(uz,z)/z$, $A_1=z(P_0)_Y(uz,z)$ and let $\mathcal C$ retain terms with both degrees divisible by $p$, dividing both degrees by $p$. The diagonal of $A_1/B$ equals $Y$. Indeed factor $P_0(X,z)=(z-Y(X))V(X,z)$ with $V$ a unit and take the diagonal after substituting $X=uz$. The $z^2 V_z/V$ term contributes nothing and only the term linear in $Y$ in $z^2/(z-Y)$ contributes. Since $B^p=B(u^p,z^p)$, the first twelve positive diagonal coefficients of $A_n/B$ give $v_n$ for

$$
A_{n+1}=\mathcal C(A_n B^{p-1}).
$$

The degrees in the basis $u^i z^{i+l}$ stay within $0\le i\le57$, $-1\le l\le74$, $i+l\ge0$, by the bounds on $B$. The verifier checks the monic relations $\sum_{i=0}^{d}b_i A_{1+i}=0$ as whole polynomials, using $d=27$ for $t=0$ and $d=33$ for $t=-1$. By linearity $b(T)=\sum b_iT^i$ annihilates both $v$ and $z$ for the forward shift $T$.

### Excluding the zero vector without enumerating the orbit

In both cases polynomial division gives

$$
b(T)\mid T^2(T^{360}-1)g(T),
$$

$$
g(T)=T^{10}-8T^9+4T^8-3T^7+4T^6-3T^5-2T^4-5T^3+8T^2+8T+2 .
$$

It follows that $d_n=z_{n+360}-z_n$ satisfies a monic recurrence of degree 10 for $n\ge3$. Hence all $d_n$ for $n\ge3$ lie in $B_*=\operatorname{span}(d_3,\ldots,d_{12})$. Summing differences gives

$$
z_{n+360j}\in z_n+B_*\qquad(3\le n\le362,\ j\ge0).
$$

It is enough to exclude the origin in each of these 360 affine spaces. Each projection of $B_*$ onto its first 10, 11 or 12 coordinates has rank ten. The [verified counts](nineteen.txt) of affine spaces containing the origin after the same projection are as follows.

| $t$ | First coordinates of $z_1,z_2$ | Width 10 | Width 11 | Width 12 |
|---:|---:|---:|---:|---:|
| $0$ | $6,5$ |360|45|0|
| $-1$ | $13,17$ |360|18|0|

This proves the asserted nonvanishing and $k\le12$. The nonzero counts at width 11 only describe the containing affine spaces. They say nothing about actual visits to the origin after projection. The number 360 is a step for taking differences. Periodicity of $z_n$ with period 360 is not assumed.

## 3. Combining four primes

At 19 every progression in (1) has a nonzero sample with $0\le T_*<17$. Indeed $17\nmid pa$ since $k\le12$. Choose $T_*$ so $m_*\equiv1\bmod17$. At 17 the first discrepancy at 1 is nonzero by [the table](../twelfth/residues.txt). The [prime-step multiplier](../thirteenth/scan.md) and $L_1=1$ give $17\nmid L_{m_*}$. Here $m_*=O(a)$ and the [integer growth estimate](../eleventh/layers.md) shows $\nu_{19}(L_{m_*})=O(a\log(2a))$. By (1), $\nu_{19}(F(T_*))=O(a\log(2a))$ as well. At each distinct integral root $u$, dividing by $T-u$ increases the lower bound on $v_*$ by at least $1/2$, since coefficient $i$ of the quotient is $\sum_{j>i}[T^j]F\,u^{j-i-1}$. Thus there are at most $2(3+\nu_{19}(F(T_*)))=O(a\log(2a))$ zeros in the progression. The same estimate at $11,13,17$ was [proved previously](../twelfth/joint.md).

For each of the four fixed primes the $s=0$ classes therefore contribute finitely many zeros. If $p\mid m$, the layer $h=\nu_p(m)$ gives $s=2h$, $a=O(p^{2h})$ and $O(p^h)$ progressions since $p^h\mid r$. If $p\mid m+1$ the layer $h=\nu_p(m+1)$ has $s=h$, $a=O(p^h)$ and $O(1)$ progressions. For each prime, summing through $1\le h\le H$ gives at most $O((H+1)p^{3H})$ integer zeros with no bound on $m$. This proves the necessary condition on any infinite sequence of distinct zeros.

Given $Y\ge2$ take $H_p=\lfloor\log_p(Y)/3\rfloor$. Outside the union of these shallow layers and the ordinary cases, each index belongs to one of $2^4$ simultaneous progressions modulo $\prod_p p^{H_p+1}\ge Y^{4/3}$. Hence

$$
Z(X)=O\big(Y\log(2Y)+X/Y^{4/3}+1\big).
$$

Taking $Y=(X/\log(2X))^{3/7}$ proves the theorem. More precisely, in a fixed choice of sides with exactly $b$ of the four primes dividing $m+1$, one can use $H_p=\lfloor\log_p Y\rfloor$ at those $b$ primes. This gives $O(X^{3/(7+2b)}(\log(2X))^{1-3/(7+2b)})$. Whenever $11$ or $13$ divides $m+1$ the [11-adic](../twelfth/minus.md) or [13-adic](../thirteenth/minus13.md) logarithmic estimate is stronger still.

## 4. Exact reproduction

Compile with C++17 and GMP, keeping assertions enabled.

~~~sh
c++ -O3 -std=c++17 -march=native nineteen.cpp -lgmpxx -lgmp -o /tmp/n19
/tmp/n19 > /tmp/n19.out
diff -u nineteen.txt /tmp/n19.out
~~~

This uses the [previous polynomial and diagonal routines](../twelfth/states.cpp). The input header gives $p,t$, the row and column counts for $P_0$ and the degree of $b$. The next line gives $b_i$ in increasing order. Each polynomial has one line, with space-separated rows in increasing $X$ degree. Each row has coefficients in increasing $Y$ degree in base 19 with A through I for 10 through 18. The identities are checked independently of how the input was found. For discovery, one can fit a polynomial to the section of $H_t$, then solve linear equations for a common denominator in its powers representing every section of $W,H_t$.

Products are computed by packing rows at stride equal to the number of columns in the product. The program checks a bound below $2^{32}$ on each unreduced coefficient, so there is no carry between slots. In the polynomial divisions every coefficient receives at most $58\cdot75$ corrections of size at most $18^2$. Every Cartier step sums at most $58\cdot76$ such products per coefficient. These fit signed 32-bit arithmetic. The checks use neither floating-point arithmetic nor any conjecture on the distribution of primes.
