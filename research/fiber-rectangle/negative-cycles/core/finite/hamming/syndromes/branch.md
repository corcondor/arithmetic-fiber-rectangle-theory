# Removing the negative Laurent shifts at every depth

This proof develops the information-theoretic approach to the single-bracket conjecture proposed and led by Yuta Shibahara (corcondor). ChatGPT derived the argument below. It is unrefereed. The coefficient of the **whole sum** is the subject here. Sections 6–7 also treat the positive shifts up to the first two digits relative to the lowest summand. The companion [finite formula](window.md) gives a truncation bound for any requested number of digits.

## 1. Statement

Use the conventions of the accompanying *Syndromes* note, equations (7)–(10). Write $v=v_2$ and $v(0)=+\infty$. Set $r=m-1$, $T=m-\lambda(m)$ and

$$
 b_i(m)=\binom{r+T-i}{r},\qquad
 c_m=\frac{L_m}{4^{m-1}(m-1)!}=\sum_{i\in\mathbb Z}M_i(m)b_i(m).
$$

**Theorem.** At every positive integral depth $m$, for every $l>0$,

$$
 M_{-l}(m)b_{-l}(m)\in 2 b_0(m)\mathbb Z_2.
$$

If $b_0=0$, this means that each such term vanishes exactly. Otherwise $M_0$ is odd and the whole nonpositive half of the sum has valuation exactly $v(b_0)$. Arbitrarily long carry chains on this side are covered. In particular, for $b_0\ne0$ a zero of $c_m$ requires some **positive** index $i$ with $v(M_i b_i)\le v(b_0)$.

This uses two ingredients. The differential equation forces exact vanishing on the second branch. Its variation in $m$ forces one more binary digit of divisibility than is lost by shifting the binomial coefficient.

## 2. Setup and convergence

Write $x=z(1-z)$ and $y=1-z$, so $x=y(1-y)$ on the second branch at $y=0$. Put

$$
 D=x\partial_x,\quad A=1+2\partial_x W^3\partial_x,\quad P=AD,\quad
 K=W^3/x^2,\quad F(u)=2u^2(u+1),\quad F=F(m).
$$

Here $W=x+W^2W'-2xW(WW')'$ at $x=0$ on the original branch, $f=(W\partial_x)^3W$, and $AC=f$. Recall

$$
 \phi(d)=\frac{F(m-d)-F(m)}d,\qquad U=KG,\qquad
 G=1+\phi(D+FU)U,\qquad
 H=-(1-2z)(W/z)^3G y^{-2}.
$$

Write $H=\sum_i H_i y^i$, $R=H_0$, $\lambda=FR$, and $I=\sum_{i\ne0}H_i(y^i-1)/i$. All the ensuing formulas hold for parameters $m\in\mathbb Z_2$. The three Laurent multipliers we use are

$$
\begin{aligned}
 \Upsilon&=\big(1+2(m+1)(D+FU-2m)U\big)\exp(FI),\\
 N&=(1-2z)\big(1-2m(m+1)U\big)\exp(FI),\\
 M&=(C/z)N.
\end{aligned}
$$

In particular $\Upsilon$ denotes $B/y^\lambda$ from (7). The exponential above is first defined at $z=0$. For clarity, the following input from pages 5, 6 and 10 of the note specifies its Laurent representative.

* Work in the ring of Laurent series in $y$ with integral coefficients tending to zero in both directions, completed for the uniform 2-adic norm. Expansion at $z=0$ by $y=1-z$ is injective. Indeed, modulo any $2^h$ one can clear powers of $y$ and apply an invertible polynomial substitution.
* Modulo $2^{h+1}$ the exponents of $H$ lie in $[-2h-2,5h-2]$, with polynomial dependence on $m$ **coefficientwise**. The bound follows symbolically from the recursions for $G,U$ with an outside factor 2 in $\phi$. Thus $H_i$ is a restricted power series in $m$ with coefficients in $\mathbb Z_2$. The bound $v(H_i/i)\ge\max(-1,|i|/10-3)$ for $i\ne0$ holds for each coefficient in $m$. Consequently $2I$ is integral and 1-Lipschitz in $m$. The same is true of $R,G,U$, with no initial factor 2 on those three series.
* For odd $m$, $2I\equiv Q+Q^2\bmod 2$, with $Q=y^{-2}-1$. The note checks this for $m\equiv1\bmod4$, and the preceding Lipschitz bound gives it for all odd $m$. If $m\equiv1\bmod4$, define $\exp(FI)$ in the Laurent ring by $(1+2Q)\exp(FI-\log(1+2Q))$. The exponent in parentheses is in $4$ times the Laurent ring. Otherwise $FI$ itself lies in $4$ times the ring. These definitions agree with the formal exponential at $z=0$. The logarithm converges because $v(2^j/j)\to\infty$.

In particular $\Upsilon,N,M\equiv1\bmod2$. The map $T(m)=m-\lambda(m)$ is an isometric bijection of $\mathbb Z_2$: $\lambda(m)-\lambda(n)\in2(m-n)\mathbb Z_2$, and inversion is the contraction $m\mapsto t+\lambda(m)$ at given $t$. Let $m_t$ denote the unique inverse at $t$.

## 3. A basis of principal parts on the second branch

Use the larger ring

$$
 \mathscr L=\left\{\sum_{i\in\mathbb Z} a_i y^i:
 a_i\in\mathbb Z_2,\ a_i\longrightarrow0\ \text{as }i\to-\infty\right\}.
$$

Modulo $2^h$ every such series is an ordinary formal Laurent series with finite principal part. Put $\mathscr L_+=\mathbb Z_2[[y]]$ and $\mathscr Q=\mathscr L/\mathscr L_+$. The quotient with the uniform 2-adic norm consists of sequences tending to zero in the basis $e_t=y^{-t-1}$, $t=0,1,\ldots$. Polynomials in $y^{-1}$ without constant term are dense in this quotient. This density is only used on principal parts.

The operator formally adjoint to $P$ for the $dx$ pairing is

$$
 P^\dagger=(-D-1)A.
$$

On the second branch $\partial_x=(1-2y)^{-1}\partial_y$ and $W$ is regular in $y$ by the polynomial lift of $W$ in $z$. Thus $P^\dagger$ is bounded on $\mathscr L$, preserves $\mathscr L_+$ and acts on $\mathscr Q$. We work with eigenfunctions for the $dx$ pairing, so no Jacobian factor is inserted in the eigenfunction.

For every ordinary integer $t$, positive, negative or zero, define

$$
 Y_t=y^{-t-1}z^{-m_t-1}\Upsilon(y;m_t)\in\mathscr L .
$$

Here $z^{-m_t-1}=(1-y)^{-m_t-1}$ is expanded at $y=0$ by integral generalized binomial coefficients. We claim

$$
 P^\dagger Y_t=m_tY_t,\qquad
 A Y_t=y^{-t-1}z^{-m_t-1}\frac{N(y;m_t)}{1-2z}.                 \tag{A}
$$

To see this, temporarily put $m=m_t$. In the reversed equation

$$
 DB=2(m-D)^2 K(m+1-D)B
$$

write $B=x^{m+1}Y$ formally. Cancellation of the common power gives $(D+m+1)Y=-2(D+1)\partial_x(W^3\partial_x Y)$, the first identity. Also

$$
 x^{m+1}A Y=B+2(m-D)K(m+1-D)B
            = y^\lambda N/(1-2z)
$$

by the operator computation giving (8). The last equality is an identity of multipliers before coefficient extraction. These symbolic manipulations do not assume that $x^{m+1}$ or $y^\lambda$ is a Laurent monomial. After cancellation of $y^\lambda$ from the equations for $B=y^\lambda\Upsilon$, the substituted differential operator is $D+\lambda(Dy)/y$ with coefficients in the completed Laurent ring. The identities hold there by injectivity at $z=0$. On the second branch the combined factor $x^{-m-1}y^\lambda=y^{-t-1}z^{-m-1}$ is an actual element of $\mathscr L$ with the required logarithmic derivative. This proves (A).

For $t\ge0$ the classes $[Y_t]$ are a 2-adic basis of $\mathscr Q$. Indeed, modulo 2 they have leading term $e_t$ and remaining terms among $e_0,\ldots,e_{t-1}$. The triangular matrix is invertible on finite principal parts. The map $e_t\mapsto[Y_t]$ extends to a bounded operator on $\mathscr Q$ because the columns are integral and the input coefficients tend to zero. Its reduction is bijective modulo two. Successively solving modulo $2^h$ and taking the limit proves bijectivity on $\mathscr Q$.

If $t<0$, expand $[Y_t]=\sum_{j\ge0}a_j[Y_j]$. By (A), $(m_j-m_t)a_j=0$ for each $j$. The eigenvalues are distinct and $\mathbb Z_2$ has no zero divisors. Thus $Y_t\in\mathscr L_+$. It follows also that $A Y_t\in\mathscr L_+$. Both $z$ and $1-2z$ are units at $y=0$ and $C$ is regular there. For every $p\ge1$ this proves the exact vanishing

$$
 \boxed{\quad [y^{-l}]V(y;m_{-p})=0
 \quad\text{for }l\ge p,\quad V=\Upsilon,N,M .\quad}           \tag{B}
$$

## 4. Variation in the parameter

Let $m,n\in\mathbb Z_2$ be distinct and $e=v(m-n)$. Write $V_i(m)=[y^i]V(y;m)$. Then

$$
 v\big(V_i(m)-V_i(n)\big)\ \ge\ e
 \quad\text{for every }i,\qquad
 v\big(V_i(m)-V_i(n)\big)\ \ge\ e+1
 \quad\text{for odd }i.                                     \tag{C}
$$

For $e=0$ use $V\equiv1\bmod2$. The factors multiplying $\exp(FI)$ in the three definitions are all 1 modulo 2, and their changes are multiples of $2(m-n)$ by integrality of $U$ and its parameter dependence. For $e=1$ use
$\exp(FI)\equiv1+2Q\bmod4$ if $m\equiv1\bmod4$, and $\exp(FI)\equiv1\bmod4$ otherwise. The change divided by two has only even exponents modulo 2.

For $e\ge2$ write $FI=(F/2)(2I)$. It is 1-Lipschitz, so its change $\delta$ is divisible by four and $\exp(\delta)$ converges in the Laurent ring. The two exponentials differ by the factor $\exp(\delta)$ by injectivity at $z=0$. The terms of order at least two in $\exp(\delta)-1$ vanish modulo $2^{e+1}$. Since $F/2=m^2(m+1)$ is always even on $\mathbb Z_2$ and its derivative is $m$ modulo two,

$$
 \frac{\delta}{m-n}\equiv
 \begin{cases}
 0 & (m\text{ even}),\\
 Q+Q^2 & (m\text{ odd})
 \end{cases}
 \pmod2 .
$$

Again only even exponents occur. This gives (C).

## 5. Proof of the theorem

Suppose first that $T=T(m)$ differs from all of $-1,\ldots,-l$. By (B), (C) and the isometry,

$$
 v(V_{-l}(m))\ge b+\mathbf 1_{l\ \mathrm{odd}},\qquad
 b=\max_{1\le p\le l} v(T+p).
$$

The integer $b$ bounds $v\binom{T+l}{l}$ from above: at each modulus $2^h$ the number of multiples in $T+1,\ldots,T+l$ exceeds $\lfloor l/2^h\rfloor$ by at most one, and for $h>b$ there is no excess. If $l$ is even there is no excess at $h=1$, so the upper bound improves to $b-1$. Thus in all cases

$$
 v(V_{-l}(m))\ge 1+v\binom{T+l}{l}.
$$

For any integer $r\ge0$ the polynomial identity

$$
 \binom{r+T+l}{r}\binom{T+l}{l}
   =\binom{r+T}{r}\binom{r+T+l}{l}
$$

now gives $V_{-l}(m)\binom{r+T+l}{r}\in2\binom{r+T}{r}\mathbb Z_2$. If $T=-p$ for $1\le p\le l$ the same conclusion follows directly from (B). Taking $r=m-1$ and $V=M$ proves the theorem. No assertion of nonvanishing for the unrestricted positive shifts is made here.

## 6. Two bounds for the pullback

From now on use the fourth multiplier

$$
 V=(1-2z)\Upsilon,\quad V_i=[y^i]V,\qquad
 \widetilde f_k=[z^k]f(z(1-z)).
$$

It satisfies (B), (C) and the conclusion of §5 for every $r\ge0$. Indeed the Jacobian $1-2z=2y-1$ is regular, independent of $m$ and constant modulo two. In particular multiplying by it preserves the extra factor of two for changes of odd-index coefficients. Also $V_0$ is odd and $V_1$ is even.

Write $s(j)$ for the Hamming weight of a nonnegative integer $j$. The two bounds we need are

$$
 \boxed{\quad v(\widetilde f_k)\ge s(k)+1\quad(k\ge2),\qquad
 v(V_i)\ge s(i)+2\quad(i\ge2).\quad}                       \tag{D}
$$

Here is a proof including the finite arithmetic certificates. The pullback of $f$ has degree at most $1+5a$ modulo $2^{a+1}$, as proved in the appendix of *Syndromes*. Consequently $v(\widetilde f_k)\ge(k-1)/5$. For $k>56$ this exceeds $1+\log_2(k+1)\ge1+s(k)$. For $2\le k\le56$, compute $W$ to degree 56 modulo $2^{12}$ in $x$, apply $W\partial_x$ three times and substitute $x=z-z^2$. This gives the first bound, as checked in the function named static in the accompanying Python script.

For the second bound write $J=FI-\log(1+2Q)$ if $m\equiv1\bmod4$ and $J=FI$ otherwise. For $i>0$ the logarithm does not contribute. The upper exponent $5a-2$ for $H$ modulo $2^{a+1}$ gives

$$
 v([y^i]J)\ge\max\big(2,2+\lceil(i+2)/5\rceil-v(i)\big)
           \ge 1+i/16 .
$$

For $i\le16$ use the first bound 2, for $17\le i\le31$ use $v(i)\le3$, and for $i\ge32$ use $1+(i+2)/5-i/16-\log_2 i>0$, increasing there. The bound $1+i/16$ holds also for $i\le0$ since $4\mid J$. As $v(a!)\le a-1$ for $a\ge1$, the coefficient of $y^i$ in $\exp(J)-1$ has valuation at least $1+i/16$.

The remaining factor $V\exp(-J)$ is the product of $2y-1$, the multiplier $1+2(m+1)(D+FU-2m)U$, and, when needed, $1+2Q$. Its coefficients of index $i$ have valuation at least $i/5$. In fact the upper exponent for $U$ modulo $2^{a+1}$ is $5a-1$, and the term in $D$ carrying a factor $2^b$ increases the exponent by at most $1+b$. Thus $DU$ has upper exponent at most $5a$, and the other factors meet the same bound separately. Multiplication and $v([y^j]V\exp(-J))\ge\max(0,j/5)$ then give

$$
 v(V_i)\ge \min(i/5,1+i/16).
$$

For $127\le i\le254$, $s(i)\le7$ and the ceiling of the bound is at least 9. For $i\ge255$, use $1+i/16\ge 2+\log_2(i+1)$. This leaves only $2\le i\le126$, where $s(i)\le6$. By (C), precision $2^8$ and 256 residue classes of $m$ suffice for all these indices.

The independent program [branch.py](branch.py) uses ordinary integer arithmetic and Laurent polynomials. Its [transcript](branch.txt) records the check. To justify its precision, proceed as follows.

1. Compute $w=W/z$ from the degree bound in $z$ at precision $2^{12}$. The script also checks the full polynomial equation for $w$ modulo $2^{12}$. Perform 12 fixed-point steps for $G$. Each step gains at least one digit by the factor 2 in $\phi$.
2. Compute $FI$ modulo $2^8$. For $0<|i|<64$, $v(i)\le5$ and $v(F)\ge2$, so division in $FH_i/i$ is covered at the stated precision. For $|i|\ge64$ the lower bound $2+(|i|-2)/5-\log_2 |i|\ge8$ suffices. The constant coefficient is minus the sum of all the others.
3. Where required, subtract the logarithm through degree 15 in $Q$, since the omitted coefficients have valuation at least $a/2\ge8$ at degree $a\ge16$. Verify $4\mid J$, then expand $\exp J$ through the sixth power of $J$. The rest has valuation at least $7+1=8$. Restore the remaining factors and check every nonzero positive-index coefficient modulo $2^8$.

This proves (D) independently of depth. The 256 tests concern a fixed congruence for the **multiplier**, not a cutoff on the sequence $L_m$.

## 7. The first nonzero summand and two digits of the integer sum

Let $d=2^{v(m)}$, $r=m-1$, and $T=m-\lambda$. For integers $a\ge0$ and $b\in\mathbb Z_2$, write $a\mathbin{\&}b$ for the finite integer whose set bits are common to $a$ and $b$. Define

$$
 C_*=(m-d)\mathbin{\&}(T-d),\qquad
 g=s(C_*),\qquad h=v\binom{r+T}{r}.
$$

Since $2d\mid\lambda$, the lowest set bit of both $m$ and $T$ is $d$. It follows that $g=s(m\mathbin{\&}T)-1=s(r\mathbin{\&}T)$. In adding $r$ and $T$, $g$ is the number of positions with two incoming operand bits equal to 1. The total number $h\ge g$ of outgoing carries also counts positions with a propagated carry. This binary form of Kummer's rule follows by counting multiples of each $2^a$ in $T+1,\ldots,T+r$ and subtracting $\lfloor r/2^a\rfloor$. It holds even for $h=+\infty$.

**Theorem.** For all positive integral depths, with $A_{m,k}=\beta_{m,k}f_k$,

$$
 \boxed{\quad \min_{1\le k\le m}v(A_{m,k})=g,\qquad
 \min\big(v(c_m),g+2\big)=\min(h,g+2).\quad}                 \tag{E}
$$

In particular $h\le g+1$ implies $v(c_m)=h$ and $v(L_m)=2(m-1)+v((m-1)!)+h$. This statement concerns the result **after addition**, including all carries.

**Proof.** For a series $a(x)=\sum_{j\ge1} a_jx^j$ with $v(a_j)\ge s(j)-1$, let $\widetilde a_k=[z^k]a(z(1-z))$. It satisfies the same bound. Indeed for $j\le k\le2j$,

$$
 v\binom{j}{k-j}=s(k-j)+s(2j-k)-s(j)\ge s(k)-s(j)
$$

by $k=2(k-j)+(2j-k)$ and subadditivity of Hamming weight. Formal change of variables in the coefficient, using $B=y^\lambda\Upsilon$, gives

$$
 [x^m]aB
 =\sum_{k=1}^m\widetilde a_k
     \sum_{i\in\mathbb Z} V_i\binom{m-k+T-i}{m-k}.          \tag{F}
$$

The inner sum converges since $V_i$ tends to zero in both directions. For $i\ge0$, Kummer's rule and $v(V_i)\ge s(i)$ give a lower bound for the valuation of this individual term,

$$
 s(k)-1+s(i)+s\big((m-k)\mathbin{\&}(T-i)\big)\ \ge\ g.     \tag{G}
$$

For the last inequality, first subtract the set bits of $k$ one by one from $m$, keeping $T$ fixed. The first coordinate stays nonnegative throughout. Next subtract the set bits of $i$ one by one from $T$, keeping $m-k$ fixed. In either coordinate subtracting a power of two clears at most one previously set bit. Borrowing through zeros changes these zeros to ones. If borrowing in $\mathbb Z_2$ never terminates it clears no bit at all. Each step thus loses at most one common bit. The initial overlap was $g+1$, proving (G).

For $i<0$, §5 with $r$ there replaced by $m-k$ gives one extra digit over the central binomial for that $k$, including exact vanishing when this binomial vanishes. Apply (F) to $a(x)=f_jx^j$ for any $1\le j\le m$. Theorem 1 of *Syndromes* gives $v(f_j)=s(j)-1$, so every summand $A_{m,j}$ has valuation at least $g$.

Equality is attained at $k_*=d+C_*\le m$. Subtracting $C_*$ from both $m-d$ and $T-d$ clears precisely the common bits without borrowing. Hence $(m-k_*)\mathbin{\&}(T-k_*)=0$. By (6) of *Syndromes*, $\beta_{m,k_*}$ is odd. Therefore $v(A_{m,k_*})=s(k_*)-1=g$. For $g>0$, the order-$g$ check (5) on the set bits of $C_*$ is 1 by Theorem 2 there. For $g=0$ the only possible odd term is at $k=d$.

Finally take $a=f$. For every $k\ge2$ the first bound of (D) improves (G) by two digits, also valid for the negative shifts via §5. For $k=1$ we have $\widetilde f_1=1$ and (D) gives the two-digit improvement at every $i\ge2$. The central term for $k=1$ is $V_0 b_0$ with $V_0$ odd. The negative shifts for this $k$ belong to $2b_0\mathbb Z_2$. At $i=1$ use

$$
 b_1=b_0\,\frac{T}{r+T},\qquad r+T=2m-1-\lambda\ \text{odd},\qquad
 2\mid V_1 .
$$

Together these give

$$
 c_m\in b_0(1+2\mathbb Z_2)+2^{g+2}\mathbb Z_2,
$$

proving (E). When $h\ge g+2$, including $h=+\infty$, this argument leaves $v(c_m)\ge g+2$ with **no upper bound**. It does not prove nonvanishing in that remaining case.
