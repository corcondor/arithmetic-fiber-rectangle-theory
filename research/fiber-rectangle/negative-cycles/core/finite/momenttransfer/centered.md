# A positive Hamming representative and its positive Jensen remainder

Yuta Shibahara introduced the use of Hamming distance and shared triangle edges in this research. This AI-assisted proof note develops his question about transferring positivity to a specified motivic coefficient. It is unrefereed. No independence of real periods is assumed.

We work with the original standard model and its prescribed coefficientwise lift. Inputs are the [centred spacings](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/second/second.pdf#page=3), [connected and chamber bounds](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/third/depth.md), [single-power-sum rule](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/fourth/fourth.pdf#page=2) and [logarithmic contrast](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/alternation/elliptic.md). We preserve the motivic lift of those formulas throughout. Equalities of projected coefficients below are obtained by their stated reduction algorithm.

## 1. Same-sign marks and a sharp threshold

Write $h=4m+2$, $a=h/2$, $m\ge2$, $\varepsilon=1/N$, $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ and $L_m=L_{G_m}$. Use a uniform permutation $\pi$ and independent unit exponential variables $U_t$. Set

$$
 X_{\pi(i)}=\sum_{t=i}^{N-1}U_t/t-\sum_{t=1}^{i-1}U_t/(N-t),
 \quad S_k=\sum_{j=1}^k X_j,
 \quad M_{N,k}(z)=\mathbb E e^{zS_k}.
$$

Thus $\sum X_i=0$. These are the internal coordinates of the standard model. The marks are analytic probes. In particular, one must not identify $S_k$ with the observable from adding $k$ antipodal pairs to a spin table. If desired the coefficient vector of $S_k$ can be centred by subtracting $k/N$ at each site without changing the observable. The fixed $k$ labels have the same law as a uniformly chosen subset of $k$ sites.

Let $[D]_m$ denote pairing the coefficient of $\varepsilon^m$ of the specified motivic lift of $D$ with $G_m$ in the depth-$m$, weight-$(3m+2)$ quotient by products, lower depths and $\zeta^{\mathfrak m}(2)$. We claim

$$
 \boxed{[\mathbb E S_k^h]_m=(-1)^{m+1} 2h!m!(h-2)\binom{k}{m+1} L_m .} \tag{1}
$$

**Proof.** By the labelled connected expansion, $Q(k)=[[z^h]\log M_{N,k}(z)]_m$ is polynomial of degree at most $m+1$ in $k$. A connected term on $k$ or fewer labels has at most $k-1$ independent indices after removing translation. Thus $Q(0)=\cdots=Q(m)=0$. This includes chamber boundary terms, and products from taking logarithms cannot introduce a new primitive class. In fact $Q(k)=[[z^h]M_{N,k}(z)]_m$. To check the latter equality, a product of positive-weight coefficients vanishes in the quotient, a positive-order rational factor leaves strictly fewer than $m$ orders for the remaining depth, and every nonconstant coefficient at order zero of $(\pi z/\sin\pi z)^k$ contains a positive power of $\pi^2$. These arguments apply coefficientwise.

Now $Q(k)=Q(m+1)\binom{k}{m+1}$. By the prescribed single-power-sum calculation,

$$
 [k]Q(k)=-\frac{2m!}{m+1}(h-2)L_m.
$$

Since $[k]\binom{k}{m+1}=(-1)^m/(m+1)$ and $\mathbb E S_k^h=h![z^h] M_{N,k}$, this proves (1). The argument also works with a general homogeneous test $F$ of the same weight and depth and its scalar $L_F$.

For $k=m+1$ put $B_h=\mathbb E S_k^h$, and write $\mathcal R_N=\log(\gamma^+/\gamma^-)$ in the standard model. Combining the charge contrast $\Delta P_h=-2^h h!$ with (1) gives the exact bridge

$$
 \boxed{\left\langle G_m,[\varepsilon^{h+m}]\mathcal R_N^{\mathfrak m}\right\rangle
 =\frac{(-1)^{m+1}2^h}{m+1}[B_h]_m.} \tag{2}
$$

This is a statement about one projected coefficient. It does not assert equality of the two finite-size functions. Formula (1) exhibits the first possible number of same-sign marks. For $k\ge m+1$, pointwise positivity of $B_h$ and the binomial factor make the remaining issue precisely the nonvanishing of $L_m$.

## 2. The transfer in Hamming coordinates

Fix a balanced $s\in\{\pm1\}^h$ and put $\chi(w)=\prod_i w_i$. For real $t$ sufficiently small define

$$
 H_k(t)=\frac{(-1)^a}{2^h}\sum_{w\in\{\pm1\}^h}
 \chi(w)M_{N,k}((h-2d_H(s,w))t)
 =\mathbb E\sinh^h(tS_k).
$$

The equality follows by multiplying the $h$ one-bit sums. The factor $\chi(w)$ can be replaced by the product of $X_{il}(w)=w_iw_l$ over **any** observation graph with every degree odd. Hence the function is independent of the number of triangles for such graphs. For $0<k<N$ and $t\ne0$ it is positive and is the $a$-th moment on $[0,1]$ of the positive measure

$$
 \mathbb E\big[\cosh^h(tS_k)\,\delta_{\tanh^2(tS_k)}\big].
$$

At $t=\varepsilon$ one has

$$
 \left\langle G_m,[\varepsilon^{h+m}] H_k(\varepsilon)^{\mathfrak m}\right\rangle=[\mathbb E S_k^h]_m. \tag{3}
$$

Indeed the first nonzero Taylor term is $t^h\mathbb E S_k^h$. Higher powers $t^j$ leave only order $h+m-j<m$ in the transform, hence insufficient depth by the chamber bound. This substitution can be made at fixed finite order with uniform errors. For a single uniform rank $i$ the exponential transform conditional on rank is a product of factors $(1-z/t)^{-1}$ or $(1+z/(N-t))^{-1}$. Its logarithm differs from $z(H_{N-i}^{\rm harm}-H_{i-1}^{\rm harm})$ by a bounded $O(z^2)$ for real $|z|\le 1/2$, by summability of inverse squares. Averaging the rank gives a uniform bound by comparison with the integral of $u^{-1/2}$ near either endpoint. Hölder's inequality now bounds $\mathbb E e^{c|S_k|}$ uniformly in $N$ for fixed $k$ and $0<c<1/(2k)$. This provides the required Taylor remainder.

**In particular, a positive Hamming probe can be chosen to represent the required coefficient.** A probe using only $X_1-X_2$ has depth at most one modulo products in this reduction. It cannot replace $S_{m+1}$ in (2) when $L_m\ne0$. This last assertion concerns the centred transform of two labels alone. It is not a claim that every model with additional fixed charges has just two labels.

## 3. A rigorous obstruction to positivity of coefficient extraction

For any fixed $k\ge2$ take

$$
 A_h=k^h\mathbb E X_1^h,\qquad B_h=\mathbb E S_k^h,\qquad D_h=A_h-B_h.
$$

For $N>k$ and every even $h\ge2$, all three are strictly positive by exchangeability and strict Jensen convexity. The same inequality holds for $H_1(kt)-H_k(t)$ by convexity of $\sinh^h$ on the real line. There is a stronger common-measure formulation. Set $V_i=k X_i$, $S=S_k$, $\bar V=k^{-1}\sum_i V_i=S$. The following two finite positive measures on $[0,\infty)$ do not depend on $h$:

$$
 \nu_B=\mathbb E\int_0^1(1-u)S^2\,\delta_{(uS)^2}\,du,
$$

$$
 \nu_D=\mathbb E\frac1k\sum_{i=1}^k\int_0^1(1-u)(V_i-S)^2
  \,\delta_{(S+u(V_i-S))^2}\,du.
$$

Taylor's formula with integral remainder for $x^h$ at $0$ and at $S$ gives

$$
 B_h=h(h-1)\int x^{h/2-1}\,d\nu_B,\qquad
 D_h=h(h-1)\int x^{h/2-1}\,d\nu_D .
$$

The linear terms at $S$ cancel after averaging. Both measures have infinite support because the interpolation intervals are nontrivial with positive probability. Each has strictly positive Hankel quadratic forms of every finite order, including shifts by nonnegative integers. Yet

$$
 [A_h]_m=0,\qquad [D_h]_m=-[B_h]_m. \tag{4}
$$

In particular, if $k=m+1$ and $L_m\ne0$, two strictly positive moment families from the same internal positions give opposite nonzero projections. At $m=2$, $h=10$, $k=3$ and $L_2=-36$, formula (1) gives $[B_{10}]_2=1152\cdot10!$ and $[D_{10}]_2=-1152\cdot10!$. At *every* depth, the positive family $A_h$ has zero projection. The latter persists for the positive Hausdorff moment $H_1(k\varepsilon)$ at order $h+m$.

Thus no orientation of this projected coefficient is a positive linear functional on the whole cone generated by these two moment families unless it vanishes on both. Positivity before extraction, even strict Hankel positivity at all orders, cannot alone exclude cancellation. Identities (1)–(3) leave open the nonvanishing of the first allowed centred probe at arbitrary depth. No counterexample to Shibahara's scalar conjecture is obtained.

## 4. What happens to the actual paired-column experiment?

Fix either parity background of the standard model. At odd $N$, replace $b$ of the padding pairs of constant columns by $b$ copies of a common pair $(w,-w)$. Keep the total $N$ fixed when comparing configurations. Let

$$
 J_{N,b}=(-1)^a2^{-h}\sum_w\chi(w)\,\gamma_{T(w)}/A_N .
$$

For fixed $b\ge1$ and sufficiently large odd $N$ this is strictly positive. Conditional on all internal positions and a balanced spin configuration, the signed average in $w$ gives a positive exponential from the background times $\sinh^h(\varepsilon D_b)$, where $D_b=\sum_{j=1}^b(X_{2j-1}-X_{2j})$. The background exponent can depend on the spin configuration and on the positions. The random variable $D_b$ is a nontrivial linear form in independent continuous spacings conditional on the label permutation, so its probability of vanishing is zero.

Put $T_m(b)=\langle G_m,[\varepsilon^{h+m}]J_{N,b}^{\mathfrak m}\rangle$. The same cutoff as in (3) shows

$$
 T_m(b)=[\mathbb E D_b^h]_m.
$$

For this assertion the background has a fixed finite number of possibly nonzero charges for fixed $h$; a term of positive Taylor degree from it leaves order at most $m-1$ for the integral. At degree $h$ all $h$ slots have already been used by the parity character. Consequently neither choice of background changes the formula. The algebraic lift is the joint marked transform with both signs, using the polynomial specialization from the third correction.

By the connected expansion with two mark families the projection of $[z^h]\log\mathbb E\exp(zD_b)$ is a polynomial of degree at most $m+1$ in $b$, and taking the raw moment gives the same primitive result after multiplication by $h!$. A chamber on $2b$ labels has at most $2b-1$ independent indices. In particular

$$
 T_m(b)=0\quad(0\le2b\le m).
$$

Thus **the original strictly positive single-pair statistic has zero target projection in every depth $m\ge2$**, even with the standard parity background present. For simultaneous independent columns $w^{(u)}$ each carrying a full parity factor, $b\ge2$ requires degree at least $bh>h+m$, so even the unprojected coefficient of order $h+m$ vanishes. Sharing one $w$ across the copies avoids this last degree obstruction.

To recover the standard test use separate formal multiplicities $u,v$ of marks $+z,-z$ and then set both to $b$. The linear term in $b$ is the sum of the two axis derivatives, equal at even $h$. Hence

$$
 [b]T_m(b)=2 h![[z^h] C_N(z)]_m,\qquad
 \langle G_m,[\varepsilon^{h+m}]\mathcal R_N^{\mathfrak m}\rangle
 =-2^{h-1}[b]T_m(b).
$$

Newton interpolation at $0,1,\ldots,m+1$ now gives an explicit recovery from strictly positive paired-column experiments,

$$
 \boxed{\displaystyle
 \langle G_m,[\varepsilon^{h+m}]\mathcal R_N^{\mathfrak m}\rangle
 =2^{h-1}\sum_{b=\lfloor m/2\rfloor+1}^{m+1}
 \frac{(-1)^b}{b}\binom{m+1}b\,T_m(b).}
$$

Here $C_N$ is the single-power-sum generating series of the earlier paper. The weights alternate. This cannot be remedied by a one-sign linear interpolation rule using arbitrary positive integer nodes on the full polynomial space subject just to the above degree and zero constraints. Indeed let $s=\lfloor m/2\rfloor$ and $P(x)=\prod_{j=0}^s(x-j)$. Both $P$ and $xP$ belong to this space since $s+2\le m+1$. They are strictly positive on every integer $x>s$, but the derivative at zero of $xP$ vanishes and that of $P$ does not. Thus no such rule can recover the derivative, even up to a fixed sign. Additional constraints on the true polynomial are still possible.

The accompanying Python script checks the binomial normalizations, the derivative interpolation, and finite centred probes with exact rational arithmetic. The small $N$ checks concern the internal random variables only. They are not full parity tables at those row counts.
