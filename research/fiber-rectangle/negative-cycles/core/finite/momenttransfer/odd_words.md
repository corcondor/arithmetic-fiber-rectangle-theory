# A Hamming difference that survives the standard-model motivic cut

This note develops Yuta Shibahara's idea of testing an interaction by its Hamming distance and by the information lost on deleting a coordinate. The derivation and verification here were prepared with ChatGPT. Unrefereed.

**What is proved.** At every depth $m\ge2$ we find an explicit nonzero part of the actual standard-model end-pivot calculation for $G_m$. It includes both pivots and the scalar contraction factor, at the physical degree $h=4m+2$. The part consists of every word with all indices odd and at least three. There is also an exact cancellation in an identifiable group of terms at every depth. In particular the Lie test does not preserve positivity of the formal word coefficients, even up to a common sign. Nonvanishing of the sum over **all** words remains open.

**Convention.** Filter the strict-chain representative of the [third correction, pp. 8–10](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/third/third.pdf#page=8) before using relations between words. A partial sum in this fixed presentation can be evaluated by the well-defined Lie test. The operation of dropping words need not descend to the motivic quotient. This distinction is essential.

## 1. The complete scalar and the selected words

Use the [fourth correction, pp. 2–4](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/fourth/fourth.pdf#page=3). Put $k=m+1$, $w=3m+2$, $h=4m+2$, $\varepsilon=1/N$, $x=\varepsilon z$. The quadratic grid is $A_i+xA_i(k-A_i)=i$, $A_i(0)=i$, $0\le i\le k$. Let $P$ be the polynomial of $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ in the sign convention of that correction. For an index string $(p_1,\ldots,p_m)$ in decreasing-summation order, the coefficient of $\prod_i y_i^{p_{m+1-i}-1}$ is the value of the cut on that word. Keep the scalar $B_m$ from the third correction, equation (7), and put

$$
 b_n=[\varepsilon^n z^n]\,B_m(\varepsilon,z)/z^k,\qquad
 D(Q)=\sum_{0\le 2j\le m} b_{2j}[x^{m-2j}]Q(A_1,\ldots,A_m).
$$

Indeed the two pivots give $Q(A(-x))+(-1)^m Q(A(x))$. The parity filter keeps exactly the displayed coefficients, since the remaining initial power of $z$ is $w$. Thus the primitive test on the single-power coefficient equals $2m!D(P)/(m+1)$ and

$$
 D(P)=-4mL_m,\qquad
 \left\langle G_m,[\varepsilon^{5m+2}]\left(\log\frac{\gamma^+}{\gamma^-}\right)^{\mathfrak m}\right\rangle
 =-2^h h!\frac{2m!}{m+1}\,D(P).
$$

The last factor uses the first differing power sum $\Delta P_h=-2^h h!$ for one parity copy, as in [the standard log-ratio rule](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/alternation/elliptic.md). Only $D(P)=-4mL_m$ uses that $P$ is a Lie polynomial. For a restriction to a set of words one must keep the full $D$.

At weight $3m+2$, depth $m$, the words with all indices odd and at least three are exactly

$$
 U_i=(\underbrace{3,\ldots,3}_{m-i},5,\underbrace{3,\ldots,3}_{i-1}),
 \qquad 1\le i\le m .
$$

Let $P_o$ retain just these monomials. Equivalently average $P(\delta_1 y_1,\ldots,\delta_m y_m)$ over independent uniform signs $\delta_i$, then retain the terms divisible by every $y_i^2$. The latter step discards indices equal to one. Convergent words with a nonleading index equal to one are also discarded.

## 2. The cut on each word is a signed binomial coefficient

For every $m\ge2$,

$$
 \langle G_m,\zeta^{\mathfrak m}(U_i)\rangle
 =5(-1)^i\binom{m-1}{i-1}=:c_i. \tag{1}
$$

To see this, use the cut recurrence in the third correction, equation (6). The first cut of length $t$ at site $i$ removes $y_i$ from the remaining polynomial and multiplies it by
$(y_i-y_{i-1})^{t-1}-\mathbf1_{i<m}(y_{i+1}-y_i)^{t-1}$, with $y_0=0$.
Consider $U_m$, whose target exponents are $(2,\ldots,2,4)$. A first cut of length three is impossible. The internal coefficient of $y_i^2$ cancels and the final exponent four is too high. A first cut of length five followed by $m-1$ cuts of length three gives $1-6=-5$. Deleting the last variable gives 1. Deleting its predecessor gives $-6$ by taking the cross term with two powers of the final variable. All other choices leave exponent four at the final site, which cannot be reached by the next cut of length three. A remaining word of all threes evaluates to 1 by successive terminal deletions. The Lie combination contributes a further $(-1)^{m-1}$, giving $c_m=5(-1)^m$.

Multiply a depth-$(m-1)$ word with a single five by $\zeta^{\mathfrak m}(3)$. The product and merged indices vanish under the test. Insertion of the three gives $(m-i)c_i+i c_{i+1}=0$ for $1\le i<m$ by the linearized stuffle relation [Brown, §5.1.2](https://arxiv.org/pdf/1301.3053#page=14). This proves (1).

In particular the sum on nonnegative weights $v_i$ has the Hamming form

$$
 \sum_{i=1}^m c_i v_i
 =-5\sum_{\delta\in\{\pm1\}^{m-1}}\left(\prod_j\delta_j\right)
 v_{1+d_H(\delta,\mathbf1)}.
$$

The positive and negative masses are both $5\cdot2^{m-2}$. All weights $v_i=1$ give exact cancellation, while $v_i=i^{m-1}$ give $5(-1)^m(m-1)!$. Thus positivity alone cannot be transported through the cut as a positive linear functional on formal word weights. This does not exclude a new positive representation **after** the signed sums have been reorganized.

## 3. A positive integral for the alternating part

Write $\Delta f(u)=f(u+1)-f(u)$. By (1),

$$
 P_o(y)=5(-1)^m\left(\prod_{i=1}^m y_i^2\right)
 \Delta^{m-1}(y_u^2)\big|_{u=1}.
$$

Here $y_u$ on the right is any interpolating function with the indicated values. Use $Y_u-\lambda Y_u^2=u$, $Y_u(0)=u$. If $0<\lambda<1/(4m)$,

$$
 \Delta^{m-1}Y_1^2=
 \int_{[0,1]^{m-1}}
 \left.\partial_u^{m-1}Y_u^2\right|_{u=1+t_1+\cdots+t_{m-1}}
 \,d\mathbf t>0 .
$$

Indeed $Y_u^2=\sum_{j\ge0}\mathrm{Cat}_{j+1}u^{j+2}\lambda^j$, where $\mathrm{Cat}_j=\binom{2j}{j}/(j+1)$. The derivative has nonnegative coefficients and at least one positive term. The integral identity follows by repeated application of the fundamental theorem of calculus. This integral is a positivity mechanism for the selected words, without identifying its measure with the paired-column measure.

For $m\ge3$ the expansion starts at $\lambda^{m-3}$. To evaluate the physical coefficient one needs three more orders. Put

$$
 S=5(-1)^m(m!)^2(m-1)!\mathrm{Cat}_{m-2},\qquad
 P_o(Y)=S\lambda^{m-3}\sum_{j\ge0}Q_j\lambda^j.
$$

For $v_n=[\lambda^n]\prod_{i=1}^m(Y_i/i)^2$ and $h_j$ the complete homogeneous symmetric polynomial at $(1,\dots,m)$,

$$
 Q_j=\sum_{t=0}^j v_{j-t}\frac{\mathrm{Cat}_{m-2+t}}{\mathrm{Cat}_{m-2}} h_t .
$$

Here $\Delta^{m-1} u^{m-1+t}|_{u=1}=(m-1)!h_t$, as follows by applying the difference to $(1-uq)^{-1}$ and comparing coefficients. To check the arithmetic, set $p_j=\sum_{i=1}^m i^j$. Then

$$
 \sum v_j\lambda^j=
 \exp(2p_1\lambda+3p_2\lambda^2+\tfrac{20}3p_3\lambda^3+O(\lambda^4)),\quad
 \sum h_j\lambda^j=\exp\left(\sum_{j\ge1}p_j\lambda^j/j\right).
$$

After $\lambda=x/(1+kx)^2$, $A_i=Y_i/(1+kx)$, the coefficient $[x^{m-3+j}]P_o(A)/S$ equals
$\sum_{t=0}^j Q_t(-k)^{j-t}\binom{4m-5+j+t}{j-t}$. Substituting $j=1,3$ gives

$$
 \frac{[x^{m-2}]P_o(A)}{S}=-(m^2-1),\quad
 \frac{[x^m]P_o(A)}{S}=-\frac{m+1}{6}(m^5-3m^4-21m^3+33m^2-16m-6). \tag{2}
$$

In particular $[x^{m-2}]P_o(A)\ne0$. For $m=2$, direct substitution gives $[x^0]P_o(A)=60$ and $[x^2]P_o(A)=1140$.

## 4. The surviving scalar correction and an exact cancellation at all depths

Only $b_0=1$ and $b_2$ can contribute to $D(P_o)$. The latter is

$$
 b_2=-\frac{k^2(k^2-k+1)}{2}. \tag{3}
$$

Here is a short verification. Write $d_i=z(A_i-A_{i-1})$, $\delta_i=d_i/z=1+(2i-k-1)x+O(x^2)$, and use the rising and falling factorial formula of the third correction, p. 10. The term with $\ell$ contractions in $B_m/z^k$ is

$$
 (1-k^2x^2)\frac{(-\varepsilon)^\ell}{\ell!\prod_{j=1}^\ell(1+j\varepsilon)}
 \left(\prod_i\delta_i\right)
 \sum_L\prod_i d_i^{\overline{a_i}}d_i^{\underline{b_i^{\rm in}}}(1+\sigma_i/d_i).
$$

Each ordered edge list $L$ has out- and in-degrees $a_i,b_i^{\rm in}$. Each edge $u\to v$ with $u>v$ adds one to $\sigma_u$ and subtracts one from $\sigma_v$. Despite the displayed division, the product is polynomial in the $d_i$. The contributions to $b_2$ are as follows.

* $\ell=0$ gives $-k^2-k(k^2-1)/6$, since $\sum\delta_i=k$ and the quadratic coefficient of their product is $-\sum(2i-k-1)^2/2$.
* $\ell=1$ gives $k^2+k(k^2-1)/3$. Indeed the list sum is $k^2z^2+\sum_{u>v}(d_v-d_u-1)$ and $\sum_{u>v}2(u-v)=k(k^2-1)/3$. The prefactor $\prod\delta_i$ has no linear term.
* $\ell=2$ gives half the coefficient of $z^2$ in the list sum with $d_i=z$. The raw coefficient is a polynomial of degree at most four in $k$, since each weak ordering of the four edge endpoints uses $j\le4$ distinct labels in $\binom{k}{j}$ ways. For $k=0,1,2,3,4$ it equals $0,-1,-14,-71,-228$. These five finite sums are supplied in [odd_words.py](odd_words.py). Equivalently for edges $i\to j$, $l\to t$ each summand is the second elementary symmetric polynomial of $[\mathbf1_{i=l},-\mathbf1_{j=t},\sigma_1,\ldots,\sigma_k]$, from the degree-four leading term times the linear corrections. Interpolation gives $-k^2(k^2-k+1)-k(k^2-1)/3$.

This proves (3). The contributions at $\ell=1$ and $\ell=2$ have opposite signs and both multiply the same nonzero $[x^{m-2}]P_o(A)$. They are actual groups of terms **at the selected physical degree**. Moreover, for the full Lie polynomial $P$ the grid vanishes through degree $m-2$ by the fourth correction. Hence the $\ell=1$ contribution of the complementary words exactly cancels the nonzero $\ell=1$ contribution of the selected words, at every depth. The same holds separately at $\ell=2$. These are cancellations of specified contraction terms in the primitive end-pivot computation.

## 5. Closed formula and what remains

Combining (2)–(3) gives $D(P_o)=-750$ at $m=2$, and for every $m\ge3$,

$$
 \boxed{D(P_o)=S\,\frac{m+1}{6}(2m^5+9m^4+24m^3-36m^2+10m+3).}
$$

The parenthesis is positive since $24m^3-36m^2>0$ in this range. Thus the selected odd-word sum has nonzero test at every depth. Its nonvanishing is independent of the conjecture about $L_m$.

| $m$ | $D(P_o)$ | $D(P-P_o)$ | $D(P)$ |
|---:|---:|---:|---:|
| 2 | −750 | 1,038 | 288 |
| 3 | −377,280 | 356,544 | −20,736 |
| 4 | 154,224,000 | −156,528,000 | −2,304,000 |

As a cross-check, the [stored depth-three chamber coefficients](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/3eac4b965f68df26921342be705a76ecc78ff103/research/fiber-rectangle/negative-cycles/core/finite/third/independent.txt) give $-5(106056)+10(504576)-5(1129464)=-1131840=3D(P_o)$. The full value is $-62208=3D(P)$. In particular even a strict constant-factor upper bound $|D(P-P_o)|<|D(P_o)|$ cannot work uniformly.

The unresolved equality for a possible zero is $D(P-P_o)=-D(P_o)$. An argument using the paired-column measure would have to control this complementary term as well as the signed cut. The exact cancellations above do not imply any zero of $L_m$.

To reproduce the coefficient checks, run Python 3.10+ without optimization.

~~~sh
python3 -B odd_words.py | diff -u odd_words.txt -
~~~

The degree-four interpolation is a finite identity proof. The checks at depths 2 through 10 only validate the cut orientation, grid and constants.
