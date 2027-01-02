# Exact criterion for a change on two consecutive rows

This note in Yuta Shibahara's project treats a question he posed about combining the Lie depth equation with a variation in weight. The proofs and computations here are by ChatGPT. Unrefereed. We specify the information retained, since this is **not** a classification of genuine Lie towers.

## 1. The retained equations

Use [the depth equation](steps.md) and [trace reciprocity](reflection.md). Put $d_i=2i-1$ locally in this note (not the value $D_i(3)$ in the depth note), $e_i=\lfloor(i-1)/3\rfloor$, $c'=1-i-c$ and $q=b+2(c-1)$. Set

$$
K_i(c,q)=H_i(c,q-2(c-1)),\qquad \Psi_i(c)=\frac{cP_i(c)-a_i}{c-1}.
$$

Consider the following data on rows $i=m-1,m$, with $m\ge6$.

$$
\begin{aligned}
&a_i=P_i(1),\quad (i+1)P_i'(1)=2ia_i,\quad K_i\in 3^{e_i}\mathbb Z[c,q],\\
&K_i(c,q)=K_i(c',-d_i-q),\qquad K_i(c,0)=\Psi_i(c),\\
&K_i(2,2)=2i^2a_i-\frac{a_{i+1}}{i+2}. \tag{1}
\end{aligned}
$$

These are exact identities for the Lie tower. The divisibility of $K_i$ follows from [the free offset theorem](alloffset.md), the [scalar divisibility](../equalmark/weighted3.md), and monic division by $(c-1)(c+i)$. A changed row is also required to retain the degree and top coefficient in $b$ of [equation (3)](steps.md), in $g_i=ia_i+(c-1)(c+i)K_i$ with $q=b+2(c-1)$.

**Theorem.** Keep every physical polynomial except $P_m$ unchanged. Replace

$$
P_m(c)\longmapsto P_m(c)-u(1+mc^2),\qquad u\in\mathbb Z.
$$

There exist modified $K_{m-1},K_m$ satisfying all the requirements above **if and only if**

$$
\boxed{2(4m^2-1)\,3^{\lfloor(m-2)/3\rfloor}\mid u.} \tag{2}
$$

The differences of the two $K$ can then be chosen quadratic or lower in $q$. The equations in (1) also admit a rational symmetric multivariate lift satisfying the mixed derivative constraint of [the depth note](steps.md), §1, with the same one-variable specialization. This last assertion concerns the marked polynomial and the mixed derivative condition. No independent formula for the full multivariate Lie symbol is imposed.

## 2. Division by the two reflected lines

For any $K$ in (1), suppressing $i$, write

$$
K(c,q)=\Psi(c)+qR(c)+q(q+d)S(c,q),\qquad
R(c)=\frac{\Psi(c)-\Psi(c')}{d}. \tag{3}
$$

Monic division in $q$ gives integral coefficients divisible by $3^e$. Indeed the values at $0,-d$ are prescribed by (1), forcing the indicated remainder. The remainder is itself invariant, as is $S$ under the simultaneous reflection. Conversely any invariant $S$ with these divisibilities is allowed by the first two lines. The last line is exactly

$$
\boxed{\frac{a_{i+1}}{i+2}=(2i^2+1)a_i-2P_i(2)-2(i+3)T_i(i+2)
-2(2i+1)S_i(2,2),} \tag{4}
$$

where $T_i$ is the [reflection polynomial](reflection.md), since $R(2)=(i+3)T_i(i+2)$. This isolates the remaining value of the quotient in a joint depth and weight equation. It proves in particular the congruence obtained by omitting the last term modulo $2(2i+1)3^{e_i}$. In the notation of the depth note $Z_i=R(2)+(2i+1)S_i(2,2)$.

On the incoming row $i=m-1$, both physical data are fixed, but $a_m$ changes by $-(m+1)u$. Thus $K_{m-1}(2,2)$ changes by $u$. The remainder in (3) is fixed. Necessarily

$$
u=2(2m-1)3^{e_{m-1}}z,\qquad z\in\mathbb Z .
$$

This condition suffices on that row by adding the constant $3^{e_{m-1}}z$ to $S_{m-1}$.

On the outgoing row $i=m$ the physical derivative law is preserved. Directly,

$$
\delta\Psi=-u(1+m+mc+mc^2),\qquad
\delta R=-\frac{um(2-m)(2c+m-1)}{2m-1}.
$$

Write $e=e_{m-1}$ and $\epsilon=e_m-e\in\{0,1\}$. The two differences are coefficientwise multiples of $3^{e_m}$ exactly when $3^\epsilon\mid z$. Indeed the coefficients of the first parenthesis have gcd one and $3\nmid2m-1$ if $\epsilon=1$. From (4) the required value of $\delta S_m(2,2)$ is

$$
3^e\,\frac{X(m)z}{2m+1},\qquad
X(m)=-4m^4-4m^3+14m^2+7m-1.
$$

For example, multiplying the change in the first three terms on the right of (4) by $(2m-1)/u$ for $u\ne0$ gives
$(1+7m-2m^2(m+1))(2m-1)+2m(2-m)(m+3)=X(m)$.

Now $4X(m)\equiv-3\bmod(2m+1)$, so $\gcd(X(m),2m+1)=3^\epsilon$. Write $z=3^\epsilon w$. The requirement $(2m+1)\mid X(m) w$ becomes $(2m+1)\mid z$. Conversely that condition already implies $3^\epsilon\mid z$. Taking $\delta S_m$ equal to the required constant proves sufficiency and (2). Since $i\ge5$, changes of degree at most two in $q$ do not touch the top coefficient in (3) of the depth note.

## 3. A sharp distinction between two and three powers per variable

For a pattern $\lambda$ let $M_\lambda$ be the average of the distinct monomials with that exponent pattern in $m+1$ variables. For $j=0,1,2$ let

$$
\lambda_j=(3^{2j},2^{m-3j},0^{j+1}).
$$

The superscripts mean repetitions. All three have degree $2m$. We have

$$
(m+1)M_{\lambda_j}(c,1,\ldots,1)=(j+1)+(m-3j)c^2+2jc^3 .
$$

This is affine in $j$. Consequently

$$
\mathcal U=(m+1)(2M_{\lambda_1}-M_{\lambda_2})
\quad\text{has specialization}\quad 1+mc^2 .
$$

Each monomial misses at least two variables. Multiplication by $C=\sum c_i$ still misses one, so the mixed derivative of $C\mathcal U$ is zero. The denominator of each average divides $(m+1)!$, hence returning to the original $Q_m$ normalization, of absolute factor $8m\,m!4^{m-1}\prod c_i^2$, gives integral coefficients. Thus the bound of two powers per variable in [§1](steps.md) is sharp over the rationals for this specialization when $m\ge6$. The earlier lift fails, yet the same univariate change with three powers per variable satisfies that particular identity.

## 4. Both outcomes occur

Take $u=a_m/(m+1)$ when integral. At $m=13$ and $m=14$ this $u$ is nonzero and satisfies (2). The altered $P_m$ has a root of multiplicity exactly two at 1 in each case, by [the integer check](repair.py). The original coefficients are nonzero. This gives a concrete obstruction to deducing a contradiction solely from (1), the top offset coefficient and the mixed derivative condition. These comparisons are **not** counterexamples to the conjecture. The equations varying the entire input of the bracket from one depth to the next are stronger.

In the other direction, there are arbitrarily large instances of the [earlier comparison](../equalmark/obstruction.md) which cannot be repaired even under (1). Require $m\equiv6$ or $7\bmod13$. Applying the scalar argument of [§4 of the depth note](steps.md) with 13 in place of 7, the ratio $a_{i+13}/a_i$ in the residue field is fixed on each of these two classes. At depths $6,7$ the values are both $12\bmod13$, and at $19,20$ they are $8,6$. Thus $13\nmid a_m$, while $13\mid4m^2-1$ and $13\nmid m+1$. The two choices obstruct respectively the outgoing and incoming factors of (2).

For any fixed precisions of the previous comparison, the additional congruence modulo 13 is compatible by the Chinese remainder theorem. Explicitly take $m=3^a d$ for arbitrarily large $a$, with $d$ a bounded positive representative satisfying $3\nmid d$ and the prescribed congruences on $3^a d$ modulo the powers of two and seven and modulo 13. The [ternary theorem](../equalmark/ray.md) applies for large $a$. All the fixed precision requirements there still hold. The criterion goes beyond agreement at those precisions, but exact vanishing of the **original** $a_m$ would simply mean $u=0$, which (2) always permits.
