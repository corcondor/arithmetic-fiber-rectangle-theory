# Exactly which indices survive over the 41-adic field?

Original idea by Yuta Shibahara (corcondor). Joint work of Yuta Shibahara and AI. 31 December 2026. Unrefereed.

Set $p=41$ and let $E_d/\mathbb Q_p$ be the unramified extension of degree $d>1$. Conjugation fixes the variable. Use [the original polynomial](norms.md).

**Theorem.** For every $m\ge1$ the following properties are equivalent.

1. $L_m(t)=cN_{E_d/\mathbb Q_p}H(t)$ for some nonzero $c\in\mathbb Q_p$ and $H\in E_d(t)$.
2. $L_m(t)$ is a polynomial norm with $H\in\mathcal O_{E_d}[t]$ and $c=1$.
3. $L_m(t)$ is an integral polynomial norm modulo $p^k$ for every $k$, with the degrees of the norm preimages bounded independently of $k$. Compatibility is not required.
4. The pair is on this list:

$$
\boxed{m=1\quad\text{or}\quad
(d=2,\ m\in\{3,9,27,39\})\quad\text{or}\quad
(d=3,\ m\in\{4,19\}).}
$$

## 1. Obstructions at different scales

For a nonzero polynomial $F$ put $w(F)=\min_i v_p([X^i]F)$. Its initial polynomial is $p^{-w(F)}F\bmod p$. Since the latter multiply in a domain, $w(FG)=w(F)+w(G)$, and both definitions extend to quotients. Unramified conjugations preserve $w$ and reduce to the finite-field conjugations. For **every** integer $s\ge0$ the initial polynomial of $L_m(p^s X)$ must therefore be a finite-field norm up to scalar if property 1 holds. Each linear factor must have multiplicity divisible by $d$, and the degree must be divisible by $d$. These tests also apply to property 3 at precision $k=w(L_m(p^s X))+1$, since substitution preserves the congruence and both sides then have the same initial polynomial.

Use [the finite-field classification](norms.md) at $s=0$ whenever the reduction is nonzero. For $s>0$ write

$$
L_m(p^sX)=L_m(0)\det(I-p^sX C_m),\qquad
C_m=A\,\mathrm{diag}(d_j),\quad d_j=\frac{m-j}{2(j+1)j^2}.
$$

Here $1\le j\le m-1$. The integral upper Hessenberg matrix $A$ has consecutive principal blocks of size two away from column 1 equal to

$$
\begin{pmatrix}3&1\\-24&3\end{pmatrix},\qquad \det=33,
$$

by $W=x-x^2+10x^3+\cdots$. Put $h_j=-v_p(d_j)$. Multiply column $j$ by $p^{\max(h_j-s,0)}$. Modulo $p$, columns with $h_j< s$ are identity columns, those with $h_j=s$ retain both terms, and those with $h_j>s$ retain just the multiple of $X$. Call these inactive, free, and saturated.

Only columns $pa-1,pa$ can be free or saturated. Delete the identity columns with their rows. Different pairs form a block lower triangular matrix because there is only one superdiagonal. The term of lowest degree takes $X$ from every saturated column and the identity from every free one. Its coefficient is nonzero by the principal minors $3,33$ and the unit factors. Therefore

$$
w=v_p(L_m(0))-\sum_j\max(h_j-s,0).
\tag{1}
$$

Up to a nonzero scalar and a power of $X$, a free column with $u=p^sd_j\bmod p$ contributes $1-3uX$ if its partner is absent or inactive, and $1-11uX$ if the partner is saturated, since $33/3=11$. When both are free the block gives $1-3(u+v)X+33uvX^2$.

## 2. Ordinary rows

Write $m=r+pq$ with $1\le r\le p-2$. For $q>0$ the nonzero reduction forces $d\mid q$ by [the table](norms.md). Set

$$
s=1+v_p(q/d),\qquad Q=q/p^{s-1}.
$$

Then $d\mid Q$ but $pd\nmid Q$. The pairs for $1\le a\le q$ have $h_{pa-1}=v_p(pa)$ and $h_{pa}=2v_p(pa)$.

A free left column, $pa=p^s b$, $p\nmid b$, gives one factor

$$
1-\frac{11(r+1)}{2b}X,\qquad 1\le b\le Q.
$$

Its partner is saturated. Distinct residues of $b$ give distinct factors. Write $Q=pc+u$ with $0\le u< p$. If $0< u< p-1$, both $c$ and $c+1$ occur as multiplicities. If $u=0$, $d\nmid c$. If $u=p-1$ the common multiplicity is $c+1$ and $d\nmid p(c+1)$ since $p(c+1)=Q+1$. In each case a forbidden multiplicity occurs.

Other free columns occur only for even $s$ at $pa=p^{s/2}b$, $p\nmid b$. They give $1-3rX/(2b^2)$. Each nonzero residue occurs $p^{s/2-1}Q$ times in $1\le b\le p^{s/2}Q$, a multiple of $d$. They cannot cancel the obstruction. By (1) failure occurs by precision

$$
k=1+\sum_{a=1}^q\big(\min(s,v_p(pa))+\min(s,2v_p(pa))\big)\le1+2sq.
\tag{2}
$$

This need not be the first failure. In particular the [small quadratic cases](lift.md) fail earlier.

## 3. The two exceptional rows

These require a separate argument since $L_m(t)\bmod p$ may vanish identically. Write $m=p^N z-\epsilon$ where $N\ge1$, $p\nmid z$ and $\epsilon\in\{0,1\}$. Set $H=\lfloor\log_p z\rfloor$. Call the pair of columns $l-1,l$ with $l=p^h b$, $p\nmid b$, $h\ge1$, a pair at height $h$. Include the left singleton for $l=m$ if $p\mid m$. Direct substitution gives the following pole orders. The right entry is used only when the column exists.

| $\epsilon$ | left, column $l-1$ | right, column $l$ |
|---|---|---|
| 1 | $h-v_p(p^Nz-l)$ | $2h$ |
| 0 | $h$ | $2h-v_p(p^Nz-l)$ |

Here $v_p(p^Nz-l)=\min(h,N)$ for $h\ne N$, and it is at least $N$ at equality.

### A leading digit above the units place, $H\ge1$

Let $b_0=\lfloor z/p^H\rfloor$. At the largest pole order ($2(N+H)$ if $\epsilon=1$, $N+2H$ if $\epsilon=0$), only right columns at height $N+H$ are free. They give

$$
\prod_{b=1}^{b_0}\left(1-\frac{3c}{2b^2}X\right),
\qquad c=-1\ \ (\epsilon=1),\qquad c=z\ \ (\epsilon=0).
$$

If $b_0< p-1$ the factor for $b=1$ occurs exactly once. If $b_0=p-1$ each factor occurs twice, so only $d=2$ remains.

Now take $s=H$ for $\epsilon=1$, $s=N+H$ for $\epsilon=0$. The free left columns at height $N+H$ have saturated partners and give all $p-1$ distinct factors

$$
1-\frac{11c'}{2b}X,\qquad
c'=z\ \ (\epsilon=1),\qquad c'=1\ \ (\epsilon=0).
$$

There are no other free left columns. Free right columns, if any, have $2h=H$ for $\epsilon=1$, or $2h=N+s$ for $\epsilon=0$. Their partners are inactive and their factors have the form $1-3cX/(2b^2)$. These cover at most half the nonzero roots. A simple factor remains.

### A single unit digit, $1\le z\le40$

If $\epsilon=1$ and $z>1$, the scale $s=2N$ gives right columns for $1\le b< z$ only, again with $c=-1$. The factor for $b=1$ is simple. If $z=1$ and $N>1$, take $s=2(N-1)$. The same product over $1\le b\le40$ forces $d=2$. But $m-1=p^N-2$ is odd, excluding a quadratic norm in property 1 by the order at infinity. For property 3 use the compactness argument below. For $N=1,z=1$ the direct calculation $I(L_{40}/41\bmod41)=1$ in [the verifier](scales.py) excludes all $d>1$.

For $\epsilon=0$ take $s=N$. The pairs $l=p^N b$ for $1\le b< z$ have both columns free with $u=1/(2b)$ and $v=(z-b)/(2b^2)$. There is also a **left singleton** at $l=m$. It cannot be dropped. Clearing unit constants gives

$$
P_z(X)=(2z-3X)\prod_{1\le b<z}
\big(4b^3-6zbX+33(z-b)X^2\big).
$$

For every $1\le z\le40$,

$$
\gcd\big(2z-1,(\operatorname{ord}_{X-a} P_z)_{a=1}^{40}\big)=1 .
$$

This is a finite computation by repeated linear division in [scales.py](scales.py), with [output](scales.txt). Therefore no $d>1$ is possible.

## 4. Lifting the surviving rows

For any $m$ in the list, the reduction has degree $m-1$, is squarefree, and each irreducible degree is divisible by $d$ (for $m=1$ the polynomial is 1). This follows from [the index computation](norms.md) and the derivative checks in the verifier. Over the residue extension each such irreducible splits into $d$ coprime conjugates. Select one factor in each orbit and multiply them. The product and its conjugates give the monic reduction. Divide $L_m$ by its leading unit and lift this factorization uniquely by monic Hensel lifting. Uniqueness preserves conjugation. The leading unit itself lifts as a norm: first use surjectivity on the residue fields, then multiply the preimage by $1+p^j a$ to change the next digit by the trace of $a$, which is onto. This proves 4 implies 2.

Property 2 implies 1 and 3 immediately. Given 3, pad the preimages by zero coefficients to the common degree bound and take a convergent subsequence by compactness of a finite product of $\mathcal O_{E_d}$. Continuity of polynomial multiplication gives 2. This finishes the proof. The input degree bound in 3 may equivalently be fixed at $\lfloor(m-1)/d\rfloor$.

**Precision caveat.** Formula (2) excludes even unbounded-degree preimages at a specified finite precision for every ordinary row with $q>0$ that passes modulo $p$. The compactness argument for general rows requires the stated bound. The [fixed-precision results](lift.md) instead allow any polynomial degrees, which is useful over rings with nilpotents.

**Consequence.** Both $\mathbb Q(\sqrt{481})$ and $\mathbb Q(\sqrt{193})$ give the unramified quadratic extension at 41, since both radicands are nonsquare units. The local classification alone thus leaves only $m=1,3,9,27,39$ for either rational question. [The independent rational proof](norms.md) eliminates $9,27,39$ for every quadratic field and distinguishes the two fields at 3.
