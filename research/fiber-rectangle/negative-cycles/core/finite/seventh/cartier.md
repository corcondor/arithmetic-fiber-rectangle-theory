# All primes. A simultaneous limit on subsequences

Use the single word $G_n=\operatorname{ad}_{\sigma_3}^{n-1}\sigma_5$ and put $S_n=L_{G_n}/(4^{n-1}(n-1)!)$ in the [integer convention](../sixth/sixth.pdf).

**Theorem.** For each prime $p$ there are positive integers $b_p,d_p$ independent of $k$ with the following property. For $k,m\ge1$, set $b=\lfloor\log_p k\rfloor$. If

$$
 a,a'\ge \max(b+m,1+m b_p),\qquad
 a'\equiv a\pmod{d_p p^{m-1}},
$$

then $S_{kp^a},S_{kp^{a'}}$ are integral at $p$ and congruent modulo $p^m$. Thus the same exponents $a=j!+s$ give convergence for every prime and every $k$, for each fixed integer $s$. For a fixed prime one can also take $a=d_p p^j+s$.

More precisely, there are a finite free module $M_0$ over $\mathbb Z_p$, an automorphism $A$ of it with $A^{d_p}\equiv1\bmod p$, a vector $v$ independent of $k$ and linear forms $\ell_k$ such that for $a\ge b+1$,

$$
 S_{kp^a}=\ell_k(A^{a-1}v)
 +O_p\!\left(p^{\min(a-b,\lfloor(a-1)/b_p\rfloor)}\right).
 \tag{1}
$$

Here $O_p(p^h)$ denotes an element of $p^h\mathbb Z_p$. On each class of $a-1$ modulo $d_p$ the main term is a continuous function of the quotient in $\mathbb Z_p$. The limits can depend on $p,k,s$ and can vanish. Already at $p=11$ the full sequence for $k=1$ [fails to converge](eleven.md).

## 1. Moving denominators

Use the [ordinary path expression](../sixth/ternary.md). Let $\partial=d/dx$. The two series $W,C\in x\mathbb Z[[x]]$ are the unique triangular solutions of

$$
 W=x+W^2\partial W-2xW\partial(W\partial W),\qquad
 C+2\partial(W^3\partial C)=(W\partial)^3 W .
$$

For $n=kp^a$ and $0<i<n$, one has $v_p(n-i)\le a+b$, even when $p\mid k$. Thus

$$
 \frac{i^2}{n-i}=-i-n+\frac{n^2}{n-i}\equiv-i\pmod {p^{a-b}}
$$

when $a\ge b$. All terms on the right are then integral at $p$. Making this replacement successively in the triangular path recursion gives

$$
 S_{kp^a}\equiv[x^{kp^a}]C\pmod{p^{a-b}} .
 \tag{2}
$$

## 2. A polynomial system with a perturbed derivative

Put $D=x\partial$, $F=W/x$, $R=C/x$. The equations become

$$
 F=1-xF(2D+1)\big(F(D+1)F\big),\qquad
 R+2x(D+3)\big(F^3(D+1)R\big)=\big(F(D+1)\big)^3F.
 \tag{3}
$$

In the last expression apply $f\mapsto F(D+1)f$ three times. Represent each series as $\sum_{j=0}^{p-1}\xi^j f_j(t)$ with $\xi^p=t=x^p$, using $\xi$ for $x$ in products. Then $D$ on component $j$ is $j+p t\,d/dt$. Replace the scalar $p$ in this last operator by a formal variable $w$, keeping the products unchanged. Apply this operator exactly where written in (3). We need no Leibniz rule for the modified operator on the quotient by $\xi^p-t$.

At $w=0$ the equations on the $2p$ components $Y$ are polynomial, say $G(t,Y)=0$. At $t=0$, in order $F_0,\ldots,F_{p-1},R_0,\ldots,R_{p-1}$, each equation is the current variable minus a polynomial in earlier variables. The outer factor $x$ shifts up one position, and a wrapped term vanishes at $t=0$. Thus $U=G(0,Y)$ has a polynomial inverse $Y=H(U)$ with unit triangular Jacobian. The new equations at $w=0$ are

$$
 U=t\Phi(t,U),\qquad J=I-t\Phi_U,\qquad \Delta=\det J,\qquad \Delta(0,U)=1.
$$

Write $U_*(t)$ for the unique formal solution with $U_*(0)=0$. Every further term of the full equations carries a positive power of $w$ and is polynomial in $t,U$ and finitely many derivatives by $\delta=t\,d/dt$.

**Degree bound.** Solve for $U=U_*+\sum_{r\ge1}w^r U_r$. At each step the unknown is multiplied by $J(t,U_*)$, invertible at zero. Each coefficient is an evaluation at $U_*$ of an element of $\mathbb Z_p[t,U,\Delta^{-1}]$. Indeed $\delta U_*=J^{-1}t(\Phi+t\Phi_t)$, so this ring is closed under the lifted derivative.

Represent an expression of size at most $q$ by $P/\Delta^q$ with total degree $\deg P\le D_0 q$ for sufficiently large fixed $D_0>\deg\Delta$. Sums use at most the larger size and products at most the sum. One derivative increases size by at most a fixed constant by the quotient rule and the formula for $\delta U_*$. The inverse matrix $J^{-1}$ also costs a bounded constant. In degree $w^r$, after removing the linear term, a monomial uses $l$ positive-index coefficients, possibly differentiated, of total index $r-h$, where $h\ge0$. If $h=0$ then $l\ge2$. All other factors and derivatives together have bounded cost because the original differential polynomials are fixed. If the preceding sizes are at most $B(2i-1)$, the new size is at most $B(2r-2h-l)+O(1)\le B(2r-1)$ for a fixed sufficiently large $B$. This proves the linear bound by induction. Substitution of the fixed polynomial map $H$ preserves a linear bound.

Taking $w=p$ converges coefficientwise and gives (3) by uniqueness. Thus

$$
 f(t)=\sum_{q\ge0}[x^{pq}]C\,t^q=t R_{p-1}(t)
 =\sum_{r\ge0}p^r f_r(t,U_*(t)),
 \tag{4}
$$

where $f_r$ has size $O(r+1)$. All constants may depend on $p$.

## 3. One denominator for all precisions

For any such expression $h$ the formal constant-term identity is

$$
 h(t,U_*)=\operatorname{CT}_U
 \frac{h(t,U)\Delta(t,U)}{\prod_i(1-t\Phi_i(t,U)/U_i)} .
 \tag{5}
$$

Indeed, in the formal residue with volume element $\prod_i dU_i$ the denominator is $\prod_i (U_i-t\Phi_i)$. Change variables to $Z_i=U_i-t\Phi_i$ using the Jacobian $\Delta$. The transformed residue is the constant coefficient in $Z$ of $h(t,U(t,Z))$. For justification work over $\mathbb Q_p$ and expand in $t$, with Laurent polynomials at each order. On a Laurent monomial differential any exponent different from $-1$ makes the form exact, of zero residue before and after substitution. For all exponents $-1$ use $dZ_i/Z_i=dU_i/U_i+d\log(1-t\Phi_i/U_i)$. Every term of the exterior product containing the last exact differential is exact because all other factors are closed. The remaining term has residue one. Both sides of (5) are integral.

Set $Q=\Delta\prod_i(1-t\Phi_i/U_i)$. It is polynomial in $t$, Laurent polynomial in $U$, and $Q(0,U)=1$. Multiplying numerator and denominator in (5) by the missing factors writes (4) as $\operatorname{CT}_U g$, where

$$
 g=\sum_{r\ge0}p^r P_r/Q^{l_r},\qquad
 1\le l_r\le C_0(r+1),\qquad \|\operatorname{supp}P_r\|_\infty\le D_1 l_r .
$$

The last bound refers to absolute exponents in every variable. We may first enlarge $l_r$ to be proportional to $r+1$ and then take $D_1$ large enough to include the support of $Q$ too.

## 4. The Cartier operator has finite image modulo p on a fixed module

Let $V_l$ be the finitely generated $\mathbb Z_p$-span of monomials divided by $Q^l$ with absolute exponents bounded by $D_1l$, nonnegative in $t$. The modules are nested by multiplication by $Q$. For an integer $K\ge\max(2,C_0)$ put

$$
 M=\left\{\sum_{i\ge0}p^i v_i:\ v_i\in V_{K(i+1)}\right\}.
$$

This module contains $g$. It is separated and complete in its $p$-adic filtration. Indeed $p^jM$ has all coefficients divisible by $p^j$, and a sum $\sum p^j m_j$ with $m_j\in M$ belongs to $M$ by regrouping according to total powers and using nesting. The same argument applies to its tails.

Let $T$ keep monomials whose exponents in **all** variables are divisible by $p$, then divide those exponents by $p$. Write $Q^{[p]}=Q(t^p,U^p)$ and $R_*=(Q^{[p]}-Q^p)/p$. For $h=\lceil l/p\rceil$ the geometric expansion gives

$$
 T(P/Q^l)=\sum_{j\ge0}p^j\binom{h+j-1}{j}
 \frac{T(P Q^{ph-l}R_*^j)}{Q^{h+j}}.
 \tag{6}
$$

This uses $T(B^{[p]}A)=B T(A)$. Before division of exponents the support bound is $D_1 p(h+j)$. Thus the fraction belongs to $V_{h+j}$. For $l=K(i+1)$, $i\ge1$ implies $h\le Ki$. For $i=0$, $h\le K-1$. Therefore whenever $i+j>0$ one has $h+j\le K(i+j)$. We have proved

$$
 T(M)\subseteq V_K+pM\subseteq M .
$$

In particular the image of $T$ on $M/pM$ is finite dimensional. The induced endomorphism of that image eventually repeats over the finite field. Choose integers $b_p,d_p\ge1$ such that $T^{b_p}(T^{d_p}-1)M\subseteq pM$. One can bound them using the number of allowed monomials in $V_K$ and the order of a general linear group on the stable image.

## 5. Lifting a period and isolating its invertible part

Write $B=T^{d_p}-1$. Commutativity of powers gives $T^{m b_p}B^i M\subseteq p^{\min(i,m)}M$. Expand $(1+B)^{p^{m-1}}-1$. For $1\le i\le p^{m-1}$ one has $v_p\binom{p^{m-1}}i\ge m-1-v_p(i)$. Since $i-v_p(i)\ge1$, every term after multiplication by $T^{m b_p}$ is divisible by $p^m$. Thus

$$
 T^{s+d_p p^{m-1}}\equiv T^s\pmod {p^m}
 \quad\text{as operators on }M,\qquad s\ge m b_p.
 \tag{7}
$$

The functional $\ell_k=[t^k]\operatorname{CT}_U$ satisfies $\ell_k(T^{a-1}g)=[x^{kp^a}]C$ for $a\ge1$. Combining (2) and (7) proves the simultaneous congruences, including the factorial subsequences.

For the refinement let $E=\lim_{j\to\infty}T^{d_p p^j}$, which exists uniformly in the filtration by (7). Doubling sufficiently large exponents preserves their classes at each precision, so $E^2=E$. It commutes with $T$. Its image modulo $p$ is finite dimensional and $EM\cap pM=pEM$. A basis modulo $p$ of $EM$ therefore lifts to a basis by successive approximation and separation, since $EM$ is complete and torsion free. On $M_0=EM$, $A=T|_{M_0}$ has $A^{d_p}\equiv1\bmod p$ and is invertible. By (7), $T^s(1-E)M\subseteq p^m M$ for $s\ge m b_p$. Taking $v=Eg$ proves (1). For $a-1=r+d_p z$ the interpolation is

$$
 \ell_k\left(A^r\sum_{i\ge0}\binom zi(A^{d_p}-1)^i v\right)
 \quad(z\in\mathbb Z_p).
$$

The binomial coefficients are integral by continuity from nonnegative integers, so this converges uniformly, also for $p=2$.

**An exact convergence criterion.** For a fixed $k$, the full sequence converges if and only if $\ell_k(A^s v)$ is constant for $s\ge0$. Necessity follows by taking $a=1+s+d_p p^j$ for each $s$. Sufficiency follows from (1). It is enough to check $\ell_k(A^s(A-1)v)=0$ for $0\le s<\operatorname{rank}M_0$ by Cayley–Hamilton. These are identities over $\mathbb Z_p$. A one-digit discrepancy on a persistent cycle suffices to disprove convergence.
