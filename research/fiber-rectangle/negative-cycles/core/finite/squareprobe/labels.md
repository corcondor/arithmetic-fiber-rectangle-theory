# Exactly what charge differences can see

**Yuta Shibahara (corcondor) × AI.** Unrefereed research note, 1 January 2027.
This note separates two levels of information in the question about positive
observations. The first has just permutation symmetry and the support rule.
The second has the omitted-input identity of the Lie recursion as well.
The answer changes when passing to the second level.

## 1. A symmetric polynomial problem

Fix an even degree $h=2d$ and $3\le k_0\le d$. Use any number of variables,
with the usual compatibility when extra variables are set to zero. Let
$\mathcal V_{h,k_0}$ be the rational space with basis the monomial symmetric
functions $m_\lambda$ of degree $h$ for which every positive part is at
least two and the number of parts is at least $k_0$. One can equivalently
take $d$ variables to list the coefficients, then use these same coefficients
in larger or smaller numbers of variables.

For an exchangeable linear test $B$ satisfying these support conditions,
the homogeneous polynomial
$$
                    F(c)=B(\textstyle\sum_i c_i X_i)^h
$$
is an arbitrary member of this space. Here and below the exponent is inside
the test. The change of coordinates between the two descriptions is
diagonal with nonzero multinomial entries. Testing all degree-$h$ forms in
$n$ positions built from **differences** is dual to restriction
$$
         \rho_n F=F(c_1,\ldots,c_n)\big|_{c_1+\cdots+c_n=0}.
$$
Indeed powers of rational linear forms span homogeneous polynomials by
polarization, and a linear form in the $X_i$ is a sum of differences
exactly when the sum of its coefficients is zero.

**Theorem.** For the full formal collection $k_0\le k\le d$ there is an
explicit rational basis indexed by
$$
  k_0\le k\le d,\qquad 0\le j\le h-2k,\qquad
  \sum_{i=2}^k i b_i=h-2k-j,\qquad b_i\ge0 .
$$
A basis vector is killed by $\rho_n$ exactly when $k+j>n$, and the images
of the rest are independent. In particular
$$
      \boxed{\rho_n\text{ is injective }\Longleftrightarrow n\ge h-k_0.}
                                                                    \tag{1}
$$
At $n=h-k_0-1$ the kernel has dimension one. This is a sharp result for
the **simultaneous formal** problem. It need not be sharp for one fixed
support, for a particular bracket, or for a different class of observables.
The two reference columns that implement the positive laws in
[universal.md](universal.md) are not counted in $n$.

## 2. Construction of the basis

Write $S=\sum_i c_i$, $c_A=(c_i)_{i\in A}$,
$\phi_b(c_A)=\prod_{i=2}^k e_i(c_A)^{b_i}$ with $e_i$ elementary
symmetric. Define
$$
  F_{k,j,b}=(-1)^j j![z^j]\sum_{|A|=k}
     \left(\prod_{i\in A}c_i^2\right)\phi_b(c_A)
                       e^{-Sz}\prod_{i\notin A}(1+c_i z).         \tag{2}
$$
No analytic exponential is required. Outside $A$ a variable occurs
through $e^{-c_i z}(1+c_i z)$, which has no linear term. Inside $A$
all exponents are at least two. With exactly $k$ available variables
the polynomial reduces to
$$
      \left(\prod_{i=1}^k c_i^2\right) S^j\phi_b(c_1,\ldots,c_k).
$$
Varying $j,b$ gives a basis on that support by the elementary symmetric
generators, since $e_1=S$. Subtract the smallest-support terms first
and continue in increasing $k$. This proves that (2) is a basis on
the full space. At $S=0$ the last factor in (2) becomes an ordinary
polynomial of degree $n-k$ in $z$, proving the claimed vanishing.

## 3. Independence after restriction

We give a short divisibility argument. Suppose a member $F$ vanishes
on $S=0$ in $n$ variables. If $F_l=F(c_1,\ldots,c_l)$ is divisible by
$S_l^a$ with $S_l=\sum_{i\le l}c_i$ and $a\ge1$, write $F_l=S_l^a G$.
There is no term linear in $c_l$. Differentiating at $c_l=0$ gives
$$
          a\,G|_{c_l=0}=-S_{l-1}\,\partial_lG|_{c_l=0}.
$$
Thus $S_{l-1}^{a+1}\mid F_{l-1}$. By induction
$$
                     S_k^{n-k+1}\mid F_k\qquad(k\le n).           \tag{3}
$$
Suppose a nonempty linear combination of the retained basis vectors
($k+j\le n$) has zero restriction. Take the smallest support $k$ in this
combination. Equation (3) says its degree-$k$-support polynomial after
removing $\prod c_i^2$ is divisible by $S^{n-k+1}$, since $S$ is coprime
to each $c_i$. Yet every term has $e_1$ exponent at most $n-k$ in the
independent variables $e_1,\ldots,e_k$. If a symmetric polynomial is
divisible by $S^a$ in the whole ring, its quotient is symmetric too.
This gives a contradiction. The largest possible $k+j$ is $h-k_0$,
attained uniquely at $k=k_0$, $j=h-2k_0$, all $b_i=0$. This proves (1).

## 4. What the genuine bracket changes

In the spin model, use $k_0=3$. The simultaneous construction for the
formal tests in [simultaneous.md](simultaneous.md) can now use the least
even $n\ge h-3$. This is $h-2$, as there. At $n=h-4$ at least one direction
is already missing. That missing direction at the smallest support is a
multiple of $S^{h-6}$ after removal of the square factors.

For tests of a specified bracket, there is a genuine additional identity:
at support $k$ write the polynomial as $(\prod c_i^2)P_k$. Then
$\partial_1\cdots\partial_k(S P_k)=0$ by the omitted-input formula.
Any nonzero $P_k$ is divisible by at most $S^{k-2}$, by
[the normal-derivative argument](hooks.md). Thus (3) implies that
all such tests, with selected supports $\mathcal K$, are determined if
$$
      n\ge\max_{k\in\mathcal K}\min(h-k,\,2k-2).                 \tag{4}
$$
Indeed choose the smallest support with nonzero polynomial. If $n\ge h-k$,
(3) exceeds its degree after removing the squares. Otherwise $n\ge 2k-2$
and (3) contradicts the additional identity. The dual construction in
[hooks.md, §3](hooks.md) works rationally for every choice of target.
This improvement is a use of the omitted-input constraint and is not
a claim of optimality of (4).

At $h=14$, the formal family on supports $3,\ldots,7$ has full rank first
at $n=11$. For $n=10$ the missing vector has $k=3,j=8$. The actual tests
at $k=3,4$ obey (4) already at $n=6$. Adding the two reference columns
makes eight extra signed columns sufficient for both signs in this case.
Neither count addresses the different partition problem for independent
antipodal pairs in [pairs.md](pairs.md).
