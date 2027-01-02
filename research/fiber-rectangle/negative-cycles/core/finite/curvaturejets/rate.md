# Uniform rate of convergence on the residue-one disk

For Yuta Shibahara's problem, this strengthens [the undeformed limit](limit.md). AI-assisted draft, unrefereed. There is an absolute constant $C\ge0$ such that

$$
v_7(D_a(m,1))\ge a-C
\qquad(m\ge1,\ m\equiv1\bmod7,\ a\ge1).
$$

In particular for $m=29+49k$ with $k\ne\kappa_{29}$ the exact equality

$$
v_7(D_a(m,\tau_m))=2+v_7(k-\kappa_{29})
$$

holds whenever $a>C+2+v_7(k-\kappa_{29})$. We do not evaluate $C$.

## Linear height under lifting

For a rational function of $z$ define height as the largest pole order over all geometric points, including infinity. Use a fixed finite pole set, enlarged finitely often as specified below, with lifts of its finite points to an unramified coefficient ring chosen compatibly with Frobenius. A rational digit lifts without increasing height by using products of the corresponding fixed linear factors in its denominator and bounding the numerator degree by the denominator degree plus the allowed order at infinity. In a finite sum, division by a scalar power of 7 dividing the sum preserves any common pole bound. Indeed use the least common denominator of the fixed factors. Its reduction is nonzero, so the numerator remains integral after this scalar division. Its degree bound at infinity is preserved.

Consider expansions as sums of $7^j$ times rational lifts of height at most $Aj+B$ in digit $j$. This property persists with possibly different constants under finite sums, products, differentiation, and inversion for nonzero reduction. For products add the heights in each product of digits. For differentiation allow an increment of one. To invert, lift the initial term as a quotient of products of fixed factors, enlarging the pole set to include its reduced zeros. A change of initial lift costs only a fixed amount in digit one. Invert the chosen lift and expand the remaining geometric series. A product of positive digits of total index at most $j$ contains at most $j$ such factors. All statements apply uniformly to families with the same reduction and uniform bounds.

By [the first-digit proof, Section 3](../kernel/layers/README.md), $w$ has linear height with fixed pole support. So do the coefficients of the companion equations of [the preceding note](limit.md), since $m$ changes only scalar coefficients. In the first-component chart eliminate $\ell$ by its row. The two remaining equations in the other components of the column are differential polynomials of degree at most two. Derivatives of the unknowns occur only linearly with coefficients independent of the unknown column. The reduced solution and inverse linearization are fixed on the residue disk.

The inverse adds at most a constant to the height of its input and can introduce poles only in a fixed finite set. Indeed take its matrix over seventh powers in the basis $1,z,\ldots,z^6$ on each component. Projection onto each basis component including its basis monomial is a polynomial of degree at most six in $z\,d/dz$, by interpolation on the seven eigenvalues. This operation increases height by at most six and introduces no new finite poles. The remaining multiplications and divisions are by fixed rational functions. Enlarge the set once by their poles and by the poles of the reduced column.

Let $H$ bound all fixed height costs in one product of a residual including any initial column factors, differentiation costs and the inverse. Let each equation coefficient of digit $i$ have height at most $Ai$ plus its fixed cost. For positive digits of the unknown column impose the inductive bound $Lj-B$, with $B>H$, $L>A+B+H$. At step $j$, each residual product uses $u$ positive digits of the previous column approximation with sum of indices $s$, and coefficient digits of total index $i$, with $s+i\le j$. Its height bound including the fixed inverse cost is

$$
Ls-uB+Ai+H .
$$

For $s< j$ this is at most $Lj-B$. When $s=j$, necessarily $u\ge2$ since only the previously known digits are used. The inequality follows again. The common denominator observation allows carries from all lower degrees in forming the residual before applying the inverse. This proves linear height for the column uniformly. Formula (3) of [the limit argument](limit.md) and the closure properties above give linear height also for the coefficient of $M\,d\log x$ in $dz$.

## The bounded primitive

Use the logarithmic decomposition in the limit proof. The differential is regular at zero, so its digits can be chosen regular there. Indeed any negative Laurent parts in individual digits at zero sum to zero and can be subtracted without increasing height. At each digit $j$ integrate the terms other than simple poles. The denominators needed for this integration are positive integers at most $A'j+B'$ for constants independent of $m$. Partial fraction coefficients are integral by distinctness of the reduced poles. The primitives after multiplication by $7^j$ have coefficient valuations at least

$$
j-\lfloor\log_7(A'j+B')\rfloor .
$$

This tends to infinity and is bounded below by $-C$ uniformly. The simple terms taken together have coefficients equal to the residues determined in Section 3 of the limit proof, constant on each Frobenius orbit. Thus we obtain the logarithmic decomposition at all precisions at once, with integral logarithmic coefficients and a primitive of valuation at least $-C$ after inversion of the coordinate. The last coefficient comparison in the limit proof gives the stated rate, and [the isometry](seven.md) gives the assertion at $\tau_m$.
