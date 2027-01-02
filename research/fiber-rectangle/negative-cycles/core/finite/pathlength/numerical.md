# Two independent ways of integrating the ordered periods

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
This is a numerical check of [the open-path construction](ordinary.md).
There is no zero test here for the equal-weight integers.

## 1. Dependency lists

[plan.py](plan.py) starts from a prescribed set of index words. At any
fixed length it stores canonical words and the increasing-block
dependencies of the square identity. It counts all choices of signs,
checks the diagonal by counting choices returning to the original
partition, and includes suffixes required for the tangent correction.
A motion is indexed by the ordered pair of assignments. Its children
are the simultaneous deletions in (2), with equal terms collected.
A constant motion is allowed and has no outgoing edges.

In the [counts](plan.txt), the five columns after the input give the
number of canonical words, requested starting words including the
noncanonical ones, moving pairs with nonempty differential, terms
in these differentials, and different motion poles. The additional
letter for $\log 2$ is counted only if it occurs in a differential.
The implementation moves directly between the two square assignments
when needed. This uses the weaker sufficient bound $2(d+1)^2$ in
place of $(d+1)(d+3)$. The last line for $(8,2,1,1)$ is a dependency
calculation only.

At length $k$ integrate all needed motions of that length, and their
shorter children, together. For a motion of length $k$ set the initial
constant to zero. Its increment is independent of that choice because
no right side in this computation contains a length-$k$ coordinate.
Use previously enclosed initial values at all shorter lengths. Then
solve (5) starting at the greatest number of free blocks and finally
recover the noncanonical starts. This avoids expanding the output into
individual shuffle words.

## 2. Error bound for the two ordinary segments

[ordinary.py](ordinary.py) uses complex balls from python-flint.
Subdivide by exact dyadic bisection. On a subsegment $t=c+hs$ put
$q_p=h/(c-p)$, so $|q_p|\le1/8$, tested in rational arithmetic.
The equations have the form

$$
\frac{df_u}{ds}=\sum_{p,v} n_{u,p,v}\frac{q_p f_v(s)}{1+q_p s},
\qquad |v|=|u|-1,\qquad \sum_{p,v}|n_{u,p,v}|\le 2|u|.
$$

The code checks the weight condition and row bound. With subscripts
on the right denoting Taylor coefficients, put $d_{p,v,-1}=0$ and use

$$
d_{p,v,n}=q_p(f_{v,n}-d_{p,v,n-1}),\qquad
f_{u,n+1}=\frac{\sum n_{u,p,v}d_{p,v,n}}{n+1}.
$$

The same auxiliary series is reused for all occurrences of $(p,v)$.

On the complex disk $|s|\le4$ the kernels have modulus at most $1/4$.
Let $b_j$ bound the sum of absolute initial values in layer $j$.
Then $B_0=b_0,\ B_j=b_j+2jB_{j-1}$ bounds **each** layer-$j$
coordinate there, by integration along radii. The Taylor tail after
degree $T$ at $s=1$ is bounded by $B_j/(3\cdot4^T)$ by Cauchy's
inequality. This much error is added outward to both real and
imaginary parts before the next step. Algebraic operations, including
solving the diagonal equations, use ball arithmetic throughout.
The independent enclosure of $\log 2$ comes from integrating
$dt/(1+t)$ on the same path.

## 3. Checks on the final answer

The [ordinary run](ordinary.txt) uses 280 bits and $T=104$. It verifies
that all imaginary enclosures contain zero. For each displayed number
it checks the radius and a unique integer part after multiplication
by the indicated power of ten and taking the absolute value. Printed
digits are **truncated**, not rounded. The following digits therefore
have a different convention from a nearest-decimal display.

$$
\zeta(5,3)=0.0377076729848475440113047822\ldots,\qquad
C^{(3,5)}_{2,\infty}=0.083476731990114945660592\ldots.
$$

Single zetas, the relation $\zeta(2,1)=\zeta(3)$, the harmonic product
of $\zeta(3)$ and $\zeta(5)$ and the [previous square
calculation](../weightflow/onepath.txt) provide checks. Only the
ordinary dlog integrals enter the construction.

[depth3.py](depth3.py) separately computes the words needed at weight
eleven, with 360 bits and $T=136$. For a piece of $X^2Y$ enumerate
the consecutive equal-index blocks, add the corresponding indices,
and divide by the factorial of each block length. Then use
$\sum_{j=1}^3(-1)^{j+1}(U-1)^j/j$ at this word. Both comparisons with
the square use the same displayed precision as at depth two. Ball
calculations check particular inputs. All depths in the general
identity are handled by the algebraic proof.
