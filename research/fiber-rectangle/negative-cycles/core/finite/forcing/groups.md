# Geometric groups at the 26 additional primes

Yuta Shibahara (corcondor) and AI, 2 January 2027. Unrefereed.

**Theorem with finite certificates.** At every prime $13\le p\le257$, $p\equiv5\bmod6$, the geometric Galois group over $k(u)$ on the marked component is $S_{1+pf}$, $k=\overline{\mathbb F}_p$, $f=(p-5)/6$. In the indicated range the determinant at the third candidate generates the same function field by [order separation](../orbittrace/local.md). The arithmetic permutation group is then the same.

## 1. Alternating subgroup

Apply [the rank and primitivity proof](../orbittrace/groups.md) with the label set recovered in [the residue theorem](recovery.md). Briefly, infinity inertia fixes one letter and has $f$ orbits of size $p$. A block containing the fixed letter would have size $1+pc$ dividing $1+pf$, impossible for $0< c< f$ by reducing the quotient modulo $p$. Thus the transitive group is primitive. For wild translations write $\gamma_h^{p-1}=J(h)/3$ with $J(h)=[X^{p-2}](4X^3-X/3+h)^{(p-1)/2}$. A linear functional on their prime-field span gives a simultaneous translation by its values on $\gamma_h$, by [Branches, pp. 25–31](../branches/branches.pdf).

[shapes.py](shapes.py) uses Moore ranks to show some $\gamma_h$ can be separated from the span of the others in every case. [shapes.txt](shapes.txt) records the prime, degree, rank, number of orbits and the list of degrees of factors whose deletion lowers the rank by the full degree. Every list is nonempty. There is an element acting by one $p$-cycle and fixing the other letters. At least three are fixed since $f\ge2$. Apply [Jordan's theorem, Jones Theorem 1.1](https://arxiv.org/pdf/1209.5169#page=1).

## 2. Opposite discriminant characters

Put $F=\mathcal D^p R$, $G=\mathcal D^{p+1}R$ with
$\mathcal D=\partial_u+V\partial_R+(2R-2uR^2)\partial_V$.
Here $m=(p-2)/3$ differs from the value in the first congruence class. Compute

$$
P_*(R,u)=\operatorname{Res}_{V;m,m}(F,G)
$$

with padding to the given degrees. For the 26 primes, the support of $R^iV^ju^k$ in the two inputs satisfies $2i+3j\le3m,3m+1$ respectively. This is **checked** over the polynomial ring in $u$ at each prime by direct differentiation, using the general induction bounds $2i+3j\le l+2,\ 2k+j\le l$ at step $l$. The degree-five case $m=5$ uses a dictionary with no imposed cuts. The leading $V^m$ coefficient of $F$ is independent of $R$ and nonzero in the tested fibers. Each Sylvester term has $m$ entries from each input, with total $V$ indices $m^2$, so

$$
\deg_R P_*\le \left\lfloor m(3m+1)/2\right\rfloor.
$$

The finite roots in $R$ over the generic base are the coordinates of the solutions, since the leading coefficient of $F$ rules out an extra root at $V=\infty$. There is the fixed zero and a single nontrivial orbit of $n=1+pf$ by (12). The coordinates distinguish the conjugates: $v$ is the derivative of $\rho$, hence belongs to $k(u,\rho)$ by separability. Thus the nontrivial factor has degree $n$. It occurs just once since $2n+1$ exceeds the bound. The zero occurs just once by existence of a squarefree specialization with nonvanishing derivative at zero. Thus $P_*$ has degree $n+1$ and the tested fibers below have full degree.

If the geometric group were alternating then the discriminant would be a square in $k(u)$, hence a prime-field constant times a square in $\mathbb F_p[u]$. Two nonzero full-degree discriminants over the same finite field would then have the same character. For $p>17$, [phase.txt](phase.txt) gives opposite signs in the prime field. [phase.py](phase.py) uses [the shared interpolation code](../orbittrace/resultant.cpp) and [independent checks](../orbittrace/signs.py) described in [the first group test, §3](../orbittrace/groups.md). For $p=257$ the two values are 123 and 28 at $u=3,2$ respectively. The nontrivial degree here is 10795.

For $p=17$ take $\eta^2=3$ in $\mathbb F_{289}$. At $u=\eta$ the discriminant is $9$, and at $u=4+\eta$ it is $7+14\eta$. Their 144th powers are $1,-1$. [quadratic.py](quadratic.py) implements the extension operations directly. The bound is 40. It interpolates at 41 distinct points and checks a further point. The degree of the recovered resultant is 36 including zero. This completes the sign argument without appealing to an assumption about specialization over the prime field.
