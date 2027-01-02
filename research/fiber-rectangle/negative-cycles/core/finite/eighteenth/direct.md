# Finite transverse field crossing check in the 8192-dimensional spin space

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

We check the [normalized crossing ratio](cross.md) directly from the 13-spin Hamiltonian. The computation uses no shortest-path amplitudes or perturbative energy expansions to find either the crossings or the gaps. The limiting value is used only for comparison at the end. These are calculations in a finite mathematical model.

## 1. Bracketing the two crossings

Use the two $4\times9$ tables of [the 13-spin example](../../README.md). At $g=1/m$ parametrize the cross-coupling by $\eta=1+y/m^2$, $0\le y\le1$. The integer $m$ on this page denotes reciprocal field, independent of any index of an iterated bracket. For each table diagonalize near the bottom of each spin-inversion parity using the scaled Hamiltonian

$$
B(y)=m(H/J+38 I)=mD-A+\frac{y}{m}C .
$$

$D$ is the diagonal of classical energies at equal coupling shifted by 38, $A$ is adjacency on the 13-dimensional cube and $C$ is the diagonal cross energy $-\sum_{i,j}T_{ij}s_i z_j$. In particular $\|C\|\le36$.

Within each parity, let $F(y)$ be the difference of the two lowest scaled eigenvalues, first table minus second. The two values $y_0,y_1$ at which these differences vanish, for even and odd parity respectively, give $\eta_i=1+y_i/m^2$. The [output](direct.txt) specifies an integer center $n_i$ for each bracket

$$
(n_i-10^{30})/10^{84} < y_i < (n_i+10^{30})/10^{84}.
$$

The bracket width is $2\cdot10^{-54}$ in $y$. Both endpoints are evaluated independently. The secant method only proposes the centers.

| $1/g$ | $(\eta_0-1)/g^2$ | $(\eta_0-\eta_1)/g^8$ | $g(\eta_0-\eta_1)/(\sqrt6\,9\bar\Omega(1,g))$ |
|---:|---:|---:|---:|
| 128 | 0.253426847696 | 0.000024956190104401 | 0.609579175184 |
| 512 | 0.255542522895 | 0.000025247293211639 | 0.620899623830 |
| 2048 | 0.256073028199 | 0.000025320548407053 | 0.623774354097 |
| 8192 | 0.256205750690 | 0.000025338892067710 | 0.624495861963 |
| 32768 | 0.256238937276 | 0.000025343479847562 | 0.624676416090 |

The weak-field predictions for the first and last columns of observables are $41/160$ and $44452468255480/71153934437607=0.62473661655\ldots$. Each value above is checked by bounding both ends of its interval before rounding. The finite points do not establish an asymptotic limit or monotonicity for all fields.

## 2. Which levels are enclosed?

Let $P$ project onto the 20 classical minima, and $Q=I-P$. The diagonal entries of $D$ on $Q$ are at least 4, checked by enumeration. Spin inversion interchanges the two orientations of the block. In either parity the compression of $A$ to $P$ is the bipartite incidence matrix for the four singletons and six two-element subsets of a four-element set, with the transpose in the other off-diagonal block. Multiplying the rectangular incidence matrix by its transpose gives $2I+\mathbf{1}\mathbf{1}^{\mathsf T}$. Hence the two lowest eigenvalues of $-PAP$ in this parity are $-\sqrt6$ and $-\sqrt2$. The diagonal entries of $C$ on $P$ are $-2,0$ on these two layers.

For $m\ge128$ the bottom eigenvalue in each parity is therefore at most $-\sqrt6$ by the variational principle. On $Q$ we have $QBQ\ge (4m-13-36/m)I$ and $\|PBQ\|\le13$. At $z=-9/5$ the second eigenvalue of the Schur complement before subtracting $z$ is bounded below by

$$
-\sqrt2-\frac2m-\frac{169}{4m-13-36/m+9/5}>-\frac95 .
$$

Inertia under block elimination shows that at most one eigenvalue in each parity lies below $-9/5$. Thus each bottom level is simple in its parity, with separation from the rest in that parity greater than $3/5$. The connected hypercube with negative off-diagonals has a simple strictly positive ground state by Perron–Frobenius applied to a sufficiently large scalar shift of $-B$. It is even under global inversion. Hence the first excited state is the lowest odd state throughout this parameter interval. This argument does not require the two levels to be separated at the scale of ordinary floating point.

## 3. Direct solution and error bounds

The [solver](direct.py) adapts the fixed-coupling [full-space residual method](../../spectrum.py). Cells start from the triple consisting of classical cost, cross energy and oriented ground layer. Repeated refinement by neighbor counts gives an equitable partition for all $y$. The program checks every state and its inverted cell, then folds the pairs with each parity sign. The reduced dimensions are 270 and 330 per parity for the positive and negative tables. Squared norms in the original space are obtained with the cell multiplicities, including both inversion partners.

To construct trial vectors, normalize the singleton amplitude to 1 and call the other layer amplitude $v$. Write $u,w$ for the sums of neighboring amplitudes outside the classical minimum at a representative of the singleton and pair layers, respectively. For the two scaled diagonal entries $d_1,d_2$, the remaining equations are

$$
z=d_1-u-3v,\qquad 3v^2+(u+d_2-d_1)v=2+w .
$$

At each update the high amplitudes use $x_j=(Ax)_j/(B_{jj}-z)$ with the previous iterate, then the positive root is used for $v$. The trials use an integer scale of $10^{105}$. No claim about convergence of this iteration is needed. At every reported evaluation the program checks by exact integer arithmetic with the original rational diagonal that

$$
\frac{\|B(y)x-zx\|}{\|x\|}<10^{-80},\qquad -3<z<-2-10^{-80}.
$$

The spectral theorem and the isolation in §2 put the desired scaled eigenvalue within $10^{-80}$ of $z$.

Each endpoint difference in trial values is below $-4\cdot10^{-80}$ on the left and above $4\cdot10^{-80}$ on the right. Thus a crossing exists in the bracket. To see local uniqueness, the second derivative of a simple lowest eigenvalue in its parity is bounded in absolute value by $2(36/m)^2/(3/5)$, by differentiating the eigenvalue equation on the orthogonal complement of the eigenvector. Thus $|F''|<1$ for $m\ge128$. The mean value theorem gives a slope greater than $2\cdot10^{-26}$ somewhere in the bracket, so $F'>0$ everywhere in it. This verifies uniqueness inside each reported bracket. Uniqueness on a larger coupling range for sufficiently small fields is a separate conclusion of [the analytic crossing theorem](../../ordering/ordering.pdf#page=3).

Finally divide the average scaled parity gap at $y=0$ by $m$ for the dimensionless gap $\bar\Omega(1,g)$. The scaled mean has absolute error below $2\cdot10^{-80}$. The two brackets for $\eta_i$, the gap interval and rational bounds on $\sqrt6$ supply the rounding checks. Run with Python 3.10 or later and assertions enabled.

~~~sh
python3 -B direct.py | diff -u direct.txt -
~~~

