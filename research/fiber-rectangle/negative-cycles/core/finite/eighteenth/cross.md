# From a difference of spectral crossings to the single-word evaluation

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

This note combines the [crossing theorem](../../ordering/ordering.pdf#page=3) with the [cycle and gas identities](../../soliton.pdf) and the [motivic selection rule](../fourth/README.md). It derives a normalized crossing observable with leading limit $4\zeta(h)/h$. Its finite-size corrections have exactly the same top-depth test as the gap contrast up to an explicit nonzero rational factor. We use only quantities of the mathematical spin model. No experimental data or identification of two physical Hamiltonians is needed.

## 1. A single column character on both sides

Fix $h=2a\ge2$ and odd $N>2h$. Form the signed complete graph on $h+N$ vertices with all signs negative among the first $h$, positive among the other $N$, and cross signs $T_{ij}$. Each row sum is $-1$. Two such tables have equal multisets of columns after deleting any single row, but different full multisets. Write $\Delta$ for first minus second and a bar for the arithmetic mean. Order the tables so that
$$
 \delta=\Delta\sum_{j=1}^N\prod_{i=1}^h T_{ij}>0 .
$$
For a sign vector $u$, the difference in its column multiplicities must change sign whenever one entry changes. Consequently it equals $2^{-h}\delta\prod_i u_i$. Equivalently this is the only nonzero Walsh coefficient of the difference, in the convention where the expansion coefficients divide the character sums by $2^h$.

Write $b_j$ for the number of unoriented negative simple cycles of length $j$. For any balanced row vector $s\in\{\pm1\}^h$, meaning $\sum_i s_i=0$, put $q_j=\sum_i s_i T_{ij}$ and $P_d=\sum_j q_j^d$. Then
$$
 \Delta b_j=0\quad(j<3a),\qquad
 \Delta b_{3a}=\frac{(h-1)!(a-1)!}{2}\delta ,
$$
$$
 \Delta P_d=0\quad(d<h),\qquad
 \boxed{\Delta P_h=(-1)^a h!\delta
       =\frac{(-1)^a 2h}{(a-1)!}\Delta b_{3a}.} \tag{1}
$$
For the graph, inclusion–exclusion for distinct column labels needs at least $a$ column slots to meet every row once. At length $3a$ a direct row edge and a two-edge path through a column alternate. There are $(h-1)!$ such patterns. Their $a$ direct negative edges and the single-block inclusion–exclusion factor $(-1)^{a-1}(a-1)!$ give the signed-cycle difference $-(h-1)!(a-1)!\delta$. Dividing by $-2$ yields the negative count, as in [Part III, pp. 4–5](../../soliton.pdf#page=4). For the charges, the surviving monomials must use every row an odd number of times. At degree $h$ each appears exactly once, in $h!$ orders, with sign $\prod_i s_i=(-1)^a$.

At $h=4,N=9$ use once each of the eight columns of the prescribed parity and append the common all-minus column. The two laws of charges for every balanced $s$ are permutations of
$$
 q_+=(4,-4,0,0,0,0,0,0,0),\qquad
 q_-=(2,-2,2,-2,2,-2,2,-2,0).
$$
Every pair of rows disagrees in four columns, so there are $6\cdot4\cdot5=120$ negative cross rectangles in both tables. The second power sums are both 32. The first differing negative count is $50320-50272=48$, and $512-128=384=8\cdot48$ is the fourth power sum difference.

## 2. A crossing observable

Let $Z,X$ denote Pauli matrices and use energy unit $J>0$. For dimensionless transverse field $g=\Gamma/J>0$ and cross-coupling ratio $\eta$ set
$$
 H/J=\sum_{i<k} Z_i Z_k-\sum_{j<l}Z_{h+j}Z_{h+l}
      -\eta\sum_{i,j}T_{ij}Z_i Z_{h+j}-g\sum_{v=1}^{h+N}X_v ,
$$
where the first sum ranges over row vertices and the second over column indices. Write $e_i^\pm(\eta,g)=E_i^\pm(\eta,g)/J$ for the ordered energies in the two systems and $\Omega^\pm=e_1^\pm-e_0^\pm$. At $\eta=1$ the two orientations of the positive clique are classical minima along with their minimizing row configurations. The shortest paths connecting orientations keep $s$ balanced and flip all $N$ block spins. The intermediate costs in units of $J$ are $2(t(N-t)+S_t)$, where $S_t=\sum_{j=1}^t q_{\pi(j)}$. By [Part III, pp. 7–9](../../soliton.pdf#page=7), omitting the table superscripts,
$$
 \Omega(1,g)=\gamma_N g^N+O_N(g^{N+1}),\qquad
 \frac{\gamma_N}{A_N}
 =\mathbb E_{s,\pi}\prod_{t=1}^{N-1}
 \frac{t(N-t)}{t(N-t)+S_t},\qquad A_N=\frac{N}{2^{N-1}(N-1)!}.
$$
The balanced vector and the permutation are uniform and independent. All denominators are positive since $|S_t|\le h\min(t,N-t)$.

For each $i=0,1$ let $\eta_i(g)$ solve $e_i^+(\eta,g)=e_i^-(\eta,g)$ near $\eta=1$. These compare the same level of two systems. Fix $1<b<\min(3,\lceil N/2\rceil/h)$. The [crossing theorem, pp. 2–7](../../ordering/ordering.pdf#page=2) gives unique simple solutions in $0<\eta\le b$ for sufficiently small $g>0$. Set
$$
 \lambda=\sqrt{a(a+1)},\qquad
 D_h(N)=\prod_{j=0}^h(N-1+2j-h),\qquad
 c=\frac{(-1)^a h!\delta}{2D_h(N)} .
$$
The two roots have the same shift $\eta_i(g)=1+\alpha g^2+O_N(g^3)$ and
$$
 \eta_0-\eta_1=\frac{\lambda}{c}\Delta\gamma_N\,g^{N-1}+O_N(g^N).
$$
In particular, isolating the difference removes the common shift. The resulting observable is
$$
 X_{h,N}:=\lim_{g\downarrow0}
  \frac{g(\eta_0(g)-\eta_1(g))}{\lambda N\bar\Omega(1,g)} .
$$
The denominator uses the mean of the two positive gaps at equal coupling. It is not a gap evaluated at either crossing.

**Exact comparison at finite $N$.** With $\widehat R_N=N^h\Delta\gamma_N/(\bar\gamma_N\Delta b_{3a})$,
$$
 \boxed{X_{h,N}=\frac{(-1)^a(a-1)!}{h}
       \prod_{j=0}^h\left(1+\frac{2j-h-1}{N}\right)\widehat R_N .} \tag{2}
$$
Indeed the limit equals $\Delta\gamma_N/(cN\bar\gamma_N)$. By (1), $\Delta b_{3a}/c=(-1)^a(a-1)!D_h(N)/h$. Substitution proves (2), even if $\Delta\gamma_N=0$.

For the 13-spin example $\lambda=\sqrt6$, $c=1/120$ and $\alpha=41/160$. The [order-nine path sums](../../tunnel.txt) give
$$
 \frac{\gamma_9^+}{\gamma_9^-}=\frac{48547267998125}{46324644585351},\qquad
 X_{4,9}=\frac{44452468255480}{71153934437607}=0.62473661655\ldots .
$$
The common shift obeys $160\alpha=41=(j(i)-744)/24=8\operatorname{tr}C_3$, combining [the crossing calculation](../../ordering/README.md) and [the fixed cubic normalization](../fifteenth/README.md). The shift and the difference of crossings are separate quantities. This finite identity does not determine either at arbitrary size from a single CM value.


## 3. The limit and its first correction

The [internal Bose state calculation](../../soliton.pdf#page=15) uses coordinates $x_j$ on the line, with the free centre of mass removed. Put $Y_j=x_j-\bar x$ and $\Psi\propto\exp(-\sum_{i<j}|x_i-x_j|/(2N))$. Under the squared wavefunction the successive decreasing-order spacings are independent exponentials of rates $t(N-t)/N$. The same factor $t(N-t)$ counts pairs across a cut of the clique and pairs spanning the corresponding gap on the line. As $\sum q_j=0$, telescoping and integrating over the spacings gives
$$
 \gamma_N/A_N=\mathbb E_{s,\Psi}\exp\left(-\frac1N\sum_j q_j Y_j\right).
$$
This is equality of one observable. The two Hamiltonians need not have the same spectra. The relative positions have correlations at finite $N$, for example $\mathbb E Y_1Y_2=-\mathbb E Y_1^2/(N-1)$. For a single label the transform is
$$
 M_N(z)=\prod_{t=1}^{N-1}(1-z^2/t^2)^{-1}
 \ \longrightarrow\ \frac{\pi z}{\sin\pi z},\qquad |z|<1.
$$
The logarithm of this limit has coefficient $\zeta(2a)/a$ at degree $2a$. In the joint transform, excluding repeated labels selects the single-power-sum coefficient which tends to the cumulant $2(h-1)!\zeta(h)$. Using (1) and the uniform remainder bounds in [Part III, pp. 19–23](../../soliton.pdf#page=19), with the [mean normalization](../README.md), gives
$$
 \widehat R_N=\frac{(-1)^a4\zeta(h)}{(a-1)!}+O_h(N^{-1}),\qquad
 \boxed{\lim_{N\to\infty} X_{h,N}=\frac4h\zeta(h).} \tag{3}
$$
This limit always takes $g\downarrow0$ first at fixed size, then odd $N\to\infty$ at fixed $h$. In particular for each fixed even $h$, eventually $\eta_0>\eta_1$ for sufficiently small $g>0$ depending on the pair. For $h=4$ the [finite-size ordering theorem](../../ordering/README.md) already gives this sign for every allowed $N$.

At $h=4$ the polynomial in (2) starts with $1-5/N$. The [first correction](../correction.pdf) for the mean-normalized contrast therefore gives
$$
 X_{4,N}=\zeta(4)
 +\frac{7\zeta(4)-4\zeta(2)-4\zeta(3)}{N}
 +O\left(\frac{(1+\log N)^6}{N^2}\right).
$$
In particular a single fixed graph has a rational crossing ratio while the large-size coefficients can involve odd zeta values.

## 4. A transfer at every order in the specified motivic lift

For the rest of the note, use precisely the family of [Part IV of the finite-size calculations, p. 2](../fourth/fourth.pdf#page=2). Take one copy of every column of the selected parity, a common all-minus column, then common pairs of opposite constant columns. Thus $N=2^{h-1}+1+2u$, $u\ge0$ with $N>2h$. In particular $N=9,11,\ldots$ for $h=4$, and the first $N$ is 8193 for $h=14$. This family fixes the behavior of the table statistics at infinity. No expansion of arbitrary, erratically varying statistics is required.

Write $\varepsilon=1/N$ and $B_h(\varepsilon)=\prod_{j=0}^h(1+(2j-h-1)\varepsilon)$. Use the [coefficientwise motivic lift](../third/third.pdf#page=8) of $\widehat R_N$ and lift $X_{h,N}$ by (2), multiplying this series by the indicated rational polynomial and constant. For positive depth $m$ take the quotient by products of positive weights, lower depth and $\zeta^{\mathfrak m}(2)$. Use decreasing indices. At order $j\ge1$ the coefficient of $\widehat R_N$ has depth at most $j$ modulo products by the [all-order depth argument](../third/depth.md). A connected contribution at that order has at most $j+1$ particle labels, leaving at most $j$ independent spacings after translation is removed. The constant term is a multiple of $\zeta^{\mathfrak m}(h)$ with even $h$, hence zero in this quotient, including for $m=1$. Therefore every term with a positive power from $B_h$ vanishes in the depth-$m$ quotient at order $m$. Since $B_h(0)=1$, the only factor left is $(-1)^a(a-1)!/h$.

For a depth-$m$ Lie element $F$ of weight $w$, set
$$
 L_F=[x^{m-1}]P_F(A_1,\ldots,A_m),\qquad
 A_i+xA_i(m+1-A_i)=i,\qquad A_i(0)=i .
$$
In the conventions of [the selection rule](../fourth/README.md) and [the fixed test](../fifth/fifth.pdf#page=1), its pairing on $\widehat R_N$ equals
$$
 -\mathbf1_{h=w+m}\frac{(-1)^a 2h}{(a-1)!}\frac{2m!(h-2)}{m+1}L_F .
$$
Multiplication by the surviving factor proves
$$
 \boxed{\big\langle F,[\varepsilon^m] X_{h,N}^{\mathfrak m}\big\rangle
 =-\mathbf1_{h=w+m}\frac{4m!(h-2)}{m+1} L_F .} \tag{4}
$$
In particular for $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$, with weight $3m+2$ and $L_m=L_{G_m}$, define the rational pairing $K_m$ by
$$
 \boxed{K_m:=\big\langle G_m,[\varepsilon^m]X_{4m+2,N}^{\mathfrak m}\big\rangle
       =-\frac{16m\,m!}{m+1}L_m .} \tag{5}
$$
The row count varies with $m$. For each such count the size expansion is taken at fixed $h$.

**What is proved at every order.** By [the fixed combination theorem](../fifth/README.md), replacing $G_m$ for $m\ge5$ by $F_m(1)=G_m+\{E,G_{m-4}\}$ in the same test, with the weight-twelve exceptional element $E$ and the indicated Ihara bracket, detects nonzero depth $m$ at $h=4m+2$ for all $m$. For $m\le4$ one keeps $G_m$. The claim for $G_m$ alone at every $m$ remains equivalent to the full nonvanishing problem for $L_m$.

**Two explicit coordinates.** Let $\operatorname{pr}_w$ denote weight projection. Multiplying the [three-particle calculation at depth two](../second/README.md) and [the three-gap calculation at depth three](../third/README.md) by $-12/5$ and $-360/7$, respectively, gives in the same quotients
$$
 \begin{aligned}
 \operatorname{pr}_8 [\varepsilon^2]X_{10,N}^{\mathfrak m}
    &\equiv \frac{768}{5}\,\zeta^{\mathfrak m}(5,3),\\
 \operatorname{pr}_{11} [\varepsilon^3]X_{14,N}^{\mathfrak m}
    &\equiv \frac{124416}{5}\,\zeta^{\mathfrak m}(5,3,3)
     =\frac{72}{5}j(i)\,\zeta^{\mathfrak m}(5,3,3).
 \end{aligned}
$$
In contrast, the pairings are $K_2=768$ and $K_3=-124416=-72 j(i)$. The last equality uses $L_3=1728=j(i)$ in [the fixed elliptic normalization](../tenth/bridge.md). These assertions concern the specified motivic expressions. A pairing is not the basis coefficient, and no independence of real periods is inferred.


## 5. A valuation of the pairing detects the curvature test

Take $p\ge5$ prime and $r=1,2$. In the [rank-three connection](../thirteenth/curvature.md) let $\Psi_r$ denote the $p$-curvature and $s$ its local parameter. Set $m=2p+r$. Then $m<p^2$, $\nu_p(m!)=2$ and $p\nmid m(m+1)$. Consequently (5) and [the two-discrepancy theorem](../fourteenth/sampling.md) give
$$
 \boxed{\nu_p(K_{2p+r})\ge4
 \iff p^2\mid L_{2p+r}
 \iff \delta_1(p,r)=\delta_2(p,r)=0
 \iff \operatorname{ord}_s\det\Psi_r\ge7p.} \tag{6}
$$
Here $L_1=1,L_2=-36$ are units at $p$, and the valuation of zero is infinite. The local discrepancies $\delta_j(p,r)$ of the differential equation are different from the single column contrast $\delta$ in (1). The comparison concerns the rational output of the motivic pairing. It does not attach a $p$-adic valuation to a measured gap.

The [quadratic character argument](../fourteenth/characters.md) and [finite table](../fifteenth/range15.md) give a sufficient condition for all $K_m\ne0$. It would suffice to bound $\nu_p(K_{2p+r})<4$ on both rows $r=1,2$ for all primes $p>200000$ inert in $\mathbb Q(\sqrt{-32231})$. Formula (6) recasts that problem and does not establish the missing uniform bound.

## 6. Reproduction

Run the following with standard Python 3.10 or later and assertions enabled.

~~~sh
python3 -B crossing.py | diff -u crossing.txt -
~~~

The [script](crossing.py) enumerates the short simple cycles of both 13-vertex graphs and sums the shortest paths by subset recursion. It computes the two layer averages in the crossing theorem and checks (2) at $h=4,N=9$. Finally it checks the rational conversions for $m=2,3$ from the earlier motivic coefficients. See [output](crossing.txt). The small examples do not replace the proofs for general $h$ or the earlier proofs of the motivic input.

