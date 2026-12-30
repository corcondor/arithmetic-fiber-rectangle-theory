# An all-orders depth bound for finite-particle corrections

Use the internal positions, marked transforms and power sums of [the second correction](../second/second.pdf), pp. 3–8. Indices in a multiple zeta value (MZV) decrease from left to right. Put

$$
\mathcal D_r=\operatorname{span}_{\mathbb Q[\pi^2]}
 \big\{1,\ \zeta(s_1,\ldots,s_d)\mid 1\le d\le r,\ s_1\ge2,\ s_i\ge1\big\}.
$$

Thus $\mathcal D_0=\mathbb Q[\pi^2]$. The ordinary harmonic product gives $\mathcal D_i\mathcal D_j\subseteq\mathcal D_{i+j}$. We count the displayed $\pi^2$ factors separately from the nested summations.

**Theorem.** At each fixed Taylor degree, the joint transform of any fixed number of marked particles has an expansion through every fixed order $R$ in $N^{-1}$, with remainder $O(N^{-R-1})$. Its coefficient of $N^{-r}$ belongs to $\mathcal D_r$. This also holds for its logarithm, the single-power-sum projection $C_N$, and the spin contrasts $R_N,\widehat R_N$ with bounded rational table statistics kept as parameters. In particular, modulo products the depth at positive order $r$ is at most $r$. This is an explicit upper bound on a representation. It does not assert that the maximum is attained at every order or that real periods of different depths are independent.

We give a proof including the boundary contributions of ordered chambers and a common cutoff for otherwise divergent series.

## 1. The spacing expansion to arbitrary order

Fix $k$ marked labels and condition on their decreasing order of positions. In this order put $Z=\sum_i z_i$, $A_i=\sum_{j\le i}z_j$, and $\varepsilon=N^{-1}$. Choose the root near $A_i$ in

$$
\alpha_i+\varepsilon\alpha_i(Z-\alpha_i)=A_i,\qquad
d_i=\alpha_i-\alpha_{i-1}.
$$

For sufficiently small arguments these are analytic functions of $\varepsilon$ near zero. Formula (2) of the second correction gives the transform for this order as

$$
 (1-\varepsilon^2 Z^2) B_{N-k}^{\boldsymbol1}(f,g),\qquad
 f(x)=\prod_i x_i^{-d_i},\quad g(y)=\prod_i(1-y_i)^{d_i}.
$$

The ordered uniform coordinates $x_i$ are the cumulative sums of the first $i$ of $k+1$ spacings. To form $B_n^\lambda$ draw spacings from $\mathrm{Dir}(\lambda)$, place $n$ independent uniform draws in their gaps, and, given the counts, draw the second spacing vector from the posterior Dirichlet law. Average $f(x)g(y)$. Write $A=\sum_i\lambda_i$.

In $E_l^n$ sum over ordered lists of $l$ edges $(i,j)$ with $i<j$ on spacing indices. Differentiate both functions along every edge by $\partial_{u_i}-\partial_{u_j}$, increase both Dirichlet parameters by one per edge, and multiply the coupled average by the original prior moment of the product of the $u_i u_j$. At $n=\infty$ both evaluations use the same point. The difference formula on p. 4 of the second correction is

$$
 E_l^{m}-E_l^{m-1}=\frac{E_{l+1}^{m-1}}{(m+A+2l)(m+A+2l-1)} .
$$

For smooth functions it follows by taking the covariance of the two posterior means upon the next draw and integrating by parts in the beta fraction of the two involved spacings. Iterating its tail sums yields, with $(b)^{\overline l}=b(b+1)\cdots(b+l-1)$,

$$
 B_{N-k}^{\boldsymbol1}
 =\sum_{l=0}^R \frac{(-1)^l E_l^\infty}{l!(N+1)^{\overline l}}
 + O(N^{-R-1}).
$$

Indeed a tail starting at $E_l^n$ has denominators $(n+A+2l)^{\overline j}$ at the $j$th step, by telescoping $1/b^{\overline{j+1}}$. The absolute error is bounded by $\sup_{m\ge n}|E_{R+1}^m|/((R+1)!(n+A)^{\overline{R+1}})$ for $l=0$.

For the singular powers one may first add a positive constant to every base. For $|d_i|\le\rho$, every differentiated term is bounded by a fixed multiple of

$$
 \left(\prod_l x_l^{-\rho}\prod_{(i,j)}x_i^{-1}\right)
 \left(\prod_l (1-y_l)^{-\rho}\prod_{(i,j)}(1-y_{j-1})^{-1}\right).
$$

The edge differentiates cumulative coordinate $l$ only for $i\le l<j$. The two factors are respectively decreasing and increasing functions of independent generating inputs. The first cumulative coordinates increase with successive independent beta fractions of remaining mass. Cumulative counts increase with those coordinates and reflected uniform draws. The posterior cumulative coordinates are order statistics of a fresh sample at increasing integer ranks given by cumulative posterior parameters. Hence the expectation of the product is at most the product of marginal means, by successive conditioning on independent inputs. This applies also to small powers $1+\eta$ of the envelopes. Under the raised Dirichlet law charge each inverse $x_i$ to gap $i$ and each inverse $1-y_{j-1}$ to gap $j$. The raised parameters cover these powers with a margin of at least one before the extra $\eta,\rho$ costs. Taking $\eta,\rho$ sufficiently small at fixed $k,R$ bounds the marginal integrals, also where several gaps vanish simultaneously. The same argument works at coincident evaluation. Posterior variances vanish as the sample grows, so uniform integrability justifies the limits and removal of smoothing. Bounds on a fixed small polydisc justify coefficient extraction by Cauchy's formula.

## 2. Graphs of dependencies

Write $Y_i=\log((1-x_i)/x_i)$ and $m(z)=\pi z/\sin(\pi z)$. After dividing by $\prod_i m(z_i)$ and averaging over orders, the base measure consists of independent labelled positions with densities

$$
 p_{z_i}(y)=\frac{e^{(1+z_i)y}}{m(z_i)(1+e^y)^2}.
$$

In fact the ordered uniform density contributes $k!$ and averaging orders cancels it. The remaining exponential factor is $\exp(\sum_i(d_i-z_i)Y_i)$. Here and below the order in $d_i$ is the realized order of the sampled positions.

In a term of $E_l^\infty$ each contracted pair of derivatives gives a directed edge $i\to j$ on **particle** labels, allowing loops. Summation over the spanning spacing edges gives $Q_{ij}=\min(x_i,x_j)(1-\max(x_i,x_j))$. Dividing by the bases from differentiation leaves

$$
 T_{ij}=\frac{Q_{ij}}{x_i(1-x_j)}
 =\exp(-\max(0,Y_j-Y_i)).
$$

If $a_i,b_i$ are the outdegree and indegree, the remaining factor for the list is

$$
 \prod_i (d_i)^{\overline{a_i}}(d_i)^{\underline{b_i}}\,
 \prod_{i\to j}T_{ij},
$$

where the underline denotes falling factorial. The two sets of derivative signs cancel. This identity follows by expanding the directional derivatives before summing the spacing indices. Each contraction is independent of the other spacing indices in the sum.

Here are the support and order counts for a term in the expansion.

* A contraction costs at least one power of $\varepsilon$ and joins its two labels. Further terms in the rising-factorial denominator have rational coefficients independent of the labels.
* By the root equation, $[\varepsilon^n]\alpha_i$ is homogeneous of degree $n+1$ in the arguments. In $[\varepsilon^n]d_i$ every monomial contains $z_i$ because setting $z_i=0$ makes its two roots equal. Such a monomial has support of size at most $n+1$, and its coefficient depends only on the order restricted to that support. One sees the last claim by setting all other arguments to zero. Join its support to $i$ with at most $n$ edges.
* In $\sum_i(d_i-z_i)Y_i$, group by the argument monomial before expanding the exponential. Each group at order $n\ge1$ is a linear combination of $Y_i$ on that support with coefficient sum zero since $\sum_i d_i=Z$. It is therefore a linear combination of differences on the support. Join it by at most $n$ edges.
* The prefactor $1-\varepsilon^2Z^2$ adds at most one joining edge at cost two.

Thus each summand at order $r$ is an expectation of a product over disjoint components, with at most $r$ joining edges altogether. On a component of $s$ labels its test is a polynomial in ordered adjacent gaps times exponentials of nonpositive integer linear combinations of those gaps. There may be different polynomials in different orders. No test depends on how outside labels interlace with the component. Consequently component integrals factor and

$$
 \sum_{\rm components}(s-1)\le r.
$$

It remains to show that an ordered integral on $s$ labels uses at most $s-1$ nested indices, with even zeta factors allowed.

## 3. Treating every collision face

For the proof set $z_i=c_i z$ with arbitrary positive integers $c_i$. The final homogeneous Taylor coefficients for independent arguments follow by rational polynomial interpolation on this grid. Take real $0<z<1/\sum_i c_i$. All normalization factors $m(c_i z)^{\pm1}$ have coefficients in $\mathbb Q[\pi^2]$.

In a fixed ordering chamber write the test as a sum of monomials $\prod u_i^{a_i}e^{-A_i u_i}$ in the positive gaps $u_i=Y_i-Y_{i+1}$, with $a_i,A_i$ nonnegative integers. Use the density family

$$
 F_{a,b;c}(y)=\frac{e^{(a+cz)y}}{(1+e^y)^b},\qquad 0\le a<b,\quad c>0.
$$

The original unnormalized density is $F_{1,2;c}$. Products at a collision add all three parameters. Expand $e^{ay}=((1+e^y)-1)^a$ to reduce to $F_{0,b';c}$, $1\le b'\le b$. For $b'>1$ use

$$
 F_{0,b';c}=\frac{\partial_y+b'-1-cz}{b'-1}F_{0,b'-1;c}.
$$

Integrate this derivative by parts **on the chamber**, holding all other positions fixed. The interior derivative hits only the test and preserves its class. The boundary terms are evaluations at the two neighboring positions with their usual upper and lower signs. At a tie, merge the two densities by multiplication and set the corresponding gap to zero. At an infinite endpoint the term vanishes by exponential decay. The new density still satisfies $0\le a<b$ and the sum of $c$'s is unchanged. Each branch reduces the sum of denominator exponents by at least one. Iteration therefore treats all intersections of collision faces, with no assumption that the tests from different chambers match smoothly. All these integrations are absolutely convergent by the stated restriction on $z$ and polynomial growth of the tests.

The result is a finite sum of ordered integrals on $m\le s$ positions of products of simple kernels $k_c(y)=e^{czy}/(1+e^y)$. Every term that used a collision has $m<s$.

## 4. Integrating the common translation

Set $C_j=\sum_{i\le j}c_i$, $C=C_m$. Hold the $m-1$ gaps fixed and integrate over any one translation coordinate. Partial fractions in its exponential give

$$
\begin{aligned}
 \int_{\mathbb R}\prod_{i=1}^m k_{c_i}(Y_i)\,dY_m
 &=\frac{\pi}{\sin(\pi C z)}
   \sum_{p=1}^m(-1)^{p-1}
 \frac{\displaystyle
 \prod_{j<p}e^{-(j-zC_j)u_j}
 \prod_{j\ge p}^{m-1}e^{-z(C-C_j)u_j}}
 {\displaystyle
 \prod_{i<p}(1-e^{-(u_i+\cdots+u_{p-1})})
 \prod_{i>p}(1-e^{-(u_p+\cdots+u_{i-1})})}.
\end{aligned}
$$

Indeed set $t=e^{Y_m}$ and $a_i=e^{Y_i-Y_m}$. The coefficient of $(1+a_p t)^{-1}$ is $\prod_{i\ne p}(1-a_i/a_p)^{-1}$. Its Mellin integral is $a_p^{-Cz}\pi/\sin(\pi Cz)$. Moving the factors with $i<p$ to negative gap powers gives the displayed formula.

Cut each gap off below $\delta>0$ **before** summing the separate fractions. The omitted region tends to zero in the unsplit integral, since the kernels and test have an integrable product. The geometric expansions now converge absolutely. For a fixed pivot $p$, cumulative indices are weakly decreasing outwards from the pivot on each side, with both chains independent. The two lengths are $p-1$ and $m-p$. Each gap has rate

$$
 \lambda=n+B+\beta z,\qquad n\ge0,\quad B\in\mathbb Z_{\ge0},\quad
 \beta\in\mathbb Z\setminus\{0\},
$$

where the test supplies $A_i$ and the displayed numerator supplies the rest. The rate is strictly positive for the chosen $z$. The gap integral is

$$
 \int_\delta^\infty u^a e^{-\lambda u}\,du
 =a! e^{-\delta\lambda}\sum_{j=0}^a
       \frac{\delta^j}{j!\lambda^{a+1-j}} .
$$

For fixed $z$ each sum is bounded by $O((1+|\log\delta|)^{m-1})$ before explicit powers of $\delta$. Hence all positive powers vanish, and the constant shifts in the damping exponent may be omitted. The required constant term uses $e^{-\delta\sum n_i}$ with coefficient **one** on every index, including when some rates have negative shifts in $z$.

## 5. The finite part and the absence of extra constants

The following argument also handles unit exponents, repeated indices and arbitrary integer translations.

First split off the zero suffix of each weak chain. Each zero contributes a rational function of $z$. Group equal positive indices into runs to obtain strict chains. A run of length $d$ gives a letter consisting of damping $e^{-d\delta n}$ and a product of $d$ shifted inverse powers of $n$. On $n\ge1$ the functions are analytic for $|z|<1/C$ and decay as $O(n^{-d})$, uniformly on smaller discs. Split every letter with a $1/n$ leading tail into its leading term and an $O(n^{-2})$ remainder. Only a singleton run can have this tail, so the only divergent letter is $L=e^{-\delta n}/n$.

For a strict word, the damped sum is a polynomial in $T=-\log\delta$ up to a vanishing error. Its polynomial is the same as for the undamped sum with common upper cutoff $M$ in the variable $T=H_M=\sum_{j=1}^M1/j$. To verify this, a nonempty word whose first letter decays as $O(n^{-2})$ converges absolutely. The damped error is $O(\delta^{1/2})$ by $1-e^{-x}\le\sqrt x$ and the inner bound $O((1+\log n)^{m})$. The sharp error is $O(M^{-1/2})$ by the same tail estimate. The single letter $L$ sums to $-\log(1-e^{-\delta})=-\log\delta+O(\delta)$, or exactly $H_M$ in sharp cutoff. Now use the harmonic product of $L$ with a word having one fewer leading $L$. If the target has $j$ leading $L$'s, exactly $j$ insertions give that word. All other insertions have fewer leading $L$'s and every merger decays at least quadratically at the merged index. Induction gives the same polynomial for both regularizations, with errors bounded by a fixed power of the logarithm times the above vanishing rates. In particular no $\log d$ arises from merged dampings. The bounds are uniform on compact subdiscs for positive-index letters. The separated zero suffix contributes only finite-order poles at zero. Cauchy's formula therefore allows the coefficientwise use of this argument on a punctured disc.

For a given Laurent coefficient every sharp-cutoff letter is a proper rational function of $n$ with poles at nonpositive integers. By partial fractions reduce it to $(n+B)^{-q}$ with $q\ge1$ and $B\ge0$. Replace this letter by $n^{-q}$ and the discrete difference

$$
 (n+B)^{-q}-n^{-q}=S(n+1)-S(n),\qquad
 S(n)=\sum_{b=0}^{B-1}(n+b)^{-q}.
$$

In a strict chain $n_{i-1}>n_i>n_{i+1}$ the difference telescopes to $S(n_{i-1})-S(n_{i+1}+1)$. This remains true for an empty interval. Use $n_0=M+1$ and $n_{d+1}=0$ for a word of length $d$. The top value $S(M+1)$ times at most logarithmic factors tends to zero, and the bottom $S(1)$ is rational. All other terms are shorter nested sums with proper rational letters of the same type. Induction on length and the number of shifted letters removes all translations. The remaining sums have unshifted positive powers. Their constant terms reduce by the same leading-one induction to convergent ordinary MZVs of depth at most the length, using the harmonic product for products of shorter sums.

The unsplit integral has a finite limit at each sufficiently small positive $z$, so all positive powers of $-\log\delta$ cancel in the total. Its value is the sum of the constant terms just computed. The sine prefactor has Laurent coefficients in $\mathbb Q[\pi^2]$. The two chains together use at most $m-1$ indices. The original integral is analytic near zero by exponential tails. The meromorphic expression obtained from the positive real interval thus gives its Taylor coefficients after cancellation of any apparent poles. This proves the required $\mathcal D_{s-1}$ bound, including all faces.

## 6. Consequences and a rule for the highest depth

The graph bound and the harmonic product prove the theorem for marked transforms. For each fixed degree, passage to symmetric power sums is a rational linear change of basis, possible with that many marked labels. Products of series at orders $r_1,\ldots,r_j$ lie in $\mathcal D_{r_1+\cdots+r_j}$. This gives the logarithm and $C_N$ as well. For each fixed positive $r$, let $\mathcal A_{<r}$ denote the algebra generated by $\pi^2$ and all MZVs of depth strictly less than $r$. A convenient stronger description of the calculation modulo this algebra is as follows.

* At order $r$ only a component of size $r+1$ can contribute a new depth-$r$ generator. A collision during integration by parts leaves too few labels.
* Only pivots $1$ and $r+1$ can contribute. Each interior pivot gives a product of two shorter chains.
* In either endpoint chain keep only strictly decreasing positive indices. Integer exponent shifts can be dropped **after** the chamber derivatives, since their differences are shorter sums by the discrete telescoping argument. Unit leading exponents still use the constant term in harmonic regularization.

These statements concern the exhibited reduction. They give an algorithm for testing the highest possible depth separately from the many lower-depth boundary terms.

For the graph application fix $h$ and the desired order $R$. Write $P_j=\sum q_i^j$ and use the spin identity (1) of the second correction. At degree $p$ each monomial with a nonzero contrast has at least one changed factor $P_j$ with $j\ge h$. Every other factor has degree at least two since $P_1=0$. In the difference of products choose exactly one changed factor by telescoping and use $\Delta P_j/\Delta b_{3h/2}=O_{h,j}(1)$ and $P_i/N=O_{h,i}(1)$. Thus, after multiplying by $N^h$ and inserting $(-1/N)^p$, a term with $l$ factors starts at order $p-h-l+1\ge (p-h)/2$. Only fixed degrees $p\le h+2R$ can contribute through order $R$. For the denominator $\bar\gamma_N/A_N$ the analogous cost is $p-l\ge p/2$, with constant term one.

To bound the Taylor tail before taking differences, expand through degree $2(h+R+1)-1$. If $D=2(h+R+1)$, bounded fixed-degree coefficients and $P_1=0$ give $\mathbb E W^{2D}=O_h(N^D)$ at fixed $R$. The exponential bound on p. 8 of the second correction gives $\mathbb E e^{2|W|/N}=O_h(1)$ for all sufficiently large $N$. Cauchy–Schwarz bounds the tail by $O_{h,R}(N^{-D/2})$ before rescaling. The nonzero integer cycle difference has absolute value at least one. The normalized error is consequently $O_{h,R}(N^{-R-1})$, uniformly in the tables. Inverting the mean series and averaging over the finite balanced spin set preserve the depth bound. A limit of arbitrary table statistics is not part of this period claim.
