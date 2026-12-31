# A parity comparison with an arbitrary common background

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

## 1. Scope

Take even $h\ge2$, a positive integer $k$ and
$$
 N\ge\max(8192,k2^{h-1}).
$$
Form $q_E$ with $k\binom{h}{j}$ entries $\eta(h-2j)$ for every **even** $j$ from 0 to $h$, and $q_O$ by taking every **odd** $j$ instead, where $0<\eta\le1$. Append to both the **same** list of $N-k2^{h-1}$ real entries with sum zero and absolute values at most $h$. The common list can depend on $\eta$. We assume neither central symmetry nor any second moment bound beyond the entry bound.

For a uniform permutation of the $N$ labelled slots put
$$
 S_j=\sum_{i=1}^j q_{\pi(i)},\qquad
 F(q)=\mathbb E_\pi\prod_{j=1}^{N-1}\left(1+\frac{S_j}{j(N-j)}\right)^{-1},
 \qquad A=\frac{N^h\log(F(q_E)/F(q_O))}{k(2\eta)^h(h-1)!}.
$$
Then
$$
 \boxed{\quad 2\zeta(h)-\frac74<A<2\zeta(h)(1-\eta h/N)^{-h}+\frac74.\quad} \tag{1}
$$
In particular $A>1/4$. This covers every admissible block size for $h\ge14$. The comparison concerns an individual path average. When both tables have the same nonnegative averaging weights over balanced row states summing to one, orient the batches consistently, exponentiate the inequalities for the individual ratios, and then sum the inequalities between the path averages. If the weights or the classical minima change with the table, a separate spectral argument is needed.

The Gaussian field below serves only to evaluate integrals. We condition on the label order **after** a change of measure. This permits arbitrary common backgrounds. Four complex disks and a fourth moment bound make the estimate uniform from $N=8192$. The finite inequalities use exact rational arithmetic in [tilt.py](tilt.py), with [output](tilt.txt).

## 2. A double Jensen bound and a coupling

Write $s=\eta/N$ and
$$
 \mathcal D f=\sum_{j=0}^h(-1)^j\binom hj f((h-2j)s),
 \qquad \mathcal L f=\frac{\mathcal D f}{(2s)^h h!}.
$$
Repeated integration gives $\mathcal L f=\mathbb E f^{(h)}(U)/h!$, where $U$ is the sum of $h$ independent uniforms on $[-s,s]$.

On the hyperplane $\sum_i X_i=0$ use the probability density proportional to
$$
 \exp\left(-N^{-1}\sum_{i<j}|X_i-X_j|\right).
$$
Writing $X_{(i)}$ in decreasing order, summing distances across each cut, and changing linearly to gaps shows that the label permutation is uniform and the gaps are $N E_j/[j(N-j)]$ with independent mean-one exponentials $E_j$, independent of the permutation. Since $\sum q_i=0$,
$$
 N^{-1}\sum_i q_i X_i=\sum_j y_j E_j,\qquad
 y_j=\frac{S_j}{j(N-j)},\qquad |y_j|\le \frac{2h}{N}.
$$
The exponential moment equals $F(q)$ by reversing the order, which changes $S_j$ to $-S_{N-j}$. Tilt the law by this exponential divided by $F(q)$. Conditional on any permutation in the tilted law, the new gaps are obtained by replacing $E_j$ by $E_j/(1-y_j)$ in the original gaps. Denote the corresponding centered positions by $X'_i$. We work **conditionally on this permutation** below. The $E_j$ used in the coupling remain independent mean-one exponentials.

Take an independent two-sided Brownian motion $B(0)=0$ of variance rate $2/N$. Define
$$
 D(x)=\frac1N\sum_i|x-X_i|,\quad D'(x)=\frac1N\sum_i|x-X'_i|,\qquad
 I'(z)=\int_{\mathbb R}e^{B(x)-D'(x)+zx}\,dx.
$$
Primes on $D,I$ denote the perturbed functions. Let $\mathbb E_q$ include the tilted permutation law, independent exponentials and Brownian motion. Then
$$
 h\mathcal L\mathbb E_{q_O}\log I'
 \ \le A\le\
 h\mathcal L\mathbb E_{q_E}\log I'. \tag{2}
$$

On $[-L,L]$ use $I_L^0(z)=\int_{-L}^L e^{B(x)-|x|+zx}\,dx$. The covariance is $(|x|+|y|-|x-y|)/N$. Thus $\mathbb E\prod_i I_L^0(q_i/N)$ integrates the uncentered position density on the box with tilt $\exp(\sum_i q_ix_i/N)$. The log ratio of products for $E$ and $O$ is $k\mathcal D\log I_L^0$, because common factors cancel. Jensen bounds the log ratio of their expectations between the means of this log ratio under the two product tilts, with $O$ giving the lower bound.

Given the uncentered positions $x_i$, the conditional Brownian field under the product tilt has the original covariance and an added mean $\sum_i\operatorname{Cov}(B(x),B(x_i))$, by completing the square on finite-dimensional marginals. Translate by the center of mass $c$ and subtract the random field value there. The centered random increments have the same two-sided Brownian law. The integral becomes $I'$ restricted to $[-L-c,L-c]$, up to a common factor times $e^{cz}$. These factors cancel in $\mathcal D\log$ for $h\ge2$.

Divide the box integrals by $2L$ and write $c=Lv$ with $|v|\le1$. For $|v|<1$ the box indicators tend to one. The translated interval contains zero and at least one of $[-1,0],[0,1]$ for $L\ge1$. The inequalities $|x|\le D'(x)\le |x|+D'(0)$ and $|B(x)|\le C+|x|/2$, $C=\sup_x(|B(x)|-|x|/2)$, bound the absolute log integral by $4+C+D'(0)$ at $|z|\le h/N$. This is integrable by the estimates below. Dominated convergence proves (2) after division by the common normalization. The remaining bounds apply to either endpoint and each conditional order.

## 3. Reference potential and exceptional probabilities

Let
$$
 p(x)=\frac1{4\cosh^2(x/2)}=e^{-D_0(x)},\qquad
 M(z)=\int p(x)e^{zx}\,dx=\frac{\pi z}{\sin\pi z}.
$$
The transform follows from the beta integral. Differentiation and the asymptote at positive infinity give $D_0(x)=\mathbb E|x-Y|$ for logistic $Y$.

For $1\le i<N$ put $Y_i=N^{-1}\sum_{u\le i} X_{(u)}$ and $Y_0=Y_N=0$. Then
$$
 Y_i=\sum_{j=1}^{N-1} b_{ij} E_j,\quad
 b_{ij}=\begin{cases}
 (N-i)/(N(N-j))&j\le i,\\
 i/(Nj)&j>i.
 \end{cases}
$$
The largest weight is $1/N$ and $\sum_j b_{ij}^2\le1/(2N)+1/N^2$. For the latter bound, integrate the increasing branch squared to $i/N$ and the decreasing branch squared thereafter, excluding the peak and adding it separately. The two integrals together, after scaling, equal $2i(N-i)/N^3$.

Let $\mathcal H(t)=-t\log t-(1-t)\log(1-t)$ and $Y(t)$ interpolate the $Y_i$ linearly at $i/N$. Then
$$
 D(x)=x+2\sup_{0\le t\le1}(Y(t)-tx),\qquad
 D_0(x)=x+2\sup_{0\le t\le1}(\mathcal H(t)-tx).
$$
The first equality follows by summing $(X_i-x)_+$ and the second by maximization. The mean $\mathbb E Y_i$ differs from $\mathcal H(i/N)$ by at most $1/N$. The latter is the integral over $u\in[0,1]$ of the unimodal function equal to $(1-t)/(1-u)$ on $u\le t$ and $t/u$ on $u\ge t$, $t=i/N$. The sum takes inner mesh points. The left and right rectangle errors on the two monotone branches give this bound. Interpolating the entropy adds at most $1/N$. For each term $-t\log t$ or its reflection the endpoint-cell error is at most $1/(eN)$, elsewhere the second derivative bound gives $1/(8N)$. Thus
$$
 \|D-D_0\|_\infty\le 2\max_i|Y_i-\mathbb E Y_i|+4/N.
$$
Each centered $2Y_i$ has exponential moment bounded at real $|s|<N/2$ by
$\exp(s^2(2+4/N)/(2N(1-2|s|/N)))$ using its weights and the exponential law. Chernoff's inequality in the two directions with $x=d-4/N>0$ and $|s|=Nx/(2+4/N+2x)$ gives
$$
 \Pr(\|D-D_0\|_\infty>d)\le
 2N\exp\left(-\frac{N x^2}{2(2+4/N+2x)}\right).
$$
The exponential martingale for a Brownian motion of variance rate $2/N$, with exponent parameter $Nb$, gives $\Pr(\sup_x(|B(x)|-b|x|)>c)\le4e^{-Nbc}$ by considering two signs and two half-lines.

The same supremum formula applies to $D'$ with $E_j$ replaced by $E_j/(1-y_j)$. With $H=\max(14,h)$ this gives
$$
 \|D'-D\|_\infty\le\frac{2H}{N-2H}D(0),\qquad
 D'(0)\le\frac2{N-2H}\sum_j E_j. \tag{3}
$$

Write $n=8192$. Define $G_i$ by $\|D-D_0\|_\infty\le d$ and $|B(x)|\le c+b|x|$ everywhere, with the following table. Then $\Pr(G_i^c)\le e^{-wN/n}$. The checker bounds the two contributions separately by half this value at $N=n$. Their ratios to this bound decrease thereafter, since the rates improve and $Ne^{-aN}$ decreases for $aN>1$.

| $i$ | $d$ | $c$ | $b$ | $w$ | radius $r$ | cap $\alpha$ |
|---|---:|---:|---:|---:|---:|---:|
|0|0.101|0.094|0.014|8.35|0.90|0.90|
|1|0.13|0.11|0.025|19|0.84|0.95|
|2|0.188|0.12|0.058|49|0.62|0.99|
|3|0.30|0.18|0.09|129|0.16|0.99|

## 4. Real-space estimates before the order perturbation

All expectations in Sections 4–7 are conditional on the chosen permutation. Put $V(x)=B(x)+D_0(x)-D(x)$, $m(x)=\mathbb E V(x)$ and $v=|x|$. We first show $0\le m(x)\le1/(N-1)$. A uniform rank from the unperturbed centered positions has moment generating function
$$
 M_N(z)=\prod_{j=1}^{N-1}(1-z^2/j^2)^{-1}.
$$
Indeed $X_{(i)}=\sum_{j\ge i}E_j/j-\sum_{j<i}E_j/(N-j)$. After multiplication by $1/M_N(z)$ the rank average becomes $1/N$ times the coefficient of $w^{N-1}$ in $(1-w)^{-1+z}(1-w)^{-1-z}$. By Euler's sine product, $M/M_N$ is the transform of an independent sum of centered Laplace variables of scales $1/j$, $j\ge N$. This sum converges in mean square and the exponential moments are bounded in a neighborhood of zero. Its variance is at most $2/(N-1)$. The uniform-rank density is at most $1/2$ by the first Laplace factor of $M_N$. Thus the second derivative of $\mathbb E D(x)$ is between 0 and 1. Adding the independent tail and applying Taylor's theorem proves the claim on $m$.

For fixed $x$, $D(x)$ is a nondecreasing $2/N$-Lipschitz function of each $E_j$ separately by its supremum formula. Reveal independent variables one at a time and telescope conditional means. Each conditional martingale difference is a centered nondecreasing $2/N$-Lipschitz function of one mean-one exponential, dominated in convex order by $2(E_j-1)/N$. Indeed the difference of the centered function and the centered line is nonincreasing with mean zero. At a crossing subtract a supporting affine function of the convex test at their common value. On either side the line lies farther from that value on the same side. This proves the comparison, including equality for identical functions. Iterating conditionally with independent copies and reversing signs gives, for every convex test with the moments in question,
$$
 V(x)\ \le_{\rm cx}\ T=m(x)+B(x)+\frac2N\sum_{j=1}^{N-1}(1-E_j).
$$

The cumulant function of $T$ is
$$
 K(u)=um+u^2v/N+(N-1)(2u/N-\log(1+2u/N)).
$$
In particular $e^{um+u^2v/N}\le\mathbb E e^{uV}\le e^{um+u^2v/N+2u^2/(N-2|u|)}$ for $|u|<N/2$. The lower bound uses independence of the Brownian term. With $Z=e^V-1$ this gives
$$
 0\le N\mathbb E Z\le(3.1+v)e^{(4+v)/N},\qquad
 N\mathbb E Z^2\le (8.01+2v)e^{(11+4v)/N}. \tag{4}
$$
For the second estimate put $a=2m+8/(N-4)+4v/N$ and $b=8/(N-4)+2v/N$. Then $\mathbb E Z^2\le b+e^a-1-a\le b e^a$, since $a\le2b$ and $e^a-1-a\le a(e^a-1)/2$ term by term.

We also need a fourth moment. With $L=(4+2v)/N$ we have at $u=\pm4$
$$
 K(u)\le(37+17v)/N,\quad |K'|\le4.26L,\quad
 K''\le1.003L,\quad |K'''|\le17/N^2,\quad |K''''|\le97/N^3.
$$
These follow directly from $K$ and $N\ge8192$. The function $y^4e^{4|y|}$ is convex, and $|e^y-1|^4\le y^4e^{4|y|}$. Thus $\mathbb E Z^4$ is bounded by the sum of fourth derivatives of $e^K$ at $4$ and $-4$. The polynomial multiplying $e^K$ is $(K')^4+6(K')^2K''+3(K'')^2+4K'K'''+K''''$. With $L\ge4/N$, the last two terms are bounded in absolute value by $(4\cdot4.26\cdot17/4+97/16)L^2/N$. This gives
$$
 \mathbb E Z^4\le 2.02 e^{17v/N}(3.2L^2+115 L^3+350 L^4). \tag{5}
$$


## 5. Uniform estimates on the four circles

Write
$$
 Z'=e^{V+D-D'}-1,\qquad
 \xi'(z)=I'(z)/M(z)-1=\frac{\int p(x)e^{zx}Z'(x)\,dx}{M(z)}.
$$
On $|z|=r$ use $t=|\Re z|$ and $J=1/|M(z)|$. On each $G_i$ define
$$
 \epsilon=\frac{2H(1.387+d)}{N-2H},\qquad
 Q=e^{c+d}\left(M(t+b)+\frac{2b}{(1+t)^2-b^2}\right).
$$
By (3), $|D-D'|\le\epsilon$ there since $D_0(0)=\log4<1.387$. The quantity $Q$ bounds $\int p(x)e^{tx+c+d+b|x|}\,dx$: on the negative half-line use $p(-v)\le e^{-v}$ to bound the correction from replacing $bx$ by $b|x|$. Thus
$$
 |\xi'(z)|\le J(e^\epsilon Q-M(t))<\alpha. \tag{6}
$$
The second inequality is checked below. Since $r+b<1$, the integral is holomorphic in a neighborhood of the closed disk there. The maximum modulus principle gives (6) throughout the disk. Hence $f=\log(I'/M)$ on the real axis continues analytically via the series for $\log(1+\xi')$.

On $G_0$ at $r=0.9$ we also claim
$$
 N\mathbb E[\mathbf1_{G_0}|\xi'|^2]<195,\qquad
 N\mathbb E[\mathbf1_{G_0}|\xi'|^4]<27. \tag{7}
$$
For $j\ge0$ set
$$
 B_j(u)=j!\left((1-t-u)^{-1-j}+(1+t-u)^{-1-j}\right).
$$
This bounds $\int p(x)e^{tx+u|x|}|x|^j dx$ for $t+u<1$. Upper bounds for the integrals of $N\mathbb E Z^2$ and $N^2\mathbb E Z^4$ against $p(x)e^{\Re z\,x}$, respectively, are
$$
 \begin{aligned}
 C_2&=e^{11/n}\left(8.01M(t)+2.01 B_1(4/n)\right),\\
 C_4&=2.02\sum_{i=2}^4\frac{c_i}{n^{i-2}}
    \sum_{j=0}^i\binom ij4^{i-j}2^j B_j(17/n),
 \qquad (c_2,c_3,c_4)=(3.2,115,350).
 \end{aligned}
$$
For $C_2$ use (4) and $e^a-1\le a e^a$ for $a=4v/N$. For $C_4$ expand (5).

Decompose the numerator of $\xi'$ into the integral of $Z$ and the correction from $Z'-Z$. On $G_0$ the correction has modulus at most $Q(e^\epsilon-1)$. Put $P=N Q^2(e^\epsilon-1)^2$. Hölder's inequality in the integration variable bounds the $j$th absolute moment of the first term by $M(t)^{j-1}C_j/N^{j/2}$ for $j=2,4$. Combining by $(a+b)^j\le(1+u)^{j-1}(a^j+b^j/u^{j-1})$ for nonnegative $a,b$ and $u>0$ gives the following two respective bounds for (7):
$$
 1.15J^2\left(M(t)C_2+\frac{P}{0.15}\right),\qquad
 \frac{1.08^3J^4}{N}\left(M(t)^3 C_4+\frac{P^2}{0.08^3}\right).
$$
The maxima in $\epsilon$ and $P$ for fixed $t$ occur at $H=14,N=n$. Indeed $H/N$ and $H^2/N$ are maximal there and $(e^\epsilon-1)/\epsilon$ increases with $\epsilon$.

The [rational checker](tilt.py) verifies (6) and (7) using 1200, 500, 500 and 200 equal cells of $[0,r]$ on the four respective circles. On $[l,u]$ use $J$ at $l$, since
$$
 J^2=\frac{\cosh(2\pi\sqrt{r^2-t^2})-\cos(2\pi t)}{2\pi^2r^2}
$$
is nonincreasing by $\sinh y\ge y$ and $\sin y\le y$ for $y\ge0$. Use $u$ in $M(t)$ and in $e^{\epsilon+c+d}M(t+b)-M(t)$, which are nondecreasing by nonnegative Taylor coefficients. Use $l$ for the rational correction in $Q$ and the endpoint maximizing each summand of $B_j$. The checker encloses $\pi$ by Machin's arctangent identity, uses alternating series for sine and cosine with decreasing tails and geometric tail bounds for the positive series. For cosine the change of argument is covered by a Lipschitz bound. All comparisons are rational, squaring to remove $J$ in (6).

For $|\xi'|\le0.9$,
$$
 |f-\xi'|\le 0.55|\xi'|^2+1.85|\xi'|^4,
$$
by the logarithm series and $a^3/3\le a^2/24+2a^4/3$ at $a=|\xi'|$. Thus (7) yields
$$
 \sup_{|z|=0.9}\big|\mathbb E[\mathbf1_{G_0}(f-\xi')]\big|<160/N. \tag{8}
$$

## 6. The linear term via the inverse logistic transform

The linear term admits a direct real-variable bound which avoids amplification by the circle radius. By (4), Cauchy–Schwarz on $G_0^c$, and $N(e^\epsilon-1)\le3.02H$ on the first circle,
$$
 N|\mathbb E[\mathbf1_{G_0}Z']|
 \le(4H+2v)e^{(11+4v)/N}. \tag{9}
$$
Indeed the contribution from $\mathbb E Z$ is bounded after scaling by $(3.1+v)e^{(4+v)/N}$, and that from $Z'-Z$ on $G_0$ by $3.02H e^{(4+v)/N}$. Removing $G_0^c$ from $\mathbb E Z$ costs at most $1.5(3+v/3)e^{(11+4v)/(2N)}$ since $N e^{-8.35 N/n}<1.5^2$ and $\sqrt{8.01+2v}\le3+v/3$, so the coefficient of $v$ in the sum is at most $1.5$.

Since $1/M(z)=\int_{-\pi}^{\pi}e^{iuz}\,du/(2\pi)$, differentiating $h$ times inside the double integral for $\mathbb E[\mathbf1_{G_0}\xi']$ adds a factor $(x+iu)^h$. At real $|z|\le h/N$, (9) and $p(x)\le e^{-|x|}$ justify this operation. Integrate $(x^2+u^2)^{h/2}$ term by term, using the exponent $-\beta|x|$ with $\beta=1-(h+4)/N$. The result divided by $h!$ gives
$$
 h|\mathcal L\mathbb E[\mathbf1_{G_0}\xi']|
 \le \frac{2h}{N}e^{11/N}\beta^{-h-2}(4H+2(h+1))\,T_h<0.37,\qquad
 T_h=\sum_{j=0}^{h/2}\binom{h/2}{j}\frac{\pi^{2j}(h-2j)!}{(2j+1)h!}. \tag{10}
$$
For $h\ge14$, the ratio of term $j$ to its predecessor is
$$
 \frac{\pi^2(2j-1)}{2j(2j+1)(h-2j+1)}.
$$
For $j\ge3$ this is at most $\pi^2/h$ since $2j(h-2j+1)\ge h$. Keeping the first two ratios separately gives $T_h<1.19$. For $2\le h<14$ the checker evaluates the bound directly. Bernoulli's inequality gives $\beta^{-h-2}<1.04$ for all admissible $h,N$. For $h\ge14$ the remaining upper bound is maximal at $h=14,N=n$ by $N\ge 2^{h-1}$.


## 7. The remaining events and conclusion

The $G_i$ are nested. On $G_i\setminus G_{i-1}$ for $i=1,2,3$ the respective bounds for $|f|$ on the indicated disks are $3,5,5$ by $-\log(1-\alpha)$. For these event-restricted functions and the one in (8), the analytic continuation on the disk is bounded and can be averaged. A bound $B$ on its average on the circle contributes at most $h B(r-h/N)^{-h}$ to $h|\mathcal L|$, by Cauchy's estimate and the uniform-sum representation of $\mathcal L$.

On the last exceptional event we use a real derivative estimate uniform as $\eta\downarrow0$. For real $|z|\le h/N<1/6$ and $j\ge1$,
$$
 \left|\frac{\partial_z^j I'(z)}{j!I'(z)}\right|
 \le 3^{j+1}\exp(2+2C+D'(0)).
$$
Indeed the numerator is bounded by integrating $|x|^j e^{C-|x|/3}$ on the line. In the denominator use $[-1,1]$ and the lower integrand bound $e^{-C-2-D'(0)}$. With $T=3e^{2+2C+D'(0)}$, the degree $h$ coefficient of the logarithm about $z$ is bounded by
$$
 3^h\sum_{j=1}^h\binom{h-1}{j-1}T^j/j
 \le [3(1+T)]^h\le70^h e^{2hC+hD'(0)}.
$$
The Brownian maximum bound at slope $1/2$ gives $\|e^{2hC}\|_8\le(1+64h/(N/2-16h))^{1/8}<1.05$. By (3) and the exponential law,
$$
 \|e^{hD'(0)}\|_8\le(1-16h/(N-2H))^{-(N-1)/8}\le e^{2.07h}.
$$
These two variables are independent. Thus the eighth norm of the normalized derivative of $\log I'$ is bounded by $590^h$. That of $\log M$ is at most $3$ by (12) below. Hölder's inequality and the derivative representation give
$$
 h\big|\mathbb E[\mathbf1_{G_3^c}\mathcal L f]\big|\le h\,600^h e^{-129(7/8)N/n}.
$$

Combining (8), (10) and the exceptional events gives
$$
\begin{aligned}
 h|\mathcal L\mathbb E f|
 &<0.37+\frac{160h}{N(0.9-h/N)^h}
       +\frac{3h e^{-8.35N/n}}{(0.84-h/N)^h}\\
 &\quad+\frac{5h e^{-19N/n}}{(0.62-h/N)^h}
       +\frac{5h e^{-49N/n}}{(0.16-h/N)^h}
       +h\,600^h e^{-129(7/8)N/n}<\frac74. \tag{11}
\end{aligned}
$$
Each term after $0.37$ decreases with $N$ for fixed $h$, and at $N=n$ increases up to $h=14$. For $h\ge14$ increase $h$ by one and double $N=2^{h-1}$. The ratios are bounded by $(1+1/14)/(2(0.9-14/n))$, by $(1+1/14)e^{-w}/(r-14/n)$ for the three intermediate terms and by $(1+1/14)600 e^{-129(7/8)}$ for the last. All are below one. At $h=14,N=n$ the checker bounds the last five terms by $1.24,0.12,0.001,10^{-6},10^{-6}$ respectively.

Finally Euler's sine product gives on the real interval $|z|\le hs$
$$
 \frac{(\log M)^{(h)}(z)}{(h-1)!}
 =\sum_{j=1}^\infty\big((j-z)^{-h}+(j+z)^{-h}\big)
 \in [2\zeta(h),\,2\zeta(h)(1-hs)^{-h}]. \tag{12}
$$
The lower bound is convexity and the upper bound uses $j-|z|\ge j(1-hs)$. Averaging in the uniform-sum formula and using (11) in both bounds of (2) proves (1).

The first bound in (10), together with the five nonconstant terms of (11), gives the explicit size-dependent error in place of $7/4$. In particular, uniformly over all these backgrounds, copy counts and scales,
$$
 A=2\zeta(h)+O\left(\frac{H^2}{N\,0.9^h}\right),\qquad H=\max(14,h).
$$
Indeed $h\le1+\log_2 N$, so all exponentially small terms satisfy this estimate, and $(1-hs)^{-h}=1+O(h^2/N)$. The sign of the alternating comparison is therefore uniform already at finite size, and $A\to2$ uniformly as the even row number tends to infinity.

## Reproduction

Use Python 3.10 or later with assertions enabled.
~~~sh
python3 -B tilt.py | diff -u tilt.txt -
~~~
