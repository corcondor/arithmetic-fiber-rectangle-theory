# An explicit dimension-uniform sign bound from a Brownian mixture

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. Unrefereed. The random field below is an integration device.

Write $h$ for an even integer at least 4 and $N$ for the block size. Make a charge list $q_E$ using $h-2j$ with multiplicity $\binom hj$ for **even** $j$ and fill to size $N$ with zeros. Define $q_O$ by taking **odd** $j$ instead. Write $F(q)$ for the average over all labelled orders of

$$
\prod_{j=1}^{N-1}\frac{j(N-j)}{j(N-j)+S_j},\qquad
S_j=\sum_{i=1}^j q_{\pi(i)}.
$$

This note proves the following quantitative bound.

$$
\boxed{ N\ge\max(32768,2^{h-1})\quad\Longrightarrow\quad
\log\frac{F(q_E)}{F(q_O)}>\frac{2^h (h-1)!}{8N^h}.} \tag{1}
$$

In particular every admissible size for $h\ge16$ is covered. Multiplication by the balanced row spin vector reverses the column parity precisely when $h/2$ is odd. Thus the sign in (1) yields the desired sign $(-1)^{h/2}$ in the table convention, since the normalization of the splitting coefficient within a pair is common and positive.

Exact rational checks on the numerical constants are in [tail.py](tail.py), with [output](tail.txt). They concern inequalities on compact intervals and fixed numbers. No sampling of the Brownian paths is used.

## 1. Jensen reduces a high cancellation to a single logarithm

Take labelled positions $X=(X_1,\dots,X_N)$ on the hyperplane $\sum_i X_i=0$, with probability density proportional to

$$
\exp\left(-\frac1N\sum_{i<j}|X_i-X_j|\right).
$$

Let $X_{(j)}$ denote decreasing order. The random permutation of labels is uniform and independent of the spacings $X_{(j)}-X_{(j+1)}=N E_j/[j(N-j)]$, where the $E_j$ are independent exponentials of mean one. This follows by summing the distances across each cut and a linear change of variables. For $\sum_iq_i=0$ the moment of $\exp(\sum_i q_i X_i/N)$ equals $F(q)$ by integration and reversal of the order. All moments used here are finite since $|S_j|/[j(N-j)]\le2h/N$.

Independently let $B(x)$ be two-sided Brownian motion starting at zero, with variance $2|x|/N$. Put

$$
D(x)=N^{-1}\sum_i|x-X_i|,\quad
I(z)=\int_{\mathbb R}\exp(B(x)-D(x)+zx)\,dx .
$$

Tilt the position law by $\exp(\sum_i(q_O)_i X_i/N)/F(q_O)$, leaving the fresh Brownian motion independent. Use $\mathbb E_O$ for this tilted expectation, and $\mathbb E$ for the original one. For real arguments near zero put

$$
\mathcal D f=\sum_{j=0}^h(-1)^j\binom hj f((h-2j)/N).
$$

Then

$$
\log\frac{F(q_E)}{F(q_O)}\ \ge\ \mathbb E_O\,\mathcal D\log I. \tag{2}
$$

To prove this, first work on $[-L,L]$ and form $I_L^0(z)=\int_{-L}^L e^{B(x)-|x|+zx}\,dx$. The covariance of $B(x),B(y)$ is $(|x|+|y|-|x-y|)/N$. Consequently $\mathbb E\prod_i I_L^0(q_i/N)$ integrates the uncentered position density on the box with weight $\exp(\sum_iq_ix_i/N)$. The logarithm of the ratio of these integral expressions is bounded below by the mean of $\mathcal D\log I_L^0$ under the product tilt for $q_O$, by Jensen. Given the uncentered positions $x_i$, completing the square for finite Gaussian vectors shifts the field by $\sum_i\operatorname{Cov}(B(x),B(x_i))$. This determines its law on continuous paths. Write $x_i=X_i+c$ with $c$ the center of mass. Translate by $c$ and subtract the field value there. The remaining random increments have the two-sided Brownian law, and the shifted integral is precisely $I(z)$ restricted to $[-L-c,L-c]$, up to a common factor times $e^{cz}$. Both the constant and the linear term in its logarithm cancel in $\mathcal D$.

Divide the configuration integrals by $2L$ and write $c=Lv$, $|v|\le1$. The indicator that all positions lie in the box tends to one for $|v|<1$. In the box the translated interval contains zero and at least one of $[0,1],[-1,0]$ for $L\ge1$. On it use $|x|\le D(x)\le |x|+N^{-1}\sum_i |X_i|$ and $|B(x)|\le A+|x|/2$ with $A=\sup_x(|B(x)|-|x|/2)$. These inequalities bound the absolute log integral by $4+A+N^{-1}\sum_i |X_i|$ at all real arguments used. This variable is integrable even after tilting, by exponential tails as quantified below. Dominated convergence proves (2).

## 2. Reference profile and control of the tilt

The moment generating function of a uniform position label is

$$
M_N(z)=\prod_{j=1}^{N-1}(1-z^2/j^2)^{-1}.
$$

Indeed for rank $j$ the position is $\sum_{i\ge j} E_i/i-\sum_{i< j} E_i/(N-i)$. After multiplying the rank average by $1/M_N(z)$ it becomes $N^{-1}$ times the coefficient of $w^{N-1}$ in $(1-w)^{-1+z}(1-w)^{-1-z}$. The limiting profile is the standard logistic density

$$
p(x)=\frac1{4\cosh^2(x/2)}=e^{-D_0(x)},\qquad
M(z)=\int p(x)e^{zx}dx=\frac{\pi z}{\sin\pi z}.
$$

The formula follows by the beta integral. Also $D_0(x)=\mathbb E|x-Y|$ for a logistic $Y$, by differentiation and the asymptote at positive infinity.

For permutation-invariant quantities the tilt is equivalent to weighting by $H/\mathbb E H$, where $H$ is the permutation average of $e^L$, $L=\sum_i q_iX_i/N$ for $q=q_O$. Both charge lists satisfy $\sum q_i^2=h2^{h-1}\le hN$, by the binomial theorem and $h\ge4$. Opposite charges pair, so $H$ also averages $\cosh L$ and $\mathbb E H\ge1$. We will use

$$
\operatorname{Var}H\le\frac{3h}{2N},\qquad \|H\|_4\le2. \tag{3}
$$

Conditional on the label order, $L=\sum y_j E_j$ with $y_j=S_j/[j(N-j)]$. At $s=6$, $|sy_j|\le12h/N$. Taking logarithms and bounding all powers beyond the linear term gives

$$
\mathbb E[e^{sL}\mid \pi]\le
\exp\left(s\sum_j y_j+\frac{s^2\sum_j y_j^2}{2(1-12h/N)}\right).
$$

Writing $a_i=\mathbb E X_{(i)}/N$ gives $\sum y_j=\sum_i a_iq_{\pi(i)}$ and $\sum a_i^2\le\mathbb E X_1^2/N< \pi^2/(3N)$. By Cauchy applied on the smaller side of each cut,

$$
\sum y_j^2\le\sum_i w_i q_{\pi(i)}^2,\qquad
\sum_i w_i=\sum_{j=1}^{N-1}\max(j,N-j)^{-2}\le 2/N+2/N^2 .
$$

Indeed a cut gives each label on the smaller side weight $1/(\min(j,N-j)\max(j,N-j)^2)$. For even $N=2m$, bound the sum by $2\int_m^N x^{-2}dx-2/N^2+1/m^2$. For odd $N=2m+1$ midpoint convexity gives the upper bound $2\int_{N/2}^{N-1/2}x^{-2}dx<2/N$.

Condition on the slots taken by each predetermined opposite pair and average its two orientations. By $\cosh t\le e^{t^2/2}$ and $(a_i-a_j)^2\le2(a_i^2+a_j^2)$ this bounds the linear exponential by $\exp(s^2\sum_i a_i^2q_{\pi(i)}^2)$. Combining the two bounds, the weights multiplying $s^2 q_{\pi(i)}^2$ are nonnegative with total at most $4.4/N$, since $h/N\le16/32768$. Convexity of the exponential in the weighted average, followed by its secant in $q^2\in[0,h^2]$, yields

$$
\mathbb E e^{6L}-1\le \frac{\exp(36\cdot4.4 h^2/N)-1}{h}.
$$

Here $h^2/N\le1/128$. This proves the fourth moment bound by Jensen and symmetry. For the variance, use

$$
\operatorname{Var} H\le\mathbb E(H-1)^2\le\mathbb E(\cosh L-1)^2
\le\frac6{6^4}\mathbb E(\cosh(6L)-1).
$$

The last inequality follows termwise since $(2^{2k-1}-2)/6^{2k}$ is largest at $k=2$ for $k\ge2$. Using the secant in $h^2/N$ proves (3).

## 3. Fluctuations of the random potential

For $1\le k< N$ put $Y_k=N^{-1}\sum_{i\le k} X_{(i)}$ and $Y_0=Y_N=0$. Then

$$
Y_k=\sum_{j=1}^{N-1} b_{kj} E_j,\quad
b_{kj}=\begin{cases}
(N-k)/(N(N-j))&j\le k,\\
k/(Nj)&j>k.
\end{cases}
$$

The largest weight is $1/N$ and $\sum_j b_{kj}^2\le1/(2N)+1/N^2$. For the latter bound, integrate the increasing branch squared to $k/N$ and the decreasing branch squared thereafter, excluding the peak and adding it separately. The two integrals together, after scaling, equal $2k(N-k)/N^3$.

Let $\mathcal H(t)=-t\log t-(1-t)\log(1-t)$ and $Y(t)$ interpolate the $Y_k$ linearly at $k/N$. Then

$$
D(x)=x+2\sup_{0\le t\le1}(Y(t)-tx),\qquad
D_0(x)=x+2\sup_{0\le t\le1}(\mathcal H(t)-tx).
$$

The first equality follows by summing $(X_i-x)_+$ and the second by maximization. The mean $\mathbb E Y_k$ differs from $\mathcal H(k/N)$ by at most $1/N$: the latter is the integral over $u\in[0,1]$ of the unimodal function equal to $(1-t)/(1-u)$ on $u\le t$ and $t/u$ on $u\ge t$, $t=k/N$. The sum takes inner mesh points. With right rectangles the increasing part overestimates by at most $t/N$. The decreasing part underestimates by at most $(1-t)/N$, with a further $t/N$ lost on removing the right endpoint. Interpolating the entropy adds at most $1/N$: for each term $-t\log t$ or its reflection the endpoint-cell error is at most $1/(eN)$, elsewhere the second derivative bound gives $1/(8N)$. Thus

$$
\|D-D_0\|_\infty\le 2\max_k|Y_k-\mathbb E Y_k|+4/N.
$$

Each centered $2Y_k$ has exponential moment bounded at real $|s|< N/2$ by
$\exp(s^2(2+4/N)/(2N(1-2|s|/N)))$ using its weights and the exponential law. Chernoff's inequality in the two directions with $x=d-4/N>0$ and $|s|=Nx/(2+4/N+2x)$ gives

$$
\Pr(\|D-D_0\|_\infty>d)\le
2N\exp\left(-\frac{N x^2}{2(2+4/N+2x)}\right).
$$

The exponential martingale for a Brownian motion of variance rate $2/N$, with exponent parameter $Nb$, gives $\Pr(\sup_x(|B(x)|-b|x|)>c)\le4e^{-Nbc}$ by considering two signs and two half-lines. In particular for the following events, defined by both inequalities $\|D-D_0\|_\infty\le d$ and $|B(x)|\le c+b|x|$ everywhere, we get

| event | $d$ | $c$ | $b$ | complement probability |
|---|---:|---:|---:|---:|
| $G$ | 0.085 | 0.10 | 0.016 | $\le e^{-0.0013N}$ |
| $U$ | 0.25 | 0.18 | 0.08 | $\le e^{-0.012N}$ |

For the constants in the table the [checker](tail.py) bounds the two terms separately by half the desired bound at $N_0=32768$. The rates improve with $N$ and $Ne^{-aN}$ decreases once $aN>1$.

We also need a pointwise estimate under the original probability. The bias $m(x)=D_0(x)-\mathbb E D(x)$ satisfies $0\le m(x)\le1/(N-1)$. Indeed $M/M_N$ is the moment generating function of an independent sum of centered Laplace variables of scales $1/j$, $j\ge N$, by Euler's sine product (the independent sum converges in mean square, and the moment products are bounded near zero). Its variance is $2\sum_{j\ge N}j^{-2}\le 2/(N-1)$. Convolving the law of $X_1$ with this sum gives the logistic law. The density of $X_1$ is at most $1/2$ by the first Laplace factor in $M_N$. Therefore $\mathbb E|x-X_1|$ has second derivative between 0 and 1, proving the bias claim by Taylor's formula.

At fixed $x$ the supremum representation makes $D(x)$ a nondecreasing $2/N$-Lipschitz function of each $E_j$ separately. Reveal the independent variables one at a time and telescope conditional means. Each conditional martingale difference is a centered nondecreasing $2/N$-Lipschitz function of one mean-one exponential, so is dominated in convex order by $2(E_j-1)/N$. To see this, the difference of the centered function and the centered line is nonincreasing with mean zero. At any crossing, subtract a supporting affine function of the convex test at the common value. On both sides, the line lies farther from that value on the same side. This proves the comparison, including the trivial case of identical functions. Iterating the conditional exponential bounds and including the independent Brownian term gives, for $V(x)=B(x)+D_0(x)-D(x)$ and $s=1,2$,

$$
1\le\mathbb E e^{sV(x)}
\le\exp\left(\frac{s}{N-1}+\frac{2s^2}{N-2s}+\frac{s^2|x|}{N}\right). \tag{4}
$$

## 4. Two zero-free disks on high-probability events

Write $\xi(z)=I(z)/M(z)-1$. On a circle of radius $r$ put $t=|\Re z|$, $J_r(t)=1/|M(z)|$. For $0\le k<1-t$ use

$$
A(t,k,m)=e^m\left(M(t+k)+\frac{2k}{(1+t)^2-k^2}\right)-M(t).
$$

This bounds $\int p(x)e^{tx}(e^{m+k|x|}-1)dx$ from above. On the negative half-line use $p(-x)\le e^{-x}$ for $x\ge0$ to bound the difference from the shift by $kx$ on the whole line. Thus on either event of Section 3

$$
|\xi(z)|\le J_r(t) A(t,b,c+d).
$$

Using (4), and Cauchy–Schwarz in the integration variable with weight $p(x)e^{\Re z\,x}$ for the second moment, we obtain

$$
\begin{aligned}
|\mathbb E\xi(z)|&\le J_r(t) A(t,1/N,1/(N-1)+2/(N-2)),\\
\mathbb E|\xi(z)|^2&\le J_r(t)^2 M(t) A(t,4/N,2/(N-1)+8/(N-4)).
\end{aligned} \tag{5}
$$

Indeed $\mathbb E(e^V-1)^2\le\mathbb E e^{2V}-1$. These integrals converge since $r+4/N<1$ at both radii.

The resulting bounds are

$$
\begin{array}{c|c|c}
&r& |\xi|\text{ on the circle}\\ \hline
G&0.9&<0.9\\
U&0.25&<0.9
\end{array}
\qquad
|z|=0.9:\quad |\mathbb E\xi|<26/N,\quad
\mathbb E|\xi|^2<250/N .
$$

The last two bounds hold under the unconditioned law. Here are details of the finite rational certificate. The bounds in (5) multiplied by $N$ are largest at $N=N_0$ by nonnegative Taylor coefficients in $1/N$ before multiplying by $N$, with zero constant term. Split $[0,r]$ into 900 equal cells at radius 0.9 and 300 cells at radius 0.25. On $[l,u]$ use $J_r(l)$, since

$$
J_r(t)^2=\frac{\cosh(2\pi\sqrt{r^2-t^2})-\cos(2\pi t)}{2\pi^2r^2}
$$

is nonincreasing by $\sinh v\ge v$ and $\sin v\le v$ for $v\ge0$. In $A$ use $u$ in $e^m M(t+k)-M(t)$ (nondecreasing by the positive Taylor coefficients) and $l$ in the rational correction. Bound the remaining $M(t)$ by $M(u)$. The script encloses $\pi$ by Machin's arctangent identity, uses alternating series for sine and cosine (the tails decrease), and geometric tail bounds for the positive series. For cosine it corrects a change of argument by its Lipschitz bound. All comparisons are rational, squaring to remove $J_r$.

On the indicated events analyticity and the maximum modulus principle now give $|\xi|<0.9$ throughout the disk, so the real-axis logarithm $f=\log(I/M)$ continues analytically there via the series for $\log(1+\xi)$. We have

$$
|f|\le 2.56|\xi|,\qquad |f-\xi|\le1.74|\xi|^2,\qquad |f|<2.4.
$$

The assertions use $\log 10<2.304$. On $|z|=0.9$, with $\mathbf 1_G f$ defined as zero outside $G$,

$$
|\mathbb E_O[\mathbf 1_G f]|
\le\frac{26+1+1.74\cdot250+2.56\sqrt{(3h/2)250}}N
\le\frac{662\max(1,h/16)}N . \tag{6}
$$

Indeed, $|\mathbb E[\mathbf 1_{G^c}\xi]|\le\sqrt{250e^{-0.0013N}/N}\le1/N$. The last term in the numerator bounds the change under the tilt by (3), since $\mathbf{1}_G f$ is invariant under relabelling the positions. On $|z|=0.25$ Hölder's inequality gives

$$
|\mathbb E_O[\mathbf{1}_{U\setminus G} f]|\le 4.8e^{-0.000975N}. \tag{7}
$$

Finally on the real interval $|z|\le h/N$, $|f(z)|\le 4+A+N^{-1}\sum |X_i|$ using the integral bounds from Section 1 and $1\le M(z)\le2$. The right side has fourth norm at most 10: $\|A\|_4\le1$ follows from the Brownian tail with slope $1/2$, and $\|X_i\|_4\le(7\pi^4/15)^{1/4}<3$ by comparison with the fourth moment from $M$. Thus

$$
|\mathbb E_O[\mathbf{1}_{U^c} f(z)]|\le20e^{-0.006N} . \tag{8}
$$

## 5. The sign

Write $\mathcal L=N^h\mathcal D/(2^h h!)$. The normalized central difference $\mathcal L f$ equals the mean of $f^{(h)}(z)/h!$ with $z$ the sum of $h$ independent uniforms on $[-1/N,1/N]$, by repeated integration. Since

$$
\log M(z)=\sum_{k\ge1}\frac{\zeta(2k)}k z^{2k},
$$

the reference satisfies $\mathcal L\log M\ge2\zeta(h)/h>2/h$. This is the only lower bound needed on the main term.

The bounded event-restricted analytic functions in (6) and (7) can be averaged and differentiated under the integral. Cauchy's estimate gives multiplier at most $(r-h/N)^{-h}\le1.04 r^{-h}$ in bounding $\mathcal L$ from either circle. Indeed for $r\ge1/4$, Bernoulli's inequality gives $(1-h/(Nr))^h\ge1-4h^2/N\ge1-4/128$. Use the sum of absolute weights $N^h/h!$ in (8) and discard $1/h!$. Thus $h|\mathcal L\mathbb E_O f|$ is at most

$$
1.04\,h\,0.9^{-h}\frac{662\max(1,h/16)}N
+1.04\cdot4.8\,h\,4^h e^{-0.000975N}
+20h N^h e^{-0.006N}. \tag{9}
$$

Each term attains its maximum in the admissible range at $h=16,N=32768$. They decrease with $N$ for fixed $h$ (use $h/N<0.006$), and for $h\le16$ the resulting values at $N=32768$ increase with $h$. For $h\ge16$ increase $h$ by one and double $N=2^{h-1}$. The first ratio is $(1+1/h)^2/1.8<1$. The second is $4(1+1/h)e^{-0.000975N}<1$. The last is $(1+1/h)2^{2h}e^{-0.006N}<1$, since $0.006\cdot2^{h-1}>2h+1$ from $h=16$ onward. At the maximum, [the certificate](tail.txt) bounds the three terms by $1.82,0.005,10^{-8}$, with sum below $15/8$. Consequently

$$
\mathcal L\mathbb E_O\log I>\frac{2-15/8}{h}=\frac1{8h}.
$$

By (2) this proves (1).

## Reproduction

Run with Python 3.10 or newer and assertions enabled.
~~~sh
python3 -B tail.py | diff -u tail.txt -
~~~
