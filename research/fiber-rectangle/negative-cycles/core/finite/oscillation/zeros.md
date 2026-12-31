# Checking the interpolation proof and resolving one source of error terms

Yuta Shibahara's single-bracket project. AI-assisted mathematical audit and additional derivations. Unrefereed.

The first section audits pages 7–9 of *Long intervals of one sign for a single iterated Ihara bracket*. Sections 2–5 prove two additional statements. The factor that corrects the interpolating determinant at the integer samples has rational asymptotic coefficients to all orders, with an exponentially accurate truncation. Derivatives of the normalized interpolation at an integer admit convergent expansions with explicit zeta terms. Neither result decides whether the dominant actions are the certified conjugate pair or whether a positive integer is an exact zero.

## 1. Audit of the analytic interpolation

The sources used here are [Part IX](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/ninth/borel.md), [Part XVI, §1](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/sixteenth/norms.md) and [Part XVII, §§1–3](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/seventeenth/spectrum.md). The audit assumes the upper estimate for $F$ on page 3 and the lower bound for one sample on each multiplicative scale on page 6.

### Page 7. Normalization and the vertical bound

The upper Hessenberg matrix of Part XVI has superdiagonal one before multiplying by the column factors $(s-j)/(2j^2(j+1))$. Thus every principal minor factors at gaps in its index set by block lower triangularity. The submatrix for a run $[i,i+\ell-1]$ comes from deleting the first row and last column of the inverse unit lower triangular block on $[i,i+\ell]$. Its determinant is $(-1)^\ell$ times the bottom left entry of that original block by the cofactor formula. The sign cancels the determinant expansion sign. The resulting run coefficients are exactly $2[x^{\ell+1}]B/(\ell+2)$ and $[x^{\ell+3}]W^3$, respectively for $i=1$ and $i>1$.

After extraction of $\prod_{j=i}^{i+\ell-1}|1-s/j|$, the denominator is
$$
2^\ell(\ell!)^2 \binom{i+\ell-1}{\ell}\binom{i+\ell}{\ell}.
$$
Part XVII (2) with $\binom{2\ell}{\ell}/4^\ell\ll(\ell+1)^{-1/2}$ gives the initial bound $O((\ell+1)^{3/2})$. For $i\ge2$ the coarser estimate using the ratio at most one gives the summable majorant
$$
 V_{i,\ell}=\frac{72(\ell+1)}{\binom{i+\ell-1}{\ell}\binom{i+\ell}{\ell}}.
$$
For $s=x+\mathrm i y,\ x\ge5$, the shift in the paper is valid since $|1-u|\le\max(1,u)$ for $u\ge0$. The product of the maxima over selected sites costs at most $e^{x-5}$ since precisely the indices with $1\le j-5<x-5$ can contribute. Euler's product gives the square root bound $[\sinh(\pi |y|)/(\pi |y|)]^{1/2}\le e^{\pi |y|/2}$ with the continuous value at zero. An initial run of length at least five has saving $\prod_{j=6}^{\ell}(1-5/j)=\binom{\ell}{5}^{-1}$. These bounds apply once to all selected sites together, before summing over runs.

At $s=m$, the zero column separates the finite determinant and shifted tail $T(m)$, giving $\mathcal D(m,1)=R_m T(m)$. The normalization $a_m=w(m)R_m$ follows by duplication of the gamma function. The quotient $d(s)=w(s)\mathcal D(s,1)/T(s)$ is holomorphic on a sufficiently far right half-plane by the tail estimate below. Stirling's formula is uniform there because $|\arg s|\le\pi/2$.

### Page 8. Inversion and the contour

Choose $k<\sigma_-<\sigma_0<\sigma_+<k+1$ in that half-plane. The factor $1/\sin(\pi s)$ gives exponential decay on each vertical line after applying the page 7 bound. For $r<e^{-1}$ the rightward shift along half-integer lines has vanishing remainder, as the exponential factor in the real direction is $(er)^{\Re s}$. The resulting rectangle has clockwise orientation for an upward starting line, accounting for the minus sign in the paper. The integrals continue along $r>0$ by local absolute convergence in $|\arg r|<\pi/2$ and continuation of $F(-r)$.

For $H(r)=F(-r)-P_k(-r)$, we have $H=O(r^{\sigma_-})$ at infinity and $H=O(r^{k+1})$ at zero. Thus $e^{-\sigma v}H(e^v)$ is integrable for $\sigma_-<\sigma<\sigma_+$. Its inverse Fourier integral also has integrable data. This justifies the Mellin inversion with exactly the sign on page 8. On the negative slit, shrink the integral for $F-P_k$ with arguments $-\pi$ below and $\pi$ above. The inner circle costs $O(\varepsilon^{k+1-\Re s})$. The remaining factor is $-\sin(\pi s)/\pi$. For each $z^j$ in $P_k$, the contour integral divided by $2\pi\mathrm i$ (with the kernel $z^{-s-1}$) is
$$
 R^{j-s}\frac{\sin(\pi(j-s))}{\pi(j-s)}
 =\frac{\sin(\pi s)}{\pi}\int_R^\infty(-r)^j r^{-s-1}\,dr.
$$
This verifies polynomial cancellation and the continuation in $s$. The contour deformation stays inside $|\arg(1-z)|<2\pi/3$ away from the negative slit. On the straight parts $|\arg(z-1)|=\pi-\varphi$, so the integral representation of $\log z$ used on page 8 stays in this convex cone. Hence $|z^{-s}|\le1$ there. The small arc and cutoff at $|s|^{-2/3}$ yield $e^{O(|s|^{1/3})}$ and both outer terms decay exponentially for the prescribed $R$. The strict cone condition $\theta<\pi/6$ is essential to this argument.

### Page 9. Zero count and sample sizes

Take the conformal image of a fixed compact real interval and the compact sector inside a disk $|\zeta|\le r<R<1$. All removed zeros lie in $|\zeta|\le R$. Dividing a bounded function by finitely many of its Blaschke factors preserves its upper bound by the maximum principle on radii tending to one. The value at the distinguished point then bounds the number of removed zeros by $O(M)$ for $M=N^{1/3}$. For the shifted functions, use $e^{-DM}-e^{-tM}\ge e^{-DM}/2$ when $t>D+1$ and $N$ is large. Harnack's inequality for the logarithm of the remaining zero-free factor gives the lower bound on $|\zeta|\le r$.

The conformal map is bi-Lipschitz on each compact subset involved here. Indeed its divided difference is continuous and nonvanishing on the compact product including the diagonal. The grid argument works even when several zeros have the same nearest sample. A disk around a removed zero containing $j$ surviving samples also contains its deleted nearest point, so it spans at least $j$ original grid steps in the sense of the divided-difference bound. For $q$ surviving small samples, each of the $O(M)$ factors has product at least $(c/N)^q q!$. Hence $t\le C+C\log(N/q)$ from $|a_m|<e^{-tM}$. Transferring this to $R_m$ changes $t$ by at most a fixed constant. To count points at a weak inequality $|a_m|\le e^{-tM}$ one may apply the strict estimate at $t-1$. The two shifted zero counts then partition the strict good set into $O(M)$ intervals. These arguments verify the claimed count and long intervals, conditional only on the stated inputs from pages 3 and 6 and Parts IX, XVI and XVII.

## 2. The shifted tail and its precision

For $\Re s$ sufficiently large put
$$
 q_j(s)=\frac{j}{2(s+j)^2(s+j+1)},\qquad
 b_\ell=[x^{\ell+3}]W^3,\qquad A_j=[x^j](x/W)^3.
$$
Here $b_\ell$ denotes the **noninitial run** coefficient, independently of the notation for $B$ in Part XVII. Use $A_j=0$ for $j<0$. Define the shifted tail by
$$
 T(s,t)=\sum_{J\subset\mathbb N_{>0},\ |J|<\infty}
 \prod_{I\ \mathrm{maximal\ run\ in}\ J}
 \left(b_{|I|}\prod_{j\in I}(-t q_j(s))\right),\qquad T(s)=T(s,1).
$$
For $i=\lfloor\Re s\rfloor+j$ we have $|q_j(s)|\le 1/(2i(i+1))$. Thus a run of length $\ell$ starting at $j$ has absolute weight at most $V_{i,\ell}$ when $|t|\le1$. In particular $T(s,t)=1+O(1/\Re s)$ uniformly on this closed disk by summability and the singleton bound, also proved quantitatively below. For sufficiently large $\Re s$ this specifies the logarithm by its germ at $t=0$. At every sufficiently large integer $m$,
$$
 \mathcal D(m,t)=\frac{L_m(t)}{L_m(0)}T(m,t),\qquad |t|\le1 .
$$

**Theorem.** Put $S=|s|$ and fix $\delta>0$ with $\Re s\ge\delta S$. There are absolute rational coefficients $\beta_j$, and constants $C,\eta>0$ depending on $\delta$, such that for all sufficiently large $S$ and $1\le N\le\eta S$,
$$
 \left|\log T(s)-\sum_{j=1}^{N-1}\frac{\beta_j}{s^j}\right|
 \le (CN/S)^N .
$$
In particular, for $N=\lfloor\eta' S\rfloor$ with a sufficiently small fixed $\eta'>0$,
$$
 T(s)=\exp\left(\sum_{j=1}^{N-1}\beta_j s^{-j}\right)\big(1+O(e^{-cS})\big),\qquad c>0.
$$
This multiplicative estimate also applies to the reciprocal with the exponent negated. All fixed-order coefficients of the expansion of $T$ itself are rational by formal exponentiation.

The first terms, with $h=1/s$, are
$$
\begin{aligned}
 \log T(s)&=\tfrac34h-\tfrac14h^2+\tfrac{13}{80}h^3-\tfrac9{80}h^4
 +\tfrac{89}{1120}h^5-\tfrac5{96}h^6+O(h^7),\\
 T(s)&=1+\tfrac34 h+\tfrac1{32}h^2+\tfrac{29}{640}h^3
 -\tfrac{169}{10240}h^4+\tfrac{459}{57344}h^5+\tfrac{14859}{11468800}h^6+O(h^7).
\end{aligned}
$$
The [exact rational check](tail_coefficients.py) implements the following proof through degree six, using only the standard Python library. It computes no sample of $L_m$.

## 3. Removing long runs and truncating the logarithm

Let $U_\ell$ be the total absolute weight of all runs of length $\ell$ at $t=1$. From $\binom{i+\ell-1}{\ell}\ge i^\ell/\ell!$ and summing $i^{-2\ell}$ from $\lfloor\Re s\rfloor+1$ to infinity,
$$
 U_\ell\le C_0^\ell(\ell!)^2S^{1-2\ell}.
$$
This bound is useful through $\ell\asymp S$ with a sufficiently small constant. For arbitrary larger lengths use the exact majorant ratio, for $i\ge2$,
$$
 \frac{V_{i,\ell+1}}{V_{i,\ell}}
 =\frac{(\ell+1)(\ell+2)}{(i+\ell)(i+\ell+1)}
 \le \frac{\ell+1}{\ell+3}.
$$
Consequently $\sum_{\ell\ge N}V_{i,\ell}\le (N+2)V_{i,N}$ by telescoping, and
$$
 \sum_{\ell\ge N}U_\ell\le C_1^N(N!)^2 S^{1-2N}.
$$
In particular $N=1$ gives total weight $O(1/S)$, valid also with $S$ replaced by $\Re s$ without the sector restriction.

Delete all runs of length at least $N$ to form $T_{<N}(s,t)$. At $t=1$ the absolute error is at most the preceding bound times $\exp(\sum U_\ell)$, by marking one deleted run. The same order of error holds for the logarithms near one. This is $O((C_2 N/S)^N)$ for $1\le N\le \eta S$ upon decreasing $\eta$, since $S(N/S)^{2N}=N(N/S)^{N-1}(N/S)^N$.

For a small fixed $\epsilon>0$ take $R=\epsilon S/N\ge2$. On $|t|\le R$,
$$
 \sum_{1\le\ell<N}U_\ell R^\ell
 \le \sum_{1\le\ell<N}\frac{C_0\epsilon\ell^2}{N}
       \left(C_0\epsilon N/S\right)^{\ell-1}.
$$
This is as small as desired uniformly, so $T_{<N}$ remains close to one and its logarithm is bounded. Cauchy's inequality gives an $O(R^{-N})$ bound on the logarithm's Taylor tail at $t=1$. Orders below $N$ are unchanged by deletion. Therefore
$$
 \log T(s)=\sum_{1\le n<N}[t^n]\log T(s,t)+O((C_3N/S)^N).
 \tag{1}
$$
The enlarged $t$ disk is used only for the truncated runs. This avoids extending the full series beyond its established domain.

## 4. Walks and Euler–Maclaurin summation

The cofactor identity of §1 without the first-column correction realizes a finite truncation of $T(s,t)$ as $\det(I+t H)$, with $H_{ij}=A_{i+1-j}q_j(s)$. For fixed trace order $n$ let $\mathbf d=(d_1,\ldots,d_n)$ denote a cyclic array with distinguished starting position, minimum zero and increments $p_r=d_r+1-d_{r+1}\ge0$ where $d_{n+1}=d_1$. All $d_r\le n-1$. Passing to the limit in each trace gives
$$
 [t^n]\log T(s,t)
 =\frac{(-1)^{n+1}}n
 \sum_{\mathbf d}\left(\prod_{r=1}^n A_{p_r}\right)
 \sum_{j\ge1}\prod_{r=1}^n q_{j+d_r}(s).
 \tag{2}
$$
Indeed the minimum $j$ runs freely and the summand is $O_n(j^{-2n})$ for large $j$ at fixed $s$. There are at most $\binom{2n-1}{n-1}\le4^n$ shapes, since $p_r$ sum to $n$ and determine the array up to translation. The Part IX bound on $[x^j]W/x$ implies $|A_j|\le C^j(j!)^2$ by the binomial expansion of an inverse cube. For each ordered composition of $j$ the product of factorials of its parts is at most $j!$, and the number of compositions and binomial weights grow at most exponentially. Hence $|\prod A_{p_r}|\le C^n(n!)^2$.

For clarity in this step put $\lambda=s/S$, $h_0=1/S$ and
$$
 f(y,h)=\prod_{r=1}^n
 \frac{y+d_r h}{2(\lambda+y+d_r h)^2(\lambda+y+(d_r+1)h)} .
$$
The inner sum in (2) equals $S^{1-2n}h_0\sum_{j\ge1} f(j h_0,h_0)$. For $y\ge0$ the polydisk
$$
 |Y-y|\le c_0(1+y),\qquad |h|\le c_0/n
$$
has all denominator factors bounded below by a constant times $1+y$, for small enough $c_0=c_0(\delta)$. In particular
$$
 |\partial_y^r f(y,h)|\le C^{n+r}r!(1+y)^{-2n-r}.
 \tag{3}
$$
Taking $N\le\eta S$ with $\eta$ sufficiently small ensures $h_0\le c_0/(2n)$ for all trace orders in (1).

For $2n-1\ge N$ the full term (2) is $O(C^n(n!)^2 S^{1-2n})$ by (3). This is bounded by $(C'N/S)^N$ after increasing the constant since $n<N$ and $N\le\eta S$. For $2n-1<N$ put $J=N-(2n-1)$. Apply [Euler–Maclaurin summation](https://dlmf.nist.gov/2.10.i) to the mesh sum:
$$
 h_0\sum_{j\ge1}f(jh_0,h_0)=
 \int_0^\infty f(y,h_0)\,dy-\frac{h_0}{2}f(0,h_0)
 -\sum_{\substack{2\le r\le J\\r\ \mathrm{even}}}
 \frac{B_r}{r!}h_0^r\partial_y^{r-1} f(0,h_0)
 +O\big(C^{n+J}J!h_0^J\big).
$$
Here $B_r$ are Bernoulli numbers. The integral remainder with periodic Bernoulli function of order $J$ has this bound by (3) and $\sup_{0\le x\le1}|B_J(x)|/J!\le C^J$, from its analytic generating function. For odd $J>1$, integrate the order $J-1$ remainder once more and use $B_J(0)=B_J(1)=0$. For $J=1$ one uses the first periodic Bernoulli function directly.

Expand each displayed integral or endpoint expression in $h_0$, retaining total degrees strictly below $J$. For a term with prefactor $h_0^r$, Cauchy's estimate on $|h|\le c_0/n$ bounds the omitted part by
$$
 C^{n+r}r!(C n)^{J-r}h_0^J
$$
with harmless changes of constants, including $r=0$ for the integral. Summing and using $n,J\le N$ gives an error $O(C^{n+J}N^J h_0^J)$. After restoring the walks and $S^{1-2n}$, the error at trace order $n$ is at most
$$
 C^{n+J}(n!)^2 N^J S^{-N}\le (C' N/S)^N ,
$$
since $2n+J=N+1$ and the extra factor $N$ is absorbed in the exponential constant. The sum over $n<N$ also costs only a change of constant.

All the retained coefficients are rational in powers of $1/s$. Indeed each term under the integral is a rational multiple of $y^p/(\lambda+y)^b$ with $b\ge p+2$, and
$$
 \int_0^\infty\frac{y^p}{(\lambda+y)^b}\,dy
 =\lambda^{p+1-b}\frac{p!(b-p-2)!}{(b-1)!}
$$
by the beta integral and continuation to $\Re\lambda>0$. The endpoint derivatives are rational multiples of powers of $\lambda$. Homogeneity of $f$ in $(y,h,\lambda)$ of degree $-2n$ gives the power $\lambda^{-j}$ accompanying $S^{-j}$ for all terms. This proves the theorem.

For example, with $q=q_j,\ q_+=q_{j+1},\ q_{++}=q_{j+2}$, the first three traces contribute the sums over $j\ge1$ of
$$
 3q,\qquad -\tfrac12(9q^2-48q q_+),\qquad
 \tfrac13\left(27q^3-216q q_+(q+q_+)+1731q q_+q_{++}\right).
$$
Their starting orders are $1,3,5$ respectively. All higher traces start in degree seven or later in the asymptotic expansion. The accuracy assertion follows from (1) and (3), independently of any finite calculation.

## 5. Where zeta values occur in an expansion near an integer

The preceding estimates concern the limit at infinity of the correcting factor. The variation with respect to $s$ at a positive integer tests a different source of error. Define
$$
 \mathcal R(s,t)=\frac{\mathcal D(s,t)}{T(s,t)},\qquad
 E_n(s)=[t^n]\mathcal R(s,t),\qquad
 J_n(s)=-n[t^n]\log\mathcal R(s,t)
$$
where the logarithm is a formal series at $t=0$. In particular $\mathcal R(m,1)=R_m$ for sufficiently large integers $m$.

**Proposition.** For each sufficiently large integer $m$ and every fixed $r\ge1$,
$$
 \partial_s^r\mathcal R(m,1)=\sum_{n\ge1} E_n^{(r)}(m)
$$
with absolute convergence. Each $E_n^{(r)}(m)$ has an expression as a rational linear combination of products of at most $r$ ordinary zeta values, each product of total weight at most $2n+r$. The constant term is allowed. For $r=1$ the expression is a rational linear combination of $1$ and $\zeta(k)$ for all integer weights $3\le k\le 2n+1$, including even weights such as $\zeta(4)$ when $n\ge2$. The coefficient assigned to $\zeta(2n+1)$ by the partial-fraction calculation is $-2(3m/2)^n$.

**Proof.** Write $c_{d,k}(s)$ and $\Delta_n(s)$ for the coefficients in [Part XVII, §3](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/seventeenth/spectrum.md). These arise by decomposing the uncorrected walks of minimum $x$ into $(x+d)^{-k}$, with the walk constants included, then accounting for the special first column by $\Delta_n(s)$. The definitions give $0\le d\le n$, $1\le k\le2n$, $\sum_d c_{d,1}(s)=0$ and $\sum_d c_{d,2n}(s)=(3s/2)^n$. For $T$ the minimum becomes $s+j$ with no special column, because $(s-(s+j))/(2(s+j)^2(s+j+1))=-q_j(s)$. Thus
$$
 J_n(s)=\Delta_n(s)+\sum_{d,k}c_{d,k}(s)
 \sum_{j\ge1}\left(\frac1{(j+d)^k}-\frac1{(s+j+d)^k}\right).
 \tag{4}
$$
The paired summands are locally normally summable even at $k=1$. At an integer $m$ the last sum is $H_{m+d}^{(k)}-H_d^{(k)}$. For $l\ge1$ its $l$th derivative at $m$ equals
$$
 (-1)^{l+1}(k)_l \left(\zeta(k+l)-H_{m+d}^{(k+l)}\right),
 \qquad (k)_l=k(k+1)\cdots(k+l-1).
$$
The part involving $\zeta(1+l)$ from $k=1$ cancels under summation over $d$, also after differentiating the polynomial coefficients. In particular $J_n^{(r)}(m)$ uses linear forms in single zeta values up to weight $2n+r$, and $J_n(m)$ itself is rational. Exponentiating at the formal level proves the product count and weight bound, since each nonconstant zeta factor requires at least one $s$ derivative.

For the first derivative there is the especially simple formula
$$
 E_n'(m)=-\sum_{q=1}^n \frac{[t^{n-q}]L_m(t)}{L_m(0)}\,\frac{J_q'(m)}{q}.
$$
Only $q=n$ can supply $\zeta(2n+1)$, and its coefficient is $-2n(3m/2)^n/n$ because $E_0(m)=1$. As an example,
$$
 E_1'(m)=-\tfrac14-\tfrac32 H_m^{(2)}
          -3m\left(\zeta(3)-H_m^{(3)}\right).
$$

Finally, the run sum for $\mathcal D(s,t)$ is locally bounded in the norm $\sum_n|[t^n]\cdot|$ near $s=m$ by §1. The same norm for $T(s,t)-1$ is $O(1/\Re s)$ by §3, hence strictly below one for $m$ sufficiently large. The reciprocal has a convergent geometric series in that norm. On a fixed small circle about such $m$ the product $\mathcal D/T$ therefore has uniformly bounded coefficient norm. Integrating on the circle gives absolute summability of each differentiated sequence by Cauchy's formula. This proves the proposition without summing the logarithm at $t=1$.

The coefficient convention is algebraic. No independence of zeta values is assumed, and the series must be kept grouped by $n$. In particular high-weight terms with large coefficients cancel within each group. Products of ordinary zeta values can be expanded as multiple zeta values by partitioning the defining sums according to the order of their indices. This representation alone gives no evidence for an irreducible higher-depth constant in a dominant oscillatory saddle. At a hypothetical integer zero one still has to control the constant term $\mathcal R(m,1)$, even with the first variation known exactly.
