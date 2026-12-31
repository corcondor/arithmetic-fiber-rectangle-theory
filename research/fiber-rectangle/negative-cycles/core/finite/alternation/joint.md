# Joint growth of the row number and the block size

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. Unrefereed.

The [uniform Brownian estimate](tail.md) also identifies a limit in which the order of the graph invariant itself tends to infinity. Use the single batch of parity columns with common constant padding, even $h=2a\ge4$, $N\ge\max(32768,2^{h-1})$. Define
$$
 x=\log(F(q_E)/F(q_O)),\qquad
 A(h,N)=\frac{N^h}{2^h(h-1)!} x .
$$
This $A(h,N)$ is a normalized logarithm, distinct from the tunnelling normalization $A_N$. Let $\delta(h,N)$ be the sum of the three terms in [equation (9)](tail.md). Then
$$
 \boxed{2\zeta(h)-\delta(h,N)\le A(h,N)\le 2\zeta(h)(1-h/N)^{-h}+\delta(h,N).}
$$

Indeed Jensen applied in both directions places $A$ between $h\mathcal L\mathbb E_O\log I$ and $h\mathcal L\mathbb E_E\log I$. The entire error calculation applies to either endpoint because both charge lists pair opposites and have the same second power sum. To bound $h\mathcal L\log M$ from above, differentiate $-\log(1-z^2/j^2)$ exactly $h$ times. After division by $(h-1)!$ the result is $(j-z)^{-h}+(j+z)^{-h}$ for even $h$. At every point $|z|\le h/N$ this is at most $2j^{-h}(1-h/N)^{-h}$. The lower bound is the even-power argument in the proof of (1).

Consequently
$$
 \boxed{
 A(h,N)=2\zeta(h)+O\!\left(\frac{h^2}{N\,0.9^h}\right),\qquad
 \lim_{h\to\infty}\sup_{N\ge2^{h-1}}|A(h,N)-2|=0 .
 }
$$
Here and below $h$ tends to infinity through even integers. The exponentially small terms in (9) obey the displayed bound since $h\le 1+\log_2 N$. The factor $(1-h/N)^{-h}$ is $1+O(h^2/N)$ in this range. In particular the convergence holds along the smallest admissible block sizes as well as with growing padding. The weak-field coefficient is always extracted first, separately at each finite size.

The inequality resolves more than the leading limit if extra columns grow fast enough. For each **fixed** integer $b\ge2$, if $N/(h^2(b/0.9)^h)\to\infty$, then
$$
 \lim_{h\to\infty} b^h\left(A(h,N)-2\sum_{k=1}^{b-1} k^{-h}\right)=2 .
$$
This follows by bounding the remaining Dirichlet-series tail $\sum_{k>b}(b/k)^h\le b/(h-1)$. The stronger size assumption matters. The bound proved here at $N=2^{h-1}$ does not distinguish $\zeta(h)-1$ from the finite-size error.

## Cycle contrast and the crossing observable

Set $\Delta b=2^{h-1}(h-1)!(a-1)!$ and $\widehat R_N=N^h\Delta\gamma/(\bar\gamma\Delta b)$ in the original table convention. For either parity of $N$ the common factor in the two path amplitudes cancels. Thus
$$
 (-1)^a\frac{(a-1)!}{4}\widehat R_N
  =\frac{A(h,N)}{2}\,\frac{\tanh(x/2)}{x/2}\longrightarrow 1
$$
uniformly for $N\ge 2^{h-1}$. Indeed $x=2^h(h-1)! A(h,N)/N^h\to0$ uniformly by the estimate above. For odd $N$ only, the [crossing identity](../eighteenth/cross.md) gives
$$
 \boxed{\lim_{h\to\infty}\sup_{\substack{N\ge 2^{h-1}\\N\ \text{odd}}}
 \left|\frac h4 X_{h,N}-1\right|=0.}
$$
The remaining factor $\prod_{j=0}^h(1+(2j-h-1)/N)$ is $1+O(h^2/N)$ by taking logarithms. This use of the crossing identity concerns the dimensionless comparison of levels in two systems, without an assertion that the experimental resolution can follow the gap.
