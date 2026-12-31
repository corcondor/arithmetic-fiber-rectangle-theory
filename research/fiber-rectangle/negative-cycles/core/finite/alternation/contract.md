# Splitting a moment at its middle insertion

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed.

This calculation encloses the **leading tunnelling coefficient** using finite sums and a proved tail. It uses the Hamiltonian via the leading path formula. The 8,207-spin calculation makes no claim to diagonalize the original Hamiltonian or to give a laboratory measurement.

## 1. Quantity to enclose

Write $h=2a$, $M=2^{h-1}$ and $N\ge M$. Use one copy of every column of a prescribed parity and $N-M$ common constant columns as in [the size comparison](../sizes/README.md). On a balanced row state the positive table has $\binom hj$ charges of value $h-2j$ when $(-1)^{j+a}=+1$, the other has those charges when $(-1)^{j+a}=-1$. Each padding charge is zero. Each multiset is centrally symmetric and has total sum zero.

Fix one charge list $q$. For a uniform permutation $\pi$ of distinct labels set $I_t=\{\pi(1),\ldots,\pi(t)\}$, $S_t=\sum_{i\in I_t}q_i$, $d_t=t(N-t)$. Define

$$
 F_q(z)=\mathbb E_\pi\prod_{t=1}^{N-1}(1-zS_t/d_t)^{-1}
       =1+\sum_{k\ge1}c_{2k}(q)z^{2k}.
$$

Reversing $\pi$ replaces $S_t$ by $-S_{N-t}$, so only even degrees occur. In particular $F_q(1)=F_q(-1)$. The variable $z$ controls the charges in the path denominators and is distinct from the transverse field. For $A_N=N/(2^{N-1}(N-1)!)$, the leading coefficient is $A_N F_q(1)$ for the odd-block family and $2 A_N F_q(1)$ for the even-block family. Thus the percentage in the table is $100(F_+(1)/F_-(1)-1)$ in both families.

## 2. Positive symmetric coefficients on an ordered prefix

For a partition $\mu$ of $k$ with $\ell$ parts define

$$
 D_\mu(I)=\sum_{\substack{i_1,\ldots,i_\ell\in I\\\text{all distinct}}}
             q_{i_1}^{\mu_1}\cdots q_{i_\ell}^{\mu_\ell},
 \qquad Q_\mu(I)=D_\mu(I)/(|I|)_\ell ,
$$

where $(t)_\ell$ is a falling factorial. Parts label ordered positions even when equal. For the empty partition use 1. Terms with $\ell>|I|$ are omitted. Define $H_{t,k}(I)$ as the order-averaged coefficient of $z^k$ from the first $t$ factors on the fixed $t$-set $I$, ordered uniformly. Set $H_{t,0}=1$ and $H_{0,k}=0$ for $k>0$. For $1\le t<N$ and $k\ge1$,

$$
 H_{t,k}(I)=\frac1t\sum_{i\in I} H_{t-1,k}(I\setminus\{i\})
              +\frac{\sum_{i\in I}q_i}{d_t}H_{t,k-1}(I).
$$

This follows by multiplying by $1-z S_t/d_t$ and conditioning on the last label. The average over a deletion sends $Q_\mu$ to itself on the larger set, by uniformity of the retained ordered labels. The other operation uses

$$
 \Big(\sum_{i\in I}q_i\Big)Q_\nu(I)
  =(t-\ell(\nu))Q_{\nu\cup(1)}(I)
    +\sum_{i=1}^{\ell(\nu)} Q_{\nu+e_i}(I),
$$

where the appended term is omitted if $t=\ell(\nu)$. The new label is either distinct from all selected labels or equal to one of them. Sort resulting exponents into partitions, retaining multiplicities. This yields $H_{t,k}=\sum_{\mu\vdash k}g_{t,\mu}Q_\mu$ with nonnegative rational coefficients. The coefficient introduced by the second term is exactly $r_{t,\mu}=g_{t,\mu}-g_{t-1,\mu}\ge0$.


## 3. The disjoint contraction

For the full $N$-set abbreviate $Q_\lambda=Q_\lambda(\{1,\ldots,N\})$. For $2k\le N$ we claim

$$
 \boxed{
 c_{2k}(q)=(-1)^k\sum_{t=1}^{N-1}
 \sum_{\mu,\nu\vdash k} r_{t,\mu}g_{N-t,\nu}\,Q_{\mu\cup\nu}.}
 \tag{1}
$$

Expand the product as a sum over weakly increasing indices $t_1,\ldots,t_{2k}$ between 1 and $N-1$. Split it at $t=t_k$. The first $k-1$ indices are at most $t$, and the $k$th factor is fixed at $t$. Their expected product on $I_t$ is the second term of the prefix recurrence, with coefficients $r_{t,\mu}$. The final $k$ indices are at least $t$. Reverse the order on the complementary set $J_t$. Since $S_j$ equals minus the sum on the last $N-j$ labels and $d_j=d_{N-j}$, the last $k$ factors give $(-1)^k H_{N-t,k}(J_t)$. Equality of adjacent insertion indices across the split is allowed. The two orders are independent conditional on the subset. Upon averaging over $I_t$, two ordered samples from its two complementary sets concatenate to a uniform ordered sample of distinct labels. Thus $\mathbb E[Q_\mu(I_t)Q_\nu(J_t)]=Q_{\mu\cup\nu}$, proving (1).

The signed quantities are computed over the integers using $p_j=\sum_i q_i^j$ and

$$
 D_{(j)\cup\nu}=p_j D_\nu-\sum_{i=1}^{\ell(\nu)}D_{\nu+j e_i}.
$$

Each forbidden coincidence is subtracted once. This recursion is memoized and uses integer powers only. Power sums below $h$ are identical between the two tables by the binomial difference, giving the same coefficients for $2k<h$.

## 4. Rounding enclosure

[contract.cpp](contract.cpp) propagates lower and upper arrays for $g$ in units $1/S$, $S=2^{416}$. All input weights in Section 2 are nonnegative integers prior to division by $d_t$. Round the newly introduced term $r$ downward on the lower pass and upward on the upper pass, then add it to the cumulative $g$. Thus both $r$ and $g$ are separately enclosed. For each union partition $\lambda$ accumulate the exact integer $W_\lambda$ from the products of lower integers in (1). The excess of the sum of all upper products over $\sum_\lambda W_\lambda$ is an exact nonnegative integer $E$. The total upper product at fixed $t$ is obtained by multiplying two sums over partitions. This avoids storing every upper prefix.

For $2k$ fixed use common denominator $S^2(N)_{2k}$. In that denominator the numerator and error bound are

$$
 v=\sum_\lambda W_\lambda B_\lambda,\qquad
 e=E\max_\lambda |B_\lambda|,\qquad
 B_\lambda=(-1)^kD_\lambda (N-\ell(\lambda))_{2k-\ell(\lambda)}.
$$

Although the $B_\lambda$ can have either sign, every exact product before multiplication by $B_\lambda$ is at least its lower product. Therefore the sum of the absolute errors in those unsigned products is at most $E$ in scaled units. The true coefficient lies between $(v-e)/(S^2(N)_{2k})$ and $(v+e)/(S^2(N)_{2k})$. Each data row gives the degree, denominator and the two $(v,e)$ pairs. The calculation uses GMP integers. Ordinary machine integers index partitions, set sizes, small weights and the positive denominators $d_t$. The build assumes a 64-bit long.

## 5. Bounding the invisible tail

For one permutation put $u_t=S_t/d_t$ and $Y=\sum_t u_t Z_t$ with independent mean-one exponential variables $Z_t$. Its generating function is $\prod(1-zu_t)^{-1}$. Write $m_j=\mathbb E Y^j$ at fixed permutation. Hence $c_{2k}=\mathbb E_\pi m_{2k}/(2k)!\ge0$. For every permutation we bound $|u_t|$ by $b_t$, the negative of the sum of the $t$ smallest charges divided by $d_t$, rounded **up** to the $10^{-12}$ grid. Central symmetry makes it an upper bound for both signs. Put $M_1=\sum b_t$, $M_2=\sum b_t^2$, $U=\max b_t$. The script checks $U<1$.

For any real polynomial $P$ of total degree at most $k$ and nonnegative weights $w_t$ set $A=\mathbb E P^2$, $B=\mathbb E \sum_t w_t Z_t P^2$. Then

$$
 B\le A\Big(\sum_t w_t+2\sqrt{k(\max w_t)B/A}\Big)\quad(A>0).
 \tag{2}
$$

Indeed, the operator $\sum_t[(Z_t-1)\partial_t-Z_t\partial_t^2]$ preserves that finite polynomial space, is symmetric by integration by parts against the product exponential density, and is triangular on monomials with their total degrees on the diagonal. Its quadratic form is $\sum_t\mathbb E Z_t(\partial_tP)^2\le kA$. The identity $\mathbb E Z_tP^2=\mathbb E P^2+2\mathbb E Z_tP\partial_tP$, summed with weights and followed by Cauchy–Schwarz, proves (2).

Use $P=Y^k$, $w_t=u_t^2$, so $A=m_{2k}$. In the nonzero case we have two useful bounds:

* For a single coordinate of weight 1, (2) gives $\mathbb E Z_tP^2/A\le(\sqrt k+\sqrt{k+1})^2\le4k+2$. Thus $B/A\le(4k+2)M_2$.
* For all weights together, $2\sqrt{kU^2B/A}\le B/(2A)+2kU^2$ gives $B/A\le2M_2+4kU^2$.

One more integration by parts gives
$$
 m_{2k+2}=\left(\sum_tu_t\right)m_{2k+1}+(2k+1) B .
$$
Using $|m_{2k+1}|\le\sqrt{m_{2k}m_{2k+2}}$, the ratio $R=m_{2k+2}/[(2k+2)(2k+1)m_{2k}]$ satisfies
$$
 R\le\frac{M_1}{2k+1}\sqrt R+
 \min\left(2M_2,\ \frac{2M_2}{2k+1}+2U^2\right).
$$
Thus if at $k=K$ the right-hand side evaluated at $R=\rho$ is less than $\rho$, then $R<\rho$ for every $k\ge K$, by dividing by $R$ and using monotonicity. A zero polynomial $Y$ contributes no tail. Averaging proves $c_{2k+2}\le\rho c_{2k}$ for $k\ge K$. In particular for $0\le z\le1$,
$$
 0\le F_q(z)-\sum_{k=0}^K c_{2k}z^{2k}
 \le z^{2K+2}\frac{\rho}{1-\rho}c_{2K}. \tag{3}
$$

## 6. Exhaustion of the two small-row ranges

[scan.py](scan.py) uses $K=8,\ \rho=49/100$ for $h=6,\ 32\le N\le511$ and $h=8,\ 128\le N\le511$. It checks the second bound in the ratio inequality separately on each charge table. Let $d_j^-$ be the lower interval endpoint of $(-1)^a(c_j^+-c_j^-)$ where the superscripts on the coefficients denote the two tables. Degrees below $h$ cancel exactly. Dividing by $z^h$, keeping the first term and only negative lower contributions above it, and bounding the subtracted tail by (3), gives for $0<z\le1$,
$$
 \frac{(-1)^a(F_+(z)-F_-(z))}{z^h}
 \ \ge\ d_h^-+\sum_{h<j\le16,\ 2\mid j}\min(d_j^-,0)
       -\frac{49}{51}\max_{\pm} c_{16,\mathrm{upper}}^\pm .
$$
The lower bound is strictly positive in **all 864 rows**, by integer and rational arithmetic. In [the output](scan.txt), the normalized lower bound includes the factor $N^h/\Delta b_{3h/2}$. Its minimum over each interval occurs at $N=511$ and is about $2.045249343635$ and $0.674360116919$, respectively. This assertion about minima concerns the computed lower bound.


## 7. Coefficients in 12 and 14 rows

[contract.py](contract.py) uses $K=15,\ \rho=1/4$ after checking the first bound in Section 5. The output [contract.txt](contract.txt) reports both exact rational endpoints for the final difference and requires both ends of every interval to round to the same displayed value. The 10-row test agrees with the [prior multiplicity calculation](../sizes/certify.txt).

| $h$ | $N$ | spins | $F_+(1)-F_-(1)$ | $100(F_+(1)/F_-(1)-1)$ |
|---:|---:|---:|---:|---:|
|10|513|523|$-6.14740097\cdot10^{-19}$|$-5.95362511\cdot10^{-17}$|
|12|2048|2060|$6.08373359\cdot10^{-29}$|$6.02536709\cdot10^{-27}$|
|12|2049|2061|$6.04813370\cdot10^{-29}$|$5.99016510\cdot10^{-27}$|
|12|4097|4109|$1.46806090\cdot10^{-32}$|$1.46452914\cdot10^{-30}$|
|12|8194|8206|$3.57502468\cdot10^{-36}$|$3.57287271\cdot10^{-34}$|
|12|8195|8207|$3.56979242\cdot10^{-36}$|$3.56764412\cdot10^{-34}$|
|14|8192|8206|$-3.34111170\cdot10^{-41}$|$-3.33173202\cdot10^{-39}$|
|14|8193|8207|$-3.33540438\cdot10^{-41}$|$-3.32604300\cdot10^{-39}$|

Here R denotes $N^h\Delta F/(\bar F\Delta b_{3h/2})$. For odd $N$, X is the normalized weak-field crossing expression from [the crossing transfer](../eighteenth/cross.md). In particular $X_{14,8193}=0.28545137$ rounded to eight places. This is the first odd-block size in the family whose size expansion admits the specified depth-three test. A value at one finite size is not itself an asymptotic coefficient. The degree 30 in this calculation is in $z$, separate from both the degree in $g$ and the order in $1/N$.

Run [check_contract.sh](check_contract.sh) with a C++17 compiler, GMP and GMP C++ bindings, Python 3.10+ with assertions enabled, POSIX shell and diff. The full run regenerates all coefficient data in temporary files. The option "scan" checks only the finite ranges from Section 6.

