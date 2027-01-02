# Carry counts after summing the dual row

An unrefereed proof proposal for Yuta Shibahara's single iterated bracket. Shibahara (corcondor) proposed the information-theoretic use of Hamming distance and higher checks. ChatGPT developed the argument below. It uses the **summed scalar** from the companion note *Syndromes*, equations (7)–(10). The inputs are recalled here. This is a distribution theorem, not a proof of nonvanishing at every positive integer.

## 1. Statements

Write $v=v_2$, $s$ for binary Hamming weight, $r=m-1$ and

$$
c_m=L_m/(4^{m-1}(m-1)!),\quad
T(m)=m-\lambda(m),\quad N(m)=m-1+T(m),\quad
B_m=\binom{N(m)}{m-1}.
$$

Here $\lambda(m)=2m^2(m+1)R(m)$ is the analytic residue in *Syndromes*, p. 5. Put $h_m=v(B_m)$, the number of carries in $r+T(m)$, possibly infinite. Use the uniform distribution on $1\le m\le X$.

**Theorem A.** If either $c_m$ or $B_m$ vanishes, record the excess as exceptional. Otherwise put $e_m=v(c_m)-h_m$. These excesses converge in distribution to a probability law on the ordinary integers. In particular, for every $\epsilon>0$ there is a fixed $K$ such that for all sufficiently large $X$, all but $\epsilon X$ of the depths satisfy

$$
c_m B_m\ne0,\qquad |v(c_m)-h_m|\le K .
$$

This controls how many positions the first nonzero digit moves after all shifted summands are added. It does not bound the move for every single depth.

**Theorem B.** In distribution as $X\to\infty$,

$$
\frac{v(c_m)-\frac12\log_2 X}{\sqrt{\frac34\log_2 X}}\longrightarrow \mathcal N(0,1),
\qquad
\frac{v(L_m)-3(m-1)}{\sqrt{\frac12\log_2 X}}\longrightarrow \mathcal N(0,1).
$$

A vanishing value may be assigned any finite placeholder in these formulas, since by A it occurs with probability tending to zero.

## 2. Analytic inputs and notation

On $\mathbb Z_2$ use Haar probability, assigning mass $2^{-b}$ to a residue class modulo $2^b$. All restricted series below have coefficients tending to zero. For a restricted series in $z$, its Gauss valuation is the infimum of the valuations of its coefficients. The integer-depth identity is

$$
c_m=\sum_{i\in\mathbb Z} M_i(m)\binom{N(m)-i}{r}.
\tag{1}
$$

The following bounds are needed.

1. $R$ is a restricted series over $2\mathbb Z_2$, $R(0)\equiv20\pmod{32}$ and $R'(0)\equiv0\pmod {16}$. Thus $T$ and $S=(N+1)/2=m-\lambda/2$ are the identity plus twice an integral restricted series. They permute all binary residue rings isometrically. $T$ has nonzero cubic coefficient $-2(R(0)+R'(0))$, so $T'''$ is nonzero as a series and $T'$ is nonconstant.
2. In every disk $m=m_0+2^A z$ with $A\ge6$, $M_i(m)$ is a restricted series in $z$ with Gauss valuation at least $|i|/30$. Indeed the Laurent coefficient bounds of *Syndromes*, pp. 5, 6 and 10, hold in the integral parameter ring before specializing $m$. Substitution into an integral series changes its constant value at $m_0$ by a series of Gauss valuation at least $A$. In particular $FI$ changes by a series of valuation at least $A-1$ because $2I$ is integral in the parameter ring. The log correction chosen on the disk is constant as a function of the parameter. Thus the bound $v(J)\ge2$ in that proof holds coefficientwise in $z$, and the weighted estimate and exponentiation there apply in the Gauss norm. Neither the parameter-series convergence nor its substitution requires convergence of $W$ at an archimedean point.

We will use that a nonzero restricted series has finitely many zeros in $\mathbb Z_2$. For a short proof, divide by $z-a$ at each root $a\in\mathbb Z_2$. For coefficients $b_i$ the quotient has coefficients $\sum_{j\ge0}b_{i+1+j}a^j$. The largest index attaining the minimal valuation drops by one, giving the assertion.

## 3. Clearing the poles of a finite sum

On dividing (1) by $B_m$, the ratios are the following functions of a general parameter $x$.

$$
U_0=1,\qquad
U_j=\prod_{d=0}^{j-1}\frac{T(x)-d}{N(x)-d},\qquad
U_{-j}=\prod_{d=1}^j\frac{N(x)+d}{T(x)+d}\quad(j\ge1).
$$

For the moment exclude all poles. Put $K_n=\sum_{|i|\le n}M_iU_i$. Use a disk $D=m_0+2^A\mathbb Z_2$, $A\ge6$. For a denominator factor $f=N-d$ normalize by $2^{\min(v(f(m_0)),A+1)}$. For $f=T+d$ use $A$ instead of $A+1$. These are the exact Gauss valuations by the linear coefficients of $T,S$. The normalized factors are integral, and invertible in the integral restricted series ring if the original valuation is below the cutoff. Multiply the normalized factors attaining the cutoff for each of the two denominator lists of length $n$, once each, to obtain $D_n$.

Then $G_n=D_n K_n$ is analytic on $D$ with Gauss valuation at least $-2A-2$. To see this, in a list of $j$ consecutive factors with argument $y$ the sum of valuations cut off at $b$ differs from $j(1-2^{-b})$ by at most $b$, by counting multiples of $2^l$ for $1\le l\le b$. Hence the loss in each ratio after clearing is at most $j2^{-A}+2A+2$, absorbed by $j/30$ up to $2A+2$. At any $x$ where every denominator factor has valuation $\le L$ one also has

$$
0\le v(D_n(x))\le 2n 2^{-A}+2L. \tag{2}
$$

Indeed the excesses above the cutoffs sum the counts at levels beyond the cutoffs, with a possible extra one at each level in each list.

At a fixed nonpolar $x$, the ordinary valuations satisfy

$$
v(U_{\pm j}(x))\ge-\max_{f\text{ denominator in that list}}v(f(x)).
\tag{3}
$$

The numerator contributes at least $v(j!)$ and the denominator at most this plus the displayed maximum. For Haar-random $x$, the probability that any factor in the two lists of length $j$ exceeds $j/100$ in valuation is at most $4j2^{-j/100}$ by the two isometries. Summability shows that $K=\lim K_n$ exists almost everywhere. In particular $v(K-K_n)\ge n/50$ outside a set of measure at most $\sum_{j>n}4j2^{-j/100}$.

## 4. Two auxiliary facts at ordinary integers

**Near-integer coincidences.** Outside $o(X)$ exceptions among $1\le m\le X$ one has

$$
\max_{|u|\le 3 X^{6/5},\ u\in\mathbb Z}v(T(m)-u)\le 8\log_2 X .
\tag{4}
$$

Here the factor $3$ is inessential. Let $F_3=T'''/6$, a nonzero integral restricted series. Discard disks of arbitrarily small total measure around its finitely many zeros. On the compact complement $v(F_3)$ is bounded by a constant $C$. Group the remaining exceptional indices by residue modulo $2^b$, $b=\lceil(3/4)\log_2 X\rceil$, and suppose four distinct indices $m_i$ lie in one group, with witnesses $u_i$. Form the integer determinant with rows $(1,m_i,m_i^2,u_i)$. Replacing $u_i$ by $T(m_i)$ gives the Vandermonde times a third divided difference congruent to $F_3(m_1)$ modulo $2^b$. Indeed the Taylor terms at $m_1$ of order below three disappear, order three gives $F_3(m_1)$ and higher terms contribute integral homogeneous polynomials in the differences of positive degree. The resulting valuation is at least $6b$ and at most $6\log_2 X+C$. The replacement error has valuation greater than $8\log_2 X$, so the integer determinant is nonzero and divisible by $2^{6b}$. Its real absolute value is at most $72X^{21/5}<2^{6b}$ for large $X$. This is impossible. The complement has at most $3\cdot2^b$ exceptions. Taking the discarded measure arbitrarily small proves (4). In particular, $h_m\le8\log_2 X$ there, since for a binomial numerator list the number of extra multiples of $2^l$ at each level is at most one.

**Nonzero witnesses of bounded height.** For every $m\equiv1\pmod5$ one has $L_m\equiv1\pmod5$. Indeed $Q=P^5-P$ raises degree by at least five modulo 5 by the triangular diagonal on each consecutive five-dimensional quotient. It commutes with $x^5$. Direct substitution of $W=x+4x^2+x^4+4x^5+O(x^6)$ modulo 5 gives $Qx=4x^6+O(x^7)$. Thus
$L_{5d+1}=4^{5d}[x^{5d+1}] Q^df\equiv4^{5d}4^d\equiv1$.
Also $\log_2 |L_m|=O(m\log(2m))$ when nonzero. For detail, the cubic recursion
$W=x+W^2W'-2xW(WW')'$ expands $[x^n]W$ over ordered full ternary trees with $n-1$ internal vertices (the child indices sum to $n+1$). Their number is at most $2^{3n}$ by preorder encoding, and each vertex contributes at most $4n^2$ for $n\ge2$, by summing the two derivative multipliers in absolute value. Thus for $n\le m$, $|[x^n]W|\le(Cm^2)^{n-1}$ for an absolute $C$. In $[x^n]f$ the four indices sum to $n+3$ and in the matrix entry from $k$ to $l>k$ of $P-j$ the three indices sum to $l+2-k$. Hence the bounds $(Cm^2)^{n-1}$ and $(Cm^2)^{l-k}$ respectively hold up to polynomial factors in $m$, with diagonal entries at most $m$ in absolute value for $j< m$. Along a product the exponents telescope, and the number of terms is at most $m^m$. This proves the bound using the integer product representation of $L_m$.

## 5. The normalized analytic sum does not vanish on a positive-measure set

Suppose the set $E$ where the almost-everywhere sum $K$ equals zero has positive Haar measure. Fix $\eta=1/10000$. Choose a disk $D$ as above with $2^{1-A}< \eta/4$ and with $E$ of relative measure at least $7/8$ there. Such disks exist at arbitrarily high levels by approximation of measurable sets by finite unions of residue classes. In each child of $D$, $E$ has relative measure $\ge 3/4$. For all large $n$, the tail estimate of §3 gives a subset of relative measure $\ge1/2$ in each child where $v(G_n)\ge n/50$.

Use the coordinate $z=(x-m_0)/2^A$. Take $q$ a power of two with $n/256< q\le n/128$. Choose a point from the good set in each occupied class of $z$ modulo $q$. There are at least $q/4$ in each parity. The Lagrange polynomial interpolating $G_n$ at these points has valuation $\ge n/50-q$ everywhere on $\mathbb Z_2$. Indeed any Lagrange denominator has valuation $\le\sum_{l\ge1}(q/2^l)$ by distinctness of the labels modulo $q$. The remainder is the product of the linear factors at the nodes times a restricted series of Gauss valuation $\ge-2A-2$. This follows by iterating divided differences, since $(g(z)-g(a))/(z-a)$ does not decrease the Gauss valuation for $a\in\mathbb Z_2$. At each $z$ at least $q/4$ factors are even. Hence, for every sufficiently large $n$,

$$
\inf_{x\in D}v(G_n(x))\ge \min(n/50-q,q/4-2A-2)\ge\eta n . \tag{5}
$$

Take now $n=\lfloor X^{6/5}\rfloor$ and choose $m\le X$ in $D$, $m\equiv1\pmod5$, satisfying (4). Such an $m$ exists for large $X$ by the Chinese remainder theorem and the $o(X)$ bound. All denominator arguments in (2) are covered because $N(m)=T(m)+m-1$. By (2) and (5), $v(K_n(m))\ge\eta n/2$ for large $X$. For $|i|>n$, the original binomials in (1) are integral since $r$ is a nonnegative integer, so these omitted terms have valuation at least $n/30$. Since $B_m$ is integral and all finite ratios at this $m$ are defined, $v(c_m)\ge\eta n/2$. But $L_m$ is a nonzero integer of logarithmic size $O(X\log X)$ by §4, and $v(L_m)\ge v(c_m)$. This contradiction proves $K\ne0$ almost everywhere.

## 6. Passing back to integer depths

For fixed $n$, on the integers satisfying (4) and $j>1000\log_2 X$ one has

$$
v\left(M_{\pm j}\binom{N\mp j}r/B_m\right)\ge j/30-8\log_2 X\ge j/50 .
$$

For $n< j\le1000\log_2 X$ the same lower bound follows by (3), except on at most a proportion

$$
\sum_{j>n}4j2^{-j/100}+O((\log X)^2/X).
$$

Indeed each bad residue has probability at most its Haar probability plus $1/X$, using the two isometries. The finitely many denominators for $K_n$ are nonzero by (4) for large $X$. This proves the same approximation to precision $n/50$ for $c_m/B_m$ in upper density as for $K$ in Haar measure.

For any fixed integer $l$, the event $v(K_n)=l$ has a limiting frequency at ordinary positive integers equal to its Haar measure: outside finitely many poles the function is continuous, and the valuation shell is clopen. This follows directly by removing small residue disks around the poles and using a finite partition on the compact complement. For $n/50>l$, the two tail estimates show that the upper and lower frequencies of $e_m=l$ differ from the Haar probability of $v(K)=l$ by at most twice the displayed summable tail in the limit. Letting $n\to\infty$ proves convergence for every $l$. The probabilities sum to one by §5, proving Theorem A. In particular the same conclusion holds with normalized Haar measure and relative frequencies in any fixed dyadic residue class, since all the approximation errors still tend to zero after division by its fixed measure.

## 7. Digit fluctuations after carries

We give details for the probabilistic step to make explicit where independence is and is not used. Write $r_i,T_i,N_i$ for the bits at position $i$, with coordinate 0 the least significant. For the moment let $x$ be Haar-random in $\mathbb Z_2$, $r=x-1$. Define

$$
Z_i=\alpha(r_i-1/2)+(T_i-1/2)-(N_{i+1}-1/2),\qquad \alpha\in\{0,1\}.
$$

Each bit $r_i,T_i,N_{i+1}$ is the fresh bit $x_i$ possibly flipped by a function of the preceding bits. For $N_{i+1}$ use $N=2S-1$ so the bit is bit $i$ of $S-1$. All three maps are isometries. Thus $Z_i$ conditional on the lower $i$ bits is symmetric about 0 and $Z_i^2$ is determined by those lower bits.

**Asymptotic decorrelation.** Put $L=i+2$, and $U=(r\bmod 2^L)/2^L$, $V=(T\bmod 2^L)/2^L$. The three bits are the second binary digits after the point of $U,V$, and the first of $\{U+V\}$. Conditional on the bits below $j$, the pair $(U,V)$ tends to uniform on the two-dimensional torus, in the sense of $L^1$ convergence of conditional expectations of fixed piecewise constant tests with finitely many line-segment boundaries, whenever $i\to\infty$ and $i-j\to\infty$.

Indeed condition first on the lower $b=\max(j,\lceil L/2\rceil)$ bits, writing $x=x_0+2^b u$. In the Fourier mode $(p,q)\ne(0,0)$ the conditional expectation vanishes unless

$$
p+qT'(x_0)\equiv0\pmod{2^{L-b}} .
$$

This is the geometric sum over $u$ after linearizing $T$ modulo $2^L$. Since $L-b\le b$, the exceptional probability equals the Haar measure of this same congruence with $x$ in place of $x_0$. It tends to zero by the nonconstancy of $T'$ and the finite-zero property of §2 (or immediately if $q=0$). Conditioning on fewer bits only decreases the $L^1$ norm. Trigonometric approximation gives the assertion for continuous tests; upper and lower continuous approximations of arbitrarily close integrals give it for the stated discontinuous tests.

Under uniform torus measure, $U,V,\{U+V\}$ are pairwise independent uniforms. Consequently, with $\sigma^2=(\alpha^2+2)/4$,

$$
n^{-1}\sum_{i=0}^{n-1}Z_i^2\longrightarrow\sigma^2
\quad\text{in mean square}.
$$

Indeed, for $l< i$ condition $Z_i^2-\sigma^2$ on the lower $l+1$ bits, which determine $Z_l^2$. Its conditional expectation tends to 0 in $L^1$ as $i-l\to\infty$, uniformly in $l$ by the argument just given. Boundedness controls the $O(n)$ pairs of bounded gap for each fixed gap cutoff.

The normalized sum $n^{-1/2}\sum_{i< n}Z_i$ therefore tends to a centered Gaussian of variance $\sigma^2$. To see this directly, for each fixed real $t$ divide its characteristic exponential by $\prod_{i< n}\cos(tZ_i/\sqrt n)$. For large $n$ the cosines are positive and measurable before the corresponding bit is revealed. By conditional symmetry the resulting product of ratios has expectation one. The reciprocal cosine product is uniformly bounded and tends in probability to $\exp(t^2\sigma^2/2)$ by Taylor expansion and the mean-square result. This gives the claimed limit by the continuity theorem for characteristic functions.

## 8. The upper bits at integer depths

Take $L=\lceil\log_2 X\rceil$ and $n=L-\lfloor L^{1/4}\rfloor-2$. The lower $n+1$ bits for $1\le m\le X$ are within total variation $2^{n+1}/X=o(1)$ of Haar. Omitting or restoring the last $L-n$ bounded increments thus does not affect the limit after scaling by $\sqrt L$.

The number of carries above position $L-1$ is tight. For fixed $q\ge1$, if a carry occurs out of position $L+q-1$, then

$$
(T(m)\bmod 2^{L+q})/2^{L+q}\ge1-2^{-q}
$$

because $r<2^L$. Once carries stop above the digits of $r$ they cannot restart. The fractions on the left tend to uniform measure for fixed $q$. Here is a proof for the incomplete sampling interval $[1,X]$. Write $b=\lceil(L+q)/2\rceil$, $H=2^{L+q-b}$, and split into classes $m=m_0+2^b u$, $0\le m_0<2^b$. Each class contains at least $H/2^{q+2}$ consecutive $u$ for large $X$. At nonzero integer frequency $p$ the phase is linear in $u$ with slope $pT'(m_0)/H$ modulo one. If the least absolute residue of $pT'(m_0)$ modulo $H$ has magnitude $>M$, the normalized geometric sum is $O(2^q/M)$. For fixed $M$ the proportion of exceptional classes tends to zero, since each condition $pT'(m_0)\equiv h\pmod H$ for $|h|\le M$ has the Haar probability of the corresponding congruence and its limiting equality has measure zero. The class sizes differ by at most one. Let $M\to\infty$ and apply Fourier approximation. The desired upper-tail probability is thus at most $2^{-q}+o(1)$.

Finally the number of carries out of the lowest $L$ positions equals

$$
\sum_{i<L}(r_i+T_i-N_i)-C_L ,
$$

where $C_L$ is the carry into position $L$. This follows by summing the column equations. Replacing $N_i$ by $N_{i+1}$ changes the sum by at most one. Taking $\alpha=1$ in §7 and using Theorem A proves the first limit. Since $v(L_m)=3(m-1)-s(r)+v(c_m)$, the choice $\alpha=0$ gives the second.

Theorems A and B allow exceptional integer depths, including a hypothetical isolated zero. Their content is that the main carry count determines the first surviving bit up to a tight error, and determines its fluctuations on the square-root scale. Neither a negligible exceptional probability nor the analytic almost-everywhere statement implies the all-depth conjecture.
