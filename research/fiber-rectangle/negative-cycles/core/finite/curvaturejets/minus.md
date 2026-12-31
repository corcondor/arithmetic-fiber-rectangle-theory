# A cubic term on the other disk and a dichotomy in every residue class

Yuta Shibahara's single-bracket problem. AI-assisted research draft. The first part uses a parameter expansion of the integral pullback at $m=-1$. The second part applies to *both* disks, with no assumption about irrationality of any individual 7-adic value.

## 1. The dichotomy

Use one of these sequences in the variable $j$, at any fixed allowed $h$. Put $m_j=t+7^h(e+7^a j)$.

* First digit, $e=a=0$. For $t=0,\ h\ge1$ or $t=-1,\ h\ge2$ let $\tau_j=\overline{T_{m_j}}$ for $j\ge1$ and $\tau_0=0$.
* Second digit, $h\ge4$. For $t=0,\ a=2,\ e\in\{29,37,38,39,43\}$ or $t=-1,\ a=1,\ e\in\{4,5,6\}$ let $\tau_j=\overline{T_{m_j}/7}$ for $j\ge0$.

For every $D\ge0,\ 0\le u<7^D$, the series
$$
 G_{D,u}(x)=\sum_{l\ge0}\tau_{u+7^D l}\,x^l
$$
is either a polynomial or transcendental over $\mathbb F_7(x)$. More precisely, if its support is infinite, its coefficient sequence has infinite 7-kernel. In particular **all full series** $G_{0,0}$ are transcendental. For the first digit this also holds on each nonzero leading digit in [the unit-count theorem](first.md). For the second digit, at every $D\ge1$ at least $3\cdot4^{D-1}$ of the $G_{D,u}$ are transcendental.

Indeed the [previous count](../zetabridge/branching.md) and the unit-count theorem give infinite support for the full series and for the specified leading digits. At depth $D$ the previous pole argument supplies at least $3\cdot4^{D-1}$ second-digit nodes with a pole. Every such node has descendants with a pole at arbitrarily large depths, and each of these gives a nonzero term further on in the same class. The remaining task is to prove the dichotomy.

## 2. The first nonlinear term modulo 7

With $y=m+1$ use the five residues of the [integral pullback](../kernel/layers/README.md) and put
$$
 A_b(y)=2(y-1)^2 c_b(y-1),\qquad b=1,-1,2,-2,3 .
$$
The coefficientwise construction in Section 6 of [the fixed-depth proof](../zetabridge/fixed.md) gives $A_b\in\mathbb Z_7[[y]]$, with the correct specializations on $7\mathbb Z_7$. We obtain
$$
 \boxed{
 (A_b(y))_b\equiv (4,6,0,2,2)+(3,0,0,4,0)y^3
 \pmod{(7,y^4)}.} \tag{1}
$$
In particular the residue at 1 gives a genuinely nonlinear exponent on the minus disk, even though the first two positive degrees vanish modulo 7.

Here are the degree bounds for this finite identity. In characteristic 7, expand $U=\sum_i U_i y^i$. At every $i>0$ the operator on $U_i$ is $\mathcal P_{-1}=1+2K(E+1)^2$ since $f(-1)=0$. Use the height estimates of Sections 2 and 3 of the integral pullback, measuring maximum pole order at any point including infinity. We have height at most 10 for $U_0$, at most 19 for $K$, a loss of at most 10 under $E=x\,d/dx$, and at most 38 under the inverse of $\mathcal P_{-1}$. The operator on the source uses, inside the factor $K$, the expression
$$
 (3m^2+2m)U-(3m+1)(EU+fU^2)
       +E^2 U+3fU EU+f^2U^3 .
$$
After removing the unknown term, the $E^2U$ term drops out and the quadratic and cubic products use total indices at most $i-1$ and $i-2$ respectively. Thus $\operatorname{ht} U_i\le10+77i$ for $1\le i\le3$. Indeed the largest bound inside is $30+77(i-1)$, attained as an upper bound for $U EU$. Adding 19 and 38 gives the induction. The coefficient of $y^i$ in $2m^2(zX'/X)U$ therefore has height at most $241+11=252<343$ through $i=3$.

The only possible finite poles are the five indicated points and the roots of $z^2-2z-2$. There is no pole at zero by the triangular solution. For a pole term $(1-z/b)^{-l}$ with $1\le l<343$, its coefficient at $z^{343j}$ is $b^{-343j}$ in characteristic 7, by clearing the denominator to the 343rd power. The polynomial part contributes nothing for $j\ge1$. Thus the first seven positive moments at multiples of 343 determine the negative residues after multiplying by $dz/z$, by the invertible Vandermonde matrix on the seven distinct nonzero inverse Frobenius images. More explicitly the matrix entries are $b^{-343j}$, so at the five rational points these are just $b^{-j}$. A pole term times $dz/z$ has residue $-1$ at its own point, as is seen also by summing its residues at zero and infinity.

The [verification](variation.py) solves the four triangular coefficient equations through $x^{2401}$, substitutes the rational pullback and checks the seven moments for degrees one through three. Their vectors are zero, zero, and $(1,4,6,5,2,0,1)$. This gives (1), with both quadratic-root weights zero at these degrees. The constant term follows from the original residue table. The [output](variation.txt) requires Python with python-flint 0.9.0. No values of the single-bracket sequence are sampled.

## 3. Why a finite kernel would force an affine exponent

For each setting, write $g_b(j)$ for the binomial exponents in [the first-digit split](first.md) or [the second-digit split](../zetabridge/branching.md). In particular
$$
 g_1(j)=-3j+\frac{e+7^a j}{7^a}\,\frac{f(m_j)}{m_j-t}\,c_1(m_j)
          + (d_1^X-d_1)\frac{e}{7^a},
$$
where $d_1^X=-3$, and $d_1=-3$ for $t=0$, $d_1=-6$ for $t=-1$ in the second-digit split. For the first digit the last correction is zero. The quotient $f(m)/(m-t)$ is taken as a polynomial.

In all cases $g_1$ is given by a restricted power series on $\mathbb Z_7$ over $\mathbb Q_7$, and it is not affine. On the plus disk this follows from [the cubic](exponent.md): $\rho=7^{h+a}g_1(j)-3e7^h$ satisfies a monic cubic equated to $3m_j$. Its root near zero has integral Taylor coefficients in $m$ by successive coefficient comparison at the unit derivative, hence converges after the indicated substitution. An affine function of $j$ cannot satisfy the cubic. On the minus disk $f(m)c_1(m)/(m+1)=A_1(m+1)$. By (1) the series $wA_1(7^h w)$ has a nonzero fourth-degree coefficient. Composing with $w=e+7^a j$ cannot make this restricted series affine. Indeed an affine identity on this subdisk would hold everywhere by uniqueness for restricted power series, or by expansion at an accumulation point.

Assume one section $G_{D,u}$ has infinite support but finite 7-kernel. If $j$ is a successful index in this class and $n\ge D$ with $j<7^n$, the entire section with coefficients $\tau_{j+7^n l}$, $l\ge0$, belongs to this finite kernel. The rational state $W_{n,j}$ belongs to a fixed finite set by the two splitting bounds. As shown in Section 2 of [the exponent digit recovery](nonautomatic.md), the two states together determine all subsequent digits of $g_1(j)$, by taking the section with next digit zero at every step. The proof there applies to either disk: it uses just the five distinct points, the first exponent congruence, the Cartier identity, and $\tau_j\ne0$. Consequently all the tails
$$
 \frac{g_1(j)-[g_1(j)]_{7^n}}{7^n}
$$
range over one finite subset of $\mathbb Z_7$ independent of $j,n$ under these conditions.

Starting at the section $G_{D,u}$, read a successful coefficient index in it digit by digit from the least significant end, applying the corresponding section transitions. Choose its ordinary expansion long enough to repeat a state before the final nonzero digit, using infinite support. Repeat that nonempty block of digits $k$ times, retaining the lower prefix and upper suffix. The resulting index is always successful since the terminal state is unchanged. In original indices this gives
$$
 j_k=A+B\,7^{rk},\qquad k\ge0,\qquad r\ge1,\quad B\ne0,\quad A,B\in\mathbb Q\cap\mathbb Z_7 .
$$
This expression follows by summing the repeated block as a geometric sum. The upper suffix ensures unbounded length. There is a fixed $c\ge D$ with $j_k<7^{rk+c}$. By the exponent congruence, $g_1(j_{k+1})-g_1(j_k)$ is divisible by $7^{rk}$. Apply the finite-tail conclusion to both indices at $n=rk+c+r$. The difference of the two least residues, divided by $7^{rk}$, is an ordinary integer of absolute value less than $7^{c+r}$. The two tails have only finitely many possibilities. Thus
$$
 \frac{g_1(j_{k+1})-g_1(j_k)}{7^{rk}}
$$
takes only finitely many values. By analyticity it converges, so it is constant for all sufficiently large $k$.

The restricted series $(g_1(A+B7^r z)-g_1(A+Bz))/z$ is then constant, as seen by evaluating at the sequence $7^{rk}$ tending to zero. In the Taylor series of $g_1$ about $A$, each coefficient of order $i\ge2$ would contribute a nonzero multiplier $B^i(7^{ri}-1)$ to a positive degree, so every such coefficient vanishes. This forces $g_1$ affine, a contradiction. The Taylor expansions here are legitimate throughout the unit disk since the coefficients of a restricted power series tend to zero, and translation by an integral constant preserves that property.

By the elementary finite-kernel implication in [the preceding proof](nonautomatic.md), the dichotomy follows. These are statements about exact residue sequences. They neither characterize the automaticity of the support alone nor rule out exact zeros of $L_m$ at the remaining indices.
