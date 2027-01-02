# How much of the discriminant can the equation select?

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

We give two finite minimality theorems. The tests are specified explicitly. They explain how the same discriminant can be found with and without using the Fourier prime. The original formal equation alone does not prescribe the tests.

## 1. One formula with three inputs

Start with $W=x+W^2W'-2xW(WW')'$ and the [two inverse series](pullback.md) of the invariant $J$ of its frozen cubic. Write $y=x/288$, $j(q)=J$, $X=1/(J-1728)$. Take $c_q=[q^2]y(q)$ and $c_X=[X^2]y(X)$. Then

$$
c_q=264,\qquad c_X=-720,\qquad
c_q-c_X=[q]\frac{E_4^2}{E_6}=984=24\cdot41.
$$

For $D=-32231=-167\cdot193$, $\omega=(1+\sqrt D)/2$ and $\mathcal O=\mathbb Z[\omega]$, the same calculation yields

$$
\mathfrak p=(\omega-c_q,\omega-c_X):6^\infty=(41,\omega-18),
\qquad \mathrm{Cl}(\mathcal O)=\langle[\mathfrak p]\rangle\simeq C_{242}.
$$

The quotient by the unsaturated ideal has order $\gcd(984,264^2-264+8058)=246$. Removing its 2 and 3 parts leaves the indicated residue field. The [reduced forms](../fourteenth/fields41.md) verify the class statement. The prime 41 splits in $K=\mathbb Q(\sqrt D)$. It is outside the inert set in the question.

Use $\beta=\overline{j_0-1728}=\overline{j_0-744}$ in the degree-242 field of the [class orbit](orbit41.md), with $j_0$ the principal singular modulus. Throughout this note $\omega$ is the integral generator above, distinct from the alternating sum denoted by that letter in the orbit proof. Let $u_n(r)=[x^n]U_r$ as in that proof, and let $\lambda_r$ be the unique trace-dual element with $\operatorname{Tr}(\lambda_r\beta^n)=u_n(r)$ for $0\le n<242$. Define

$$
M(r)=-8r^2(r+1)\operatorname{Tr}\big(\lambda_r(\beta^{41}-\beta)\big),
\qquad B(r)=1-(r-1)^{20}.
$$

For **every positive integer** $m$ one has the following identity in $\mathcal O/\mathfrak p$:

$$
\boxed{B(m)\,M(m)^{40}=B(m)=B(m)\,L_m^{40}.} \tag{1}
$$

Indeed the trace is $u_{41}(r)-u_1(r)$, so $M$ is the [prime-step multiplier](../thirteenth/scan.md) for $1\le r\le39$. The triangular recurrences give the exact zero set of $M$ on $\mathbb F_{41}$ as $0,22,38,40$ and $41\nmid L_r$ for $1\le r\le39$. Subtracting 1 from these four residues gives the squares of $9,12,18,11$, respectively. If $B(m)\ne0$, the initial residue $r$ belongs to $[1,39]$ and $M(r)\ne0$. The [prime-step formula](../fifth/scalar.md) gives $L_m=M(r)^{(m-r)/41}L_r\bmod41$. Fermat's theorem gives (1). At $B=0$ both equalities hold directly. This also handles $m=1\bmod41$ without interpreting zero as a nonsquare. Thus $L_m=0$ implies $(\frac{m-1}{41})=+1$. The converse fails, for example at $m=2$.

The power-basis interpolation works for any list of 242 coefficients. It is the four-element zero set together with the nonvanishing of the seeds that gives the arithmetic assertion. The [next two coefficients](obstruction.md) constrain any attempt to use a single fixed orbit in other characteristics.

## 2. Least discriminant with the common ideal root

Consider negative fundamental discriminants $D'=-d$ for which 2 and 3 split. Require the common value $18$ of the two coefficients to be a root of $g_{D'}(T)=T^2-T+(1-D')/4\bmod41$. Also require splitting at the primes of first-discrepancy failure in rows 1 and 2 up to 100000. These primes are $7,443,9043$ by the [complete two-row data](../fourteenth/residues.txt). These are conditions on the **first** discrepancy alone.

**Claim.** The least possible $d$ is 32231. Splitting at 2 and 3 gives $D'\equiv1\bmod24$. The root condition is $D'\equiv(2\cdot18-1)^2\equiv36\bmod41$. Hence $d=743+984k$, $0\le k\le32$ if $0< d\le32231$. Test $(-d/\ell)=1$ for the three extra primes. The [list](selector.txt) shrinks from 33 to 15 to 6 to one, ending at $k=32$. The remaining integer is squarefree. The larger $d=39119$ also works, so absolute minimality matters.

## 3. A second minimum without the prime 41 as input

Here is an independent rule for choosing a field. Require splitting at 2 and 3 and at the primes of first failure for the first **three** rows through 100000 apart from 43. We exempt $(43,3)$ because both offsets are excluded by the [previous separate calculation](../fourteenth/scan.md). Thus the explicit split list is

$$
E=\{2,3,5,7,349,443,619,9043\}.
$$

For each odd prime $\ell\mid d$ use the first test only,

$$
R_\ell=\{0,-1\}\cup
\{i:1\le i\le\ell-2,\quad L_i\,\delta_1(\ell,i)=0\bmod\ell\}.
$$

For $D'=-d$ fundamental with 2 split, $d$ is odd squarefree and $d\equiv7\bmod8$. Require the character $(D'/\cdot)$ to take the value $-1$ on **all three** shifts $m-1,m-2,m-3$ for every independent assignment $m\bmod\ell\in R_\ell$ at the factors of $d$. This strong condition suffices for the local argument at a hypothetical zero. It allows primes with nonempty initial or multiplier root sets.

**Claim.** Again the least $d$ is 32231. By reciprocity this character is the product of $(\cdot/\ell)$ over the factors of $d$. Toggle only one coordinate between $0$ and $-1$. Constancy for shifts 1 and 2 forces $(2/\ell)=(3/\ell)=1$ for every $\ell\mid d$. Enumerate strictly increasing products of such primes up to 32231, including single primes. Retain $d\equiv7\bmod8$ with $(-d/p)=1$ at every odd $p\in E$. The complete list is

$$
8231,\quad12071,\quad21839,\quad24239,\quad32231.
$$

For each of the first four (all prime), the following data have $\ell\mid L_i$ and $(\frac{i-r}{\ell})=+1$. Each violates the required sign.

| $\ell$ | $i$ | $r$ |
|---:|---:|---:|
|8231|6772|2|
|12071|1039|3|
|21839|4255|1|
|24239|8503|1|

For the seed test [seed.cpp](seed.cpp) uses $F=W/x$, $K=xF^3$, $\beta_0=(W^2(WW')'-(WW')^2/2)/x$ and $z_0=1$, $jz_j=f(i-j)[x^j]Kz$ for $j< i$. All divisions are by units. It computes $4^{i-1}(i-1)!(i+1)[x^i]\beta_0z=L_i$ by the [reversed recurrence](../eighth/method.md). The array for $\beta_0$ starts at degree one. Each convolution sums at most $65535$ products of residues and uses unsigned 128-bit sums.

Finally $32231=167\cdot193$. At both primes $R_\ell=\{0,-1\}$ by the [complete tables](../sixth/spectrum.txt). The four integers $-1,-2,-3,-4$ have negative signs at 167 and positive signs at 193. This proves the rule, including every mixed choice of residues. Only now compute $D\bmod41$ and obtain 36 as in Section 2.

These are minimality results for specified local tests. Changing the shifts, the split list, the coordinate or the allowed residues can change the answer. For example 43 itself is inert in this field. The [selector check](selector.py) and [minimum check](minimum.py) reproduce the two searches with [exact output](minimum.txt).
