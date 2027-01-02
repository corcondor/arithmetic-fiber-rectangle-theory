# A simple complex zero of the Newton trajectory and its action

Yuta Shibahara's signed-graph research project. AI-assisted mathematical argument and interval computation. Unrefereed.

Take the solution $\rho''=2\rho(1-u\rho)$ with $\rho(u)=1/u+O(u^{-3})$ at positive infinity. This is the real solution constructed in [Part IX](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/ninth/trajectory.md). Define a primitive by

$$
Q'(u)=(4\rho(u))^{1/3},\qquad
Q(u)-\tfrac32\,4^{1/3}u^{2/3}\longrightarrow0\qquad(u\to+\infty),
$$

with positive cube root on the positive ray. The integrable remainder in $Q'$ guarantees uniqueness.

**Certified result.** Continue $\rho$ from $0$ along the segment to
$c=-4.12676114638+1.34707087480\,i$. The continued germ on $|u-c|<1/28$ has exactly one zero $u_*$ in $|u-c|<10^{-10}$, counted with multiplicity. There are no more zeros within $2\cdot10^{-9}$ of $c$. The path for $Q$ follows the segment only as far as

$$
u_e=c\left(1-\frac8{1024}\left(\frac78\right)^{130}\right),
$$

then goes straight to $u_*$. No point before the last endpoint on this path is a zero. On this branch,

$$
\left|Q(u_*)-(-1.6080289004+6.2606584930\,i)\right|<10^{-9},\qquad
\operatorname{Im}Q(u_*)<2\pi-0.022 .
$$

Complex conjugation gives the reflected result.

The action is natural because the highest derivative of $P$ in $u$ is $-(4\rho)^{-1}\partial_u^3$ and becomes $-\partial_Q^3$ in this coordinate. This certificate concerns one specified continuation. No assertion of dominance of this action, an asymptotic frequency for $L_m$, or exclusion of all integer zeros follows from this certificate alone.

## 1. Reproduction

Use Python 3 with python-flint 0.9.0, assertions enabled, and the two files in the same directory.

~~~sh
python3 -B zero_path.py
python3 -B action.py
~~~

[Zero check](zero_path.py) · [Zero output](zero_path.txt) · [Action check](action.py) · [Action output](action.txt)

The first check is independent of the action computation. The two input balls at zero are outward enclosures of the endpoints in [orbit.txt](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/ninth/orbit.txt), reproducible by [orbit.py](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/614f641f14d8edb1f491e9511fd3807476cc4f4c/research/fiber-rectangle/negative-cycles/core/finite/ninth/orbit.py). Arithmetic uses real and complex balls at 256-bit precision, with exact rational arithmetic for tail constants. The decimal string inputs to Arb enclose the indicated decimal rationals.

## 2. Local analytic disks and the zero

Let $(u,r,v)$ be any current position, value and derivative. Put $R=1/28$, $a=|r|+4$, $b=|u|+R$. The script checks

$$
R|v|+R^2 a(1+ba)<4,\qquad R^2(1+2ba)<1 .
$$

The integral equation at $u$ has initial polynomial $r+vz$ and the twice-integrated right-hand side $2\rho(1-(u+z)\rho)$. In the sup norm on the closed disk of radius $R$, the first inequality gives a self-map of $|\rho-r|\le4$ and the second gives a contraction. Integrations are along straight segments. Analyticity in the interior and uniqueness follow.

For every step $h$ we check $8|h|< R$. Set $Y(z)=\rho(u+hz)=\sum y_jz^j$. The program computes through $N=72$ by matching the equation

$$
Y''=2h^2(Y-(u+hz)Y^2).
$$

For $j\ge1$ the Cauchy bound is $|y_j|\le4/8^j$. At $z=1$ the value tail is at most $e=4/(7\cdot8^N)$ and the derivative tail in $z$ is at most $(N+2)e$. To enclose $\rho'$ we keep $v$ as the first term and divide the remaining derivative terms by $h$. All these error disks are covered by boxes with both radii equal to the disk radius.

After $1024$ steps $h=c/1024$ the program verifies the local disk once more at $c$. It checks

$$
|\rho(c)|+H(d)<d|\rho'(c)|,\qquad
H(d)=4(d/R)^2/(1-d/R)
$$

at $d=10^{-10}$ and, in the action script, at $d=2\cdot10^{-9}$. The term $H$ bounds the Taylor tail of order two and higher on $|u-c|\le d$. Comparing with $\rho'(c)(u-c)$ by Rouché proves both zero counts. In particular the unique zero is simple.

## 3. Continuation of the cube root

For every step that integrates $Q$, the additional test is

$$
\sum_{j=1}^N2^j|y_j|+\frac4{3\cdot4^N}<\frac{|r|}{2}.
$$

The omitted terms at $|z|\le2$ are covered by the second summand. Thus $Y$ is zero-free, and $g=Y/r-1$ satisfies $|g|<1/2$ there. The analytic root $G=(1+g)^{1/3}$ with $G(0)=1$ has $|G|<2$. Its coefficients follow from $3(1+g)G'=g'G$. For $G(1)$ and $\int_0^1G(z)\,dz$, each tail is bounded by $2/2^N$. If $w$ is the current cube root, $wG(1)$ is the next root and $hw\int_0^1G(z)\,dz$ is the increment in $Q$. This rule never resets the branch by taking a principal root at an intermediate complex point.

From $0$ use $1016$ steps of $c/1024$ followed by $130$ steps $h=(c-u)/8$. The resulting $u_e$ is in the larger zero-count disk of radius $D=2\cdot10^{-9}$. All the preceding segments are zero-free by the additional test, and analytic uniqueness along the common segment identifies the solution with the one in Section 2. On the last segment from $u_e$ to $u_*$ the only zero is at the endpoint by the larger disk test. The length is at most $2D$ and throughout the disk

$$
|\rho|\le M=|\rho(c)|+D|\rho'(c)|+H(D).
$$

Consequently $2D(4M)^{1/3}$ bounds the last integral in absolute value. This already certifies the imaginary part of $Q(u_*)$ since $Q(0)$ is real.

## 4. Normalization at positive infinity

The real integral from $0$ to $U=24$ is computed with $24\cdot256$ steps of size $1/256$. To obtain $Q(U)$ use $n=14$, $b=2n+2$, $t=u^{-2}$ and

$$
P_n=\sum_{j=0}^{n}c_jt^j,\quad R_n=P_n/u,\quad
c_0=1,\quad c_j=-j(2j-1)c_{j-1}-\sum_{k=1}^{j-1}c_k c_{j-k}.
$$

Write $C_n$ for the degree-$n$ truncation of $P_n^{1/3}$ with constant term 1. Define

$$
d(t)=u(R_n''-2R_n+2uR_n^2),\qquad e(t)=C_n^3-P_n,\qquad
\|f\|=\sum_k |f_k|U^{-2k}.
$$

The first two polynomials vanish through degree $n$. Put $A=\|P_n-1\|$ and $E=2\|d\|/b$. For $u\ge U$,

$$
Y=\sqrt{2(\rho-R_n)^2+(\rho'-R_n')^2}\le E(U/u)^b .
$$

Indeed, the differentiated asymptotics in Part IX give $Y=o(u^{-b})$. The oscillator equation for the error gives the integral inequality from infinity with integrand bounded by

$$
3A(U/u)^2Y +uY^2+\|d\|(U/u)^b/u .
$$

Inserting the claimed bound on a tail and integrating gives, relative to $E(U/u)^b$, a factor at most

$$
\frac{3AU}{b+1}+\frac{U^2E}{2b-2}+\frac12<1.
$$

The strict inequality is checked over the rationals and proves the claim by continuation.

The program verifies $A+UE<1/4$ and $\|C_n\|-1<1/4$. Both $(u\rho)^{1/3}$ and $C_n$ then exceed $3/4$. The absolute difference is bounded by that of their cubes, hence by

$$
\|e\|(U/u)^b+UE(U/u)^{b-1}.
$$

Integrating after multiplication by $(4/u)^{1/3}$ gives

$$
\left|\frac{Q(U)}{(4U^2)^{1/3}}-
\sum_{k=0}^{n}\frac{[t^k]C_n}{U^{2k}(2/3-2k)}\right|
\le \frac{\|e\|}{b-2/3}+\frac{UE}{b-5/3}.
$$

Subtract the real integral from $0$ to $U$, then add the complex integral of Section 3. This proves the stated enclosure.

