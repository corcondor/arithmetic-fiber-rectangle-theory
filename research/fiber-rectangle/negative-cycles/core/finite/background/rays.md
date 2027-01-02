# Nonvanishing on rays with arbitrary 5-adic height

Original idea by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara and AI. 31 December 2026. Unrefereed, computer assisted.

We use only $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ and its original integer evaluation $L_m=L_m(1)$, starting with $1,-36,1728,144000$. Write $\nu=\nu_5$, $\nu(0)=+\infty$. Here $m$ denotes depth, $n=m+1=k5^a$ with $5\nmid k$, and $a$ is a valuation unrelated to the row count.

* For each fixed $k$ at most **one** zero can occur among all $a\ge8$ with $5^{a+1}\ge k$. In particular there are no zeros far enough up any fixed ray.
* Simultaneously for **all** $1\le k\le10^{173}$, **all** $a\ge0$ and $m=k5^a-1\ge1$, one has $L_m\ne0$. Extra factors of 5 in $k$ may be absorbed into $5^a$.
* For $k\le 5^{\theta a}$ with $0< \theta<1/2$, the number of zeros up to $X$ is $O_\theta(1+\log\log X)$ for $X\ge3$.

This leaves unrestricted $k$ open. For an arbitrary interval the [parallel work on constant roots](../cusp/README.md) bounds the number of zeros in terms of the interval length, even after rescaling by a power of 5 as explained there. That result allows isolated zeros. Our ray statement excludes each individual zero for the indicated cofactors and uses no interval estimate. Page numbers below refer to the shifted line in the [48-page proof](../ternary/ternary.pdf) ([source](../ternary/ternary.tex)).

## 1. Two sides of the Laurent series

Set $w=1-t$, $\theta_t=t\,d/dt$. Write $D(n)$ for the earlier $D(-1+n)$. By pp. 20, 27, for $a\ge1$,

$$
S_m=\frac{L_m}{4^{m-1}(m-1)!},\quad
N_m=\frac{S_m}{n}=[t^n]w^{D(n)} P(n,w),\qquad
D(n)=5d(n)=5\sum_{i\ge1}d_i n^i,
$$

$$
d_i\in\mathbb Z_5,\qquad d_1\equiv1,\quad d_2\equiv3\pmod5,\qquad
c=D'(0)=5d_1.
$$

With $\mathfrak a$ the trajectory called $a(t)$ there, $V=1-\mathfrak a$, $\alpha_0=\theta_t V/V$, $U=(\alpha-\alpha_0)/n$, one has

$$
P(n,w)=(1-n)tV e^H U/2,\qquad
P(0,w)=V^2 U(0,w)/2 .
$$

Indeed at $n=0$ the normalized primitive $H$ is $\log(V/t)$, since its $\theta_t$ derivative is $\alpha_0-1$ and $V=t+O(t^2)$. Thus $P(0,1)=0$.

Write $B_j(n)=[w^j]P(n,w)$ for any integer $j$. We use

$$
\nu(B_j(n)-B_j(0))\ge a-1,\qquad
\nu B_j(n)\ge |j|/600-2 . \tag{1}
$$

The coefficients are integral restricted series in $n/5$ by pp. 13–17, 27. For $U$ use formal divisibility before specializing, or use that removing one factor $n=5(n/5)$ loses at most one digit and that $\alpha$ is constant modulo 5. This proves the first estimate. For the second, measure a term at index $j$ by its valuation minus $|j|/600$. Lower bounds on this quantity add under products. In $\alpha$ weight $i\ge1$ costs at most $100i$ in absolute Laurent index. After dividing by $n$, $U$ has bound $-1$. In $V$ weight $i$ costs at most $18i+1$ (p. 10), so $V$ and $t$ have bounds $-1/600$ each. In $H$ the index costs at most $100i$ and integration leaves valuation at least $i-\lfloor\log_5(100i)\rfloor$. For $i\ge4$ this is at least $i/4$, enough for the bound $1/4$ after subtracting $100i/600$. For $|j|\le300$ use $H\equiv0\bmod5$ from pp. 15–17, which covers the normalization constant. Thus $e^H$ has bound zero by $\nu(l!)\le l/4$. The products converge in the ordinary 5-adic topology, and (1) follows.

Define

$$
B_+=\sum_{j\ge0}B_j(0),\quad B_-=\sum_{j<0}B_j(0),\qquad
\Lambda=B_++(1-1/c)B_-=-B_-/c .
$$

The last equality uses $P(0,1)=0$. The [short calculation](rays.py) solves pp. 38–39 with $Y_1,Z_1$ as unknowns and checks the two residuals. It gives

$$
c\equiv89349038032526505\bmod 5^{25},\qquad
\Lambda\equiv7935850634869730\bmod 5^{24}.
$$

In particular $\Lambda\equiv5\bmod25$ and $\nu\Lambda=1$. Use $c=-[w^{-1}]\big((Z_1+1)/t\big)$ and $B_-=\sum_{j<0}[w^j]V^2 Z_1/2$. Only one digit is lost in the division.

## 2. A binomial ratio, including the negative indices

Write $D=D(n)$, $Q=\binom{D}{n}$ and $v_Q=\nu Q$. If $Q\ne0$ and $2\le b< a$, then

$$
\boxed{\quad\nu\left(\frac{N_m}{(-1)^n Q}-\Lambda\right)\ge
\min\left(a-b,\ a-2,\ \left\lfloor5^b/600\right\rfloor-3-v_Q\right).\quad} \tag{2}
$$

Indeed,

$$
N_m=(-1)^n\sum_{j\in\mathbb Z} B_j(n)\binom{D+j}{n}.
$$

The Laurent tails $|j|\ge5^b$ in the ratio and in $\Lambda$ satisfy the last bound by (1), integrality of binomial coefficients on $\mathbb Z_5$ and $\nu(1-1/c)=-1$. For $0< j<5^b$,

$$
\frac{\binom{D+j}{n}}{Q}=\prod_{i=1}^j\left(1+\frac{n}{D-n+i}\right)
\equiv1\bmod 5^{a-b+1}.
$$

For $j=-l$, $0< l<5^b$, the product becomes

$$
\prod_{i=0}^{l-1}\left(1-\frac n{D-i}\right).
$$

All factors except the first are again $1\bmod 5^{a-b+1}$. The first has valuation $-1$ and differs from $1-1/c$ by a quantity of valuation at least $a-1$ since $D/n=c+O(5^{a+1})$. The first inequality of (1) loses at most one further digit in the products. This proves (2), also including $j=0$.

## 3. What a zero would force

For $a\ge8$ put

$$
T_a=\left\lfloor5^{a-2}/600\right\rfloor-5,\qquad y=D(n)/5^a .
$$

Then $T_8=21$ and $T_a\ge 2a+2$. Factoring out $D/n$ in $Q$ leaves the product of $(D-i)/i$ over $1\le i< n$. Only multiples of $5^a$ can contribute to its valuation. Consequently

$$
v_Q=1+\nu\binom{y-1}{k-1}.
$$

If $v_Q\le T_a$, (2) with $b=a-2$ gives the exact formula

$$
\boxed{\nu L_m=\nu((m-1)!)+a+2+\nu\binom{y-1}{k-1}}. \tag{3}
$$

If $v_Q>T_a$, including $Q=0$, some $1\le i< k$ satisfies $\nu(y-i)\ge T_a$. For finite valuation, count the indices $1\le i< k$ in the class of $y$ modulo $5^j$. Subtract $\lfloor(k-1)/5^j\rfloor$ for each $j\ge1$. Each excess is 0 or 1, and the sum is at least $T_a$. An index with the claimed precision follows. For $Q=0$ one of the factors vanishes exactly.

Since $y=ck+5^{a+1}d_2 k^2+O(5^{2a+1})$ and $5\nmid d_2 k$, a necessary condition for a zero is therefore

$$
\boxed{\quad 1\le i<k,\qquad \nu(ck-i)=a+1 .\quad} \tag{4}
$$

For fixed $k$ and two heights in the stated range, both $i$'s agree modulo $5^{1+\min(a_1,a_2)}\ge k$, so they agree as integers. The exact valuation forces the heights to coincide. In fact for fixed $k$ at every sufficiently large $a$, $v_Q\le a+2$ by the same counting argument, since no $i$ can be closer than valuation $a+1$ unless (4) holds. Hence (2) with $b=\lfloor a/2\rfloor$ gives the 5-adic limit $N_m/((-1)^nQ)\to\Lambda$.

## 4. One possible exception in an entire window

Fix $A\ge8$. There is at most one pair $(k,a)$ with $5\nmid k$, $a\ge A$ and $k\le5^{(A+1)/2}$ giving a zero. Indeed $i_1 k_2-i_2 k_1$ is divisible by $5^{A+1}$ and is strictly smaller in absolute value, so the two fractions $i/k$ agree. By (4) the heights agree. At this common $a$, the two values of $D(k5^a)/(k5^a)$ agree modulo $5^{T_a}$ because each approximates that fraction. For distinct $k_1,k_2$ their difference has valuation exactly $a+1+\nu(k_1-k_2)$, by the unit $d_2$ in the expansion. This is less than $T_a$, a contradiction. To obtain the counting assertion take geometric blocks of integers $A\le a< \lfloor\lambda A\rfloor$ with $1< \lambda<1/(2\theta)$, starting sufficiently far out and using the right endpoint as the next left endpoint. There are $O_\theta(1+\log\log X)$ blocks up to $\log_5(X+1)$, and the bounded initial range contributes a constant.

## 5. A uniform certificate for all heights

For $a<500$ and $k\le10^{173}$, use $k5^a<10^{1153}$ and the [finite bound of Part XVII](../seventeenth/README.md). For $a\ge500$ a zero forces $i\equiv sk\bmod 5^{500}$ with $s=c\bmod 5^{500}$. The [first derivative computation](first.py) repeats [the previous coefficient solver](../ternary/jets.py) only through order one in $n$, changing the polynomial coefficient ring to support the higher precision. Both linear equations are checked at full precision. Its output [slope500.txt](slope500.txt) lists the order, residue and support bounds.

In the lattice generated by $(1,s),(0,5^{500})$ the two integer vectors $A,B$ in [rays.txt](rays.txt) have determinant of absolute value $5^{500}$ and satisfy the congruence. They give a basis with

$$
2|A\cdot B|\le\|A\|^2\le\|B\|^2,\qquad \|A\|^2>2\cdot10^{346}.
$$

The checks are [integer comparisons](rays.py). Every nonzero $pA+qB$ has squared length at least $(p^2-|pq|+q^2)\|A\|^2\ge\|A\|^2$. But $(k,i)$ would have squared length below $2\cdot10^{346}$. This proves the simultaneous claim.

The result exploits the extra digit of information in the valuation equality (4). It does not assert irrationality of $c$, rule out all rational approximations to the analytic graph, or establish nonintegrality of the earlier 11-adic root.
