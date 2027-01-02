# Recovering the component from several observations

Yuta Shibahara (corcondor) and AI, 2 January 2027. Unrefereed. See [the setup and the formulas for $T_j$](local.md), [the finite poles](finite.md) and [the group calculation](groups.md).

## 1. Global residue equations

Let $p=6f+1\ge13$, $p\ne2689$. The labels $h$ above infinite time are the roots of the Hasse polynomial $H$. Write $S$ for the unknown subset on the distinguished component and $b=|S|$. Its function field $K$ is separable of degree $1+pb$ over $k(u)$ where $k=\overline{\mathbb F}_p$. Let $z_1,z_2$ be the roots of $1250z^2-9375z+14553$, $m_i$ the nonzero pole counts with multiplicity over one square root of $z_i$, and $\delta$ the tame count at the scaled equilibrium $(-6,18)$ over zero.

Apply the [residue theorem on the smooth projective normalization](https://mathweb.ucsd.edu/~eizadi/203C/203C-2025/203C-2025-05-20.pdf#page=3) to $u^{2j}\rho\,du$ for $1\le j<p/2$. The distinguished point at infinity gives $-c_j$. Each other point at infinity gives $T_{2j}(h)$. Above $\alpha^2=z_i$ the terms in (1) of the finite pole calculation give $e(9/5-6j)z_i^{j-1}$ at a point of index $e$. Indeed one may take the residue on the base and multiply by $e$. At zero there is no contribution unless $j=1$. Then the differential is $U_*\,du/u$, giving $e\overline U_*$, also valid in wild ramification by writing $u=y^e$ times a unit. Thus wild points at zero do not enter. Summing gives
$$
 \begin{aligned}
 66 b + 42(m_1+m_2)+30\delta&=5,\\
 \sum_{h\in S} T_{2j}(h)
   &= c_j+(12j-18/5)(m_1z_1^{j-1}+m_2 z_2^{j-1})\quad (j\ge2).
 \end{aligned}
 \tag{1}
$$
The equalities are in characteristic $p$. Use $c_1=-1$, $c_2=5$ and $T_2=-66/5$. No assumption of tame ramification at infinity has been made.

## 2. An inexpensive conditional test

If $P_6$ is irreducible over the prime field, Frobenius and time reversal give $m_1=m_2=m$. If also $-S=S$, (4) of the local calculation gives $\sum T_4=123b$. Thus
$$
 66b+84m+30\delta=5,\qquad 123b-153m=5.
 \tag{2}
$$
For $\delta=1$ this forces $b=m=f$: the determinant is $-20430=-90\cdot227$, $(f,f)$ satisfies (2), and both unknown counts are in $[0,f]$. For $\delta=0$ it forces
$$
 1362b\equiv79,\qquad1362m\equiv19\pmod p.
$$
If $b=0$, the first congruence permits only 79. If $m=0$, then $p=19$, where $66b=5$ has no solution $0\le b\le3$. Otherwise $1362b=79+xp,\ 1362m=19+yp$ with $0\le x,y\le226$. Enumeration of the possible invertible classes $p\equiv1\bmod 6$ modulo 1362 gives
$$
 (p\bmod1362,x,y)=(61,155,89),(325,71,155),(565,77,53),(877,149,191).
$$
This is only a necessary condition. For instance if $97$ is nonsquare and $p$ avoids those classes and $79$, the stated irreducibility and sign-stability hypotheses force the full component. In the finite classification below **neither hypothesis is imposed**.

## 3. Consequences for the third candidate

Assume $r=-1/6$ gives an identically singular determinant on the main component. Let $a_\infty$ count all labels (over the algebraic closure) where $[q^4]R_h=0$. Let $d_i$ be the bounds for $m_i$ from [the finite obstruction](finite.md), taking $f$ when the row 5 test vanishes. Then $b\le a_\infty$, $m_i\le d_i$. If $Z^3-6Z^2-4Z+4$ has no root in the prime field, then $\delta=0$ and
$$
 66a_\infty+42(d_1+d_2)\ \ge\ p+5 .
 \tag{3}
$$
Indeed the left side of the first equation of (1) is a nonnegative integer divisible by 6, congruent to 5. It cannot be 5 itself. Any further verified pole obstruction can decrease $a_\infty$ in this argument.

If $d_1=d_2=0$, then $\delta=0$ requires $p\equiv61,37\bmod66$ and $\delta=1$ requires $p\equiv25,13\bmod66$. To see this write $66b=5-30\delta+\ell p$, where $0\le b\le f$. For $\delta=0$ we have $\ell=1,7$ by reduction modulo 6 and the size bound. For $\delta=1$ use $25\le66b+25\le11p+14$ and $\ell\equiv1\bmod6$, again giving $1,7$. These implications require no balance assumption on $S$.

In all applications the equations are filters. We only claim sufficiency for recovering a component if a unique possibility survives and a true component is already known to exist.

## 4. Exhaustive classification at 24 primes

For every prime $13\le p\le257,\ p\equiv1\bmod6$, use the following finite procedure.

1. Factor $H$ over $\mathbb F_p$. Include or omit each Frobenius orbit as a whole. No other grouping is assumed. Compute the traces on each orbit in its own residue field. In the code $h$ and $-h$ may be evaluated using the same field, but distinct conjugacy orbits are independent choices.
2. Enumerate $0\le m_1,m_2\le f$, with $m_1=m_2$ when $P_6$ is nonsplit. Form the right sides of (1) for $2\le j\le\min(7,\lfloor p/2\rfloor)$. Do **not** use the first equation or any $\delta$ constraint here.
3. Compute subset sums of the trace vectors in two groups. For each target and right sum, count the left sums equal to their difference, retaining multiplicities. This is the additive convolution of the two counting functions. No floating point or random projections enter. Append one coordinate at a time until only one possibility remains or the list of coordinates is exhausted.
4. Check explicitly that the all-label set with $m_1=m_2=f$ is always among the candidates. When unique, it must be the actual solution. In particular it gives the **full** degree, since the theorem at infinity counted all other possible sheets. For the two exceptions use the earlier [rational formulas](../rational/README.md). Their actual set is empty.

[profiles.txt](profiles.txt) records the counts. For $p=199$ the successive numbers after $T_4,T_6,T_8,T_{10},T_{12}$ are $12182438,60917,289,2,1$. Every nonexceptional case is decided by $T_{12}$ or earlier. The upper limit $T_{14}$ allows another measurement at the exceptions and does not resolve them.

**Theorem with a finite certificate.** For this set of 24 primes, the marked component has degree $1$ for $37,79$, and $1+p(p-1)/6$ in the other 22 cases. In each of those 22 cases both $m_i=f$. In particular the label $128$ at $181$ and the label $0$ at $19$ with vanishing fourth residual coefficient are on the distinguished component. Their sixth coefficients are nonzero. These are statements about the equation of motion in characteristic $p$. They do not assert that the original integer sequence never vanishes.
