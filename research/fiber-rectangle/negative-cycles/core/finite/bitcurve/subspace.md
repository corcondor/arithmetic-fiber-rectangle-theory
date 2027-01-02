# An arithmetic alternative for the two residue constants

**Yuta Shibahara (corcondor) × AI**, 2 January 2027. Unrefereed.
Use $c,U,b,X,Y$ and (1)–(7) of [the two-scale calculation](scales.md).
A *strong occurrence* is a pair $(b,r)$ on the upper swap family with
$v(h_m)\ge 2b-2$. A zero of the original scalar on this family is
automatically such a point. Put $N(B)=\#\{(b,r):9\le b\le B,\ (b,r) \text{ strong}\}$.

The last implication for zeros was also obtained, in a wider region,
in [Bit windows](../hamming/words/README.md). Here we include strong
occurrences, isolate the two separate arithmetic assumptions, and
deduce growth rates. For an extension to the larger region for zeros
see [certificate §6](certificate.md#6-uniform-extension-to-the-larger-window).

**Conclusions.**

* If $c$ is rational, there are finitely many strong occurrences.
  More explicitly, for $c=a/d$, $d>0$, in lowest terms, every
  occurrence which has a successor has
  $2^{b-3}<4d+2|a|$. There is at most one later occurrence.
* If $c$ is algebraic over $\mathbb Q$ and occurrences are infinite,
  successive scales satisfy $b_{i+1}/b_i\to\infty$. Thus
  $N(B)=o(\log B)$. For instance a positive limsup of $N(B)/\log B$
  would prove that $R(0)$ is transcendental.
* If $U$ is algebraic, an infinite sequence of successive occurrences
  satisfies $\liminf b_{i+1}/b_i\ge2$. Consequently
  $\limsup N(B)/\log_2 B\le1$.
* If **both** $R(0)$ and $R'(0)$ are algebraic over $\mathbb Q$,
  there are only finitely many strong occurrences. Equivalently,
  infinitely many such occurrences imply the transcendence of at
  least one of these two constants. In particular this is a
  necessary condition for infinitely many zeros on the family.

Here algebraic refers to numbers over $\mathbb Q$ embedded in
$\mathbb Q_2$. We have not made any assumption on the arithmetic of
the constants in the unconditional [finite certificate](certificate.md).
In particular we do not assert they are periods to which a period
conjecture for real numbers applies.

## Proof

The external input is the $p$-adic Subspace Theorem of Schlickewei,
in [Bilu, Theorem 2.3, Séminaire Bourbaki 967](https://www.numdam.org/item/AST_2008__317__1_0.pdf#page=5).
For the real place and 2 we use three independent algebraic forms at
each place. Whenever the product of the six local absolute values
on an integer triple is below a fixed negative power of its maximum
norm, those triples lie in finitely many proper rational linear
subspaces. Our triples have first coordinate 1.

Let $b,b+t$ be successive scales. There is at most one point on each
scale by §3 of the two-scale calculation. Along an infinite sequence
we have $t\to\infty$ by (7). Use $Q=\pm2^t$ as there.

For rational $c$ the nonzero integer $dA-(1-Q)a$ is divisible by
$2^{2b+t-3}$ by (7), since $d$ is odd. Its absolute value is
strictly less than $(4d+2|a|)2^{b+t}$, which proves the first claim.

Suppose $c$ algebraic irrational and $t\le Cb$ infinitely often for
some fixed $C$. On $(1,Q,A)$ take the real coordinate forms, and at 2
the first two coordinates and $A-(1-Q)c$. The product is bounded by

$$
2^t\cdot4\,2^{b+t}\cdot 2^{-t}\cdot2^{-2b-t+3}=32\,2^{-b}.
$$

Since the height is $O(2^{(1+C)b})$, the theorem applies. Infinitely
many of the triples must obey one fixed nontrivial rational linear
relation. But their 2-adic limit is $(1,0,c)$, so both the first and
third coefficients of the relation vanish. Since $Q\ne0$ the second
also vanishes. This contradiction proves the second claim, using
$c^2=20/R(0)$. For the counting assertion use any fixed geometric
ratio greater than 1 on a sufficiently late tail.

For $U$ algebraic irrational replace $A$ by $B$ in the triples, and
the last form by $B-(Q-1)U$. Now the product is $O(2^{t-b})$, the
height $O(2^t)$, and the 2-adic limit $(1,0,-U)$. Thus $t\le(1-\eta)b$
cannot occur infinitely often for any $\eta>0$. For rational $U$
the same conclusion follows by clearing its odd denominator in (7)
and comparing the absolute value with $2^{b-2}$. Taking geometric
ratios arbitrarily close to 2 gives the claim on the limsup.

Finally if both $c,U$ are algebraic, use $(1,X,Y)$ and the form
$Y-c-UX/2$ at 2. The product is at most

$$
24\,2^{2b}2^{-b}2^{-2b+3}=192\,2^{-b}.
$$

A fixed rational relation on infinitely many such triples would
pass to the limit $(1,0,c)$. For $c$ irrational this is impossible
as before. The rational case has already been disposed of.
Algebraicity of $R(0),R'(0)$ is equivalent to that of $c,U$ by
the explicit expressions and $p_0\ne0$.

## A quantitative obstruction independent of algebraicity

Even without algebraicity, close pairs require special rational
approximations. For a nonrational $z$ define

$$
\mu_{\pm}(z)=\limsup_{t\to\infty}
\ \max_{\substack{\sigma=\pm1,\ n\in\mathbb Z\\ |n|\le96\cdot2^t}}
\frac{v((\sigma2^t-1)z-n)}{t}.
$$

If infinitely many pairs have $b_{i+1}\le(1+\theta)b_i$, and $U$
is irrational, then (7) gives $\mu_{\pm}(U)\ge1/\theta$.
The argument for $U$ shows $\mu_{\pm}(U)\le1$ for algebraic irrational
$U$ (apply the same proof to the maximizing numerators). Rounding to a
residue modulo $2^t$ gives the reverse inequality. This restricted
exponent is not the usual irrationality measure with all denominators.

If $c$ is irrational and we ask only for $v(h_{m_i})\ge(1+\eta)b_i$
at two scales, $0< \eta<1$, the error in the first approximation of
(7) still has valuation at least $(1+\eta)b+t$ for large $b$.
The same proof for $c$ works when $t\to\infty$. For bounded $t$ one
can pass to fixed $Q$ and use the two-dimensional theorem on $(1,A)$
with $A-(1-Q)c$ at 2. Thus for algebraic irrational $c$ the ratio
conclusion persists at every such lower threshold. Likewise if $c$
is algebraic irrational and $U$ algebraic, the last argument on
$(1,X,Y)$ gives $v(h_m)\le(1+o(1))b$ uniformly in $r$.
None of the finiteness statements identifies a last possible zero.
