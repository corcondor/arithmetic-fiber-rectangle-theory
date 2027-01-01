# One original positive measure suffices, with three moment indices

Yuta Shibahara (corcondor) × AI. Unrefereed derivation, 1 January 2027.

We answer the positive-measure question using **one** of the original
two measures in [Odd forests, Theorem 4](../hamming/Odd_forests_and_brackets.pdf#page=7).
The model, the size sequence, the variable pair and the measure all stay
fixed. No constant below requires division by the unknown diagonal value.
The price is a rational calibration using unequal tuples of charges.

## 1. The cutoff and its sign

Use the notation of [the one-pair comparison](../squareprobe/fixed.md).
Take $m\ge2,\ h=4m+2=2d,\ k=m+1$. Choose either $i=E$ or $i=O$.
Let $q_1,\ldots,q_b$ list the **nonzero** background charges with
multiplicities after balancing the spins. These are all $h-2j$ with
multiplicity $\binom hj$, for $j$ even in $E$ and odd in $O$.
Zeros may be included everywhere. Additional constant pairs have
zero charge. Use $x=\tanh^2(|X_+-X_-|/N)$, and set
$$
     \ell_i(p)=\mathscr D_m\int p(x)\,d\mu_i(x),
     \qquad \ell_{i,r}=\ell_i(x^r).
$$
As in [the spin test](../squareprobe/spin.md), $\mathscr D_m$ first
extracts $N^{-h-m}$ and pairs with the specified primitive Lie
element of weight $3m+2$. It acts on the lifted asymptotic expansion.
In particular, it does not act on one measured real number.

**Theorem.** Let $s=3$ for $m=2$ and $s=m+2$ for $m\ge3$.
Then for either original measure
$$
 \ell_{i,r}=0\quad (r>s),\qquad
 \ell_{i,s}\ne0,\qquad \operatorname{sign}\ell_{i,s}=
 \begin{cases}-1&m=2,\\+1&m\ge3.\end{cases}                     \tag{1}
$$
At the cutoff the values are the same for $E,O$. This tests a
proper sub-boundary in the triangle model, since $s<d$.

**Proof.** For $c=(-q_1,\ldots,-q_b,t,-t)$ put
$$
 J_i(t)=\sum_{\substack{T\subseteq[b+2]\\|T|=k}}
             H_m((c_j)_{j\in T}),\qquad
 a_j(p)=[y^{2j}]\cosh^h y\,p(\tanh^2 y).
$$
Here $H_m$ is [the grid polynomial (3)](cut.md), with signs
and factorials included. Expanding the extra pair by the two
marks $t,-t$ gives
$$
     \boxed{\ell_i(p)=\sum_{j=0}^{d} a_j(p)(2j)![t^{2j}]J_i(t).} \tag{2}
$$
Indeed the Taylor coefficient of total degree $l$ in the background
and the pair carries $N^{-l}$ before the rank expansion. The two
independent degree bounds in [cut.md, §2](cut.md) require $l\ge h$
and $h+m-l\ge m$. Thus $l=h$ and we use exactly the leading
$\epsilon^m$ rule of [cut.md, (11)](cut.md). The same extraction
in the earlier lift uses the depth and Taylor bounds in
[spin.md](../squareprobe/spin.md) and the leading mixed-moment
polynomial. Here $J_i(t)$ is even by exchange of the last two marks.
The factorial in (2) undoes the exponential generating convention
of the charge pair. The absolute value in $x$ is immaterial.

Write $\sigma=(-1)^{m+1}$ and $D_m=2^{2m+1}m^2(m-1)!$. By
[the symbol identity](../squareprobe/kernel.md),
$$
 H_m(c)=\sigma D_m\left(\prod c_j^2\right)\mathcal P_m(c),
 \qquad\deg\mathcal P_m=2m.
$$
One active pair label gives degree at most $2m+2$ in $t$, both
give degree at most $2m+4$. For $m\ge3$ and $r=m+2$ the leading
coefficient of $\cosh^h y\tanh^{2r} y$ is 1. Consequently
$$
 \ell_{i,s}=(2m+4)!\,\sigma D_m\,
       \mathcal P_m(1,-1,0^{m-1})\,e_{m-1}(q_1^2,\ldots,q_b^2),
                                                                    \tag{3}
$$
where $e_j$ is the elementary symmetric polynomial. The last factor
is positive and common to both laws by Newton identities: every
charge power sum below $h$ agrees by the elementary parity filter.
The middle signed factor is positive by
[pairs.md, (4)](../squareprobe/pairs.md). Higher powers give zero.

At $m=2$ this signed factor vanishes, since
$\mathcal P_2(1,-1,z)=z^4-10z^2$. Put $p_j=\sum q_\nu^j$.
The $t^6$ contributions with one active pair mark have factor
$2e_2=p_2^2-p_4$, since $\mathcal P_2(1,0,0)=1$. The two-mark
factor is $-10p_4$. Thus $\ell_{i,4}=0$ and
$$
 \ell_{i,3}=6!\,\sigma D_2(p_2^2-11p_4)<0,\qquad
          p_2=5120,\quad p_4=143360.                            \tag{4}
$$
This proves (1). In fact $\ell_{E,r}=\ell_{O,r}$ for **all**
$r\ge1$ by [the comparison theorem](../squareprobe/fixed.md).

## 2. A strictly positive weight selected without an equal-tuple evaluation

Let $n_q$ count occurrences of charge $q$. Form
$$
 A_i=\sum_q \binom{n_q}k q^h,\qquad
 B_i=\sum_{\substack{T\subseteq[b],\,|T|=k\\
                  (q_j)_{j\in T}\ \mathrm{not\ constant}}}
               H_m((-q_j)_{j\in T})
           +\sum_{j=1}^{s} a_j(1)\,
                              (2j)![t^{2j}]J_i(t),              \tag{5}
$$
where
$a_j(1)=[y^{2j}]\cosh^h y$.
The first sum has **no equal tuple**. In the second sum only terms
containing a formal $t$ or $-t$ are used. They can be computed as
polynomials, or by interpolation at values avoiding constant tuples.
In particular these data do not require $H_m(\mathbf1)$ as input.
They can be expensive and depend on this particular Lie element.

By (2) and homogeneity, $\ell_i(1)=A_i H_m(\mathbf1)+B_i$.
Both $A_i$ are positive: $j=1$ supplies $h$ copies of a nonzero
charge in $O$, and $j=2$ supplies $\binom h2$ in $E$.
Now set
$$
      v_i=-B_i/\ell_{i,s},\qquad
      p_v(x)=1+v x^s+v^2 x^{s+1}.
$$
For every real $v$ and $0\le x\le1$,
$$
 p_v(x)=1-\tfrac14 x^{s-1}
           +x^{s-1}\left(vx+\tfrac12\right)^2\ge\tfrac34 .
$$
The term ensuring this bound is killed at its highest degree by
(1). It follows exactly that
$$
 \boxed{\mathscr D_m\int p_{v_i}(x)\,d\mu_i(x)
          =(-1)^{m+1}8m\,m!\,A_i L_m.}                         \tag{6}
$$
This uses just moment indices $0,s,s+1$, all at most $d$. In the
original wording these are available from the empty boundary and
matchings having $s,s+1$ edges, with the nonzero known factors of
Theorem 4 in Odd forests. No large powers beyond the available row
count are required. One may also use the square
$(1+\tfrac12 v_i x^s)^2$ for (6) if all distance moments are admitted;
this alternative needs index $2s$ and has no uniform lower bound.

## 3. What positivity can and cannot do

The very same family gives
$\ell_i(p_v)=\ell_i(1)+v\ell_{i,s}$. As $v$ runs over the rationals
this takes **every rational value**, even though the integrands
are uniformly bounded below by $3/4$ and the measure has full support.
At $v=v_i$ this is a transfer identity for the precise conjecture.
It does not bound the extracted value away from zero. It rules out
an inference from positivity of the original integrand and measure
alone, even within these three moment indices. It does not rule out
an argument that uses further identities special to the bracket.
