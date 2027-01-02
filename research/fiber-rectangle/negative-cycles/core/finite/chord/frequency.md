# How often can any word at weight 3r + 2 survive the binary test?

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara proposed studying binary carries and what
survives after summation. AI derived the walk, generating function,
asymptotics and exact checks. This counts **available observations**,
not zeros of the prescribed bracket.

## 1. Counting theorem

Let $B(X)$ count $1\le r<X$ for which **some** admissible word at
$w=3r+2$, depth $r$, has [leading bit](unbalanced.md) 1. For
$r\ge2$ these are also exactly the depths where that bit can be
prescribed independently of all successive odd cuts, by the
[joint image theorem](support.md).

Set $C_k=B(2^k)$, $C_0=0$. Let $\rho$ be the power series with zero
constant term satisfying $\rho=z^2(1+\rho^2)/(1-z)$. Then
$$
 \boxed{(1-z)\sum_{k\ge1} C_k z^k
   =z+z^2+(1+2z)\frac{\rho}{1-\rho}
                            -z\,\frac{z\rho}{1-z\rho}.}          \tag{1}
$$
In particular
$$
      B(2^k)=\frac{4}{\sqrt{6\pi}}\frac{2^k}{\sqrt{k}}
                              (1+O(k^{-1})).
$$
But the leading constant does **not** extend to arbitrary endpoints:
$$
 \boxed{\begin{aligned}
 \liminf_{X\to\infty}\frac{B(X)\sqrt{\log_2 X}}X
       &=\frac4{\sqrt{6\pi}},\\
 \limsup_{X\to\infty}\frac{B(X)\sqrt{\log_2 X}}X
       &=\frac6{\sqrt{6\pi}}.
 \end{aligned}}                                                \tag{2}
$$
The proportion of supported depths tends to zero. The factor
$3/2$ in (2) comes from the upper third of each binary interval
$[0,2^k)$, in which only its last two integers can contribute
(up to rounding of the lower endpoint, see §2). In §5 we give
the continuous singular distribution governing the entire profile.

## 2. Reverse the carries

Use $k$ bits $x_i$ for the depth $r$, allowing leading zeros.
For $3r+2$ write the low $k$ bits as $y_i$ and the high digit
as $c_k$:
$$
           3x_i+c_i=2c_{i+1}+y_i,\qquad
           c_0=2,\quad c_i\in\{0,1,2\}.
$$
At the top $c_k=\lfloor(3r+2)/2^k\rfloor$. For
$N=\lfloor(3r+2)/2\rfloor$, the digitwise dominance in
[Theorem 1](support.md) reads
$s_2(\lfloor N/2^i\rfloor)\ge s_2(\lfloor r/2^i\rfloor)$
for every $i$. Read from high to low, starting at carry $c_k$
with height $H=s_2(c_k)$. Just before reading position $i$,
$H$ is the number of 1 bits of $3r+2$ above $i$ minus the number
of 1 bits of $r$ above $i$. Thus the required comparison is
$H\ge x_i$. Then update the height by $y_i-x_i$.

For a given new bit $y_i$ the reverse step is unique by division
of $2c_{i+1}+y_i$ by 3. Here the entry is (next carry, increment,
$x_i$). Disallow steps with $H<x_i$.
$$
 \begin{array}{c|cc}
 c_{i+1}&y_i=0&y_i=1\\ \hline
 0&(0,0,0)&(1,1,0)\\
 1&(2,0,0)&(0,0,1)\\
 2&(1,-1,1)&(2,0,1)
 \end{array}                                                   \tag{3}
$$
The start states are $(0,0),(1,1),(2,1)$ and the final carry is 2.
Each path of $k$ steps with this last carry reconstructs a unique
$r$, and conversely before imposing the tests.

There is one final condition from (1) of the support theorem.
For odd $r$ it is already implied by dominance at $i=0$.
For even $r>0$ it reads
$s_2(N)-s_2(r)\ge \nu_2(r)-\nu_2(N)$.
For $\nu_2(r)=1$ it is automatic since $N$ is even. For
$t=\nu_2(r)\ge2$ the number $N$ is odd. The final height is
$s_2(N)-s_2(r)$ since $y_0=0$. This must be at least $t$.

Here are the allowed endings, written as carries.

* Odd $r$ ends with $2\to2$ from positive height.
* At $t=1$ the ending is $2\to1\to2$ from positive height.
* At $t\ge2$ we must have $1\to0$, followed by $j=t-2$
  loops at 0, then $0\to1\to2$. The starting height $h$ of
  this ending must satisfy $h\ge j+1$. This description needs
  the last 1 bit of $r$, so omits $r=0$ as intended.

With initial carry 2 we can stay at 2, or go down to height zero
at carry 1. Only a terminal move from there to 2 can then be
used. Thus for $k\ge2$, in the exact range $3r+2\ge 2^{k+1}$
the only successes are $2^k-2$ and $2^k-1$. This is also a
check on the upper endpoint in (2).

## 3. Return to carry 1

Let $U_h$ count all prefixes ending at carry 1, height $h\ge1$,
with variable $z$ marking the number of steps. Returns to 1
before absorption pass through 0 or 2 with any number of loops,
and increase or decrease the height by one. Each choice has
generating function $u=z^2/(1-z)$. Starting at $(1,1)$ or first
entering from $(0,0)$ gives the input $1/(1-z)$ at height 1.
Using a zero boundary for the positive-height recurrence gives
$$
 U_h=\frac{\mathbf1_{h=1}}{1-z}+u(U_{h-1}+U_{h+1}),
                 \qquad U_h=\frac{\rho^h}{z^2}\quad(h\ge1).
$$
The solution follows by substitution and uniqueness by degree.
Height zero at carry 1 cannot return to a positive height.

Initial carry 2 contributes $(z+z^2)/(1-z)$. From the last
positive-height carry 1 at height $h$ the first two types of
endings have combined series $(z^2+z^3)/(1-z)$, including the
entry into 2 with its possible loops. For the last type we get
$z^3(1-z^h)/(1-z)$. Summing against $U_h$ proves (1).

At the unique dominant singularity $z=1/2$,
$$
   \rho=\frac{1-\sqrt{1-4u^2}}{2u},\qquad
   1-\rho=\sqrt{6(1-2z)}+O(1-2z).
$$
Indeed $|u|\le1/2$ on $|z|\le1/2$ with equality only at $1/2$,
and the series for $\rho$ has nonnegative coefficients.
These algebraic functions have a slit neighborhood there and
no other singularity on the circle. Thus the leading term is
$4/\sqrt{6(1-2z)}$. After the constant term the remainder in
this local expansion is $O(\sqrt{1-2z})$. Coefficient transfer
gives the stated error by
[Flajolet and Odlyzko, Corollary 3](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf#page=10).

## 4. Fixed leading bits

Put the uniform probability mass $1/C_k$ on the real number
$(3r+2)/2^k$ for each success with $r<2^k$. Consider a fixed
initial carry and $j$ specified leading bits $y_i$. These define
an interval of length $2^{-j}$ in $[0,3)$. If the prefix fails
(3), its limiting probability is zero. If it ends at $(c,h)$,
the limiting probability is
$$
                 2^{-j-1} H(c,h),\qquad
                 H(c,h)=\max(0,h+1-c).                        \tag{4}
$$

To verify this, first start at carry 1 of fixed height $h>0$.
The walk of returns at positive heights, absorbed at zero, has
Green function from $h$ to $l\ge1$
$$
       G_{hl}=\frac{\rho^{|h-l|}-\rho^{h+l}}
                          {\sqrt{1-4u^2}}.
$$
This follows by substitution into the three-term recurrence with
input $\mathbf1_{l=h}$ and zero boundary at $l=0$. For $l\ge h$
the ratio $G_{hl}/G_{1l}$ is a finite sum of $h$ powers of $\rho$
(possibly including negative exponents), tending to $h$. Each
fixed $G_{hl}$ stays finite at $1/2$. Thus the leading singular
coefficient after summing the endings is $h$ times that for
initial state $(1,1)$. The contributions weighted by $z^l$
stay bounded: beyond $l=h$ they have ratio $z\rho$. Everything
is a finite sum or a geometric series of algebraic functions,
so the same coefficient transfer applies.

From carry 0 the first entry into 1 has height $h+1$ and factor
$z/(1-z)$ tending to 1. From carry 2 at positive height the
corresponding entry has height $h-1$, with the same factor.
Staying at 2 can give only bounded coefficients. The dead cases
in (4) have no leading contribution. If the final run of zero
$x$ bits reaches into a fixed prefix, only one all-zero suffix
of $x$ can do this. More generally allowing the last two
steps to cross the prefix changes the count for bounded suffix
length only. Thus the argument applies to each specified prefix.

The total in §3 gets two equal leading contributions, from
$(0,0)$ and $(1,1)$. The factor $2^{-j}$ for fixing $j$ bits
now proves (4). Equivalently the sum of the children's $H$ equals
twice the parent's $H$, with disallowed children assigned zero.

## 5. A continuous singular profile and sharp oscillation

Let $G$ be the cumulative distribution on $[0,3]$ defined by
the interval masses (4). The masses are consistent, and their
maximum at subdivision $j$ is at most $(j+2)2^{-j-1}$.
Hence there are no atoms. The cumulative distributions converge
uniformly: first fix a dyadic mesh, use (4) at its finitely many
endpoints, then use monotonicity and the maximum-mass bound.

The distribution is singular with respect to length. Indeed
for a uniformly random binary expansion, each height change at
a return to carry 1 is $+1$ or $-1$ with equal probability,
until the walk hits zero. Loops continue forever with probability
zero. A symmetric walk started at any finite positive height hits
zero almost surely: the probability of reaching $b$ first from
$h<b$ is $h/b$, and the finite interval is exited almost surely.
Thus almost every expansion enters a cylinder of mass zero.
Countably many such cylinders have zero total $G$-measure.

For $1/2\le\theta\le1$ we have, uniformly,
$$
      B(\theta 2^k)=
       \frac{4\,2^k}{\sqrt{6\pi k}}\left(G(3\theta)+o(1)\right).
                                                                    \tag{5}
$$
The offset $2/2^k$ in the real variable is harmless by continuity.
The two positive initial masses are $1/2$ each. In the second
unit interval $[1,2)$ the first half has mass zero, because the
state $(1,1)$ goes to $(2,1)$ on bit 0. Therefore
$G(3/2)=1/2,\ G(2)=1$. On $[3/2,2]$ we claim
$$
                    y/3\le G(y)\le y/2 .
$$
Indeed the starting state of this half-interval is $(0,1)$.
In every state the left child gets at most half of the mass.
The conditional cumulative distribution in a cylinder is
therefore at most the uniform one, by induction on dyadic mesh
depth and then continuity. This gives $G(y)\le y-1\le y/2$.
The all-zero continuations from $(0,1)$ always have half the
parent mass. The longest such initial dyadic interval contained
in $[3/2,y]$ has length at least $(y-3/2)/2$ and equal mass.
So $G(y)\ge1/2+(y-3/2)/2\ge y/3$. For $2\le y\le3$ the same
bounds follow from $G(y)=1$.

It follows that $1\le G(3\theta)/\theta\le3/2$. Equality on the
left occurs at $\theta=1$, on the right at $\theta=2/3$.
Substituting into (5) proves (2). The continuous profile also
gives every intermediate value as a subsequential limit.
$\square$

[Exact counting and harmonic checks](frequency.py) ·
[Output](frequency.txt) · [Which words can be used?](support.md)
