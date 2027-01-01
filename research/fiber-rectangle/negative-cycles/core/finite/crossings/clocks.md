# Two independent time variables remove the orientation cancellation

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.
We develop the suggestion to separate higher-order correlations by
their Fourier support. This note defines a **new observation** using
the local order kernel of [the SU(N) calculation](cubic.md).
It can see a cycle count even when the original exchange trace vanishes.
It is not an identification of a positive moment with a primitive
motivic coordinate.

## 1. A cycle polynomial and the Barnette question

Let $G$ be a loopless cubic multigraph on $h$ vertices and $r=3h/2$
labeled edges. Sum over spanning 2-factors $F$ all of whose cycle
components are even. Digons of parallel edges are allowed. Write
$c(F)$ for the number of components. Define
$$
 F_G(z)=\sum_F z^{c(F)},\qquad
 W_G(z)=\sum_F z^{c(F)}\prod_{C\subset F}b_{|C|}^2,\qquad
 b_\ell=\frac{2\zeta(\ell)}{\pi^\ell}.
$$
Products are over components. With $H(G)$ the number of unrooted,
unoriented Hamiltonian cycles distinguished by edge set,
$$
 [z]F_G=H(G),\qquad F_G(2)=P(G),\qquad
           [z]W_G=b_h^2 H(G),                               \tag{1}
$$
where $P(G)$ counts proper edge colorings with three labeled colors.
Each complement is a perfect matching of color 3, and each even
component has two alternations of colors 1 and 2.

The question of joining all components into one is central in
[OpenAI, *Paired states and Hamiltonian cycles in cubic bipartite
planar graphs* (2026/09), main theorem and proof](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Paired-states-and-Hamiltonian-cycles-in-cubic-bipartite-planar-graphs-September-24-2026/build/paper.tex).
Taking the main theorem of that preprint as input, the linear
coefficients of both polynomials are positive on **simple, cubic,
bipartite, planar, 3-vertex-connected** graphs. Our identities and
checks do not assume that theorem. Merely proving $F_G(2)>0$
would not isolate the one-component sector.

## 2. A positive square inside a sum over pairs

Let $q\ge1$ be integral. For each edge $e$ independently take a label
$a_e$ uniform on $1,\ldots,q$ and two independent uniform times
$t_e,t'_e\in[0,1]$. All labels and times are mutually independent.
With the scalar kernel $K(u,v)=\operatorname{sgn}(v-u)-2(v-u)$ form
$$
 X_v=\sum_{\{e,f\}\subset E(v)}
 \mathbf1_{a_e=a_f}K(t_e,t_f)K(t'_e,t'_f).
$$
The order of the pair is immaterial. The kernel also has a direct
interpretation in terms of the local time permutation from the spin
trace. By (4) of [the cubic proof](cubic.md), integrating the third
time of $V(u,v,t)$ independently leaves $K(u,v)$. Do this **after
choosing the same two edges** in both factors. Squaring a scalar
answer after all orderings have already canceled would lose the signal.

**Theorem.** The scaled correlation equals
$$
                    \boxed{q^h\,\mathbb E\prod_v X_v=W_G(q).} \tag{2}
$$
Indeed a time selected only once kills the term. Every surviving set
of local choices consists of a spanning 2-factor. On each cycle of
length $\ell$, equality of labels has probability $q^{1-\ell}$.
The two sets of times give the square of the cyclic kernel integral,
which is zero for odd lengths and $b_\ell^2$ for even lengths. The
two sign changes at any reversal cancel before summation. Multiplying
the probabilities over cycles proves (2). This is a positive sum
of integrated contributions even though individual samples can be
negative.

In particular $K_{3,3}$ has $D_2=0$ in the previous observation, while
here $F_G=6z$ and $W_G=6b_6^2 z$. Planarity is unnecessary.

## 3. A finite version on three clock values

Replace each time by a uniform element of $\mathbb Z/3\mathbb Z$.
Replace $K(u,v)$ by $k(v-u)$ with $k(0)=0,k(1)=1,k(2)=-1$.
Write $Y_v$ for the new local sum. The averaging operator has
eigenvalues $0,i/\sqrt3,-i/\sqrt3$ by the three-character Fourier
transform. A cycle integral squared is now $4/3^\ell$ for even
length and zero otherwise. Consequently
$$
             \boxed{3^h q^h\,\mathbb E\prod_vY_v=F_G(4q).}  \tag{3}
$$
No continuous integration or division by a color amplitude is
needed. For simple graphs $c(F)\le\lfloor h/4\rfloor$ and $F_G(0)=0$.
This many positive integer evaluations thus suffice to reconstruct
the polynomial. This is an identity about **exact expectations**.
The evaluation by summing all $(9q)^r$ assignments is expensive.
We give no efficient algorithm for counting Hamiltonian cycles from
a graph alone.

## 4. One evaluation for binary digits

Let $s_2(u)$ count the one bits of $u$. For positive even $\ell$,
$$
 \nu_2(b_\ell)=s_2(\ell)-1.                                \tag{4}
$$
Indeed $\nu_2(B_\ell)=-1$ by
[von Staudt–Clausen, DLMF 24.10.1](https://dlmf.nist.gov/24.10.E1).
Use $b_\ell=2^\ell|B_\ell|/\ell!$ and
$\nu_2(\ell!)=\ell-s_2(\ell)$.

For $q=4$, a component length $\ell$ contributes $4b_\ell^2$ of
valuation $2s_2(\ell)$. The sum of the digit counts is at least
$s_2(h)$, with equality exactly when the component lengths add
without any binary carry. Thus
$$
 \boxed{\frac{W_G(4)}{4^{s_2(h)}}\equiv
  \#\{F:\text{component lengths add with no carry}\}\pmod2.}  \tag{5}
$$
If $h$ is a power of two this is the parity of $H(G)$. The same
holds for $h=2^j+2$, $j\ge2$, on simple graphs, because a component
of length 2 is forbidden. In general the parity need not select
only Hamiltonian cycles. On the hexagonal prism there are 14
carry-free configurations, of which eight are Hamiltonian.

For any $h$ and any $k\ge1$, put $q=2^{k+2}$. Then
$$
 \boxed{\frac{W_G(q)}{q b_h^2}\equiv H(G)\pmod{2^k}.}       \tag{6}
$$
In fact a factor with $c$ components of lengths $\ell_i$ has
valuation in this quotient
$$
       k(c-1)+2\left(\sum_i s_2(\ell_i)-s_2(h)\right).
$$
This is zero for one component, with contribution exactly one,
and at least $k$ otherwise. In particular the quotient belongs to
$\mathbb Z_2$. For a simple cubic graph take $2^k>3^h$ to recover
the ordinary integer by its nonnegative residue, since specifying
one unused incident edge at each vertex suffices. This observation
does not address the cost of the exact evaluation at that $q$.

## 5. A single prime and no replicas

When $p=h+1$ is prime, (2) at $q=1$ gives
$$
             \boxed{p^2 W_G(1)\equiv H(G)\pmod p.}           \tag{7}
$$
All shorter even lengths have $p$-integral $b_\ell$. The only
nonintegral weight has $(p b_h)^2\equiv1$, by §5 of the
[cubic proof](cubic.md). Neither a coloring multiplicity nor
its inverse remains. In particular at $K_{3,3}$ the result is
$6\bmod7$ even though the single SU(2) trace is zero.

[The program](clocks.py) checks (3) by summing the clocks directly
on the digon example with an extra parallel edge and on $K_4$.
It separately enumerates factors, colorings and Hamiltonian cycles
on eight graphs and tests (4)–(7). [Output](clocks.txt).
For the cube $F_G=6z+3z^2$, and for the hexagonal prism
$F_G=8z+10z^2+2z^3$. The edgeless case is excluded throughout.

The Bernoulli calculation is an explicit use of Shibahara's idea to
follow binary carries. The argument is specific to this observation.
It gives no rule excluding a cancellation within $L_m$.
