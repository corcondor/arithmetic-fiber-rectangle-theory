# A selection rule for signed central-spin stars

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.

Our four-site test led to a character identity for an arbitrary number
of leaves. It identifies an obstruction to carrying a positivity
argument from scalar observations to noncommuting exchange. We give
one theorem for varying SU(2) spins, one for varying SU(N) dimension,
and a qubit calculation with unequal couplings. The two variations
agree at a two-dimensional site but are different operations.

## 1. Any number of leaves, arbitrary spins

Use angular momentum in units with $\hbar=1$, and let
$V_b=\operatorname{Sym}^b\mathbb C^2$ have spin $b/2$. Put spin $1/2$
at the center and spins $b_i/2$ at $n\ge1$ leaves. All $b_i$ are
nonnegative integers. Use Pauli matrices $\sigma=2S_0$, and set
$$
 X_\epsilon=4 S_0\cdot\sum_{i=1}^n\epsilon_i S_i,\qquad
 \chi_b(z)=\sum_{k=0}^b e^{(b-2k)z},\qquad
 u_b(z)=\chi_b(z)/(b+1).
$$
Write $\tau$ for normalized trace. The edge signs
$\epsilon_i=w_0w_i$ are independent under uniform vertex signs on
a star. For all complex $z$,
$$
 \boxed{\tau\sinh(z X_\epsilon)=
 -\sinh^2 z\,\sum_i \epsilon_i\, u'_{b_i}(z)
                               \prod_{j\ne i} u_{b_j}(z).}    \tag{1}
$$
Consequently every Walsh coefficient of $\tau\exp(z X_\epsilon)$
on an **odd** set of three or more edges vanishes for all $z$.
Indeed changing all edge signs selects its odd part for such a
coefficient. With all leaves qubits this becomes
$$
  \tau\sinh(z X_\epsilon)=
       -\left(\sum_i\epsilon_i\right)\sinh^3 z\cosh^{n-1}z.     \tag{2}
$$
Here $4 S_0\cdot S_i=2P_{0i}-I=2K_{0i}$, so $z=\beta J/2$
in the notation of [the exchange note](exchange.md).
This is a trace of a simultaneous exponential at zero applied
field and **equal coupling magnitudes**. The trace is real on the
real axis. No phase transition is assumed.

### Proof by addition of angular momenta

Let $A=\sum_{\epsilon_i=1}S_i$ and $B=\sum_{\epsilon_i=-1}S_i$,
and fix irreducible summands of spins $u/2$ and $v/2$ in the two
groups, respectively. Empty groups have label 0. On
$V_1\otimes V_u\otimes V_v$ write $J=S_0+A+B$ and $X=2\sigma\cdot(A-B)$.
Using the Pauli product identity and
$[A_i-B_i,A_j-B_j]=i\varepsilon_{ijk}(A_k+B_k)$ gives
$$
                 X^2=8(A^2+B^2)-4J^2+3.                    \tag{3}
$$
Thus its square is scalar at each fixed total spin. The
[Clebsch–Gordan rule, §10.19](https://www.physics.rutgers.edu/~gmoore/618Spring2022/GTLect1-AbstractGroupTheory-2022.pdf#page=291)
gives intermediate labels $l=|u-v|,|u-v|+2,\ldots,u+v$ for $A+B$,
then final labels $j=l+1$ and, for $l>0$, $j=l-1$.
Each final label occurs twice except the top $u+v+1$ and, when
$u\ne v$, the bottom $|u-v|-1$.

For $l>0$ the compression of $A-B$ to $V_l$ is
$$
           \frac{u(u+2)-v(v+2)}{l(l+2)}(A+B).
$$
Indeed the vector representation occurs once in
$\operatorname{End}(V_l)=V_l\otimes V_l^*$, and dotting with
$A+B$ gives $A^2-B^2$. At $l=0$ the compression is zero.
Now $2\sigma\cdot(A+B)$ acts by $l$ on $j=l+1$ and by
$-(l+2)$ on $j=l-1$. Hence for a double label $j$ the
two diagonal entries of the multiplicity matrix of $X$ are
$\pm(u(u+2)-v(v+2))/(j+1)$. This includes $l=0$ because then
$u=v$. Their sum is zero. By (3) all odd traces vanish on that
block.

The top has dimension $u+v+2$ and eigenvalue $u-v$. The bottom,
when present, has dimension $|u-v|$ and eigenvalue
$-\operatorname{sgn}(u-v)(u+v+2)$. With $a=u+1$, $b=v+1$,
the unnormalized odd trace is therefore
$$
 (a+b)\sinh((a-b)z)-(a-b)\sinh((a+b)z)
 =\left.\frac12\partial_s\big(4\sinh(a(s+z))\sinh(b(s-z))\big)
                                                       \right|_{s=0}.
$$
Summing the characters with their multiplicities turns the
differentiated expression inside parentheses into
$$
  4\sinh(s+z)\sinh(s-z)\prod_i\chi_{b_i}(s+\epsilon_i z).
$$
This follows from $\sinh z\,\chi_u(z)=\sinh((u+1)z)$.
The first two factors together have zero derivative at $s=0$.
Divide the result by $2\prod_i(b_i+1)$ and use evenness of the
characters. This proves (1), including points where the hyperbolic
sines vanish.

For comparison, [Nepomechie and Guan (2018), §§2–3](https://arxiv.org/abs/1810.03937)
treat the spectrum of a homogeneous central spin coupled to
spin-$1/2$ bath sites. Here we retain signed interactions and
extract the odd sector, allowing different bath spins. The
comparison does not establish priority for (1).

## 2. A change of central spin is detectable in degree nine

Put spin $d/2$ at the center, and take three nonzero leaf labels
$b_1,b_2,b_3$. Let $X_\epsilon$ still denote the operator with factor
4 above. Let $\mathcal W$ denote the Walsh coefficient on all three
edge signs, and set $C=d(d+2)$. Then
$$
 [z^9]\mathcal W\tau\exp(zX_\epsilon)
       =-\frac4{315}\, C(C-3)(5C-36)
                         \prod_{i=1}^3\frac{b_i(b_i+2)}3.    \tag{4}
$$
All earlier coefficients vanish. Thus the response first occurs
in degree nine for **every** $d\ge2$. The case $d=1$ vanishes in
all degrees by (1). The trivial representation $d=0$ gives zero.

We detail the finite part of the proof. The sign average forces
an odd multiplicity on each edge, and a single occurrence has
zero leaf trace. Degree nine therefore uses three occurrences
per edge. For $R=2S$ on $V_b$ one has
$\tau R^aR^bR^c=i\varepsilon_{abc}\, b(b+2)/3$. This follows by
antisymmetrizing with the commutator and using rotational
invariance. The symmetric cubic trace vanishes by the symmetric
spectrum along any one direction. The leaf factors are now explicit.

The remaining normalized center trace is a polynomial in $C$
of degree at most four. Indeed exchanging adjacent letters in a
word of $R$'s produces the swapped word plus a commutator of
length one less, with coefficients independent of $d$. Subtract
the completely symmetrized word and induct on length. For the
symmetrized trace, polarize the moments of one linear combination
of generators. By rotation and homogeneity these moments come
from $\chi_d(t)/(d+1)$. Its series is the quotient
$$
 \frac{\sinh((d+1)t)}{(d+1)t}\frac{t}{\sinh t}.
$$
Odd terms vanish and the coefficient at order $2j$ is a polynomial
of degree at most $j$ in $(d+1)^2=C+1$. Length nine gives the claim.

Thus **five rational matrix calculations** suffice. With all three
leaves qubits they give, in order $d=0,1,2,3,4$,
$$
     0,\quad0,\quad -128/63,\quad-624/7,\quad-2688/5.
$$
These are the values of (4) at $C=0,3,8,15,24$. For reproducibility
the matrices in [spins.py](spins.py) use
$R^z e_j=(d-2j)e_j$, $S^+e_j=j e_{j-1}$ and
$S^-e_j=(d-j)e_{j+1}$. A dot product $4S_0\cdot S_i$ has
diagonal part $R^z_0R^z_i$ and off-diagonal part
$2(S_0^+S_i^-+S_0^-S_i^+)$. Sum signed ninth traces, divide by
$8\cdot8(d+1)\cdot9!$. The extra test at $d=5$ and with varied
leaf spins is independent of interpolation. [Exact results](spins.txt).

## 3. The SU(N) contrast on the same three edges

Now all sites carry the fundamental representation of SU(N).
Return to $K=P-I/N$ and use strengths $a,b,c>0$ on the three
edges. For $y=N^2$ the coefficient of $\beta^9$ in the all-edge
Walsh response is
$$
       (abc)^3\frac{(y-1)(y-4)(40+20y-3y^2)}{4320 N^9}.      \tag{5}
$$
The minimum join in the star has three edges. The graph bound
is nine, and (5) attains it for every integer $N\ge3$. Varying
$N$ in (5) changes the group. Varying $d$ in (4) changes a
representation of SU(2). The two coefficients need not agree
in the same site dimension.

For $N=2$, degrees nine and eleven vanish and degree thirteen is
$$
 \boxed{\frac{(abc)^3}{425779200}
       \big((a^2-b^2)^2+(b^2-c^2)^2+(c^2-a^2)^2\big).}       \tag{6}
$$
Thus for positive strengths the first degree is thirteen unless
all three strengths coincide, in which case no order detects
the full sign by (2).

### Finite algebra certificate for (5) and (6)

For powers of $A=\sum x_i (N P_{0i}-I)$ initialize the coefficient
of the identity to one at degree zero. For each next letter $i$,
increase its multiplicity, subtract the previous coefficient on
the same permutation and add $N$ times that coefficient on the
right-transposed permutation. Evaluate the trace of each permutation
as $N^{\#\text{cycles}}$ and keep the monomials with all exponents
odd. The [integer calculation](star.py) gives at degree nine
$$
 84N^4(160-120y-72y^2+35y^3-3y^4)(abc)^3.
$$
Divide by $N^{4+9}9!$ for (5). At $N=2$, degree eleven gives zero.
At degree thirteen the only exponent triples are permutations
of $(7,3,3)$ and $(5,5,3)$ with unnormalized integer coefficients
$3833856$ and $-3833856$ respectively. Dividing by $2^{17}13!$
and collecting terms proves (6). All even terms vanish by parity.

An independent bit-basis matrix calculation gives spectra of $A$
at unit strengths for signs $+++$ and $++-$, respectively,
$$
 \{3^{[5]},1^{[6]},(-5)^{[3]},(-3)^{[2]}\},\quad
 \{1^{[5]},(-1)^{[3]},3,-5,(\sqrt{17})^{[3]},(-\sqrt{17})^{[3]}\}.
$$
Brackets denote multiplicities. The first sixteen power sums
determine each multiset by Newton's identities. Their odd traces
have ratio three whenever the second is nonzero, as required by
(2). With all signs averaged and the edge gates kept in a fixed
order the degree-nine coefficient instead equals
$-(abc)^3/512$ for qubits, by (6) of [the exchange note](exchange.md).
[Verification log](star.txt).
