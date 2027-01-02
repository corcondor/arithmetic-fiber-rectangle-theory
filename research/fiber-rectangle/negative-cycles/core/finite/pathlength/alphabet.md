# Linear-size alphabets and bounded power maps

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Research draft. The questions about order, prime-adic conditioning
and recovering all periods are from Shibahara's project. AI derived
these reductions. Neither of the numerical period hypotheses is used.

## 1. A linear number of rational poles at fixed depth

In [the ordinary endpoint formula](ordinary.md) one can replace
the cubic upper bound on the number of distinct allowed letters by
a **linear** one. More precisely, for every $d\ge1$ put $D=d+1$.
One alphabet of at most $10D$ rational poles of height at most $2D$
suffices for *every* weight and all depths $\le d$. It uses the same
two-segment path $\gamma:0\to(1+i)/2\to1$. The coefficients are
rational, in fact in $\mathbb Z_{(2)}$ (odd denominators), and
every integral has length exactly the input weight. Elements of the
alphabet may be between 0 and 1. They must not be on the path.
On the real interval one may instead use the real and imaginary
rational forms of [(7)](ordinary.md), at most twice as many forms,
each of denominator degree at most four.

There is no change of the distribution formula. Only the motions of
the poles change. Keep the zero letter and the marker 1 fixed throughout.

* Unsquare the positive labels simultaneously by moving
  $j^2\to j$, including $j=0,1$, for labels still present.
  The only nonconstant logarithmic forms in the parameter have
  poles of the form
  $$
   \frac{j^2-k^2}{j^2-k^2-j+k}=\frac{j+k}{j+k-1},
   \qquad 2\le j+k\le 2D-1 .
  $$
  This step also works for every subset left by letter deletion.
* Permute the available positions
  $-D,\ldots,-1,2,\ldots,D$ by adjacent transpositions, including
  exchanges with empty positions. Any injection of the active labels
  into the available positions extends to such a permutation. Thus
  every assignment from the square-root lifts with this equality
  pattern can be reached. Explicitly, a label meant to become $-1$
  is free. It never belonged to the block of the fixed marker in the
  *lifted* pattern.
* Interpolate each transposition affinely in a fresh parameter along
  $\gamma$. If both compared labels move, (3) of the ordinary proof
  gives $1/2$. With one moving position and one stationary neighbour
  the only possibilities are $m$ or $m/3$, $|m|\le2D$, since the
  jump has size 1 or 3. Include comparisons with the stationary 0
  and 1. Drop 0 and 1 from the list of poles. They cannot occur
  because the configurations have the same equality pattern at
  the two ends. Every jump is legal, including the one from $-1$
  to 2. At interior parameters every moving position is nonreal,
  and two distinct affine motions with real endpoints cannot meet
  at a nonreal parameter.

These three lists include the correction letter $-1$. The first has
at most $2D-2$ elements, the second and third together at most
$8D-2$, and one more pole $1/2$ suffices. At each step one may use
all lower-length entries at the preceding step by transporting them
from the original canonical configuration with the same list. In
particular no extra letters are needed for subwords in intermediate
configurations. Concatenating the parameter computations and
shuffling uses the same alphabet and preserves total length. This
proves the bound. It is an upper bound on the alphabet, not a
linear-time algorithm for producing all words. One can use duality
to take $d$ to be the smaller of depth and weight minus depth for a
single convergent MZV.

## 2. Integer inversion at bounded degrees

Let $w\ge1$ and let $P$ be the largest prime $\le w+1$. For all
nonconstant modes $1\le a\le w$ of the
[marked partition projector](projectors.md) one has
$$
       \boxed{\quad\gcd_{\ p\le w+1\ {\rm prime}}(p^a-1)=1.\quad}   \tag{1}
$$
In fact primes through $a+1$ suffice for that mode. If a prime $l$
divided their gcd then $l>a+1$, since it cannot be among the primes
used. All $1,\ldots,a+1$ factor over the supplied primes. They
would be distinct roots of $X^a-1$ modulo $l$, impossible.
Find integer coefficients $b_{a,p}$ by the extended Euclidean algorithm.
Writing $E_p=(p^zD_p-I)F$ as in [§2](projectors.md) gives
$$
           F=\sum_j P_j\sum_{p\le w+1} b_{z+j,p} E_p .             \tag{2}
$$
The pure-one pattern when $z=0$ is treated separately, as before.
Over $\mathbb Z_l$ with $l\le w+1$, $p=l$ is already enough. For
a larger $l$ one may choose a nonvanishing diagonal separately
for each mode.

The maximum degree $P$ is **optimal for uniform integral inversion by
power differences** over all the modes $1,\ldots,w$. For each prime
$l\le w+1$, the mode $a=l-1$ forces $l\mid N$ for at least one
allowed degree $N$, by Fermat. In particular some degree is at least
$P$. The modes really occur for the collection of all masks through
weight $w$ (even the length-$w$ masks with $w-1$ nonzero letters
supply all of them). This is a statement about a left inverse over
the integers on arbitrary vectors, not a lower bound on the periods
of particular words. With degree at most $w+1$ the number of maps
is at least $\pi(w+1)-\pi(\sqrt{w+1})$: two required primes greater
than $\sqrt{w+1}$ cannot divide one degree in the budget. The list of
all primes through $w+1$ is therefore asymptotically optimal in
cardinality too. For instance the elementary bound
$\binom{2m}{m}\ge 4^m/(2m+1)$ and the fact that each prime-power
contribution to that binomial is at most $2m$ give
$\pi(x)\gg x/\log x$, sufficient for the ratio.

This replaces the potentially very large second power in the
[two-map proof](projectors.md), without changing the separate fact
that two maps suffice if degrees are unrestricted.

## 3. What this gives on one path, without coefficient denominators

For ordinary MZVs of weight at most $w$ and depth at most $d$,
$1\le d\le w$, one can use **integer linear combinations** and keep
the length, with an alphabet of at most $O(D^3(w+1)^3)$ algebraic
logarithmic letters on a **single straight real interval**. Each
individual pole has degree at most $4(P-1)$ and none is on $[0,1]$.
In the intermediate parameter plane, even the poles themselves are
in individual cyclotomic fields of prime conductor at most $P$, or
rational. There is no assertion that their compositum has small
degree. This trades the rational alphabet of §1 for integer
coefficients. It does not require a denominator estimate for any
real zeta value.

Here are construction details. In this section choose the canonical
free labels to be $2,3,\ldots,k+1$, not their squares.
Use the same ordinary parameter path for all the calculations,
$$
        t(s)=s+i\delta s(1-s),\qquad
        \delta=(4D)^{-w-2},\quad 0\le s\le1.
$$
At fixed weight, assume all shorter initial words with labels in
$\{0,1,\ldots,D\}$ have already been evaluated.
For a parent pattern and a given prime $p$ in (2), move its canonical
labels $j$ to $j^p$, and apply the $p$-power substitution there.
The difference on the left from the original parent is a signed sum
of ordinary integrals times lower initial words by
[(2) of the ordinary proof](ordinary.md). Its signs and multiplicities
are integers. Each lower subword needed for the endpoint correction
is obtained by that same motion applied to a lower initial word.
The correction $(\log p)^i/i!$ is the ordinary repeated-letter
integral at pole $-1/(p-1)$. The substitution yields choices of
lifts $j\omega$, $\omega^p=1$, with 1 still fixed as marker.
To evaluate the difference between a child and its canonical
representative, move the latter's integer labels affinely to the
chosen lifts. These differences are again known at lower initial
lengths. The equations on the unknown canonical words are exactly
the $E_p$ of (2). Solve by the integer inverse. For any remaining
noncanonical assignment in the initial range permute the free labels
by an affine motion from the corresponding canonical assignment.
Subwords stay within the original range at the starting end of the
motion. Pure-one and empty words are supplied as usual. This is a
simultaneous induction through all weights. It also explains why
changing assignments on the **parent** side of a power substitution
does not change the linear system.

To justify the motions, real assignments at the two ends cause no
difficulty, as in §1. For a motion ending at complex lifts let $a$
be any nonzero initial difference and $b$ the corresponding final
difference, also nonzero. Include differences with fixed endpoints.
If $b$ is nonreal, $b-\bar b$ is a nonzero algebraic integer of
$\mathbb Q(\zeta_p)$, with all conjugates bounded in absolute value
by $4D$. Taking the norm gives
$$
 |\Im b|\ge\big(2(4D)^{p-2}\big)^{-1}.
$$
The correction to the imaginary part $s\Im b$ caused by the bend is
at most $3D\delta s$, strictly smaller for $s>0$. If $b$ is real,
the difference either stays constant or has nonzero imaginary part
in the interior. This proves absence of collisions. The same
argument for each moving free label (difference with zero) keeps
it off the original integration interval. All branch comparisons
are therefore made by integration in a valid domain.

For a lift the possible parameter poles are
$$
       \frac{a}{a-b},\qquad
       0<|a|\le D,\qquad b=j\omega-l\omega',
       \qquad 0\le j,l\le D,\quad\omega^p={\omega'}^p=1 .
$$
Omit constant differences, and omit zero final differences since
identically equal labels were not compared. This contributes at most
$2D(D+1)^2p^2$ candidates per prime. The positive-power motion adds
at most $(D+1)^2$ further rationals per prime. The final integer
reassignment and tangent corrections add $O(D^2+w)$. Finally pull
back by $t(s)$. The logarithmic derivative of $t(s)-q$ is the sum
of at most two letters $ds/(s-\alpha)$ counted with multiplicity.
These roots lie in at most a quadratic extension after adjoining
$i$ to the field of $q$, giving the degree bound. This proves the
claim including the stated alphabet size, since
$\sum_{p\le w+1}p^2\le(w+1)^3$. Integer shuffles give a sum of
individual words on the same path. The two different alphabet
bounds in this note answer different cost questions.

[Independent checks](alphabet.py) · [output](alphabet.txt).
The checks enumerate legal elementary motions, certify the integer
Bezout identities and compare the maximal required degrees. They do
not substitute for the all-weight induction.
