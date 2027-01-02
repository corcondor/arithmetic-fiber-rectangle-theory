# All words on one ordinary chord

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, January 2, 2027 JST.
Research draft. Shibahara proposed connecting endpoint data, the
order of the observations, dyadic information and the period problem
in the OpenAI papers. AI developed the choice of ordinary endpoints,
the filtration proof and the checks below. We build on Deligne,
Goncharov, Glanois and in particular Hirose. No monodromy conjecture
or numerical independence statement is needed in this file.

## 1. A two-letter example

On the straight segment from $-1$ to $i$ take just two forms
$$
               \omega_0=\frac{dz}{z},\qquad
               \omega_1=\frac{dz}{z-1}.
$$
Use every word of length $w$, with the latest integration on the left.
These $2^w$ words give a basis over $\mathbb Q$ of the weight-$w$
**effective motivic periods** of mixed Tate motives over
$\mathbb Z[i,1/2]$. In particular **every ordinary MZV** of weight
$w$ is a rational linear combination of them. The latter spanning
conclusion holds for their complex numbers too. Linear independence
of the complex numbers is a separate question.

Here $z=-1+(1+i)t$, so on $[0,1]$ the two poles are $(1-i)/2$ and
$1-i$. Neither endpoint needs regularization. The two letters are
independent of weight, depth and which MZV is requested. For real
MZVs one can take the real part after evaluation. Equivalently one
can work on $[0,1]$ with four rational forms: at $u-iv$ use
$$
 \frac{(t-u)\,dt}{(t-u)^2+v^2},\qquad
 \frac{-v\,dt}{(t-u)^2+v^2},\qquad
             (u,v)=(1/2,1/2),(1,1).
$$
In expanding a real part only terms with an even number of
imaginary components remain. This change is over $\mathbb Q$.
The earlier [moving-pole construction](../pathlength/ordinary.md)
remains useful: it constructs the coefficients recursively and can
avoid any field extension in the logarithmic poles on a bent path.
The present argument achieves bounded alphabet size by changing
the ambient period algebra.

## 2. Full statement and provenance

Let $p=2$ or 3, $D=6-p$, $m\ge0$, $q=p^m$, $N=Dq$. Put
$K=\mathbb Q(\xi)$ for a primitive $N$-th root $\xi$. Take the
alphabet of $q+1$ logarithmic forms $\omega_a=dz/(z-a)$ at
$$
       a\in\{0\}\cup\mu_q.
$$
Our ambient effective motivic algebra is
$\mathcal H_N$ for $\mathrm{MT}(\mathbb Z[\mu_N,1/p])$ with the
specified complex embedding, in the convention of
[Hirose, §§1.1–1.2](https://arxiv.org/pdf/2408.15975#page=2).
Use the unipotent quotient $\mathcal A_N=\mathcal H_N/(\tau)$ with
$\tau=(2\pi i)^{\mathfrak m}$. All vector spaces in the statement
are over $\mathbb Q$.

**Ordinary chord theorem.** For either orientation, choose the two
endpoints as follows:

| $N$ | one endpoint | other endpoint |
|---|---|---|
| $4\cdot 2^m$ | primitive $N$-th root | primitive $(N/2)$-th root |
| $3\cdot 3^m$ | primitive $N$-th root | negative of a primitive $N$-th root |

Join them within the complement of the poles. The straight segment
works except for antipodal pairs, where one must pass around zero.
For **each weight $w$**, the $(q+1)^w$ word entries of this ordinary
path of length exactly $w$ form a basis of $\mathcal H_{N,w}$.
The empty word represents 1. The assertion is valid for every
homotopy class with those endpoints. In the quotient by $\tau$
the words with last letter nonzero form a basis in positive weight.
At the top cut level the transition matrices in the proof are units
over $\mathbb Z_{(p)}$ with determinant $1$ modulo $p$ in the
matched ordering with the positive primitive endpoint last in time.
This last assertion concerns the normalized cut matrices, not an
integral lattice of all periods.

The table is **necessary** too for distinct endpoints among all
roots of unity in $K$ which are integral sections of the indicated
punctured line over $\mathbb Z[\mu_N,1/p]$. Full rank in weight 1
alone is enough to decide the property in every weight. Thus there
are $4q^2$ good oriented pairs when $p=2$ and $8q^2$ when $p=3$.

**Existing work.** [Deligne, §§4 and 6](https://numdam.org/item/10.1007/s10240-010-0027-6.pdf#page=19)
treats the cyclotomic cases including $3,4,8$.
[Glanois, §3 and §4.3](https://arxiv.org/pdf/1411.4947#page=12)
gives the coaction and the prime-adic proof in the small levels.
[Hirose, Theorems 10 and 11](https://arxiv.org/pdf/2408.15975#page=3)
proves the general result for powers of 2 and 3, with a **tangential**
endpoint and primitive colors. The modification at coinciding
neighbors below is [Hirose's Definition 28](https://arxiv.org/pdf/2408.15975#page=13).
We use his depth-one description and cut formulas. Our question
concerns a single ordinary path with *both* endpoints disjoint from
the alphabet, a criterion for the pair, and the full Tate layer.
The filtration by powers of the augmentation ideal packages the
internal and the new endpoint calculations together. We do not
claim priority for the construction or for the proof technique.

### Why these are periods of the right ring

Reverse the path if necessary and take terminal endpoint $\xi$,
calling the start $\alpha$. Write $\eta=\xi^D$.
Differences between distinct poles are units after $p$ is inverted.
The same holds for differences between an endpoint and a pole. At
$p=3$ use $1+u=(1-u^2)/(1-u)$ for a primitive $N$-th root $u$.
Hence both endpoints extend to sections of the smooth complement of
the disjoint marked divisors over the ring of $p$-integers.
[Deligne–Goncharov, Proposition 4.17](https://arxiv.org/pdf/math/0302267#page=50)
applies to the ordinary path torsor. In particular the negative
endpoint in the second line does **not** require adjoining an
independent $\log 2$. Its ratio to a nonzero pole is a negative
primitive root, never $-1$. Equivalently the weight-one logarithms
needed below are already in the permitted unit space.

## 3. Depth-one coordinates

Use the coradical filtration $C$ on $\mathcal A_N$. The standard
cofree identification by repeated cuts is
$$
 \mathrm{gr}^C_r\mathcal A_{N,w}
   \simeq\bigoplus_{\substack{n_1+\cdots+n_r=w\\ n_i\ge1}}
              V_{n_1}\otimes\cdots\otimes V_{n_r},
 \qquad V_n=\mathrm{gr}^C_1\mathcal A_{N,n}.
                                                        \tag{1}
$$
Use [Hirose's Lemma 22](https://arxiv.org/pdf/2408.15975#page=10)
in depth one. In our orientation of the integral let
$$
 B_n(t)=I^{\mathfrak u}_{0\to t}(0^{n-1}1)
       =-\mathrm{Li}^{\mathfrak u}_n(t),\qquad
 e_c=B_n(\xi\eta^{-c}),\quad c\in\mathbb Z/q.
$$
The $q$ vectors $e_c$ are a basis in each $V_n$. Reversing the
choice of representative in a primitive inverse pair just gives
the factor $(-1)^{n-1}$. In particular (1) has dimension
$q^r\binom{w-1}{r-1}$ at $1\le r\le w$. The algebra before
quotienting by $\tau$ is (noncanonically) a polynomial extension
by $\tau$; this gives dimension $(q+1)^w$ in weight $w$.
Set $B_n(0)=0$ and $B_1(1)=0$ by regularization.

Here are the reduction rules in these coordinates:
$$
 B_n(t^{-1})=(-1)^{n-1}B_n(t),\qquad
 B_n(t^s)=s^{n-1}\sum_{\lambda^s=1} B_n(\lambda t).
                                                        \tag{2}
$$
Use the second formula only away from the divergent value when
$n=1$. These are unipotent identities for roots of unity. The
unipotent logarithms of roots are zero. For $x\ne1$ of order
$N/p^v$, lift $x$ to its $p^v$ primitive preimages, using (2) then
inversion. For the value 1 and $n>1$ use
$$
 B_n(1)=\frac{p^{n-1}}{1-p^{n-1}}
               \sum_{x\in\mu_p\setminus\{1\}}B_n(x).
$$
In this paragraph the order formula includes the possible case
$x=-1$ at $p=2$. Inversion can then identify pairs of preimages.
All coefficients for nonprimitive $x\in\mu_N$ are $p$-integral,
and are zero modulo $p$ for $n>1$. These are also
[Hirose's Lemma 24](https://arxiv.org/pdf/2408.15975#page=11).
For $p=3$ and the additional negative arguments we shall only
need $B_n(-x)=2^{1-n}B_n(x^2)-B_n(x)$ for primitive $x$.

## 4. One deletion and its two boundaries

In a word of length $w$ and $r$ nonzero letters, call a letter
$\eta^c$ a color $c$. To compute the image in (1), repeatedly
remove a contiguous block containing **one** color and any adjacent
zeros. A block $0^l\,\eta^c\,0^k$ between surviving neighbors
$x$ on the left and $y$ on the right contributes the factor
$$
 (-1)^k\binom{l+k}{k}
       \big(B_n(x\eta^{-c})-B_n(y\eta^{-c})\big),
                   \qquad n=l+k+1.                         \tag{3}
$$
Use $x=\xi$ or $y=\alpha$ at exposed boundaries, and 0 for a
surviving zero letter. Tensor factors are listed in order of
removal. Sum over all choices which exhaust the word in $r$ steps.

Indeed a positive-length interval of zeros contributes zero in
the unipotent quotient, since its endpoints are roots of unity or
unit tangents at 0. The reduced coproduct therefore costs at least
one color in each positive factor. At maximal length there is
exactly one, and a product of two nontrivial removed intervals costs
at least two. This is the argument of
[Hirose, Lemmas 17–18](https://arxiv.org/pdf/2408.15975#page=6)
in the ordinary endpoint case. For (3) rescale the color to 1,
concatenate at the unit tangent at zero, and shuffle away the
$k$ right-hand zeros. The zero-letter logarithms vanish. Tangent
changes by roots of unity, including minus signs, disappear here.
The computation may first be made over the field $K$ with all
ramification allowed. All depth-one terms used are in the indicated
subspace by (2), and restriction to the period algebra in §2 gives
(3). This explains as well why relative paths or changes of branch
do not change this quotient calculation.

Consider the square matrix of successive cuts on words
$$
      0^{a_1}\eta^{c_1}\cdots 0^{a_r}\eta^{c_r},
          \qquad a_j\ge0,\quad \sum a_j=w-r.                 \tag{4}
$$
Rows are indexed by $(n_j-1,c'_j)_{j=1}^r$ from (1), columns by
$(a_j,c_j)_{j=1}^r$ from (4), with the same order of labels.
All entries lie in $\mathbb Z_{(p)}$. We prove the determinant is
1 modulo $p$. There is a simple role for each term of (3).
An exposed left boundary produces the **identity** on the color,
while internal boundaries and the exposed right boundary increase
a filtration. For consecutive equal colors there is one important
qualification.

## 5. A single filtration for the three kinds of terms

Identify both the color space and every $V_n$ modulo $p$ with
$$
 \mathscr R=\mathbb F_p[X]/(X^q-1)
     =\mathbb F_p[Z]/Z^q,\qquad Z=X-1,\qquad c\leftrightarrow X^c .
$$
Use the decreasing filtration $Z^j\mathscr R$, with **total**
degree on tensor products. Say that a map raises if it takes
degree $\ge j$ to degree $\ge j+1$. Each permutation of tensor
slots preserves this filtration.

### Internal neighbors

It suffices to consider
$X^c\mapsto B_n(\eta^{-c})$. In a two-color pair with surviving
neighbor $b$, first send $(c,b)$ to $(c-b,b)$, preserving total
filtration by the induced group algebra automorphism. Apply the
indicated map on the first slot and leave the other untouched.
When $n>1$ this map is zero modulo $p$ by §3.

For $n=1$ write $\theta(c)=B_1(\eta^{-c})$. Replace just the
internal value at zero by
$$
 \widetilde\theta(0)=-\sum_{c\ne0}\theta(c).
$$
This is a correction to a **single side** of (3), never to a
zero-letter neighbor. It does not change the sum of cuts. At two
equal adjacent colors, removing either member leaves exactly the
same word with opposite signs for this shared face. This is the
cancellation behind [Hirose's modification](https://arxiv.org/pdf/2408.15975#page=13).
It matters in characteristic three. The modified map kills
$\sum_{c=0}^{q-1}X^c=Z^{q-1}$.

For $0\le l<m$ put $t_l=q-q/p^l$, with $t_0=0$. In characteristic
$p$ we have the exact group-ring identity
$$
      Z^{t_l}=\sum_{j=0}^{p^l-1}X^{j q/p^l}.                   \tag{5}
$$
Indeed multiply the geometric polynomial in $X^{q/p^l}$ out, or
use $(Y-1)^{p^l-1}=(Y^{p^l}-1)/(Y-1)$ before taking the quotient.
Thus $Z^{t_l}\mathscr R$ is spanned by translates of this sum.
On each translate the sum of internal values is either
$B_1(\eta^{-c p^l})$ by distribution, or a multiple of $\log^{\mathfrak u}p$
when the coset contains 1. For the latter use the product
$\prod_{\lambda\in\mu_{p^l}\setminus\{1\}}(1-\lambda)=p^l$
and include the correction at zero.

In the first case the argument, if nontrivial, comes from a primitive
root by a $p^v$-power with $v\ge l+1$. Its preimages among primitive
representatives and their inverses are whole cosets of size at least
$p^{l+1}$ in the color group, or the whole group with multiplicity.
Indeed their exponents are fixed modulo $N/p^v$ before inversion.
For $p=2$, if $N/p^v=2$ both inverse classes contribute the full
set, which gives zero modulo 2. Every such sum belongs to
$Z^{t_{l+1}}\mathscr R$ by (5). In the other case use
$\log^{\mathfrak u}p=2\sum_c e_c$ in weight one, by taking the
product over primitive roots at 1. It belongs to the last
filtration piece. We have proved that every exponent in
$[t_l,t_{l+1})$ increases by at least one, and the top exponent
$t_m=q-1$ goes to zero. For $m=0$ only the top case occurs.

### The starting endpoint at the right, $p=2$

Write $\alpha=\xi^{2u}$, $u$ odd. For $n>1$ the map
$X^c\mapsto B_n(\alpha\eta^{-c})$ is zero modulo 2.
For $n=1$ the same subgroup sum (5) on the translate by $c$
gives $B_1((\alpha\eta^{-c})^{2^l})$, with no collision when
$l\le m$. This has $v=l+1$. It belongs to the next filtration
piece for $l<m$, and is $B_1(-1)=\log^{\mathfrak u}2=0\bmod2$
at $l=m$. This map raises as well.

### The starting endpoint at the right, $p=3$

Write $\alpha=-\xi^u$, $3\nmid u$. A nonzero boundary argument
is $-x$ with $x=\xi^u\eta^{-c}$ primitive. Replacing $x$ by
its inverse as needed expresses $B_n(x)$ by an affine permutation
$c\mapsto a\pm c$ and a sign independent of $c$. Such a
permutation preserves the filtration. Write the resulting primitive
representative as $y=\xi\eta^{-b}$. Now
$$
       B_n(-y)=(-2)^{1-n}B_n(y^{-2})-B_n(y).
$$
In colors $y^{-2}$ corresponds to $1-2b$. Modulo 3 the prefactor
is 1. Thus the remaining operator sends a polynomial $f(X)$ to
$$
                       Xf(X^{-2})-f(X).
$$
On $Z^j$ the two leading coefficients are $(-2)^j$ and $1$,
equal modulo 3. The map raises, including at $j=q-1$. No use of
a weight-one logarithm of 2 occurs.

### The terminal endpoint at the left

Here $X^c\mapsto B_n(\xi\eta^{-c})=X^c$ in our basis. A
neighbor 0 always contributes zero. This completes the filtration
calculation. It controls the sum of cuts together at each step,
since the color correction above cancels for every fixed remaining
word. No unstated nilpotence assumption is needed.

## 6. Determinant and the Tate direction

On the associated graded of total augmentation degree only the
exposed left boundary in §5 survives, at every step. The colors
exit in their original order. The matrix on zero runs is the
coefficient matrix
$$
 M_{\mathbf b,\mathbf a}=
 [x_1^{a_1}\cdots x_r^{a_r}]
             \prod_{j=1}^r(x_j-x_{j+1})^{b_j},
 \qquad b_j=n_j-1,\quad x_{r+1}=0.                         \tag{6}
$$
Indeed the first cut takes all $a_1$ leading zeros and $k$ of
the next run, with $b_1=a_1+k$ and multiplier
$(-1)^k\binom{b_1}{k}$. Repeat with the shortened next run.
This gives (6). It is unitriangular in lexicographic order,
with inverse substitution $x_j\mapsto\sum_{\nu\ge j}x_\nu$.
Both input and output color bases are changed identically in
taking the filtration. The determinant of the full cut matrix
is therefore 1 modulo $p$.

This proves the basis claim for (4) in (1), then in the total
unipotent quotient by summing over $r$. To recover the missing
Tate direction note that
$$
 I_{\alpha\to\xi}(\omega_0)
    = \left(\frac{\arg(\xi/\alpha)}{2\pi}+\text{an integer}\right)\tau
       \ne0.
$$
The multiplier is a nonzero rational because the endpoints are
distinct roots of unity. This is a motivic identity on the
multiplicative group: take a power that closes the path. In each
weight lift the unipotent basis, then take multiples of $\tau$
of the preceding weight basis. This gives a basis of
$\mathcal H_{N,w}$. Every member is a rational sum of length-$w$
entries of the same path by shuffle. There are exactly $(q+1)^w$
words, equal to the dimension. This gives both spanning and
independence. Reversal multiplies a word by $(-1)^w$ and reverses
its letters. A change of primitive terminal root permutes the
choices of colors and of primitive coordinates. General path classes
only change the chosen lift and the nonzero Tate multiplier.

**Refinement.** With the Tate period assigned cost zero, to recover
a word using at most $r$ nonzero letters it suffices to use words
with at most $r$ nonzero letters also on the new path. Indeed on
the full comodule any iterated unipotent cut requires one nonzero
letter each time. The filtered dimension at weight $w$ is therefore
at most
$$
      1+\sum_{j=1}^r q^j\sum_{v=j}^w\binom{v-1}{j-1}
        =\sum_{j=0}^r\binom wj q^j.
$$
Here indices beyond $w$ contribute zero. This uses the cofree
presentation tensored with $\mathbb Q[\tau]$ and the filtration
by the number of unipotent letters. The same number of independent
chord words are already in that filtration. This applies in
particular to convergent ordinary MZVs of depth $\le r$ by the
usual motivic inclusion and their zero-and-one words.

## 7. Necessity with root-of-unity endpoints

The roots of unity in $K$ are $\mu_N$ for even $N$ in the table,
and $\mu_{2N}$ for odd $N$. For example adjoining a root of
order $s$ forces $\varphi(\operatorname{lcm}(s,N))=\varphi(N)$,
which gives just these lists. Remove poles. In the odd case also
remove $-\mu_q$, because one pole difference is then twice a
unit. All remaining roots qualify individually by §2.

Consider the logarithm of a nonzero pole letter, modulo the Tate
line. Its argument is the ratio of the endpoint differences with
that pole. For a primitive endpoint, the absolute field norm of
each difference is $p$ by $\Phi_N(1)=p$. For the other endpoint
type it is 4 at $p=2$ (use the degree-two field extension and
$\Phi_{N/2}(1)=2$), and 1 at $p=3$ (use the unit ratio in §2).
If the endpoints are of the same type, **all** such ratios have
norm 1. The zero-pole ratio is torsion. Hence in weight one all
unipotent entries are killed by the $p$-valuation of the norm
on the rationalized unit space. This is a nonzero functional
since the primitive differences have norm $p$. The full rank
fails. Together with §§3–6 this proves the classification. There
are $2q$ primitive endpoints, and $q$ or $2q$ endpoints of the
second type, respectively. Include both orientations for the count.

## 8. Scope and tests

The construction concerns a *maximum length*, not a claim that a
coefficient is numerically cheap. In particular all $2^w$ complex
words at level 4 are sufficient as linear data, but no assertion
of their numerical linear independence is needed. A one-letter
alphabet would have just one word per weight, insufficient already
in weight one for this whole motivic algebra. More generally $q+1$
letters are minimal under this single-path, all-weights, linear
recovery convention. This statement does not extend to arbitrary
nonlinear encodings or to just one target MZV.

[The direct cut calculation](chord.py) uses rational (3), with
no correction of a single boundary and no change of color basis.
It verifies the [finite ranks](chord.txt) by elimination. The
[independent filtration check](flags.py) uses the correction and
tests every power of $Z$ for both boundary maps through $N=256$
and $243$ in component weights 1 through 6. It checks the
necessity and sufficiency in weight one on every indicated pair
at the smaller levels over $\mathbb Q$ and $\mathbb F_p$
([results](flags.txt)). These computations illustrate the proof.
Neither an infinite verification nor an oracle for real relations
is used.
