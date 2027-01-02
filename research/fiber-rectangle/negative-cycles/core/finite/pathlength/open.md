# Removing a tangential endpoint without raising the length

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027.
Research draft. Shibahara's question about using the ordered rectangle
observables together with period theorems prompted this work. AI derived
the endpoint reduction and wrote the checks.

## 1. A depth bound uniform in weight and level

Use $A_w$ as in [the field theorem](theorem.md). The following result
uses neither O nor D. In fact in this note we can replace $A_w$ by
the field generated **on punctured lines** by logarithmic forms at
ordinary algebraic endpoints, of length $\le w$. Only finitely many
entries are used for any one formula.

**Theorem.** Let $d\le 8$, $s_i\ge1$, $w=\sum_i s_i$.
Let $P_1,\ldots,P_d$ be arbitrary roots of unity, not necessarily
distinct. With $\omega_a=dz/(z-a)$, use the word
$$
     0^{s_1-1}(1/P_1)\ \cdots\ 0^{s_d-1}(1/P_d).
$$
The regularized integral from the unit tangent at 0 to any ordinary
algebraic point belongs to $A_w$. In particular this covers
$\operatorname{Li}_{s_1,\ldots,s_d}(xP_1,P_2/P_1,\ldots,P_d/P_{d-1})$
for algebraic $0<|x|<1$, with the strictly decreasing index convention.
The bound is on the number of nonzero letters, with **no** upper bound
on the number of zero letters or on the orders of the roots.

For ordinary MZVs split the interval at $1/2$ and reflect the second
half. A weight-$w$ binary word with $d$ ones is covered if
$\max(d,w-d)\le 8$. The reflection need not preserve depth.
This distinction is important for transferring the result to the
[closed and open path lengths](theorem.md).

## 2. What we may discard

Fix $w$. Work throughout in the **additive** quotient
$\mathbb C/A_w$, viewed as a rational vector space. All calculations
with products below are done in $\mathbb C$ first. An integral of
length $<w$ from the tangent at 0 to an ordinary endpoint already
belongs to $A_w$. Indeed conjugate a small positive loop at 0 by
the path, take its logarithm divided by $\tau=2\pi i$, and use the
[recursion for the conjugator](../weightflow/onepath.md). Through
length $w-1$ this needs loop length at most $w$. To restore the pure
zero-letter normalization use the integral of $dz/z$ from 1 to the
endpoint on $\mathbb G_m$ with the chosen branch. Products of such
lower entries therefore have class zero. At length $w$ changing an
ordinary endpoint or a path changes a given coefficient only by an
ordinary integral and products of shorter entries, by concatenation.
All claims are for algebraic endpoints. One can always add the other
poles to a common alphabet when using products.

Let $T_{\mathbf s}(P)$ denote the class of $(-1)^d$ times the indicated
word to any ordinary endpoint. Its radial series is
$$
 \sum_{n_1>\cdots>n_d>0}
   \frac{(xP_1)^{n_1}\prod_{j>1}(P_j/P_{j-1})^{n_j}}
        {\prod_j n_j^{s_j}} .
$$
In particular common rescaling of the $P_j$ by a root of unity does not
change the class. The endpoints used in the series products can be
chosen on the unit circle provided **every cumulative product** of
the arguments is different from 1. Indeed the corresponding path to
1 has no endpoint pole. The sum converges even for $s_1=1$: the
inner sum up to $n-1$ is $O((1+\log n)^{d-1})$ and its increments are
$O((1+\log n)^{d-2}/n)$ when $d\ge2$. After division by $n^{s_1}$
there is summable variation and limit zero, and the outer exponential
has bounded partial sums. The depth-one case is immediate. Abel's
theorem identifies this with the radial integral. We use finite
strict sums followed by this limit, never a rearrangement of a
conditionally convergent multiple series.

Induct on $d$ **at fixed weight**. The case with no nonzero letters
is the exponential of a logarithm. In a shuffle product of integral
words both factors of positive length less than $w$ can be discarded
after taking the product. In a harmonic (series) product, any
coinciding indices merge the exponents by addition and the arguments
by multiplication. They have depth $<d$ at weight $w$, hence disappear
by induction whenever their prefixes are allowed. We shall always
arrange that *every* interleaving, including simultaneous advances,
has allowed prefixes. The remaining relation is an ordinary shuffle
of the **increments** $(s_i,u_i)$,
$$
 u_1=xP_1,\qquad u_i=P_i/P_{i-1}\quad(i>1).
$$
By contrast the integral shuffle acts on individual **pole letters
and zeros**. Keeping these two actions separate is essential.

We also use the distribution relation for each $N\ge2$,
$$
 T_{\mathbf s}(P)=N^{w-d}
     \sum_{R_i^N=P_i}T_{\mathbf s}(R).
 \tag{1}
$$
It follows either by $z\mapsto z^N$ or by summing the series at a
small ordinary endpoint whose $N$-th power is the old endpoint.
Averaging over the $N$-th roots forces all the consecutive differences
$n_i-n_{i+1}$ (where $n_{d+1}=0$) to be multiples of $N$. This
explains both the exponent and the independent choices of lifts.

## 3. Two kinds of freedom

In either shuffle, modulo the discarded terms, the elementary identity
$$
 [U a V]=(-1)^{|U|}[a(\operatorname{rev} U\shuffle V)]
 \tag{2}
$$
holds for a designated letter. To see exactly what products are needed,
write $U=u_1\cdots u_l$ and sum, with sign $(-1)^{l-i}$ for
$0\le i\le l$, the shuffles of $u_1\cdots u_i$ with
$a((u_l\cdots u_{i+1})\shuffle V)$. The sum is $UaV$. Group terms by
how many letters precede $a$, then use the alternating shuffle of a
word with its reversed complementary segment, which is zero for a
nonempty word. For $i>0$ these are products. The remaining term is
(2). In the harmonic use of this identity the products are interpreted
first with all merges included.

**An independent cut.** If no label in $P_1,\ldots,P_j$ occurs
in $P_{j+1},\ldots,P_d$, the two blocks may be rescaled independently
as long as the two sets stay disjoint. Indeed apply (2) to the
increment $a=P_{j+1}/P_j$, with the corresponding exponent understood.
All products involved have one nonempty factor starting at $xP_1$
and the other starting at $a$. Before the generic first increment
$xP_1$ is consumed, a nonempty prefix of the latter has value
$P_q/P_p$ with $q>j\ge p$. This follows by telescoping the reversed
suffix of the left block and the forward prefix of the right block.
It is different from 1. After consuming $xP_1$, avoid the finitely
many forbidden choices of $x$. The same argument applies to merges.
Thus the product calculation is legitimate. In every output on the
right of (2) the only increment changed by rescaling the right block
is now *first*, where the class is independent of its value. The
same $x$ can be chosen for both configurations. The case of a free
first label is the special case $j=1$.

**A singleton anywhere.** A label appearing only once can be changed
freely while kept distinct from the others. Apply (2) to the
corresponding nonzero letter in the **integral** shuffle, including
all zeros when reversing the prefix. The given label is now the first
nonzero one. Trailing zeros may be removed by shuffling with a single
zero and solving for the term with the largest terminal run, whose
multiplicity is the length of that run. This preserves the order of
all nonzero letters. Apply the preceding result to each resulting
word. A sole label at depth 1 uses common rescaling instead.

These freedoms hold for a fixed tuple of exponents, even when the
exponents themselves have repetitions. Relations with labeled letters
are specialized after counting interleavings with multiplicities.

## 4. Eliminating a whole equality pattern

Encode equal labels by equal symbols, labeling the blocks in order of
first occurrence, starting at 0. A pattern is proved when its class
is zero for **all** exponents under consideration and **all** choices
of distinct values for distinct symbols. A strict refinement splits
one or more equality blocks. In each step below all strict refinements
are already proved, so finer coincidences can be ignored. A proof order
need not be lexicographic. It is a finite elimination by dependencies.

* **P (separate blocks).** Delete the singleton positions for a moment.
  Suppose every remaining label occurs in a single run. By §3 any two
  assignments to this pattern give the same class. Indeed first set
  singleton values generically. The boundaries between consecutive
  repeated-label runs are independent cuts, so each such run can be
  rescaled separately. Move through an intermediate assignment of
  fresh distinct values to avoid collisions at any cut, then restore
  the desired singleton values. This also covers zero or one repeated
  label. If there are $k$ distinct labels, exactly $N^k$ of the lifts
  in (1) have this pattern. Every other lift is a strict refinement.
  Hence $T=N^{w-d+k}T$ and $T=0$.
* **I (integral).** Use (2) to place a designated nonzero letter first.
  Ignore zeros when listing the possible output label orders. They
  are that letter followed by any shuffle of the reversed prefix and
  the suffix of the original labels. Elimination of trailing zeros
  is as in §3. If every output order has a proved pattern, this
  proves the input pattern.
* **S (one series letter).** Take a nonfirst increment $P_{i+1}/P_i$
  with $P_{i+1}\ne P_i$ and multiply its single series by the series
  on the remaining increments. The original interleaving occurs once
  for labeled increments. For each other placement form the new
  cumulative products, then their equality pattern. If every such
  pattern has been proved, the input class vanishes.
* **C (series cut).** Split after a position $i$ whose label does
  not occur again. Multiply the two series and use the same test on
  every other interleaving.
* **B (two subsequences of pole letters).** Color the nonzero positions
  in two nonempty parts. Shuffle the two subsequences, distinguishing
  occurrences even if they have equal labels. Suppose every order other
  than the original one has proved pattern. Then this pattern is proved.

The two series rules are valid for arbitrary exponents, including 1.
An initial segment before the first generic increment in **S** consists
only of the moved nonidentity letter. In **C** it gives $P_j/P_i$ with
$j>i$. All other prefixes, including simultaneous advances, contain a
generic factor $x$. This is why a cut after an arbitrary position
would be unsafe.

For the series rules, it suffices to prove the input class after
lifting by (1). Strict refinements already vanish, and in lifts with
the original pattern we may require that the ratios of distinct
labels have order exceeding any specified bound $B$: take $N=B!$.
Indeed having order $\le B$ would make the original labels equal.
The rules can be chosen separately for different lifted
configurations. We do not assume that an estimate for generic roots
of unity extends by continuity to exceptional ones.

For **B**, assign each block of preceding zeros to its nonzero letter
and take the integral product on these two subwords. The terms with
the original *labeled* order may still move some zeros. Before the
$i$-th nonzero letter at least $\sum_{k\le i}(s_k-1)$ zeros must have
occurred. Equality at every $i$ forces the original interleaving,
exactly once. Otherwise the vector of these cumulative counts
increases lexicographically. Descending induction on that finite list
at fixed $w,d$ removes the other terms. This argument is uniform in
the weight. In the certificate this rule is needed at depth eight
only for the patterns $00012221$ and $01110222$, each time isolating
just one block (positions four and five respectively, counting from one).

## 5. Why only a finite set of tests on ratios suffices

The rule **S** moves one increment. There is one shift by the ratio
$P_{i+1}/P_i$ or its inverse on a consecutive stretch of labels.
If the moved increment comes first, the initial value before the
old first increment is isolated by the free $x$. In **C** at a
grid location $(p,q)$ (first $p$ increments of the left block and
indices $i+1,\ldots,q$ of the right block), for $p>0$ the cumulative
product is $xP_pP_q/P_i$, including the boundary $q=i$. For $p=0$
it is $P_q/P_i$ and is separated from all the other values by the
choice of $x$. Hence the only tests beyond equality of labels are
equalities of two ratios of labels. In additive notation they are
$$
             v_i-v_j=v_k-v_l .                 \tag{3}
$$
A list of distinct **representatives** that retains all true
equalities may impose extra ones. If every other labeled shuffle of
the representatives has proved pattern, its actual pattern is the
same or a refinement. Both are proved, by our ordering. The prefix
conditions for **S,C** only ask for inequalities between distinct
labels. They are not affected by adding ratio equalities.

Use §3 to choose singleton labels freely and to shift by a common
generic factor in each block cut out by **all** independent cuts.
For example $001221$ splits as $00\mid1221$. A nontrivial equality
(3) involving a free singleton, or having different multiplicities
of some free block on its two sides after rearrangement, can be
avoided. Indeed there are only finitely many forbidden nonzero
Laurent polynomial equations on the free factors, and tuples of
roots of unity are Zariski dense (successive one-variable choices
suffice). These choices do not require a continuity argument. The
only remaining nonautomatic equalities come from the repeated labels,
at most four of them. Balanced equalities within this list are
unaffected by the block shifts.

We justify passing from the torsion labels to a list of distinct
rational numbers for testing (3). Use (1) with $N=24!$, ignoring
strict refinements. On the $r\le4$ repeated labels impose the true
relations (3) *before* the generic shifts as rows of an integer matrix.
Its rank is at most $r-1$ since all the row sums are zero. If a
difference of two coordinates were in its rational row span, some
positive integer $b\le24$ times that difference would be in the
integer row span. Indeed use a nonsingular rank minor and Cramer's
rule. Each row has Euclidean norm at most $\sqrt8$, so Hadamard's
bound gives $|\det|\le(\sqrt8)^3<24$. This would give two lifted
labels whose ratio has order at most 24, impossible. Thus the rational
kernel contains a vector with all coordinates distinct, by avoiding
finitely many proper hyperplanes. Its entries retain all required
equalities. The zero-rank and one-coordinate cases are immediate.

Up to permutation it suffices to use the following assignments,
allowing extra equalities:

* One or two distinct entries need no test beyond distinctness.
* For three use $0,1,2$.
* For four use $0,1,2,3$ and $0,1,2,4$.

Indeed write three consecutive positive gaps as $a,b,c$.
The only nontrivial equalities between positive differences require
$a=b$, $b=c$, $a=c$, $a+b=c$ or $b+c=a$. With neither of the last
two, constant gaps work. In the case $a+b=c$ only $a=b$ can also
hold, so gaps $1,1,2$ suffice. Reflect for $b+c=a$. The case of
three points is the same with two gaps.

In [patterns.py](patterns.py), separate independent blocks of repeated
labels by adding $20\cdot10^g$ to their small representatives, and
use distinct powers of ten starting at $10^6$ for singleton labels.
The construction retains every needed equality and separates distinct
labels. Deduplication uses the entire ordered difference pattern.
The independent check below instead keeps block and singleton tags as
independent integer coordinates and uses all permutations.

## 6. Finite part of the proof

The following counts refer to the last rule for each proved pattern.
A series proof which uses **C** for even one representative is listed
under **C**. The proof includes $1+2+5+15+52+203+877+4140=5295$
patterns. No upper truncation on exponents occurs.

|$d$|patterns|P|I|S|C|B|
|---:|---:|---:|---:|---:|---:|---:|
|1|1|1|0|0|0|0|
|2|2|2|0|0|0|0|
|3|5|4|1|0|0|0|
|4|15|8|6|1|0|0|
|5|52|18|28|6|0|0|
|6|203|40|126|37|0|0|
|7|877|101|582|182|12|0|
|8|4140|250|2729|1061|98|2|

[The first implementation](patterns.py) generates the elimination
order, checks all premises and prints a digest of the ordered list.
[The second](confirm.py) uses just that order of input patterns.
It rechecks every strict refinement and finds a legal rule separately,
using different enumeration of the shuffles and the literal cumulative
products in additive coordinates. See [output](patterns.txt) and
[recheck](confirm.txt). Both use Python's exact integers. The
[three-loop argument](sphere.md) explains how to use this one-sided
result without imposing a bound on the complementary depth.

The method of series and integral products at roots of unity has a
long history. See [Racinet](https://arxiv.org/abs/math/0202142) for
cyclotomic double shuffle and [Malkin](https://arxiv.org/abs/2003.06521)
for a different setting with cyclic correlators. Here the quotient is
by ordinary paths of a specified length. A product only drops out for
the reasons in §2.
