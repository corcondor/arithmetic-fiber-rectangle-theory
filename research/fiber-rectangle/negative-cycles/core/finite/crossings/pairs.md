# How many state observations are necessary to see the sign?

**Yuta Shibahara (corcondor) × AI.** 1 January 2027. Research draft.

The starting point is [OpenAI, *Paired states and Hamiltonian cycles in cubic bipartite
planar graphs*, 24 September 2026](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Paired-states-and-Hamiltonian-cycles-in-cubic-bipartite-planar-graphs-September-24-2026/build/paper.tex), in particular the
propositions on pairs and forest states, the disk lemma and the
conversion to a rooted white tree. The factorization and the
first nonzero degree for positive circulations are **theirs**.
Below we polarize it, keep the incidence coordinates separate,
and use Shibahara's question about the first detectable marginal.
This gives a signed trade, a lower bound on the number of tours,
and a description of the equality case for states. For independent
checks see [pairs.py](pairs.py), [output](pairs.txt) and
[the infinite family](rings.md).

## 1. Pairs, states and injectivity

Let $T$ be a simple even sphere triangulation with no separating
triangle and $n$ vertices. Color the facial triangles black and
white across edges. Take a black triangle as outer face, call its
three vertices roots. Let $A$ be the other black faces and $X$
the other vertices. Both have size $N=n-3$. A state is an incident
bijection $s:A\to X$. A pair $(r,s)$ differs at every coordinate.
Each black triangle $t\in A$ contributes the edge $r(t)s(t)$,
directed towards $s(t)$. The undirected result $D$ is a cover
of $X$ by disjoint simple cycles. Conversely any such cover
using one edge of each $t$ admits exactly $2^{c(D)}$ orientations
giving pairs, where $c(D)$ counts its cycles. At least one pair
exists by the cited result. Put
$$
 c=\min_D c(D).
$$
Count $+1$ on a side with the black face on its left, $-1$
otherwise. By the disk lemma each counterclockwise cycle has
sum $-3$, its reverse $3$. In particular every component has
odd length so $1\le c\le N/3$ and $c\equiv N\bmod 2$.
Write $J$ for one third of the total sum over the directed cover.

Use only the second states $s$ having at least one partner. In
each $t$ take the side opposite $s(t)$, giving $Q_s$. If cyclic,
the sum of $i^{J(r,s)}$ over partners is zero by the cited
reversal involution. Otherwise $Q_s$ is a forest and any partner
directs it towards the three roots by putting the tail at $r(t)$.
Indeed every nonroot has one outgoing arrow and the roots none.
Consequently the partner is unique. Write $\mathcal S$ for these
forest states, with signs
$$
               \epsilon_s=i^{N+J(r,s)}\in\{1,-1\}.
$$
These are state signs, distinct from assigning signs to edges
of the original cubic graph.

Fix a side $e_0$ of the root triangle. The construction in the
cited paper associates to each $s\in\mathcal S$ a spanning tree
of white faces and then a two-tree partition of $T$. Its
monochromatic edges $P$ correspond to the matching *omitted*
by a tour in the cubic dual, with $e_0\in P$. This construction
is injective. From the tour recover $P$, remove $e_0$, and orient
each tree towards its only root. There are three such trees
because the endpoints of $e_0$ were together and the third
root apart. The paper constructs these edges with tails $s(t)$
at the supplying black faces. Uniqueness of the orientation
therefore recovers $s$. Distinct choices of $e_0$ give disjoint
sets. In particular $H(T^*)\ge3|\mathcal S|$, where $H$ counts
unoriented Hamiltonian edge sets.

## 2. A multivariate first derivative that counts covers

Give each possible incidence an independent variable $a(t,v)$
and write $a(s)=\sum_t a(t,s(t))$. Replace each covered edge
by two spokes through its black center. These detours are simple,
preserve orientation, and use no root. Write $I_C(a)$ for the
counterclockwise circulation around the detour of $C$, with
center-to-vertex weight $a(t,v)$. With brackets for homogeneous
degree we have the formal identity
$$
 [\deg c]\sum_{s\in\mathcal S}\epsilon_s e^{a(s)}
   = (-1)^{(N-c)/2}\sum_{D:c(D)=c}\ \prod_{C\subset D}I_C(a). \tag{1}
$$
All lower positive degrees and the constant term vanish. Indeed
sum $i^{N+J} e^{a(s)}$ over pairs first by the second state, then
by undirected covers. Each cycle gives $-i(e^{L_+}-e^{L_-})$,
where $L_\pm$ sum the head weights in the two orientations and
$L_+-L_-=I_C$. The global factor is $i^N$. This proves (1).
For the graph of spokes use **all** vertices including roots,
the black centers other than the outer one, and all their spokes.
Weights on incidences at roots can be freely assigned here.
Prescribe any circulation on each bounded face (orient
counterclockwise), compensating at the outer face. A flow on the
dual along paths to the outside realizes it. Circulation one
everywhere inside makes every summand strictly positive after
removing the common sign. The degree is exactly $c$.

More precisely, mark $c$ bounded faces $f_1,\ldots,f_c$, allowing
repetitions, and prescribe $\sum_{j:f_j=f}u_j$ on face $f$.
The absolute coefficient of $u_1\cdots u_c$ counts minimum
covers together with **bijections** from the marks to their
cycles such that each mark lies inside its assigned detour.
This follows from expanding (1), since an oriented simple curve
sums exactly its interior face circulations. There is no extra
factorial with labeled marks.

## 3. Marginals and the minimum number of states

Given any $c-1$ coordinates and any prescribed incidence values
there, equally many positive and negative states extend them.
For some $c$ coordinates this fails. Indeed the coefficients
on products of distinct-coordinate incidences on the left
of (1) are the signed extension counts at order $c$, and the
lower-degree expressions work identically. A repeated coordinate
with different incidences gives zero, and a repeated identical
incidence reduces to a lower-order marginal after multiplication
by the appropriate factorial. It follows that
$$
               |\mathcal S|\ge 2^c,\qquad H(T^*)\ge3\cdot 2^c.
                                                               \tag{2}
$$
Here is the elementary argument. In any nonempty $\pm1$ array
of distinct words with zero signed margins through order $c-1$,
choose a varying coordinate. Each nonempty slice has zero margins
through $c-2$, so induction gives at least $2^{c-1}$ words in
each slice. Start at order zero with at least one word if there
are no constraints. This also shows every varying coordinate
is binary when equality holds.

Suppose $|\mathcal S|=2^c$. Project onto $c$ coordinates witnessing
failure. Every line sum of the projected signed array is zero.
Hence all $2^c$ cells have equal nonzero magnitude and alternating
sign. There is exactly one state per cell. Code these cells by
independent bits $z_i=\pm1$ with signs proportional to $\prod z_i$.
Any further nonconstant coordinate is a Boolean function $g(z)$
coded by $\pm1$. For $|B|\ge2$ the marginal condition gives
$\sum_z (\prod_i z_i) g(z)\prod_{i\notin B} z_i=0$. Thus $g$
has Fourier degree at most one. Squaring $g$ shows that only
one coefficient can be nonzero. All varying coordinates consequently
fall into $c$ disjoint blocks, one per bit, each changing
simultaneously between two prescriptions. Since every state is
a bijection, each block permutes a fixed set of targets. Each
block has size at least three, since two black triangles cannot
share an edge. The converse cube with alternating signs attains
the bound. This is the familiar minimum-support phenomenon for
trades, here applied to the white-tree construction.

## 4. An integer refinement at the boundary

Fix $c$ distinct triangles in $A$ that touch roots. Each meets
exactly one root, and each must supply the side opposite that
root to every $D$. Let $M$ count minimum covers in which these
sides lie in distinct components. On the two possible second
values at each of these $c$ coordinates, **each of the $2^c$
cells has signed weight of absolute value $M$**. In particular
$$
               H(T^*)\ge3\cdot 2^c M.                          \tag{3}
$$
Use one marked incidence per triangle in (1). It can contribute
only if every detoured cycle gets exactly one mark. Its own local
coefficient is a sign independent of the rest of the cover.
Indeed the spare spoke leads to a root in the exterior of every
cycle, so it fixes the exterior side at that black center. The
counterclockwise traversal of the other two spokes is thereby
fixed. Replacing either incidence reverses that sign. This proves
(3). For $c=1$ all minimum covers contribute. One cannot simply
multiply the **state** bound in (2) by the number of minimum
covers for general $c$. The 13-vertex triangulation in
[pairs.py](pairs.py) at root $(0,5,4)$ has $c=2$, two minimum
covers and six forest states, fewer than eight.

## 5. Cutting along triangles

When there is a separating triangle, split and cap both sides
with that triangle. Each triangulation inherits the proper vertex
3-coloring, hence again has even degrees. A two-tree partition
restricts to a two-tree partition on each side. Each color meets
the triangle, and its section there is connected, so paths using
the other side can be shortened along the triangle. Conversely,
gluing along each color's tree on the triangle preserves trees.

Root the decomposition at any piece, choosing an arbitrary facial
triangle there. At every other piece use the attachment triangle
towards its parent. For the resulting values $c_i$, and similarly
using $|\mathcal S_i|$ where available,
$$
                H(G)\ge3\prod_i|\mathcal S_i|
                     \ge 3\,2^{\sum_i c_i}.                   \tag{4}
$$
At each child the unique monochromatic side is prescribed, and
the labels of the colors are fixed by the parent. The choices
multiply injectively. In the fair signing model orthogonality of
distinct edge sets then gives
$\Pr(\text{only one tour sign})\le 1/H(G)$, by averaging the square
of the signed sum. The bound applies to arbitrary such graphs
but need not approach zero from (4) when $\sum c_i$ stays bounded.
See [the independent constraints on signs](splitting.md).

The graph inputs in the finite illustrations use the rotation
format of [Brinkmann and McKay's plantri](https://users.cecs.anu.edu.au/~bdm/plantri/).
We make no claim that the minimum support lemma by itself is new.
