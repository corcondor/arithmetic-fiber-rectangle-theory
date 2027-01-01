# Face weights invisible to all Hamilton comparisons

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Research draft.
This extends [the cube calculation](../../../hamilton/cube_flux.pdf).
We use grouping into fibers, subtraction of the two boundary
effects, and a residual rectangle. Throughout $T$ is a finite
simple sphere triangulation, properly vertex 3-colored, of order
$n\ge6$. Equivalently the degrees are even (one can transport
the coloring across the triangles, consistently around each
vertex and hence on the sphere). An admissible side $A$ is a
part of an unordered partition into two induced trees. Both
sides are used. Such partitions correspond to undirected
Hamilton cycles, called tours, of the plane cubic dual.

## 1. Full integral span and switching

Define $w_v=\deg_T(v)/2-1$. Then
$$
 w(V)=2(n-3),\qquad w(A)=n-3.                              \tag{1}
$$
Indeed the $n-2$ monochromatic edges are a forest with two
components and each triangle has one. Counting vertex degrees
over $A$ gives $2(|A|-1)+(2n-4)$, since the cut is a tour
in the dual. This is the Grinberg constraint. Conversely a
two-coloring with no monochromatic triangle and one induced
tree gives two trees. A monochromatic cycle on the other side
would have to enclose a vertex of the tree on **each** side
of the cycle (look at adjacent triangles), violating connectivity.
Use the count of monochromatic edges to conclude.

For any abelian group $B$ write $I_B(T)$ for weights $y_v\in B$
with $\sum_{v\in A}y_v$ independent of the admissible side.
Say that $T$ has full span if
$$
 \mathop{\rm span}_{\mathbb Z}
 \{\mathbf1_A-\mathbf1_{A'}\}=\ker_{\mathbb Z}(w^t).          \tag{2}
$$
Equivalently $I_B(T)=Bw$ for **every** $B$. In fact there
is a degree-four vertex (at least six, by Euler), giving
a weight-one coordinate. Projecting off it identifies the
integer kernel with $\mathbb Z^{n-1}$. If (2) fails one can
take $B$ to be the quotient of $\mathbb Z^n$ by the differences
and send coordinate vectors to their classes. This homomorphism
does not factor through $w^t$. The reverse implication follows
by extension from the weight-one coordinate.

The same problem with $\sum_v y_v=0$ describes constant flux
of **all oriented** tours. Assign abelian gains to oriented
primal edges, negated on reversal, modulo vertex potentials.
Face sums give exactly the total-zero weights on $T$, since
they can be realized by sending along a dual tree and facial
boundaries generate the integral cycle group. Summing face
weights on one side gives the oriented tour gain. For
$B=\mathbb F_2$ this is switching of signings and comparison
of undirected signs. Over other groups the statement with
both orientations requires equality to the reversed value.

Full span already forces all six nonmonochromatic prescriptions
at any triangle. Otherwise if the isolated corner $t$ is missing,
weight 1 at the two other corners and 0 elsewhere is constant
on admissible sides. This contradicts (2) over the integers.

## 2. Separating triangles give a direct sum

Split at a separating triangle into pieces $T_1,T_2$, each
retaining the triangle, and extend weights by zero outside
their piece. Then
$$
                 I_B(T)=I_B(T_1)\oplus I_B(T_2).             \tag{3}
$$
We use occurrence of all nonmonochromatic prescriptions on
each piece, by [OpenAI, *Paired states and Hamiltonian cycles in cubic bipartite
planar graphs*, 24 September 2026](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Paired-states-and-Hamiltonian-cycles-in-cubic-bipartite-planar-graphs-September-24-2026/build/paper.tex), theorem on two induced
trees. If this occurrence is available independently there is
no need for that theorem here. Admissible sides are precisely
compatible choices on both pieces, by [the tree gluing
argument](pairs.md#5-cutting-along-triangles).

Split $y$ between the pieces arbitrarily on the three shared
vertices. The contribution of each piece is constant within
each boundary prescription, since we can hold the other side
fixed. Call its three singleton values $a_i$ and its total
weight $U$. The other three values are $U-a_i$. All six values
are exactly represented by a constant $C=\sum a_i-U$ and weights
$v_i=a_i-C$ on the corners. This expression is unique over
any abelian group, as is seen by evaluating at singles and pairs.
Since the original sum is constant, the two sets of boundary
weights add to zero. Subtract them to obtain invariants on
each piece. No nonzero invariant is supported entirely on the
three shared vertices, by the same uniqueness. This proves (3).

Iterate until the pieces have no separating triangle. If each
has full span then every invariant is uniquely
$\sum_{i=1}^t c_i w^{(i)}$. In particular oriented constant flux
is characterized exactly by
$$
     2\sum_i(n_i-3)c_i=0,\qquad
     \text{common flux}=\sum_i(n_i-3)c_i .                  \tag{4}
$$
There are exactly $2^t$ single-sign switching classes among
$2^{n-1}$, split equally between positive and negative if
some $n_i$ is even, otherwise all positive. As $n=3+\sum(n_i-3)$
and $n_i\ge6$, this tends exponentially to zero in proportion.
The same conclusion holds for the uniform distribution after
identifying switching classes by graph automorphisms, since a
plane cubic 3-connected graph of order $h$ has at most $6h$
automorphisms (a directed edge and a choice of orientation
determine a map automorphism, and the embedding is unique up
to reversal). Compare [Zaslavsky §6](https://people.math.binghamton.edu/zaslav/Tpapers/npc.pdf).
The graph families here are specified, not a distribution
on all host graphs.

## 3. A family of full pieces

Let the three color classes be red, blue and green. Each
degree-four blue vertex gives an edge on its two red neighbors.
Retain multiple edges to make a graph $J$ on **all** red vertices.
Assume

* $J$ is connected, has no cut vertex, and all its edges are
  joined by chains of common cycles (parallel pairs count).
* For each red $r$, the bipartite subgraph consisting of the
  blue neighbors of $r$, the other red vertices, and all
  incident edges between those sets is acyclic.

Then (2) holds. To see this take all red vertices and the blue
centers of the edges of a spanning tree of $J$. This induced
tree creates no monochromatic triangle. Basis exchanges along
a cycle show all degree-four blue vertices have the same
weight $c$ in any invariant. Indeed complete the cycle minus
one edge to a spanning tree, then exchange the missing edge
with any other on the cycle. The baseline value is
$\sum_R y_v+(|R|-1)c$.

A higher-degree blue vertex or any green vertex $g$ can be
taken with all reds as a star on its $\deg(g)/2$ red neighbors,
and this forest can be extended to a tree by edges of $J$.
For green $g$, no selected blue center can be adjacent to $g$,
because both its red neighbors then already belong to that star.
Hence the side is induced and no triangle is monochromatic.
Counting the edges saved gives $y_g=w_gc$ in both cases.

Finally omit one red $r$ and include all its blue neighbors,
starting with the forest from the second hypothesis and extending
using $J-r$. Every blue neighbor has another red neighbor.
There is no monochromatic triangle, since every triangle at $r$
has its blue vertex selected. For a selected blue center $b$
the number of red neighbors on the chosen side is $\deg(b)/2$
less one if adjacent to $r$. Subtracting one more and summing
over the centers gives $|R|-2$, by the tree edge count. Thus
$\sum_{b\ \mathrm{selected}}w_b=|R|-2+\deg(r)/2$. Comparison
with the baseline gives $y_r=w_rc$ as well.

In particular this proves (2) when all blue vertices have
degree four. Deleting greens and suppressing blues gives a
connected loopless plane map on red vertices, whose facial
walks are simple cycles (possibly digons) by the links of
the deleted green vertices. Thus there are no bridges or cut
vertices and chains of common cycles join all edges. The second
hypothesis holds because all those blue vertices are leaves.

## 4. Splitting along four-cycles

Assume now $T$ has no separating triangle. Let $b,d$ be
nonadjacent vertices of different proper colors with at least
two common neighbors. These neighbors all have the third color.
List them $z_1,\ldots,z_l$ in cyclic order. The paths $b z_i d$
divide the sphere into disks. Add the edge $bd$ outside each
disk and the two triangular caps $b d z_i,b d z_{i+1}$. Call
the result $T_i$. It is a simple properly colored sphere
triangulation with no separating triangle. In fact any triangle
using $bd$ must be one of the added faces by the complete
common-neighbor list, and any old triangle remains facial.
We have
$$
 n=2+\sum_i(n_i-3),\qquad
 \sum_i w^{(i)}=w+\mathbf e_b+\mathbf e_d.                   \tag{5}
$$
At a joint $z_i$ the two copies count the two pole edges twice.
At a pole the excess degree sum is $2l$, from these overlaps
and the cap edges. This proves the second identity.

**Claim.** If every cap has full span, then so does $T$
provided $l\ge3$ or at least one cap is octahedral. For two
general caps the quotient of invisible weights by $Bw$ injects
into $B$ by one mixed rectangle. The proof uses the
$P_4$ corollary of [OpenAI, *Paired states and Hamiltonian cycles in cubic bipartite
planar graphs*, 24 September 2026](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Paired-states-and-Hamiltonian-cycles-in-cubic-bipartite-planar-graphs-September-24-2026/build/paper.tex) (its reduction uses
[Gorsky, Steiner and Wiederrecht](https://arxiv.org/abs/2202.11641)).
The claim also holds if the local prescriptions used below
are proved separately. In particular all uses in finite
examples can be checked by enumeration.

### What we can prescribe

For $b=1,d=0$ either bit at each of $z_i,z_{i+1}$ is possible
on $T_i$. In the dual the central edge crossing $bd$ is used.
At each end choose the other tour edge according to the bit.
This gives a three-edge path, since the dual is simple and
bipartite. Its inclusion in a tour gives exactly the requested
bits with the chosen orientation of the two sides. With
$b=d=1$ use avoidance of the central edge, which puts both
$z$'s at zero. Complements give the reverse data.

At $b\ne d$ any cap configurations agreeing on the $z$'s
combine. Each color is connected through its pole, the deleted
edges were crossing edges, and no old triangle is monochromatic.
Connectivity of both sides and the edge count imply two trees.

For $b=d=1$ and all $z=0$, deleting $bd$ from a cap partition
separates the two poles in class 1 and leaves the two joints
connected in class 0. Call this the ordinary choice. We also
need the **opposite** choice in each disk, with class 1 connected
and class 0 split into two trees, one at each joint. To obtain
it replace $bd$ in that cap by the adjacent pair $x,y$ of
[the ring construction](rings.md). The new triangulation is
simple and properly 3-colored, taking $x$ the color of $d$
and $y$ that of $b$. On the dual square surrounding $x$, prescribe
the three consecutive tour edges other than the one crossing
$xb$. Thus $x=b=1$, $y=z_i=z_{i+1}=0$, and $d=1$ by the
triangle on $d,y,z_i$. Deleting $x$ removes a leaf and deleting
$y$ splits the tree on the path $z_i,y,z_{i+1}$, as required.
Use one opposite choice and ordinary choices elsewhere. Both
sides are connected, since only one link in the ring of joints
is lost and one connection between the poles is gained.
Once again these are trees by the edge count.

### Boundary calculation

Split any invisible weight among the disks on shared vertices,
and view each part as weights on $T_i$. Write $Y_i$ for the
sum of those weights. With $b=1,d=0$ its value on an admissible
side depends only on the two adjacent bits, say $f_i(z_i,z_{i+1})$,
by holding all else fixed. The sum of these functions is
constant on the binary cube. For $l\ge3$ each mixed rectangle
on a neighboring pair of bits isolates just one $f_i$. Therefore
each $f_i$ is affine in the bits. For $l=2$ the two mixed
rectangles sum to zero. If one piece is octahedral, write $x,y$
for its interior vertices as above. In the ordinary choice
at $b=d=1$, interchanging the two bits at $x,y$ is allowed
with an opposite choice in the other disk. This forces
equal weights there. At $b=1,d=0$ their bits sum to
$2-z_i-z_{i+1}$, hence the rectangle in that piece vanishes
and both do.

Suppose the rectangles vanish. For a fixed cap suppress
subscripts and write $f=a+pz+qz'$. At $b=d=1$ the ordinary
value $L$ is also constant, by placing the opposite choice
elsewhere. Complementation now gives all ten prescriptions.
Their values are represented by the affine function
$$
 C+(a-C)b+(L-a)d+pz+qz',\qquad C=Y-p-q-L .
$$
Subtract these four weights. What remains is constant on
admissible sides of the cap, hence is $\lambda_i w^{(i)}$
by its full span. On assembling, the remaining weights at the
joints cancel by varying one joint at a time with $b=1,d=0$.
Thus
$$
              y=\sum_i\lambda_i w^{(i)}
                         +\beta\mathbf e_b+\gamma\mathbf e_d .
$$
Comparison of the two directions with different pole bits gives
$\beta=\gamma$. For an opposite choice in disk $j$, class 1
has weight $n_j-2$ under $w^{(j)}$. Indeed on restoring $bd$
it has one more edge than a tree, and the two added triangles
are nonmonochromatic, so the same degree count as in (1)
applies with this extra edge. Comparing the all-zero joints
with one opposite disk to the different-pole value now gives
$\lambda_j+\beta=0$ for every $j$. By (5), $y=-\beta w$.

When $l=2$ the rectangle of the first piece is a well-defined
homomorphism, independent of the arbitrary splitting (boundary
terms are affine). It vanishes on $Bw$ by (5). We have shown
its kernel is exactly $Bw$, proving the stated injection.
An immediate corollary is preservation of full span under
replacing any edge in a full piece without separating triangles
by the above two-vertex patch. The octahedron is covered by §3.


## 5. An exact test for two disks

Continue to assume full span of both capped pieces. We give
a criterion for the extra element of §4, including how to
decide it using **only the separate disks**. The two joints
are named $z,z'$ in the same order throughout.

### A sufficient spanning test

Fix one capped edge $bd$ with common neighbors $z,z'$. Write
$W=V(T_i)\setminus\{b,d,z,z'\}$. Take differences of admissible
sides **with identical bits on the four marked vertices**.
If their projections onto $W$ generate the integer kernel of
$w^{(i)}|_W$, then the rectangle vanishes. Indeed, the
invisible weight restricted to $W$ annihilates these
differences. For different pole bits glue with a fixed
compatible cap. For equal bits use the opposite choice
in the other disk. There is a coordinate of weight one
in $W$, so subtracting a multiple of $w^{(i)}$ removes
the whole interior. Only boundary weights remain, which
are affine on the four patterns with $b=1,d=0$.
By §4 a test on **either** disk suffices. This certificate
has $n_i-5$ pivots, compared with $n_i-1$ for full span.
Merely knowing the rational ranks would not prove the
conclusion for arbitrary torsion groups.

### The exact boundary condition

The following also handles a failed or unavailable certificate.
Bits on a disk describe induced subgraphs in the disk with $bd$
**absent**. Each component must meet the boundary. Write
$\mathcal T_i(u)$ for the configurations with $b=d=u=1$,
the other joint zero, in which both classes are trees. Here
$u$ denotes one of $z,z'$. These sets may be empty.
The class with bit 1 contains the path $bud$.

For $R\in B$ ask for a weight $Y$ on the disk, of total
zero, satisfying:

1. In cap configurations with $b=1,d=0$ its sum on class 1
   is $Rzz'$ (product of the two bits times the group element).
2. With both poles 1 and both joints 0 its sum in **every**
   ordinary or opposite configuration from §4 is zero.

Denote a solution by $Y_i(R)$. It is unique if it exists:
the difference of two solutions vanishes on all cap configurations
by complementation, so is a multiple of $w^{(i)}$. The
opposite sum minus the ordinary sum recovers that multiple.
In particular $Y_i(-R)=-Y_i(R)$.

Then the group $I_B(T)/Bw$ is exactly the subgroup of $B$
consisting of $R$ with the following two properties:

* Both $Y_1(R)$ and $Y_2(R)$ exist.
* For $u=z,z'$ with **both** $\mathcal T_i(u)$ nonempty,
  every sum for $Y_1(R)$ on $\mathcal T_1(u)$ equals every
  sum for $Y_2(R)$ on $\mathcal T_2(u)$.

Indeed, the representative is $Y_1(R)-Y_2(R)$ after extension
by zero. To see sufficiency, the different-pole sums cancel.
With both poles 1, at most one joint has bit 1 by acyclicity.
When both joints have bit 0 there is one opposite disk.
To check this description directly, every component touches
the boundary and the disk has $n_i-3$ monochromatic edges:
there are $2n_i-6$ triangles remaining, each with one such edge,
and the four boundary edges are crossing. Thus the two forests
have three components in total. Exactly one class connects its
two boundary vertices in each disk, and only one disk may
connect the poles. When one joint has bit 1 the boundary in
each class is connected, so the restrictions are in
$\mathcal T_i(u)$. Conversely any such two choices glue along
the path and the isolated vertex. Complementation handles
the cases with both poles 0.

For necessity split a global invariant as in §4. On each piece
$O$ and $L$, the opposite and ordinary sums respectively,
are separately constant by fixing the other disk. Subtract
$(O-L)w^{(i)}$ to make them equal. Write the remaining
different-pole function as $a+pz+qz'+R_i zz'$. Use the same
affine subtraction displayed in §4 with the current $Y$
(total weight) and $L$. This removes the constant and the
two linear terms, preserves equality of the ordinary and
opposite sums, makes both zero and leaves total zero. Thus
the two residual weights are precisely the unique solutions
with $R_1=R$ and $R_2=-R$. Their assembled sums vanish in the
different-pole cases and in the ordinary/opposite combinations.
The rest of the original invariant is a sum of cap
multiples and four boundary weights. The comparisons at the
end of §4 use only those same configurations, so that rest is
a multiple of $w$. Testing the remaining configurations now
gives precisely the second property. This proves the claim.

Consequently if a fixed capped edge is doubled by gluing a
reflected copy with the two joints identified by name, the
extra group is exactly the set of $R$ for which $Y_i(R)$
exists and is constant on each nonempty $\mathcal T_i(u)$.
This does not assert that the group can be nontrivial. It
isolates the obstruction without listing tours of the glued
graph. For $B=\mathbb F_2$ only $R=1$ needs to be tested.


## 6. The boundary test propagates

Call the fixed-boundary integer test of §5 at an edge $e$ property
$D(e)$. It is equivalent to the following statement for every
abelian group. Any weights whose sums on admissible sides
depend only on the four marked bits of $e$ are of the form
$$
          \lambda w+\text{weights on the four marked vertices}.
                                                               \tag{6}
$$
Use the argument after (2) on the unmarked coordinates, with
the quotient by the subgroup of differences within prescriptions
for the converse. Euler's formula gives at least two unmarked
coordinates of weight one. Under the ten prescriptions,
$D(e)$ for just one $e$ also implies full span, since no
nonzero weights supported on its four vertices have constant
sum on all ten patterns. Indeed varying the joints separately
and then comparing the three pole patterns $(1,0),(0,1),(1,1)$
suffices.

**Propagation theorem.** Suppose all the capped pieces have
$D(e)$ at every edge. Then $T$ has it at every edge in the
interior of a disk (including edges from a boundary vertex
into the interior). For $l\ge3$ it also has it at **all**
edges on the joining paths. In particular, one may start with
any number of such pieces, repeatedly assemble at least three
at a time, and still have all the fixed-boundary certificates.
A final assembly of two pieces has full span by §5. The
pieces need not be copies of one another.

*Proof.* Fix the marked edge $e$ of $T$ and weights whose sums
depend only on its four bits. A disk is active if it contains
a face at $e$. At most two are active. In an inactive disk
compare cap configurations with identical four boundary bits.
They can be extended with all other choices fixed. If the
poles agree use an opposite choice elsewhere, and if they
differ fill the other disks independently with matching bits.
Since no marked vertex is interior to the disk, the differences
give zero. Applying $D(bd)$ in that cap shows that the weights
in its interior are $\lambda_i w$. For two inactive disks
these scalars agree: with poles 1 and all joints 0, move
the opposite choice from one to the other. The weight inside
the disk with the opposite choice increases by $\lambda_i$
relative to the ordinary one by the count at the end of §4.

In the situations stated there is at least one inactive disk.
Subtract its common multiple of $w$ globally. All inactive
interior weights now vanish. Any joint not on an active
disk has weight zero as well, by varying it with poles
different. All remaining weights lie on the active disks,
including their boundaries.

For one active disk its two faces at $e$ are unchanged.
Any admissible cap side extends to $T$, using an inactive
opposite disk when necessary. Hence (6) on its cap applies
to the remaining weights. Its cap multiple is zero. Take
an opposite choice on the active disk with all other disks
ordinary. It has nonmonochromatic triangles at $e$.
Hence by the ten prescriptions in **that cap at $e$** the
same four marked bits occur in an admissible cap side, possibly
with different pole or joint bits. Extend the latter to $T$.
Their sums must agree, whereas the values of $w^{(i)}$ are
$n_i-2$ and $n_i-3$. Thus only marked weights remain.

For two active disks write $e=bz$, where $z$ is their common
joint. Their other joints are different, since $l\ge3$.
Call the third vertices of the faces at $e$ in $T$ respectively
$x_1,x_2$. In cap $i$ the four marked vertices at $e$ are
$b,z,d,x_i$. Split the remaining weights between the disks
arbitrarily on the shared $b,d,z$. In one cap compare two
admissible sides agreeing on $b,z,d,x_i$. They can be extended
with a **fixed** admissible choice in the other active cap.
If the poles differ, accommodate changes of the other joint
in the inactive chain. If the poles agree, use an inactive
opposite disk. Hence cap $D(e)$ applies separately, leaving
a multiple of $w^{(i)}$ plus weights supported on $b,z,d,x_i$.
The multiple is again zero. Place the opposite disk first
at $i$ and then in the inactive chain, keeping the other
active disk fixed. With $b=d=1,z=0$ the ordinary choice at
$i$ can match either bit of $x_i$ by the ten prescriptions
at $bz$; its other joint is automatically 0. The change
of sum is precisely the multiple in question.

Only $d$ is now possibly weighted outside the marked set.
Take $b=1,z=0$, keep $x_1,x_2$ fixed and vary $d$. For $d=0$
one can use the ten prescriptions independently on both
caps and fill in the intervening chain. For $d=1$ do the same
and put the opposite choice in that chain. This removes $d$
as well and proves (6).

The construction is reversible on the relevant class of
inputs. Choose any edge in each piece, name its endpoints
$b,d$, name the two neighboring vertices in cyclic order,
delete $bd$ and glue the disks cyclically. Permute the three
proper colors of each piece to agree on the boundary.
No separating triangle is created: its vertices would all
have to occur together in one disk, in which case its edges
already give a face. The joint vertices are independent
since they have a common proper color. In particular the
octahedron gives the rings of [rings.md](rings.md), but
the statement applies at unboundedly many successive levels
of the construction.


### The edge on the seam of two disks

There are also useful two-disk cases. For $e=bz$ fix $b=1,z=0$.
For each cap let $X_i(t)$ be the attainable values of $x_i$
for $d=0,z'=t$ and let $O_i$ be its values in opposite choices
with $d=1,z'=0$. All these sets are nonempty. Each cap
satisfies $X_i(0)\cup X_i(1)=\{0,1\}$ by the ten prescriptions
at $bz$.

With $D$ on the cap edges as above, any **one** of the
following suffices for $D(bz)$ in the glued graph:

* some $O_i$ has two elements,
* for a common $t$ both $X_i(t)$ have two elements,
* all four $X_i(t)$ are singletons.

In either of the first two cases realize all four pairs
$(x_1,x_2)$ by independent choices, in the first case using
an ordinary choice in the other disk. The mixed rectangle
of the value is then zero. The affine argument of §4
applied at the marked edge $bz$ of the assembled graph
itself, which already has full span by §5, proves (6).

For the last case split the weights between the two caps.
On each cap the sums depend only on $(b,d,z,z',x_i)$ by
gluing to a fixed choice in the other disk. For $b=d=1$
both values of $x_i$ are allowed in ordinary choices.
Subtract a weight at $x_i$ to equalize these two values.
For $b\ne d$, $x_i$ is determined by the four boundary bits,
either by a triangle with $b=z$ or by the singleton
hypothesis and complementation. Thus $D(bd)$ expresses the
original weights as cap multiples plus weights at $b,d,z,z'$
and $x_1,x_2$. With poles 1 and joints 0, switch the opposite
disk keeping both $x_i$ fixed; this is possible since ordinary
choices realize both bits. This equates the two cap multiples.
By (5) remove a global multiple of $w$ and weights on the four
marked vertices, leaving only $d,z'$. At $b=z=1,d=0$ we have
$x_1=x_2=0$ and can vary $z'$, so its weight vanishes.
At $b=1,z=0$, the $d=0$ choices realize at least two pairs
$(x_1,x_2)$ as $z'$ varies, while the $d=1,z'=0$ choices
realize at least three (ordinary and opposite in either order).
There is a common pair, removing $d$ as well. This proves (6).
The argument applies at the other joining edges by relabeling.

In particular a cap with $\deg(b)=4$ has
$(X_i(0),X_i(1),O_i)=(\{1\},\{0\},\{1\})$. At that pole the
only other neighbor besides $d,z,z'$ is $x_i$. It must
connect the pole to the rest in the first and last cases,
and its triangle with $b,z'$ forces the second value. In the
first case the pole cannot be the only vertex of its class:
the induced graph on the rest would contain a cycle.
We check these seam conditions independently in
[seams.py](seams.py). We do **not** use the finite sample to
infer that these cases exhaust all possible disks.

## 7. Finite certificates

The label $n$ here counts vertices of the **triangulation** $T$.
The primal cubic graph has $2n-4$ vertices. We used the
[plantri 5.8 distribution](https://users.cecs.anu.edu.au/~bdm/plantri/)
by Brinkmann and McKay and its simple Eulerian, connectivity at least
four, unrooted sphere-map enumeration (one representative up to
reflection). The input command is `plantri -bc4a n`.
Every map was checked individually, with no restriction on its
automorphism group. We rely on plantri for completeness of the input.
The SHA-256 of the
[archive](https://users.cecs.anu.edu.au/~bdm/plantri/plantri58.tar.gz)
was `e78a944116fec9f2c9f5e484206276cc2b0043bae803e9815f4b2683614629b8`
and that of the unmodified generator source was
`3f70de5a3cacc78b2ed25b6a257588da94a518d8ae1dae74bcd0bf259cea07e8`.

In [partitions.cpp](partitions.cpp) assign bits in order of the most
already assigned neighbors, breaking ties by larger degree and then
smaller label. Fix the first bit to 0. Maintain disjoint connected
components of both induced forests as bit sets. The new vertex must
not meet any one component of its own color twice, otherwise it closes
a cycle. A completed acyclic assignment is automatically a two-tree
partition by (1)'s edge count. Each unordered partition is reached
once, and both complements are used as rows. In full mode, count
all tours. In early mode, stop as soon as (2) is proved.

For the span certificate, subtract a reference row and project off one
degree-four vertex. Eliminate with integer pivots $1$ or $-1$ only.
A row not giving a new pivot may be tried again after later successes.
Rows growing beyond $10^6$ are discarded, with products and differences
taken in signed 64-bit arithmetic (absolute value at most
$10^{12}+10^6$). Thus a failure to certify would be inconclusive.
A success exhibits a unimodular triangular matrix of height $n-1$,
using only integer combinations of legitimate differences.

[boundary.cpp](boundary.cpp) first computes the same full set of tours.
For each edge, group oriented sides by the four bits on the edge and
its two common neighbors. Take differences only within a group.
Verify occurrence of all ten allowed patterns and height $n-5$
after projecting off a weight-one vertex outside those four.
There is such a vertex by Euler. This is precisely the integral
certificate in §5. The all-edge run through $n=22$ certified all
**3,172,335 edges of 54,173 maps**, without taking any edges modulo
automorphisms. Thus all the pieces in this range may be used in the
propagation theorem. In particular this gives infinite families
of examples beyond the orders in the finite tests.

[Output for the full spans](partitions.txt) and
[output for the four bits](boundary.txt). To reproduce with the
distributed generator and a C++17 compiler, from this directory,
with `plantri` on the path, run

```sh
set -euo pipefail
g++ -std=c++17 -O3 partitions.cpp -o partitions
g++ -std=c++17 -O3 boundary.cpp -o boundary
for n in {6..23}; do plantri -bc4a "$n" | ./partitions "$n"; done
for n in {24..26}; do plantri -bc4a "$n" | ./partitions "$n" early; done
for n in {6..22}; do plantri -bc4a "$n" | ./boundary "$n"; done
```

The last lines in early mode record leaf visits, not the number
of tours. Those visits may depend on the order of the vertices in
the input. The boundary program and the Python checks use no
early termination of the tour enumeration. The recorded sizes
7 and 9 have no maps.
