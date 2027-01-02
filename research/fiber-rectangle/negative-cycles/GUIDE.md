# Negative cycle counts in signed graphs

**A short guide to the research drafts** · Yuta Shibahara · 31 December 2026

[Japanese index](README.md) · [Provenance](ORIGINS.md#provenance-in-english) · [Reproducibility](REPRODUCE.md) · [Source questions, §§6–7](https://people.math.binghamton.edu/zaslav/Tpapers/npc.pdf#page=13)

[Rectangles and equal-weight specialization](core/finite/rectangleperiods/README.md) · [Revised Japanese note](core/finite/rectangleperiods/NCV_rectangles_and_periods_ja.pdf) · [2-adic row criterion](core/finite/rectangleperiods/rows/README.md) · [Extension by binary carries](core/finite/rectangleperiods/rows/carry.md). A uniform large-weight estimate reduces each depth to finitely many pairs. The remaining region is certified through depth 16. All depths at the fixed pair $(3,5)$ remain open as a whole.

[Good primes to 15,000, twin pairs and a bias modulo 6](core/finite/goodprimes/README.md) · [Conditional theorems from U_p alone](core/finite/goodprimes/moments.md) · [Graphs, physics and arithmetic in words](core/finite/goodprimes/meaning.md) · [Table](core/finite/goodprimes/primes.txt).

[Two finite resonances in characteristic p](core/finite/forcing/README.md) · [Forced equation](core/finite/forcing/normalize.md) · [Exceptional branches](core/finite/forcing/scale.md) · [Recovering all labels](core/finite/forcing/recovery.md) · [Symmetric groups](core/finite/forcing/groups.md) · [Sharper cutoff](core/finite/forcing/bound.md).

[Recovering a component by global residues](core/finite/orbittrace/README.md) · [Bounds on discrepancies](core/finite/orbittrace/height.md) · [Residue profiles](core/finite/orbittrace/global.md) · [Proving full symmetric groups](core/finite/orbittrace/groups.md).

[Two leading coefficients and a recovery formula](core/finite/twoheights/README.md) · [Proof for all pairs of odd weights](core/finite/twoheights/proof.md) · [Decoding a single integer](core/finite/twoheights/radix.md) · [Primes and finite differences](core/finite/twoheights/short.md).

[One additional bracket](core/finite/onebracket/README.md) · [The 16-row recovery identity](core/finite/onebracket/readout.md) · [An arithmetic bound on missed probes](core/finite/onebracket/zeros.md). Any list of $r-1$ distinct additional odd weights works for the $(3,5)$ word of depth $r\ge4$. Nonvanishing at the first weight alone remains open.

[Ordinary chords and binary digits](core/finite/chord/README.md) · [Exact Tate constants](core/finite/chord/tate.md) · [Order and integral images](core/finite/chord/smith.md) · [Counting supported depths](core/finite/chord/frequency.md).

[Raising depth by nine](core/finite/raising/README.md) · [Independent motivic spin coefficients](core/finite/raising/family.md) · [Open and closed paths](core/finite/pathlength/README.md) · [Conditional lower bounds](core/finite/pathlength/theorem.md). The numerical independence and minimality claims assume the specified inputs O and D from two OpenAI preprints.

[Cancellation at two binary scales](core/finite/bitcurve/README.md) · [Local residue equations](core/finite/bitcurve/germ.md) · [Spacing and finite certificates](core/finite/bitcurve/certificate.md) · [An arithmetic alternative](core/finite/bitcurve/subspace.md). In the digit-swap family any two zeros of the single $(3,5)$ word require a gap of at least 8,212 in the exponents. The even and odd bounds have explicit multiplier restrictions.

[Signs at equal weights](core/finite/resonance/README.md) · [The logarithmic range](core/finite/resonance/logarithmic.md) · [Exhaustive certificate](core/finite/resonance/finite.md). All distinct odd weights $a,b\ge3$ for $m\le1024$ or $m\le2a+1$. The number of unresolved pairs at depth $m$ is at most $O(m\log m)$.

[Equal weights, periods and recovery](core/finite/weightflow/README.md) · [Two weight bounds](core/finite/weightflow/localized.md) · [Single-loop reconstruction](core/finite/weightflow/onepath.md) · [Separation at every depth from three](core/finite/weightflow/dual.md). The equal-weight nonvanishing bounds concern the original lattice. The independent observations use a different map. The fixed pair $(3,5)$ remains open in unbounded depth.

[Graph and exchange measurements](core/finite/crossings/README.md) · [Paired states](core/finite/crossings/pairs.md) · [Integer span certificates](core/finite/crossings/splitting.md) · [Centered exchange](core/finite/crossings/exchange.md) · [Hamilton counts](core/finite/crossings/clocks.md) · [Research sources and assumptions](core/finite/crossings/sources.md).

[Predicting the binary valuation from low bits](core/finite/carrylaw/README.md) · [Joint central limit](core/finite/carrylaw/gaussian.md) · [Local limit](core/finite/carrylaw/local.md) · [Conditional entropy](core/finite/carrylaw/entropy.md) · [Certified finite range and limitations](core/finite/carrylaw/census.md). With $j$ unknown upper bits tending to infinity the optimal single guess for $\nu_2(L_m)-3(m-1)$ succeeds with probability asymptotic to $(\pi j)^{-1/2}$. The result averages over observed words. It gives no pointwise exclusion of an integer zero.

[Binary residues of the single iterated bracket](core/finite/binaryresidue/README.md) · [Proofs of the frequency law](core/finite/binaryresidue/law.md), [finite-precision formula](core/finite/binaryresidue/packet.md), [exceptional count](core/finite/binaryresidue/near.md). The binomial valuation agrees with the valuation of the sum at about 95.1283% of depths. For very long cancellations the counting exponent drops to $8/45$ at the earlier explicit threshold, or to $1/13+\epsilon$ with an adjusted threshold. This includes long cancellations in nonzero sums. It does not exclude an integer zero.

[Hamming checks and integer carries](core/finite/hamming/syndromes/README.md) · [Sources and code](core/finite/hamming/syndromes/sources.md). Yuta Shibahara (corcondor) led this research and proposed using Hamming distance, Hamming checks and higher Reed–Muller checks with the differential recurrence. ChatGPT developed the proof drafts, computations and illustrations. The [adjoint calculation](core/finite/hamming/syndromes/branch.md) gives the minimum summand valuation and the next digit test at every depth. See also [the distribution proof](core/finite/hamming/syndromes/tight.md) and [the finite decoder](core/finite/hamming/syndromes/decoder.md). Nonvanishing of their sum at every depth remains conjectural.

[Proof audit](core/finite/hamming/syndromes/audit.md) · [Polynomial residues](core/finite/hamming/syndromes/poles.md) · [Shorter digit formula](core/finite/hamming/syndromes/sharp.md) · [Two types of exceptional depths](core/finite/hamming/syndromes/disks.md) · [Finite test for exact zero](core/finite/hamming/syndromes/height.md). At every depth, at most $8q+23$ shifted binomials give $q$ normalized digits. The new bound on the first surviving digit allows exceptional depths. The height bound decides each individual case and leaves the universal claim open.

**Even shifts in the same recursion.** The [integral gradient equations](core/finite/parityflow/even.md) and the [graded series at even depths](core/finite/parityflow/reduction.md) improve the upper bound for first detection to $5m-1$ at odd depths $m\ge3$ and $5m-2\nu_2(m)$ at even depths $m\ge6$. The lower bound $4m+2$ remains conjecturally exact.

**When a positive moment detects the bracket.** A [single original measure](core/finite/rankflow/one.md) and three moment indices recover the specified Lie value. Strictly positive tests of this form also realize every rational value after projection. The [empirical moment identity](core/finite/rankflow/powers.md) selects exactly one power of $1/N$ and one number of factors. At equal marks the first degree that detects the same bracket satisfies $4m+2\le j_*\le6m-2-2\nu_2(m)$ for $m\ge3$. The [two-branch proof](core/finite/rankflow/binary.md) uses the [alternating branch](core/finite/rankflow/alternating.md). Whether the first degree always equals the lower endpoint remains open. See also the [correction to the mixed-moment argument](core/finite/momenttransfer/README.md).

**From positive correlations to a single iterated bracket.** [One variable pair](core/finite/squareprobe/fixed.md) gives two measures whose difference recovers the standard splitting contrast at finite size. The difference is [positive for sufficiently large sizes](core/finite/squareprobe/uniform.md), yet only the constant test survives the prescribed projection. A [complementary matching identity](core/finite/squareprobe/complement.md) reads the equal-weight bracket with positive coefficients on nonempty observations. Their projections can have either sign. Nonvanishing at all depths is open. [Japanese paper](core/finite/squareprobe/Positive.pdf) · [Proofs and checks](core/finite/squareprobe/README.md) · [Separate note on the 5-adic approximation graph](core/finite/subpower/README.md).

**Hamming distance and higher-order triangle correlations.** Yuta Shibahara proposed the information-theoretic approach of reading charge through Hamming distance and allowing triangles to share edges. On 14 rows the choice of family gives every minimal correlation order from 7 through 13. [Provenance](ORIGINS.md#provenance-in-english) · [Monochrome paper](core/finite/hamming/Odd_forests_and_brackets.pdf) · [Checks](core/finite/hamming/README.md).

**A resultant of order 1728 at 41.** [Notes](core/finite/contacts/README.md) · [Proof](core/finite/contacts/contacts.pdf) · [Elimination](core/finite/contacts/confirm.txt). Among primes at least 13 the pole-marked resultant has order 1728 only at 41. The proof separates the different, pairwise contacts and the mark. For primes 11 modulo 12 the local discriminant character gives the class number of the field of discriminant $-p$ modulo four.

**From 209 bracket digits to point counts.** [Notes](core/finite/jacobian/README.md) · [Proof](core/finite/jacobian/jacobian.pdf) · [The 209 digits](core/finite/jacobian/pencil.txt). A filter and two Hankel matrices recover the zeta numerator modulo 41. The Jacobian has 41-rank 78. Over the algebraic closure there is an absolutely simple factor of 41-rank at least 31 and no ordinary elliptic factor. An explicit class first admits division by 41 over the extension of degree 205.

**A translation at prime powers.** [Japanese notes](core/finite/sections/README.md) · [Proof](core/finite/sections/sections.pdf) · [Periods](core/finite/sections/powers.txt). At powers of 41 a normalized coefficient from the tunnelling calculation cycles through all 41 digits at a fixed spacing. A regular differential and a residue account for the shift. The first exceptional multiplier is 92. For the integer zero problem we prove the simultaneous condition at nine primes.

**Four curves and one visible bit at 41.** [Japanese notes](core/finite/marked/README.md) · [Proof](core/finite/marked/marked.pdf) · [Independent check](core/finite/marked/direct.txt). A marked theta pair gives the same Hadamard operator as an eight-cycle. The bracket at prime depth has a common 41-adic law on four disjoint prime sets. The image of an order-four subgroup changes that law. We compute support, collisions and optimal discrimination with one observation.

**An energy and a tangent action.** [Japanese notes](core/finite/trace41/README.md) · [Proof](core/finite/trace41/trace41.pdf). At 41 the energy and slope come from the same CM generator. Two tests on rational singular moduli run over all eligible primes. The product of two CM actions and an eight-step return give a comparison with a marked two-state probability.

**Six poles at 41.** [Japanese notes](core/finite/branches/README.md) · [Proof](core/finite/branches/branches.pdf). Two conjugate poles recover the matrix of Note XVI. A finite test distinguishes 41 among all coincidences of rational singular moduli in the stated range. The same trajectory has symmetric groups of degrees 247 and 353 over two base fields. Its determinant generates both extensions away from three residues.

**How far apart must the exceptional depths be?** [Interval bound](core/finite/cusp/README.md) · [Proof](core/finite/cusp/cusp.pdf). A moving Hamiltonian trajectory leads to a supersingular cubic at a pole. Every prime from seven onward has at most three exceptional residues. Prime weights on pairs of indices yield a polylogarithmic bound on the number of zeros in every interval, uniformly in its starting point.

**Sign alternation at finite size.** For one copy of each column of prescribed parity with common constant padding, the difference of the leading tunnelling coefficients has sign $(-1)^{h/2}$ for every even row count $h$ and every admissible block size. [Theorem](core/finite/alternation/README.md) · [Brownian estimate](core/finite/alternation/tail.md) · [Uniform bounds](core/finite/alternation/slab.md) · [Checks up to 8,207 spins](core/finite/alternation/contract.md).

**Common columns and multiple copies.** [Sign theorem and 15-spin counterexample](core/finite/background/README.md) · [16 rows and 32,785 spins](core/finite/background/number16.md) · [Elliptic curves and the generating series at every depth](core/finite/background/tower.md) · [Nonvanishing on 5-adic rays at all heights](core/finite/background/rays.md).

**Why does 41 occur?** [The marked cubic](core/finite/cube/README.md) · [Proof](core/finite/cube/cube.pdf). The trace-free part of the depth-three matrix selects a twist. For the given scale, exactly one finite field has all three quartic collision slopes as its complete image. We classify product decompositions of the surface and the Jacobian and recover two interference measurements.

**How does the valuation fluctuate?** [Digit sums and a random correction](core/finite/fluctuations/README.md) · [Proof](core/finite/fluctuations/fluctuations.pdf). On three residue classes, the original integer and its factorial normalization have joint Brownian fluctuations along prefixes. Their limiting correlation is $\sqrt{2/3}$. The comparison with the central binomial has an almost surely stable valuation difference and a sharp negative tail.

**How many sizes can have eigenvalue one?** [The 5-adic lines](core/finite/ternary/README.md) · [Proof](core/finite/ternary/ternary.pdf) · [Rank certificate](core/finite/ternary/rank.txt). The number of zeros of the original word through $X$ is $O_\varepsilon(X^{1/31+\varepsilon})$. Independently of the rank test its lower growth exponent is zero. See pages 41–46 for the role of the three distinct poles.

**Why do the limits split at 79?** [Rational trajectories](core/finite/rational/README.md) · [Proof](core/finite/rational/trajectory.pdf) · [All three quadratic tests](core/finite/rational/exceptions.txt). Only 5, 37 and 79 among primes at least 5 give a rational trajectory with the prescribed expansion. At 79 the two parity limits differ at all 78 one-digit indices. The 5,656 local roots through height two bound the number of integer zeros there.

**What can a Fourier measurement at 41 recover?** [Two analytic branches and a CM curve](core/spectrum/phases.md) · [Proof](core/spectrum/phases.pdf) · [Interactive figures](core/spectrum/readout.html). The paired quartic and an interference measurement recover both coordinates of $5-4i$. A collision sequence detects the first nonconstant even degree at a specified center. The readout distinguishes supplied copies from coherent control of the inputs.

**Can singular moduli recover an eigenvalue?** [Class invariants and the spectrum](core/spectrum/fields.md) · [Proof](core/spectrum/fields.pdf). At order three a pair at discriminant −1924 is optimal at 41. At orders 4–257 all eigenvalues retain their full degrees over the compositum of imaginary quadratic ring class fields. Includes prime densities and a necessary local condition for norm presentations at every order.

**How many eigenvalues leave the real axis?** [Fourier profiles and closed walks](core/spectrum/fourier.md) · [Proof](core/spectrum/fourier.pdf). At least half the square root of the matrix size from order five on. The limiting profile recovers all fixed-length traces, with one correction. Its slowest rate is simple. It fails a positive-measure test for imaginary-time correlations.

**When do closed walks give energy moments?** [Exact thresholds by starting length](core/spectrum/moments.md) · [Proof](core/spectrum/moments.pdf). Orthogonalization of a quadratic fails at order 48 for lengths 3 through 7. One polynomial separates two thresholds. A rank-one term explains the closing interval for mixtures. Consecutive minors extract the second spectral limit from single zeta values.

**Why do 48 edges appear in a two-vertex minimization?** [A directed graph for every bracket order](core/spectrum/README.md) · [Proof](core/spectrum/spectrum.pdf). The graph realizes the Part XVI determinant. Two isolated positive eigenvalues rule out norms from totally imaginary fields. A negative trace of a square forces nonreal eigenvalues starting at order five.

**How can two CM traces approximate the spectrum at depth three?** [The eight-term sum at 17 block spins](core/ordering/orbits.md) · [Proof](core/ordering/orbits.pdf). The affine weights are selected to match the discriminant modulo $41^2$. The error in every power trace is exact. A separate Pell family varies the order in one imaginary quadratic field.

**Why 41 in a crossing of two finite spin systems?** [Displacement and tunnelling](core/ordering/README.md) · [32-page proof](core/ordering/ordering.pdf) · [Finite sign certificate](core/ordering/sign.cpp). For one common negative column, the reduced numerator of the quadratic displacement is $(N^2+1)/2$. The block sizes start at $9\to41\to841$ in the four-row iteration. For arbitrary common columns in four rows we give a uniform finite-size lower bound on the change in the leading tunnelling coefficient. These are comparisons between two systems.

**Where do 1728 and 41 reappear?** [Two CM points and a Bose spectrum](core/finite/cm_modes/cm_modes.pdf) starts from [Yuta Shibahara's four questions](ORIGINS.md). Pages 2–7 distinguish the three quadratic fields. Pages 11–29 recover the same bracket by a thermal limit and by prime powers. Pages 64–70 prove that the two elliptic values determine the growth of every nonzero signed difference of level totals. Pages 71–82 compare powers of orders 72m and 41m. This ideal gas is a separate construction. [Guide in Japanese and verification](core/finite/cm_modes/README.md).

**How many spins determine a cycle count?** [Sharp bounds for every length](hamilton/marginals/marginals.pdf) distinguish the presence of a sign from counting it. For the whole negative cycle vector on $K_{h,N}$ the answer is the largest $2a\le h$ with $4^{a-1}+a\le N$. The proof for a single length uses Hahn polynomials and explains why six columns are exceptional at length ten. A one-time measurement scheme and a field-sampling lower bound also determine the first two terms of the log sample cost on $K_{n,n}$.

**Real-time measurements.** [Reading a signed magnet in real time](core/coherence/coherence.pdf) gives exact short-time orders at every active support size. Without the transverse field, opposite coherences carry the entire difference. We give sharp success probabilities for different inputs and measurements, the reduced spectrum, the rectangle formula for purity and a one-time Walsh reconstruction criterion.

**A finite magnet and a different oscillator.** [Three exact ties in a finite Ising magnet](core/finite/levels/finite_levels.pdf) classifies and minimizes the grids realizing the moment cubic. The discrete drift determines a reversible chain with Poisson equilibrium. An oscillator constructed from these rates gives sharp thresholds for excluding zero in one and several dimensions. Neither the distribution of the original primes nor the spectrum of the signed magnet is postulated by this construction.

**First gaps and weighted triangles.** [When the larger tunnelling gap becomes smaller](core/splitting/splitting.pdf) locates a unique equality of the two gaps at $g=2.7932905194886613\ldots$. Both gaps stay positive. The first excited energies stay strictly ordered. Moments of the vertex counts of negative triangles recover the first cycle contrast. Weighting each vertex by its probability in the limiting one-spin state instead gives the leading high-field gap contrast for every even row count from four on. The [product-state correction](core/finite/ninth/signed.md) checks all thirteen eigenvector equations.

**Where does the ordering reverse?** [Ground energies, magnetic response and costs of spin paths](core/reversals/reversals.pdf) gives the first different spectral moment and a positive large-field coefficient for general even row counts. The 13-spin example has exactly one ground-energy crossing and two magnetization coincidences at positive field. A connected set of free-energy coincidences joins the classical thermal crossing to the zero-temperature field crossing. [Exact interval checks](core/reversals/field_cover.txt) cover the intermediate fields. The two tails use series bounds. The minimum barrier changes when one allows longer walks.

**Can a symmetric gas produce odd zeta values?** [Pair distances and the static structure factor](core/pair.pdf) · [Finite corrections](core/correction.pdf) · [Japanese guide](core/finite.md). For four active rows with fixed parity columns and constant padding, the first correction to $N^4\Delta\gamma_N/(48A_N)$ is $(48\zeta(4)-16\zeta(2)-16\zeta(3))/N$. The general first correction includes a term depending on the row Hamming distances. A [direct interval computation](core/correction.txt) tests the four-row expansion through order $N^{-3}$. Two active rows and two sizes suffice for [exact recovery of odd and even harmonic sums](core/invert.txt) from even derivatives in the cross strength. [Pair transform source](core/pair.tex) · [Correction source](core/correction.tex).

**What can a cycle count predict?** [Two-page overview](core/brief.pdf) · [Japanese guide](core/README.md). The [first failure of negative cycle packing](core/threshold.pdf) on a signed clique occurs at frustration $3n/2-4$ for even $n\ge86$ and $2n-6$ for odd $n\ge109$. All first failures are classified. A reduction also bounds the deficit by $O((\ell/n)^2)$ and gives an algorithm for the two values.

Two thirteen-spin inputs agree on all three-row projections and 120 negative rectangles. They differ by 48 negative six-cycles, a [cubic shift in the mean of the lowest pair](core/centre.pdf) and a 4.8 percent change in the [ninth-order tunnelling coefficient](core/soliton.pdf). An exact internal Bose-gas moment gives a large-size ratio involving $\zeta(2a)$. [Integer residuals](core/spectrum.txt) · [Detuning](core/detune.txt) · [Direct magnetization](core/magnetism.txt) · [Moment tests](core/density.txt). The TeX files are beside each PDF.

The finite-size series studies [odd zeta values](core/finite/README.md), [double sums](core/finite/second/README.md) and [four-particle correlations](core/finite/third/README.md). The [selection rule](core/finite/fourth/fourth.pdf) and [fixed combination](core/finite/fifth/fifth.pdf) lead to a question about the range of row counts. Our [depth-nine construction](core/finite/support/support.pdf) detects a primitive motivic class at every even $h\ge4r$, except $(r,h)=(2,8),(3,12)$. A single 16-row family realizes successive depths one through four. Real period independence and the minimum at every depth above ten remain open.

**How often does the original repeated bracket work?** The [uniform zero bound](core/finite/density/density.pdf) gives $O(X^{3/4}(\log(2X))^{1/4})$ possible failures in every interval of length $X$, without a prime distribution hypothesis. At most ten integer zeros can lie outside $0,-1$ modulo 121. Whether there is even one integer zero remains open. [Finite certificate](core/finite/density/jets.py) · [First two layers](core/finite/density/layers.txt)

**Which interactions preserve the limit?** [Dense graphs and marked degrees](core/hosts.pdf) · [Code and examples](core/hosts.md)

With the same contrast of 48 negative six-cycles, halving the degree of eight marked sites changes the limit from $4\zeta(4)$ to $60\zeta(4)$. A relative degree $\alpha$ produces a Hurwitz zeta value. We give an equivalence between bulk degree regularity and a mean distance test under a uniform cut bound, and explain when a three-particle interaction survives in the parent Hamiltonian.

**Can moving one contact change the sign of its effect?** [Two spins in opposite longitudinal fields](core/probes.pdf) · [A single change of sign](core/switch.pdf) · [Code and examples](core/probes.md)

At relative degree $3/4$ and bias $1/4$, the third and fifth derivatives of the logarithm of the leading tunnelling coefficient tend to $24\zeta(3)$ and $1440\zeta(5)$. A Brownian representation makes the coefficients a moment sequence in the number of shared neighbours. Increasing the overlap by one changes from raising to lowering the coefficient at a limiting bias between 0.2881103883620 and 0.2881103883621. We prove uniqueness for all sufficiently large sizes and certify the small cliques through size twelve. [Six-spin spectral enclosures](core/probe_levels.txt) · [Rational bracket](core/probe_switch.txt) · [Finite polynomials](core/probe_roots.py)

**Why does a cubic term occur?** [Five groups of signed spins](five/packing.pdf) · [TeX](five/packing.tex) · [Japanese guide](five/README.md). The same fifteen vertices give a third-order hopping coefficient of $-34$ and a third-order tunnelling gap with coefficient $3/8$. A uniform longitudinal probe misses the lowest transition and sees a line six times as high to leading order. [Numerical check](five/levels.txt) · [Exact arithmetic](five/spins.py).

The [prior general refutation of Conjecture 5.4$^-$](https://arxiv.org/pdf/2606.11108#page=9) uses a wheel. The draft classifies the failures through five vertices, exhibits a quadratic deficit on complete graphs, attains both edge packing maxima by actual decompositions and gives vertex packing formulas. [Census](five/census.txt) · [Certificates](five/fifteen.json) · [All cycle lengths at order fifteen](five/traces.txt).

**How many tour phases suffice?** [English proof](hamilton/tour_queries.pdf) · [TeX](hamilton/tour_queries.tex) · [Japanese overview](hamilton/tour_queries.md). With one phase call acting on all tours, exact decision and identification of all relative signs cost the same. The first full Fourier support of a power of the anchored sign sum gives this cost. In a $d$-regular host with $d\ge(1/2+\epsilon)n$ and sufficiently large $n$, the answer is $\lceil d/2\rceil$ plus one exactly when $d$ is even and there are two vertex-disjoint odd cycles with no joining edge. A restricted Walsh procedure uses explicit [affine families](hamilton/tour_queries.py). No claim about physical gate costs is made.

[Odd-order construction](hamilton/odd_lift.md) completes the minimum-list algorithm for every simple graph of order $n$ and minimum degree at least $n/2$. For odd $n\ge5$ the minimum number of absolute sign queries for an exact deterministic decision is $m-n+1$, where $m$ is the edge count. Remove one vertex, compare insertion costs and lift an even list. A maximum independent set of size $(n-1)/2$ instead gives direct rectangle tests. [Code](hamilton/dirac_basis.py) · [Checks](hamilton/odd_checks.txt)

**Conjecture 6.1 at the Dirac bound.** [When can all Hamilton cycles have one sign?](hamilton/critical.pdf) treats even order $2k$ and minimum degree at least $k$. Only three types need separate rules for a signing beyond balance or antibalance. They are graphs with an independent half, graphs with a separating pair, and the triangular prism. The probability of both signs under fair independent edge signs is at least $1-2^{-k(k-2)}$ for $k\ge4$, with equality cases. The small-order step uses a [finite calculation](hamilton/critical.cpp) with [independent counts](hamilton/critical_verify.txt). [Source](hamilton/critical.tex) · [Japanese guide](hamilton/critical.md)

[Sections 20–23](hamilton/critical.pdf#page=20) construct a minimum list of tours in polynomial time and give two exact spectra. A dual basis of edge flips toggles the selected comparisons one at a time. This differs physically from the single-edge field of Sections 16–19. [Implementation](hamilton/dirac_basis.py) · [Tests](hamilton/basis_checks.py) · [Output](hamilton/basis_checks.txt)

[Four explicit lists](hamilton/explicit_bases.json) include all 171 selected tours on $K_{20}$, the 170 decision queries and the dual flips. A [standalone verifier](hamilton/verify_bases.py) checks the rank bounds in these four examples directly from their graphs and the lists. [Output](hamilton/verify_bases.txt)

**Conjecture 6.1 above half the order.** [When do Hamilton cycles force the signs?](hamilton/flux_dense.pdf) treats every order with $\delta(G)>n/2$. Exactly balance and antibalance give a common sign, with probability $2^{n-m}$ for independent fair signs. If $Z$ is the integral circulation lattice and $D$ is generated by differences of directed Hamilton cycles, $Z/D$ is cyclic of order $2(n-2)$ on planar hosts and two otherwise. Five small graphs have index above two. The argument uses insertion and block exchanges, plus finite certificates in the small cases. [Source](hamilton/flux_dense.tex) · [Verifier](hamilton/flux_verify.py) · [Results](hamilton/flux_verify.txt)

**Face flux and Conjecture 6.1.** [When every Hamilton cycle has the same sign](hamilton/cube_flux.pdf) gives a signing outside the proposed list on every planar bipartite Hamiltonian graph of minimum degree at least three. For any graph formed by joining $t$ cubes at deleted vertices, the paper determines all exceptional switching classes, the oriented integer quotient and the sharp one-third minority bound. The binary exception probability is $4^{-(t+1)}$ for independent fair signs. A Fourier inversion of the energy coefficients recovers how shorter cycles split the vertices off them. [Source](hamilton/cube_flux.tex) · [Independent computation](hamilton/cube_flux.py) · [Results](hamilton/cube_flux.txt)

A cycle is simple and counted without a starting point or orientation. Its sign is the product of the edge signs. Switching reverses all signs on a cut. It preserves every cycle sign. The negative cycle vector $b$ records the number of negative cycles at each available length. The proofs below are working drafts, with AI assistance. They have not been independently refereed or formally verified.

## Which lengths can we separate?

Let the edge signs be independent uniform signs. Write $\chi_C$ for the sign of a cycle $C$. For fixed $D$, flipping any edge in the symmetric difference of $C$ and $D$ gives the first identity. Substituting $b_j=\frac12\sum_{|C|=j}(1-\chi_C)$ gives the second.

$$
\mathbb E(\chi_D\chi_C)=\delta_{D,C},
\qquad -2\mathbb E(\chi_D b)=e_{|D|}.
$$

Here $e_j$ is the standard coordinate vector indexed by length $j$. This proves full dimension for the available lengths. It does not imply that $b$ determines the signing. See the [earlier proof](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/1a1e5fa797bb63265453f35a9423ba1b64f45dcc/research/fiber-rectangle/v3/SIGNED_GRAPHS.md#L35-L41) and [Schaefer and Zaslavsky](https://doi.org/10.26493/1855-3974.1605.43F).

For the two trees with the same vector, set $h(t)$ equal to the number of vertices belonging to exactly $t$ negative triangles. On 12 vertices $h(30)$ is zero for tree A and one for tree B. The [one-page argument](h_supplement/trees.pdf) also counts copies of B in a disjoint union.

## Conjecture 6.1 has two readings

**An exhaustive list of exceptions would need additional examples.** Sign just the three edges of one triangular face of a triangular prism negatively. Every Hamilton cycle uses exactly two of the three edges joining the faces and hence exactly two negative edges. The two faces have opposite signs, excluding both balance and antibalance. This example concerns the list. It leaves a frequency question.

**For a fixed graph with fair independent edge signs**, let $H$ be the number of Hamilton cycles and assume $H>0$. Fix one such cycle $C_0$ and let $a$ be the binary rank of the vectors $C\mathbin{\triangle}C_0$ as $C$ runs through all Hamilton cycles. All signs agree exactly when the negative edge vector is orthogonal to that span. Thus

$$
2^{1-H}\le \Pr(\text{all Hamilton cycles have the same sign})
=2^{-a}\le 1/H .
$$

The span contains $H$ distinct vectors and is generated by at most $H-1$ of them. Along any sequence of hosts the probability of seeing both signs tends to one exactly when $H$ tends to infinity. The [frequency paper](hamilton/frequency.pdf) also studies random hosts. Choosing [isomorphism classes uniformly](hamilton/orbit_signs.pdf) and [allowing unequal sign probabilities](hamilton/biaslaw.pdf) require separate arguments.

## Questions 7.1 and 7.2

| What is observed? | A result and its scope |
| --- | --- |
| A single length | On complete and complete bipartite graphs a count close to either end forces a representative with few negative edges, allowing global reversal. [The inverse test](hamilton/count_bands.pdf) separates overlap of intervals from equality of actual counts. Pages 16–19 use Fourier analysis to count integer rounding errors. |
| All lengths | On $K_{r,s}$, any fibre containing a sign matrix of real rank at most two is determined by the available lengths among 4, 6, 8 and 12. [The classification](hamilton/rank_two.pdf) gives at most two switching isomorphism classes in such a fibre. |
| A Hamilton cycle | The [even clique maximum](hamilton/even_tours.pdf) is $n(n-2)!/4$ for even $n\ge4$. The [equal-side bipartite case](hamilton/bip_tours.pdf) has maximum negative fraction $\lfloor n^2/4\rfloor/\binom n2$ on $K_{n,n}$ for $n\ge2$. |
| All lengths added together | For odd $n\ge3$, the [draft on the conjecture attributed to Tomescu](hamilton/odd_total.pdf) gives the antibalanced switching class as the unique maximizer on $K_n$. |

The archived enumeration reports maximum multiplicities 5 and 4 on $K_{12}$ and $K_{13}$, respectively. See the [negative edge sets](atlas/results/witnesses.json) and [computation record](atlas/README.md). The ratio of distinct vectors to switching isomorphism classes over **all** signings of $K_n$ remains open. Large exceptional fibres alone do not determine how frequent a collision is.

## What can a perturbation detect?

The [phase projection note](h_supplement/phase_projection.md) extracts a prescribed cycle from the eigenvalue of a single marked vertex. A cycle of length $j$ at distance $d$ from the vertex appears at order $j+2d$. The coefficient is twice the number of shortest paths to the cycle. Projecting onto one directed frequency of continuous magnetic phases gives half that coefficient. The [interactive triangle](h_supplement/20261230-triangle-energy.html) separates cubic order in the hopping strength from the first harmonic in the flux.

Take $K_{15,16}$. Put six negative edges in one row, or seven in one column. At every length $2k$ the two counts are $4(14)_{k-1}(15)_{k-1}$, with falling factorials. In the finite exchange model, averaging the operator over rows first gives identical spectra at every coupling. Taking the lowest energy for each row first and then averaging gives a difference of $3/224$ at second order. The [derivation on pages 10–12](hamilton/rank_two.pdf#page=10) identifies the extra information as a second moment of a local histogram. The [rectangle paper](hamilton/rect_orders.pdf) explains how mixed differences of an integer table enter related measurements.

## Credit and checks

Shibahara proposed both steps of the dimension argument, the histogram $h(t)$, and investigating the connections to quantum perturbation theory, arithmetic rectangles and Conjecture 6.1. AI helped check and write up the dimension argument. Thomas Zaslavsky's comments prompted the shorter tree proof. The subsequent local formula, models, proofs and computations were developed with AI assistance. The [record of contributions](ORIGINS.md) distinguishes these stages.

Run `python -B check.py --hashes` in this directory to verify the two manifests. Run `python -B check.py --matching` to reproduce the eight checks on matching and exchange calculations, including the two inverse problems. These checks use Python 3.10 or later and the standard library. The [full instructions](REPRODUCE.md) distinguish archived results from new computations.
