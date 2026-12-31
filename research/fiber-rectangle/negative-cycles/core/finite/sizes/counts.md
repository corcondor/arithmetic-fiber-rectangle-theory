# Absolute negative-cycle counts beyond thirteen spins

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

Use the [two cliques and parity tables of Part III](../../soliton.pdf). There are $h=2a\ge4$ active vertices joined negatively, $N$ block vertices joined positively, and cross signs given by the columns. Set $M=2^{h-1}$. Table $T_\sigma$ uses every column of product $\sigma\in\{1,-1\}$ once, followed by $\lfloor(N-M)/2\rfloor$ all-positive and $\lceil(N-M)/2\rceil$ all-negative columns. Take any $N\ge M$. The row sums are $-\epsilon$, where $\epsilon=N\bmod 2$. All formulas here count undirected simple cycles in the **complete** signed graph. The even case has different row sums. See [the even-block proof](even.md) for its spectral analysis.

## 1. Closed formulas at four rows

For every $N\ge8$, the negative cross rectangles number $24(N-4)$ on both tables. The negative-cycle counts $b_j$ are
$$
 \begin{aligned}
 b_3&=N^2+6N-20-\epsilon,\\
 b_4&=N^3+N^2+18N-24+\epsilon(5-N),\\
 b_5&=N^4+N^3+6N^2-108N+480+\epsilon(-N^2+5N+12),\\
 b_6(T_+)&=N^5-\tfrac32 N^4-N^3+24N^2+72N-656
                +\epsilon(-N^3+9N^2+13N-\tfrac{423}2),\\
 b_6(T_-)&=b_6(T_+)-48 .
 \end{aligned}
$$

| Total | $N$ | Negative rectangles | $b_3$ | $b_4$ | $b_5$ | $b_6(T_+)$ | $b_6(T_-)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
|12|8|96|92|696|4608|27568|27520|
|13|9|120|114|944|7260|50320|50272|
|14|10|144|140|1256|11000|86464|86416|
|15|11|168|166|1620|15936|140488|140440|
|17|13|216|226|2568|30756|329872|329824|
|19|15|264|294|3836|54072|684520|684472|

For each pair of rows the dot product is $N-M$ by orthogonality. Its columns split into equal-sign and opposite-sign classes. A negative rectangle uses one from each, giving $\binom h2(N^2-(N-M)^2)/4$ in general. For the cycle formulas, fixing the parity of $N$ makes $b_j$ a polynomial of degree at most $j-1$: each negative cycle uses at least one active vertex, and filling any marked positions from a class of identical columns gives a falling factorial in that class size. The two variable class sizes are affine in $N$ on each parity. Evaluating the exact count below at $j$ consecutive arguments of each parity proves the formulas by interpolation. The [code](counts.py) uses rational forward differences and checks additional arguments.

## 2. Counting without enumerating cycles

Write $(n)_t=n!/(n-t)!$. A length-$j$ cycle with $k\ge1$ active vertices and $q=j-k$ block vertices is represented by choosing a starting active vertex, a direction, and then the ordered active labels with $k$ gaps of total length $q$. Each cycle has $2k$ such descriptions. Permutations of the rows preserve the column multiset, so the signed sum $L(k,q)$ over gaps and distinct block labels is independent of the fixed order of active labels. Hence
$$
 b_j=\sum_{k=\max(1,j-N)}^{\min(h,j)}\frac{(h)_k}{4k}
 \left\{\binom{j-1}{k-1}(N)_q-L(k,q)\right\}.
$$

A gap of length zero contributes a minus sign. A gap of length one has one marked slot weighted by the product of the two incident row signs. A longer gap has two marked slots weighted by one incident sign each. The rest have weight one. For the $t$ marked slots indexed by $i$, write $w_i(z)$ for the sign on column label $z$. Start with $V(\varnothing)=1$ and zeros elsewhere. For each column label replace
$$
 V(S)\gets V(S)+\sum_{i\in S} w_i(z)V(S\setminus\{i\})
$$
in decreasing subset size. This assigns a distinct column label to every occupied slot. Use $V([t])(N-t)_{q-t}$ with the gap signs. For a fixed pattern of zero, one and long gaps, the $q-t$ unmarked positions have $\binom{q-t+b-1}{b-1}$ distributions among $b>0$ long gaps, or one distribution if $b=0$ and $q=t$. Rotations and reversals of the pattern preserve the weight. This independent label calculation never uses the predicted difference as input.

## 3. A shorter recurrence for the minimal tables and one extra column

When $N=M$ or $M+1$, one can count the two sides separately through $j=3h/2$ using only small combinatorial sums. Put $c(l)=(-1)^{l-1}(l-1)!$. For $q=0$ we have $L(k,0)=(-1)^k$. For $q>0$,
$$
\begin{aligned}
 L(k,q)={}&[q=1](N-M)k(-1)^{k-1}
 +[k=h,\ 2q=h]\,2(-1)^q c(q)M\sigma\\
 &+[q=k]\,M c(k)
 +\sum_{b=1}^{\min(k,q-k)}
  \frac{k}{b}\binom{q-k-1}{b-1}B(k,b)(N-k-b)_{q-k-b},\\
 B(k,0)={}&[k=0],\\
 B(k,b)={}&M\sum_{u=1}^{b}\sum_{l=u}^{k-b+u}
 \binom{b-1}{u-1}\binom{l-1}{u-1} c(l+u)\, B(k-l,b-u).
\end{aligned}
$$
Empty sums are zero. Brackets denote indicators.

**Proof.** Assign only the $M$ parity columns to marked slots first. Flipping any two rows preserves this set. Therefore the total mask of incident rows taken modulo two must be empty or full for the signed sum to survive. For full support, $k=h$ and at least $a$ slots are necessary. The length bound forces exactly $a$ singleton gaps alternating with $a$ empty gaps. There are two patterns. In the distinct-label sum, partition inversion assigns each block of $l$ identified slots the factor $c(l)$ times its column sum. This follows by expanding the condition of distinctness over permutations of the slots with weight equal to their permutation sign, identifying labels on each permutation cycle. The sum of signs cancels whenever any label repeats. For full support only one block survives, of weight $c(a)M\sigma$. This gives the second term.

For empty support, each active vertex has either two cross edges or none. Since $q>0$, all gaps must be positive. Then $k<h$, so in partition inversion only empty-mask blocks survive, each giving $M$ times its factor $c$. A singleton gap joins two adjacent active vertices through one marked slot. A long gap breaks that link into two terminal slots. If all gaps are singletons, the marked slots form one component and must be taken together, giving $M c(k)$. Otherwise there are $b$ path components. A component on $l_i$ active vertices has $l_i+1$ marked slots. An empty-mask block is exactly a union of whole components, because either both slots incident to each active vertex belong to it or neither does.

Sum over ordered positive compositions $l_1+\cdots+l_b=k$ and partitions of the $b$ components. The block of the first component contains $u$ components on a total of $l$ active vertices. Choosing the other $u-1$ components and composing $l$ gives the two binomial coefficients in $B(k,b)$. Marking one of the $b$ breaks in the cycle and choosing its position gives the factor $k/b$. Distribute the unmarked slots and assign their labels as in Section 2.

Finally, one optional all-negative column can occupy a marked slot. The remaining parity labels cannot give full support by the length bound. To give empty support the omitted marked slot must account for the entire odd incidence mask of the original pattern. That mask consists of the transitions between zero and positive gaps, so it has even size. A long-gap endpoint has a one-row mask and cannot work. A singleton works only if all other gaps are empty. Its two negative edges multiply to a positive sign, giving the first term of the formula. A common column in an unmarked slot is already included in the falling factorial. This proves the recurrence.

In particular, the term containing $\sigma$ occurs only at $j=3a$. Substitution gives
$$
 b_{3a}(T_+)-b_{3a}(T_-)=(h-1)!(a-1)!\,2^{h-1}.
$$
The same difference for arbitrary common padding follows from [the general character argument](../../soliton.pdf), since all proper row projections still agree and the full character difference stays $2^h$.

## 4. Exact tests

| $h$ | $N$ | Total | First length | Positive-product table, negative cycles | Negative-product table, negative cycles | Difference |
|---:|---:|---:|---:|---:|---:|---:|
|6|33|39|9|1772211660800|1772211653120|7680|
|8|129|137|12|295307867363406896517120|295307867363406892646400|3870720|

Run with Python 3.10 or newer and assertions enabled.

~~~sh
python3 -B counts.py | diff -u counts.txt -
~~~

The [output](counts.txt) includes the actual counts through the first difference using the labelled-slot calculation for $h=4,6,8$. It also includes a fully labelled simple-path check for $h=4$ at $N=8,9,11$. For $h=4,6,8$ the component formula agrees at both $N=M,M+1$ on both tables for every tested length. The final lines use only the component recurrence at $N=M+1$, up to $h=20$, i.e. 524309 vertices. These are exact graph counts, with no diagonalization or measurement of a many-body system.

