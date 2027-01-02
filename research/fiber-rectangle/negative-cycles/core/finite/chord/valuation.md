# The first occupied binary place in the two-letter coordinates

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara proposed recovering information lost at
equal weights by tracking ordered observations, finite differences
and specific binary digits. AI derived the formulas below. They
concern **rational coordinates of motivic periods**. No $p$-adic
evaluation of the complex numbers is used.

## 1. Normalizations and a precision law

Use the ordinary chord $-1\to i$ from [the basis theorem](theorem.md)
and orient a word with the latest integration first. Take the
unipotent quotient and then the coradical graded piece of length
$r$ in weight $w$. The chord basis here consists of the words
$$
                 0^{a_1}1\cdots0^{a_r}1,\qquad
                      \sum a_i=w-r .
$$
For an ordinary motivic MZV combination $Z$ of depth at most $r$
let $v$ be its vector of $r$ successive cuts, normalized by
$\zeta^{\mathfrak u}(j)$ in odd weights $j\ge3$, with indices in order
of removal. Other entries are zero. Let $u$ be its coefficient vector
in the displayed chord basis. Write $\nu_p$ of a vector for the
minimum valuation of its entries, including $\nu_p(0)=+\infty$.

**Precision law.**
$$
                    \nu_2(u)=2w-r+\nu_2(v).                    \tag{1}
$$
In particular it is at least $2w-r$ for an integral sum of convergent
ordinary MZVs of that depth. Equality is possible at every $r$,
even on a sequence with nonzero primitive class at every $r$.

Indeed, in the coordinates of [§3](theorem.md) at $N=4$,
$$
 \zeta^{\mathfrak u}(j)=-B_j(1)
       =\frac{2^{2j-1}}{2^{j-1}-1}\,B_j(i)
                         \qquad(j\ge3\text{ odd}).              \tag{2}
$$
The factor after extraction of $2^{2j-1}$ is 1 modulo 2. Each tensor
is multiplied by exactly $2^{2w-r}$ times a dyadic unit. The matrix
of chord cuts is invertible over $\mathbb Z_{(2)}$, which proves
(1). The cut rule for an ordinary word in these normalizations
has integral coefficients by (3) of the basis theorem. The minus
sign for each nonzero letter is absorbed by $B_j(1)=-\zeta^{\mathfrak u}(j)$.
An order lower than $r$ cannot contribute.

The leading binary vector can also be read without inversion of a
large rational matrix. With binary input
$\bar v=2^{-\nu_2(v)}v\bmod2$ for $v\ne0$, set $b_j=n_j-1$ for
the cut weights $n_j$. The normalized leading bit of $u_{\bf a}$ is
$$
 \sum_{\bf b}\bar v_{\bf b}
    [x^{\bf b}]\prod_j(x_j+\cdots+x_r)^{a_j}
 =
 \sum_{\bf b}\bar v_{\bf b}
     \prod_j\binom{a_j+c_{j-1}}{b_j}\pmod 2,\qquad
 c_j=\sum_{k=1}^j(a_k-b_k),\quad c_0=0.                         \tag{3}
$$
For each summand the product is zero at the first negative $c_j$.
This is the inverse substitution in (6) of the basis theorem.
Peeling off $x_1,x_2,\ldots$ proves the product. The nonzero
products correspond to $c_j\ge0$ and bitwise $c_j\mathbin{\&} b_j=0$
for all $j$ by expansion of $(1+x)^m$ in characteristic two.

## 2. Which entries are occupied for a single 5?

In this note $A,B$ in cut words denote normalized letters
of weights 3 and 5. For $n=r-1\ge1$, put $Z_+=\zeta^{\mathfrak m}
(\{3\}^n,5)$ and $Z_-=\zeta^{\mathfrak m}(5,\{3\}^n)$ with
strictly decreasing summation indices. The two exact tensors are
$$
 v(Z_+)=6\sum_{J=0}^n A^JBA^{n-J}-5A^nB,\qquad
 v(Z_-)=-5 BA^n.                                              \tag{4}
$$
The repeated word of threes gives $A^r$. To see these assertions,
the single cut of odd weight $k\ge3$ on a string of odd indices has
a last-index term if that index is $k$, and at each adjacent pair
$(s,t)$ replaces it by $s+t-k>0$ with coefficient
$\binom{k-1}{s-1}-\binom{k-1}{t-1}$. This follows by taking, in
the zero runs, the left boundary term and then the right boundary
term of the deletion rule. The complete intervening block gives
zero when both neighbors are 1. At $s=t$ the terms cancel.
At $(3,5)$ the two possible weights are 3 and 5, with coefficients
1 and 5, and the last 5 contributes one more. At $(5,3)$ the
weight-3 term cancels the last 3 and the weight-5 term gives $-5$.
This proves (4), including $r=2$.

Consequently at $w=3r+2$ **both** first occupied places are
$$
                           \nu_2(u_\pm)=5r+4 .
$$
Count all coordinates with a 1 at this place:
$$
 \begin{array}{c|cc}
 & r=2 & r\ge3\\ \hline
 Z_+ & 3 & (r+1)2^{r-2} \\
 Z_- & 3 & 7\cdot2^{r-3}.
 \end{array}                                                  \tag{5}
$$
At $r\ge3$ the two supports are disjoint.

For $Z_-$ the bits of $\mathbf b$ come from $(4,2,\ldots,2)$.
Starting with $c_r=0$ and going backwards, each $c_j$ for
$2\le j<r$ is freely 0 or 1. One has $c_{j-1}\le b_j+c_j$
from $a_j\ge0$ and the bit of value 2 is forbidden at $j-1\ge2$.
The first carry is any integer in $[0,2+c_2]$. For $Z_+$ the
pattern is $(2,\ldots,2,4)$. The last free carry is $0,1$ or 4.
Working backwards, a low carry 0 or 1 admits either low value
before it. A high carry 4 or 5 admits all four values before it.
Thus the high carries make a suffix, giving $2^{r-1}$ choices
if empty and $2^{r-2}$ for each nonempty length. For $r=2$
the two sets intersect once. When $r\ge3$, an input compatible
with $Z_-$ has $c_2=0$ or 1, while for the same input in $Z_+$
this would be 2 or 3, impossible. This proves (5).

The result is about a **vector**. The value on the single
bracket uses a finite difference as in §5 below.

## 3. A denominator theorem for the ordered observations

Take the [ordered logarithm](../weightflow/dual.md)
$C_{r,\infty}^{(a,b)}=[X^{r-1}Y]\log\prod_{j=\infty,\ldots,1}
\exp(X/j^a+Y/j^b)$ with its prescribed motivic lift. Let
$C^+=C_{r,\infty}^{(3,5)}$ and $C^-=C_{r,\infty}^{(5,3)}$.
For each of the two choices let $f_J$ be the entry on
$U^JVU^{n-J}$, $0\le J\le n=r-1$, for the repeated letter $U$
and the other letter $V$ respectively. Use Bernoulli numbers with
$B_1=-1/2$ here and distinguish them from the depth-one periods
$B_j(t)$ of (2).

**The only nonzero entries are among these $r$ positions.** They are
$$
 \begin{aligned}
 f_J^+&=6(-1)^n B_n-5\sum_{t=0}^J\binom Jt B_{n-t},\\
 f_J^-&=\sum_{t=0}^J\binom Jt(-5)^t B_{n-t}.                  \tag{6}
 \end{aligned}
$$
In particular for **both** orientations the exact common denominator
of $v(C^\pm)$ at $r\ge2$ is
$$
 \boxed{\displaystyle D_r=
      \prod_{\substack{p\ \mathrm{prime},\,p\le r\\
                    p\ne5\ \mathrm{or}\ 4\mid r-1}}p.}       \tag{7}
$$
For the chord vector $u$, (1) yields
$$
 \nu_2(u(C^+))=5r+3,\qquad \nu_2(u(C^-))=9r-5
                                                        \tag{8}
$$
because the two weights are $3r+2$ and $5r-2$.

**Proof.** At maximal coradical length a collision of indices costs
one letter and drops out. Cutting products becomes tensor shuffle,
denoted by $\shuffle$. The series of the repeated prefix alone is
$$
       F(x)=\sum_{j\ge0} U^jx^j=\exp_\shuffle(Ux).
$$
The final part containing $Y$ has series $H(x)=\sum W_j x^j$
where $W_j=v(\zeta^{\mathfrak m}(\{a\}^j,b))$ in order $j+1$.
If the noncommutative logarithm cuts $X^nY$ into $k+1$ pieces
its coefficient is $(-1)^k/(k+1)$ and only the last piece can
contain $Y$. Hence the desired series of tensors is
$$
 \bigg(\sum_{k\ge0}\frac{(-1)^k}{k+1}(F-1)^{\shuffle k}\bigg)
            \shuffle H
       = \bigg(\sum_{\ell\ge0} B_\ell U^\ell x^\ell\bigg)
            \shuffle H .                                     \tag{9}
$$
For the plus case use (4), also valid for $Z_+$ at $n=0$.
For the minus case, at a final pair $(5,3)$ the cut 3 cancels the
last index, and the 5 carries $-5$. Hence $W_j=(-5)^jU^jV$.
The word $U^tV$ contributes $\binom Jt$ to the given position
after shuffling with $U^{n-t}$. The sum over all positions of $V$
in $W_t$ contributes $\binom nt$. Now
$\sum_t\binom nt B_{n-t}=(-1)^nB_n$, proving (6).
In particular (9) shows for *every* odd $a,b\ge3$ that the
denominator in the ordinary cut basis divides
$\prod_{p\le r}p$: each $W_j$ has integer coefficients.

To see sharpness in (7), apply the integral unimodular map on
positions $f\mapsto(\Delta^j f_0)_{0\le j\le n}$.
For $j>0$ the resulting entries are
$$
         -5B_{n-j},\qquad (-5)^j B_{n-j}                       \tag{10}
$$
respectively. For $j=0$ they are $(6(-1)^n-5)B_n$ and $B_n$.
Use the [von Staudt–Clausen theorem](https://dlmf.nist.gov/24.10)
for positive even indices, $B_0=1$, $B_1=-1/2$ and the zero odd
numbers above 1. For an odd prime $p\le n+1$, take $j=n-(p-1)$.
If $p\ne5$ the denominator includes $p$. At $p=5$ all entries
at positive $j$ are integral, and $j=0$ has a 5 in the denominator
exactly when $4\mid n$. For 2 take $j=n-1$ using $B_1$.
The coefficient at $j=0,n=1$ is odd times $B_1$. This gives (7).

### Numerators and the exceptional direction

More precisely, the gcd of $D_r v(C^+)$ is 5 for $n=3$ and
1 otherwise. For $D_r v(C^-)$ the gcd is $5^e$ where
$$
 e=\begin{cases}
  [5\mid n]&n\equiv2\bmod4,\\
  1+[5\mid n-1]&n\equiv3\bmod4,\\
  0&\text{otherwise}.
 \end{cases}                                                 \tag{11}
$$
These are ordinary gcd's of integer vectors. At primes other than
5 the last coordinate of (10) is a unit before clearing denominators,
and (7) handles the primes in $D_r$. At 5 the plus case follows by
looking at $j=0$ and, for $n>4$, at $j=n-4$. For the minus case one
minimizes $j+\nu_5(B_{n-j})$. For positive $s\equiv2\bmod4$,
$B_s\equiv s/2\bmod5$. Indeed, summing the $s$-th powers of
$1,2,3,4$ gives $5B_s\bmod25$ for $s\ge6$ by the power sum
formula: the term of degree two in 5 vanishes and for degrees
$k\ge3$, $k-\nu_5(k)-1\ge2$. On writing $s=4t+2$, the same sum
is $30+5t\sum_{a=1}^4 a^2(a^4-1)/5\equiv 5(1+2t)\bmod25$.
The case $s=2$ is direct. For $n\equiv2\bmod4$ use $j=0,2$,
for $n\equiv3\bmod4$ use $j=1,3$, checking $n\le3$ separately.
If $n\equiv1\bmod4$ use $j=1$ when $n>1$. If $4\mid n$ the
denominator is already sharp. This proves (11).

## 4. An integer transform on the whole space with one exceptional letter

We give a complementary description, useful when testing the
equal-weight specialization. Fix $w=3r+2$. The top unipotent
tensor of any weight-$w$ ordinary motivic MZV lies in the $r$ slots
$A^JBA^{n-J}$. In fact even without bounding depth, $r$ letters
cost at least $3r$ and $r+1$ letters cannot fit. The only allowed
excess is one 5. For
$$
 Z_j=\zeta^{\mathfrak m}(\{3\}^j,5,\{3\}^{n-j})
                    \qquad(0\le j\le n)
$$
the exact matrix $v_J(Z_j)$, with $J$ the row, is
$$
       \begin{pmatrix}
        -5 I_n & 6\mathbf1_n\\
             0 & 1
       \end{pmatrix}.                                        \tag{12}
$$
Indeed if $0<j<n$ there are two unlike pairs. Cutting a 5 gives
opposite terms and cutting a 3 deletes a preceding 3, the
contribution from the other pair cancelling the final index.
The cases $j=0,n$ are (4). Thus the Smith factors are one 1 and
$n$ copies of 5.

**Integral saturation by an even pair.** Add just the $n$ words
$$
 P_{j,k}=\zeta^{\mathfrak m}(\{3\}^j,2,6,\{3\}^k),\qquad
          j+k=n-1 .
$$
Then the combined columns generate **all of** $\mathbb Z^r$.
The result uses actual convergent MZVs. It is about their specified
tensor coordinates and does not identify an integral lattice of
the whole period algebra.

For the proof, replace $P_{j,k}$ by
$Y_j=P_{j,k}+(3^{j+1}-1)Z_{j+1}$. This makes the following
matrix exactly upper triangular:
$$
 \det\big(v(Y_0),\ldots,v(Y_{n-1}),v(Z_n)\big)
                   =8^n 3^{n(n-1)/2}.                         \tag{13}
$$
Indeed, use $Z_{j,k}$ as temporary notation for the word with
$j$ threes, then 5, then $k$ threes. With general indices the
pair coefficient for an odd cut $l$ is
$(-1)^{s-1}\binom{l-1}{s-1}-(-1)^{t-1}\binom{l-1}{t-1}$
for $s+t>l$, by the same two-boundary rule. Thus
$$
 \begin{aligned}
 D_3 P_{j,k}&=3P_{j-1,k}-2 Z_{j,k},\\
 D_3 Z_{j,k}&=Z_{j-1,k},\\
 D_3^j P_{j,k}&=3^jP_{0,k}-(3^j-1)Z_{1,k},\\
 D_3^{j+1}P_{j,k}&=(1-3^{j+1})Z_{0,k}.
 \end{aligned}
$$
A negative first subscript means zero. Here $D_l$ strips the
first tensor factor of weight $l$. When $k>0$, cutting 5 from
$P_{0,k}$ gives $-4$ times the all-threes word of length $k+1$,
and $-6$ times $(2,4,\{3\}^{k-1})$. A subsequent 3 cut on the
latter gives $-2$ times the all-threes word of length $k$. For
$k=0$ the term with $-6$ is absent. Hence
$$
 \begin{array}{c|cc|c}
   &v_j(P_{j,k})&v_{j+1}(P_{j,k})&v_J,\ J>j+1\\ \hline
 k>0 & 8\cdot3^j & 5(3^{j+1}-1)&0\\
 k=0 & 6-10\cdot3^j & 1-3^{j+1}&0 .
 \end{array}                                                  \tag{14}
$$
For completeness take $0\le J\le j$. In the all-3 cuts of
$(\{3\}^{l},2,4,\{3\}^{k-1})$ at $k>0$, the scalar $a_l$ satisfies
$a_0=-2$ and $a_l=3a_{l-1}-2$, by the same argument. Hence
$a_l=1-3^{l+1}$. A first 5 cut of $P_{l,k}$ gives
$v_0=-4-6a_l$ for $k>0$, or $-4$ if $k=0$; the pair $(3,2)$
has no index left after a 5 cut. Combining with
$D_3^J P_{j,k}=3^J P_{j-J,k}-(3^J-1)Z_{j+1-J,k}$ gives, for
**both** cases,
$$
 v_J(Y_j)=
      \begin{cases}
        18\cdot3^j-10\cdot3^J & 0\le J\le j,\\
        0& j<J\le n .
      \end{cases}                                             \tag{15}
$$
This proves (13). Its value is coprime to $(-5)^n$. In particular
the $n$ extra columns are **minimal in number** if one begins with
(12): its reduction modulo 5 has rank 1.

Here is a direct integral inverse. Choose
$\lambda_j\in\{-2,-1,1,2\}$ with $\lambda_j3^{j+1}=1\bmod5$,
and let $U_{-1}=0$,
$$
 U_j=\lambda_jY_j+\sum_{J=0}^j
      \frac{\lambda_j(18\cdot3^j-10\cdot3^J)-1}{5}\,Z_J .
$$
All coefficients are integers. The vector is exactly the prefix
of ones through position $j$. Thus $U_j-U_{j-1}$ for $j<n$ and
$Z_n-6U_{n-1}$ for the last slot are integral observations
of each coordinate. Only a first difference is needed here.
The inverse concerns the indicated layer, not lower lengths.

## 5. The precise limitation at equal weights

On the tensor in §4 the single-bracket test with the sign
convention of [the transfer calculation](../pathlength/transfer.md)
is the integer functional
$$
           (\Delta^n v)_0=
              \sum_{J=0}^n (-1)^{n-J}\binom nJ v_J .
$$
This is the pairing with $\operatorname{ad}_A^n B$. In particular
the gcd of this test on (12) is exactly 5. It is 1 after (14)
is included, since the functional itself is primitive. On $C^+$
it is exactly $-5$, independent of $r\ge2$, by (10). At $r=2,3$
on $Z_-$ the values are respectively 5 and $-5$.

For the standard parity spin coefficient at $h=4r+2$, project to
weight $3r+2$ and take the $r$-cut vector $v^{\rm spin}$. By the
transfer theorem
$$
       (\Delta^{r-1}v^{\rm spin})_0=
              \frac{32r(2r+1)r!}{(r+1)(2r)!}\, L_r .          \tag{16}
$$
For example $L_2=-36$ gives $-320$ and $L_3=1728$ gives
$12096/5$. The corresponding ratios to the test of $Z_-$ are
$-64$ and $-12096/25$. The weight projection in (16) matters:
higher powers of the Tate period have been set aside here.

Equations (12)–(15) remove all prime obstructions to **choosing**
an integral observation of each ordered slot. They cannot assert
that the one specified spin vector avoids this kernel. In fact
the all-ones vector belongs to the kernel, is nonzero modulo
every prime, and already occurs from a sum of the $Z_j$.
At higher order a detector involving Brown's exceptional element
can read a class invisible to tests of coradical length $r$.
See [the raising argument](../raising/uneven.md). The single
bracket nonvanishing problem remains open.

[Exact checks](valuation.py) · [output](valuation.txt).
