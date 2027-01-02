# Retaining the shift parameter and reconstructing every word

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027.
Research draft. The motivation is Shibahara's distinction between
an unmarked sum and retaining the order of the operations. AI
derived the deformation and interpolation argument.

## 1. Two ways to recover the information

In [the test by repeated brackets](probes.md) a class whose entire
leading symbol vanishes remains invisible. Here are two finite
remedies. They do **not** change the value of the original scalar.

* With a single analytic grid at a time, but arbitrary choices of that
  grid, expansion through power $(r-1)(w-r)$ suffices to recover
  the whole associative gap polynomial of weight $w$ and depth $r$.
  The worst case over all depths at weight $w$ requires order
  $\Theta(w^2)$, even if only motivic Lie polynomials are to be
  identified. The lower bound is [separate](dimension.md).
* With independent input modes, expansion through $\binom r2$ suffices.
  There is an explicit selector polynomial for each of the $r!$
  orderings. Noncommutativity is retained in the shift. No
  transcendence hypothesis enters either statement.

For clarity, expansion through a power includes every coefficient
from zero up to that power. We are counting the **order required**,
not runtime, number of evaluations, or shots of a physical experiment.

### Single grids

A word $\partial^{i_1}U\cdots\partial^{i_r}U$ has gap polynomial
$\prod g_j^{i_j}$ with $\sum i_j=w-r$. Let $P_F$ be the cumulative
polynomial, i.e. substitute $g_j=x_j-x_{j-1}$ with $x_0=0$.
Take
$$
 f(z)=z+\sum_{i=2}^r a_i z^i,\qquad
            X_j=f(jh)/h .
$$
These grids are local analytic changes of variable at zero even if
the coefficients are large. Each $P_F(X_1,\ldots,X_r)$ is
polynomial in $h$ of degree at most $(r-1)(w-r)$. So knowing its
coefficients through that order for all choices of $a_i$ recovers its
value at $h=1$ by polynomial evaluation. This does not require
analytic continuation of the inverse grid to that point.

The matrix $(j^i)_{1\le j,i\le r}$ is invertible, by the Vandermonde
determinant and nonzero $j$. Hence those values determine $P_F$ on the
affine hyperplane where the coefficient of the first column is
one. Homogeneity recovers the polynomial on the complement of the
parallel hyperplane through zero, which suffices. In fact use just
the box $a_i\in\{0,\ldots,w-r\}$ by polynomial interpolation. The
cumulative-to-gap change is invertible. For $r=1$ the sole value at
gap 1 determines the scalar.

## 2. Arbitrary modes and the product

Use normal ordering on formal symbols $a(t,\xi)$ via
$$
   a\star b=\sum_{j\ge0}\frac{\lambda^j}{j!}
               (\partial_\xi^j a)(\partial_t^j b).
$$
Leibniz proves associativity, or check it on formal exponentials and
compare Taylor coefficients. For $T=t/\lambda$, $[a,T]_\star=\partial_\xi a$
has no negative powers. For each label put $u_i=\exp(n_i\xi+c_i t)$.
In particular
$$
 u_i\star u_j=\exp(\lambda n_i c_j)\,u_i u_j,\qquad
       \partial^b u_i=n_i^b u_i .
$$
Let $F(g_1,\ldots,g_r)$ denote the **gap** polynomial, keeping the
original order. With $U=\sum z_i u_i$, take the coefficient of
$z_1\cdots z_r$ in the word evaluation and divide by $\prod u_i$.
The result is precisely
$$
 \Psi_F=\sum_{\pi\in S_r}
 F(n_{\pi_1},\ldots,n_{\pi_r})
 \exp\!\left(\lambda\sum_{a<b} n_{\pi_a}c_{\pi_b}\right).       \tag{1}
$$
This is one calculation with commuting marks $z_i$. Forgetting the
exponential factor before taking its coefficients would sum the
permutations indiscriminately.

For fixed nonnegative order $\ell$, vanishing of $[\lambda^\ell]\Psi_F$
as a polynomial is equivalent to universal vanishing at that order in
the normal product with $T=t/\lambda$ and arbitrary analytic $U$
independent of $\lambda$. Indeed the polarized differential operator
at a point depends on finitely many derivatives of its input slots,
and exponentials with parameters $(n_i,c_i)$ give their ordinary
monomials. Conversely polarization in characteristic zero recovers
the multilinear form. When all lower coefficients vanish, the same
vanishing through that order holds for inputs depending formally on
$\lambda$ with no negative powers.

The original analytic grids are included. Set $u=f(t)$ with
$f(0)=0$ and $f'(0)\ne0$, use $T=u/\lambda$, and take
$$
 U=\exp\bigl(\xi (f(f^{-1}(u)+\lambda)-u)/\lambda\bigr)
$$
in the $u$ version of the normal product. Left multiplication by
$U$ multiplies by that ordinary exponential and replaces $u$ in the
right operand by $f(f^{-1}(u)+\lambda)$, by Taylor's formula.
Each $\partial^j U$ supplies the $j$th power of that gap divided by
$\lambda^j$. Thus evaluating the product at $u=\xi=0$ gives exactly
the cumulative grid $f(i\lambda)/\lambda$.

## 3. The leading symbol and its higher filtration

A Lie polynomial of depth $r$ starts at order $r-1$ because each
commutator of gap letters costs one $\lambda$. Extracting that
first possible order is equivalent to using the Poisson bracket
$a_\xi b_t-a_t b_\xi$ at every ordinary commutator of gap letters.
In particular
$$
 [\lambda^{r-1}]\Psi_F\equiv0
 \quad\Longleftrightarrow\quad \mathcal S_F\equiv0               \tag{2}
$$
with exactly the input space of [the probe theorem](probes.md).

Here is a verification of both directions. For the Poisson calculation
the change of coordinates $u=y(t)$, $\eta=\xi/y'(t)$ preserves the
bracket, by the chain rule and determinant one. It sends the nonflat
choice $T=y(t)/\lambda$ to $u/\lambda$ and is invertible near zero.
The factor $2^{r-1}$ relating (6) of the operation proof to the
Poisson coefficient does not affect a zero. With the original
$y(t)=(1-\sqrt{1-4t})/2$, the modes
$v^{4n-4+q}\exp(n\xi)$ span arbitrary finite jets at zero.
To see this use $z=\log v$ as local coordinate ($z'(0)=2$).
The modes are ordinary exponentials in $(\xi,z)$ with frequencies
$(n,4n-4+q)$. A polynomial vanishing on every such pair is zero:
take $q$ arbitrary first, then $n\ge1$. Dualizing gives the finite
jet assertion. Since the Poisson coefficient uses only finite jets,
testing all these modes is equivalent to testing arbitrary jets
in the flat coordinates. This proves (2).

Let $\mathcal K_j$ in depth $r$ mean vanishing in (1) through all
powers **strictly less** than $r-1+2j$. Thus $\mathcal K_0$ is the
whole Lie space. We have
$$
              \{\mathcal K_i,\mathcal K_j\}\subseteq\mathcal K_{i+j}.
                                                               \tag{3}
$$
Indeed a value starting at $s-1+2i$ inserted by $D_G U=[G,U]$
starts at $s+2i$. A differential of the depth-$r$ evaluation in
this direction costs at least $r-1+2j+s+2i$, using the universal
vanishing above and linearization. The ordinary commutator has
the same bound. This proves (3).

To see why the step is two, divide (1) by
$\exp((\lambda/2)\sum_{a\ne b}n_a c_b)$. The exponential in each
term then has exponent
$(\lambda/2)\sum_{a<b}(n_{\pi_a}c_{\pi_b}-n_{\pi_b}c_{\pi_a})$.
Reversal negates it and multiplies the word coefficient by
$(-1)^{r-1}$, by the ordinary Lie antipode. Only powers congruent to
$r-1$ modulo two remain. This centering is invertible at every
truncation. In particular the first ideal in (3) with $j=1$ is
precisely the invisible ideal of the probe theorem.
The extra order is in the shift parameter. It cannot be equated
with an extra physical order in $1/N$ without a separate argument.

## 4. An explicit finite selector

Fix positive integer $n_i$. For an ordering $\pi$ let
$u^\pi_i=\sum_{a<\pi^{-1}(i)} n_{\pi_a}$ be the frequency preceding
label $i$. As a polynomial in the variables $c_i$, the coefficient
of $\lambda^\ell$ in (1) supplies every monomial moment of degree
$\ell$ of the vectors $u^\pi$, with signed masses
$F(n_{\pi_1},\ldots,n_{\pi_r})$. For a multi-index $\alpha$ of
degree $\ell$, multiply the coefficient of $c^\alpha$ by
$\prod_i\alpha_i!$ to get that moment.

For a desired ordering $\sigma$ put
$$
 B_\sigma(u)=\prod_{a=1}^{r-1}\ \prod_{b>a}
       \left(u_{\sigma_b}-\sum_{l<a} n_{\sigma_l}\right).
$$
At another ordering $\pi$ take the first mismatch $a$. The next
label of $\pi$ is a later $\sigma_b$, and its preceding sum is
exactly the number subtracted in that factor. Therefore
$B_\sigma(u^\pi)=0$. For $\pi=\sigma$ every factor is a positive
partial sum. Even repeated $n_i$ cause no problem because the $c_i$
are independently labelled. The selector has degree $\binom r2$.
Applying it to the moments and dividing by $B_\sigma(u^\sigma)$
recovers the chosen mass. Thus all the coefficients through
$\binom r2$ suffice. Use $n_i=1,\ldots,w-r+1$ independently to
determine the gap polynomial by interpolation. Alternatively at fixed
$\mathbf n$ obtain all needed $c$ coefficients by sampling
$c_i=0,\ldots,\binom r2$.

There is a small refinement for Lie words: one may stop at the largest
power $\le\binom r2$ congruent to $r-1$ modulo two. Use the centered
parity to restore a missing last coefficient before applying the
selector. This proves finite separation, not efficiency of an
enumeration of all labels. [counts.py](counts.py) checks the selector
directly in small dimensions and the independent example in
[words.py](words.py) tests recovery of actual bracket polynomials.
