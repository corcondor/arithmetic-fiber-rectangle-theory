# Integer rigidity from the elliptic invariant and a test for cancellation

**Yuta Shibahara (corcondor) × AI.** Unrefereed. The starting question
about the two 1728s, the normalization, and the proposed use of more
than one measurement are Shibahara's. We use his left-anchored
convention in [the elliptic note](../rectangleperiods/elliptic/bridge.md).
This argument uses ordinary formal power series and real inequalities.

## 1. A converse with no choice of orientation

Let $y(t)=t f(t)$ with $f\in 1+t\mathbb Z[[t]]$. Set
$$
 d=1-f(t)/f(2t),\quad J=64(3+d^2)^3/(1-d^2)^2,\qquad
 \mathcal M(x^n)=\frac{J_{n+2}-4J_{n+1}}{5184},\quad J_i=[t^i]J .
$$
Extend $\mathcal M$ linearly to real polynomials. In particular
$\mathcal M(1)=f_1^2$. Write $U_n(x)=T_n((x-4)/4)$ for a rescaled
Chebyshev polynomial of the **first** kind and $c_n=\mathcal M(U_n)$.
Here $c_n$ is local notation, unrelated to the binary valuation notes.

**Theorem.** The following are equivalent.

1. $y(1-y)=t$.
2. $\mathcal M$ is expectation for some probability law on $[0,8]$.
3. $\mathcal M(1)=1$, $|c_n|\le65/64$ for $n\ge1$ and
   $\mathcal M(x^2),\mathcal M(P^2)\ge0$, where
   $P=3U_0+U_1-5U_2-3U_3+3U_4+3U_5-U_6-3U_7$.

For $f_1=1$ alone, the bounds $|c_n|\le7/5$ suffice without any
tests of squares. The converse works for prefixes. In condition 3 it
is enough to test through $n=N\ge14$ to force every $f_i$ through
$i=N+1$. With the positive orientation fixed this works for every
$N\ge1$. There is no input coefficient of a Lie bracket in this test.

**Proof.** The [jump calculation](curve.md#3-reflection-and-an-exact-moment-theorem) proves
$1\Rightarrow 2$. Since $|U_n|\le1$ on the support, $2\Rightarrow3$.
We prove the reverse implication by changing coordinates **before**
testing positivity.

### The Fourier coefficients of the quadratic lattice

As an identity of formal series, put $t=z/(2(1+z)^2)$. The Chebyshev
generating function and $J_1=0$ give
$$
  c_0+2\sum_{n\ge1} c_n z^n
  =\frac{1-z^2}{(1+z)^2}\mathcal M\left(\frac1{1-tx}\right)
  =(1-z^4)\frac{J(t)-1728}{1296 z^2}.                     \tag{1}
$$
For the quadratic lattice let $R=\sqrt{1+z^2}$. The two square roots
in the formula for $d$ in [curve.md](curve.md) now give
$d=z/(1+R)$, hence
$$
 J=128\frac{(2R+1)^3}{R+1}
   =128\left(8R^2+4R+2-\frac1{R+1}\right).
$$
Write $(J-1728)/(1296z^2)=\sum B_j z^{2j}$. Then $B_0=1$ and
$$
 B_j=\frac8{81}\left(4\binom{1/2}{j+1}-\binom{1/2}{j+2}\right)
 \quad(j\ge1).
$$
These coefficients alternate, $B_1=-1/18$ and $|B_j|$ decreases
strictly to zero by the binomial recurrence. Consequently
$$
 c_{2j+1}=0,\qquad 2c_{2j}=B_j-B_{j-2}\ (j\ge1,\ B_{-1}=0).
$$
In particular $|c_4|<1/2$ and $|c_n|\le1/36$ for $n\ge1$, $n\ne4$.

### How much an integer step costs

Fix $A=f_1=\pm1$ and the coefficients through $f_n$, $n\ge1$.
Adding any $k$ to $f_{n+1}$ increases $[t^{n+1}]d$ by
$(2^{n+1}-1)k$. Since $J=1728+5184d^2+O(d^4)$ the first possible
change in $J$ is $10368A(2^{n+1}-1)k$ at degree $n+2$. As $U_n$
has leading coefficient $2^{-n-1}$, the exact step is
$$
                    \Delta c_n=A(2-2^{-n})k.               \tag{2}
$$
For $A=1$ any first deviation $k\in\mathbb Z\setminus\{0\}$ from
the quadratic lattice gives $|c_n|\ge 3/2-1/36>7/5$ for $n\ne4$.
At $n=4$ it gives $|c_4|>31/16-1/2>7/5$. This proves the claim
with fixed orientation.

### Excluding the opposite orientation

If $A=-1$, $c_1=-1-3f_2/2$ gives $f_2=0,-1$. In the first case
$c_2=13/18-7f_3/4$ leaves only $f_3=0$, so
$\mathcal M(x)=0$, $\mathcal M(x^2)=-20/9$.
In the second case (2) forces
$f_j=-\binom{2j-2}{j-1}/j$ through $j=15$. To verify this finite
step, the values of $c_2,\ldots,c_{14}$ on this prefix are
$$
\begin{gathered}
 \frac{25}{72},\ \frac{23}{72},\ -\frac{193}{1296},\
 -\frac{85}{432},\ -\frac{1387}{10368},\
 -\frac{487}{3456},\ -\frac{3559}{20736},\\
 -\frac{1075}{6912},\ -\frac{9715}{82944},\
 -\frac{2791}{27648},\ -\frac{16229}{165888},\
 -\frac{4529}{55296},\ -\frac{157907}{2654208}.
\end{gathered}
$$
Each is smaller than $1/2$ in modulus and the step is at least
$7/4$. The list follows from (1) with $f=1-y_0$, $y_0(1-y_0)=t$.
Using $2U_iU_j=U_{i+j}+U_{|i-j|}$ and $c_1=1/2$ now gives
$$
                   \mathcal M(P^2)=-268955/5308416 .
$$
This excludes the last possibility and proves the theorem.
The [exact calculation](corridor.py) also expands $P^2$ in powers
of $x$ and checks the value independently.

The choice of integer coefficient ring matters. Over the rationals,
replacing $d$ by $-d$ leaves $J$ unchanged, and the resulting $f$
has $f_1=-1$, $f_2=-2/3$. Nor does a test of $J_0$ alone distinguish
any of these lattices.

## 2. A sharp stability gap

There is a sharp version with fixed $f_1=1$. Among all other such
integer series the minimum of $\sup_{n\ge1}|c_n|$ is
$$
      \frac{31}{16}-\frac{1-B_2}{2}=\frac{31}{16}+c_4(y_0).
$$
Indeed the first different index must be $n=4$ to attain this.
At $n=1$ the step costs $3/2$, and at all $n\ge2$, $n\ne4$ it
costs at least $7/4-1/36$ after the maximum offset. The displayed
value is strictly between $7/5$ and $3/2$. It is attained by adding
one to $f_5$ and then, at each later step, taking the nearest integer
to the value that would make $c_n=0$. By (2) this keeps $|c_n|<1$
thereafter. This is a statement in the formal ring. The resulting
series does not define a probability law.

## 3. A test without assuming integer coefficients of the perturbed grid

Fix $m\ge5$, set $n=m-3$, and keep the Catalan inputs through $f_n$.
The [triangular identity, §4](../rectangleperiods/elliptic/bridge.md)
applies to the coefficient $\ell_m$ of the original $(3,5)$ bracket.
Eliminating the next coefficient of $J$ gives the exact two-point law
$$
    \Delta\ell_m=-H_m\,\Delta c_n,\qquad
    H_m=\frac{6(3m-4)((m-1)!)^2(m+1)!}{m(1-2^{2-m})}.       \tag{3}
$$
This time arbitrary real perturbations are allowed, and later
coefficients have no effect. Write $c_n^*$ for the Fourier coefficient
which would force cancellation. It is computable from earlier inputs
alone by setting $f_{n+1}=0$ and taking $c_n+\ell_m/H_m$ there.
Equivalently $c_n^*=c_n(y_0)+L_m/H_m$.
If $|c_n^*|>1$, **no** probability law with the prescribed lower
moments can give cancellation. If the law is required to be symmetric
and $m$ even, then $c_n$ is already fixed at zero.

A sufficient magnitude for excluding the entire interval is
$$
 |L_m|\ \ge\ \frac{36(m!)^3}{m-2}.
$$
Indeed $H_m<18(m!)^3/(m-2)$ for $m\ge5$ by
$(m-2)(3m-4)(m+1)=3m^3-7m^2-2m+8<3m^3(1-2^{2-m})$,
and $|c_n(y_0)|<1$. In the last strict inequality one can use
$m2^{2-m}\le5/8$. The exact test and this coarser criterion both
succeed at **every depth 5 through 160**. At depths 5 and 6 the
earlier test using just the averaged law $\nu$ and a uniform distance
of two Chebyshev units did not suffice. The use of $\mu$ removes the
loss of a factor $m-2$.

See [the calculation](corridor.py) and [output](corridor.txt).
The test through 160 uses the integer recursion for $L_m$. At small
depth we also compute the forbidden target directly on two altered
grids without using $L_m$ as an input. The theorem in §1 identifies
the integer grid for **all** orders. The size criterion in §3 is
only a sufficient condition. In particular we have not proved that
$c_n^*$ is always outside the interval or that $L_m$ never vanishes.
