# A finite certificate for all pairs through depth 1024

**Yuta Shibahara (corcondor) × AI**, 2 January 2027 (JST). Research
draft. Shibahara proposed the equal-weight conjecture and its extension
to arbitrary distinct odd weights. The proof and programs here are AI
contributions. No conjecture concerning real periods is used.

## 1. Removing both upper limits on the weights

Let $d=a-1=2A$, $e=b-1=2B$, with $A,B$ positive and distinct.
At **every** $1\le m\le1024$ we obtain $L_m^{(a,b)}\ne0$.
Depth one gives 1. For $m\ge2$ use the earlier results
[$d\ge m$](../rectangleperiods/specialization/all-depths.md) and
[$e-d\ge12m$](../weightflow/terminal.md). It remains to certify
$$
  1\le A\le\lfloor(m-1)/2\rfloor,\qquad
  1\le B<A+6m,\quad B\ne A.                                     \tag{1}
$$
For each $m$, putting $x=\lfloor(m-1)/2\rfloor$, the number is
$x(6m-2)+x(x+1)/2$. The sum is **1,117,168,640**. This is the number
of triples in (1), not a bound on either weight in the theorem.
Two implementations separately exhaust (1). Each reports zero
unresolved triples. This is a finite computer-assisted proof proposal
conditional only on the indicated earlier arguments and correctness
of the arithmetic, enumeration and implementation.

The analytic [half-range corollary](logarithmic.md) consequently gives
$$
 \boxed{\quad m\le 2a+1\quad\Longrightarrow\quad
 L_m^{(a,b)}\ne0\quad}
$$
without any cap on $m$. The finite check itself also covers many
cases outside this range. This statement does not imply nonvanishing
for the fixed pair $(3,5)$ at every depth.

## 2. Why a test of at most twice the prime suffices

We give the argument of the
[prime reduction](../rectangleperiods/rows/odd_extension.md)
so the normalization of both programs is explicit. Let $p$ be any
of the odd primes used below, and put $F_m=L_m/4^{m-1}$, $C=A+1$,
$E=B-C$. Work in the polynomial ring in $Z_i$, $i\in\mathbb Z/p$,
over $\mathbb F_p$. Define a derivation $\partial$ and a matrix $M$ by
$$
 \partial Z_h=\sum_{i+l=h}i^d(l-Ci)Z_iZ_l,\qquad
 (MH)_h=\sum_{i+l=h}\left((Ci+El)(i+l)^d-(i+El)l^d\right) H_i Z_l.
$$
At $z_*=(Z_1=1,\ Z_i=0\text{ for }i\ne1)$ take
$H_{1,i}=i^e Z_i$, $H_{r+1}=(\partial+M)H_r$.
A monomial in $H_{r,i}$ has degree $r$ and total index $i$.
Consequently at $z_*$ only index $r\bmod p$ can survive.
This entry gives $F_r$: differentiate the displayed rules with the
product rule, writing $\tilde g_n=(\partial^{n-1}Z_n)(z_*)$ and
$h_{r,n}=(\partial^{n-r}H_r)_n(z_*)$ for ordinary indices $n\ge r$.
Then $\tilde g_1=1$ and
$$
\begin{aligned}
 \tilde g_n&=\sum_{i+l=n}\binom{n-2}{i-1}i^d(l-Ci)\tilde g_i\tilde g_l,\\
 h_{1,n}&=n^e\tilde g_n,\\
 h_{r+1,n}&=h_{r,n}+\sum_{\substack{i+l=n\\ i\ge r}}
  \binom{n-r-1}{i-r}
  \left((Ci+El)n^d-(i+El)l^d\right) h_{r,i}\tilde g_l .
\end{aligned}
$$
These are the original forward recurrence with $\tilde g_n=g_n/4^{n-1}$
and $h_{r,n}=H^{\rm original}_{r,n-r}/4^{n-1}$, so $h_{r,r}=F_r$.
In characteristic $p$, $\partial^p$ is again a derivation.
At $z_*$ it acts as $\tilde g_{p+1}$ times the Euler derivation:
only $\partial^p Z_1$ can survive by total degree and total index.
Further, $(\partial+M)^p-\partial^p$ commutes with multiplication
by each scalar polynomial by the iterated product rule. It is a
polynomial matrix, of degree $p$, whose entries have total index
equal to output minus input. At $z_*$ it is diagonal, say with
entries $Q_i$. Thus
$$
 F_{r+p}\equiv (r\tilde g_{p+1}+Q_{r\bmod p}) F_r\pmod p .
$$
The multiplier is constant on each residue class. So for $m>p$
the zero status is exactly that of $F_n$ with
$n=p+1+((m-1)\bmod p)$: if $F_n\ne0$ the multiplier and the
starting value are both nonzero, and if it vanishes all later
values in that class do too. For $m\le p$ take $n=m$.
The zero status is identical for $F_m,L_m$ since $p$ is odd.

Finally each half exponent may be replaced by its representative
in $1,\ldots,p(p-1)/2$. The differences preserve all scalar
coefficients modulo $p$ and all exponents modulo $p-1$. At bases
divisible by $p$ the exponents are still positive. The two reduced
weights are allowed to coincide. There is no division by a
binomial coefficient or by $(m-1)!$ over the finite field.

## 3. Two enumeration orders

In both C++ files the code variables `a,b` in the loops are $A,B$.
For fixed $A,B$ admissible depths form the interval from
$\max(2A+1,1+\lfloor(B-A)/6\rfloor)$ to $1024$. For $B<A$ the
first bound dominates even if division truncates towards zero.

* [sieve.cpp](sieve.cpp) calculates $L$ using the unscaled integer
  recurrence. It tabulates all half-exponent classes for
  $p=5,7,11,13,17,19$. The build below compares every such entry with
  the [adjoint](adjoint.md). It visits each depth separately and
  retains only unresolved triples for the larger primes. These are
  evaluated with the adjoint. The optional omission of $n\ge2p-1$
  at those primes can only forgo a certificate. It does not discard
  a triple.
* [forward.cpp](forward.cpp) uses only the scaled forward recurrence
  of §2. It builds bit sets of depths by repeated subtraction of $p$,
  uses modular exponentiation, and intersects the zero sets without
  omitting any residue. Its table for $B\bmod p(p-1)/2$ is rebuilt
  whenever $A$ changes. The two implementations share the reduction
  lemma but no source or output data. Both update a forward row
  from larger to smaller indices to preserve its old entries.

In each case $p\le79$, $n\le158$. Residues after truncating signed
remainders have modulus $<p$. In the $g$ sum, the absolute partial
sums are bounded by $2\cdot158\cdot79^4(2+79)158<2^{48}$, using
signed 64-bit arithmetic from the first product. In the adjoint
sums the bound is $158\cdot79^4<2^{33}$. Each unreduced transition
bracket is below $2(2\cdot79+2)158\cdot79<2^{23}$ in modulus.
Forward row sums are bounded by $79+158\cdot79^3<2^{27}$.
Thus the specified signed widths suffice on a platform with 32-bit
int and 64-bit long long. Counts use 64-bit unsigned integers.
Only the small primes use a table indexed by two residues at once,
with at most $171^2\cdot39$ entries per table.

## 4. Reproduction

Use a 64-bit C++17 build with assertions enabled. Standard error from
the second program reports progress. The retained list of the first
program can take over 1 GiB in a build that grows by doubling.
```sh
g++ -std=c++17 -O3 -DCHECK_ALL sieve.cpp -o sieve
g++ -std=c++17 -O3 forward.cpp -o forward
./sieve > sieve.out
./forward > forward.out
python verify.py sieve.out forward.out
```

The logs [sieve.txt](sieve.txt) and [forward.txt](forward.txt)
contain counts for all 19 primes. After $p=67$ only
$(419,11885,986)$ and $(421,2873,589)$, in order $(a,b,m)$,
remain. Neither is eliminated at 71. Both are nonzero at 73.
[verify.py](verify.py) compares the logs and checks the last witnesses
against the integer recurrence reduced modulo each prime at their
**actual depths** without invoking the depth reduction. Comparison
of saved logs alone is not an exhaustive rerun.
