# Direct evaluation of the exceptional 11-adic root and a simultaneous-prime bound

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

This concerns the original single bracket, with $L_m$ in the normalization of the [interval calculation](../fourth/intervals.md). We use the [analytic interpolation](../eleventh/layers.md) and the [exceptional-branch theorem](../eleventh/exception.md). They reduce all positive integer zeros off $m=0,-1\bmod 11$ to one possibility:

$$
m=17+22q,\qquad q=\alpha\in\mathbb Z_{11}.
$$

Here $\alpha$ is the unique simple root of $F_{17}$, with $F_{17}(q)\equiv7+5q\bmod 11$ coefficientwise.

**Result.** We determine $\alpha$ modulo $11^{512}$ and use 52 additional good primes to prove that a positive integer zero off $0,-1\bmod 11$ must exceed $10^{722}$. The large integer in [root.txt](root.txt) represents a residue class. It is not itself an integer zero. The [character argument](anchors.md) places further constraints without an upper bound on the index. A proof that $\alpha$ cannot be a nonnegative integer remains open.

## 1. A direct evaluation at an arbitrary argument

Write $p=11$, $\nu=\nu_p$, $n_i=17+22i$, $m=n_q$ for $q\in\mathbb Z_{\ge0}$. In the [reversed recurrence](../eighth/method.md), use $z=z(x;m)$ and $\beta$ as in the interpolation proof. Define

$$
R(x;q)=\beta z\exp(-5x^{22}/11),\qquad
T_i(q)=\frac{11^i i!}{5^i}[x^{n_i}]\beta z,
\qquad H(q)=T_q(q).
$$

All $T_i(q)$ in one evaluation use the **same** parameter $m=17+22q$ in $z$. This makes it possible to compute all of them by solving a single linear triangular recurrence up to a cutoff independent of the size of $q$.

**Lemma.** $\nu([x^n]R)\ge-\lfloor n/30\rfloor$.

Indeed the exceptional-branch proof gives this bound first with $\sigma(q)$ in place of 5. There

$$
\sigma(q)=(N_{22}(m)-N_2(17))/2\equiv 5\pmod {11}
$$

since $f(17)\equiv9$ and the second discrepancy equals 6. Replacing $\sigma$ by 5 multiplies the residual by $\exp((\sigma(q)-5)x^{22}/11)$. At degree $22j$ its valuation is at least $-\nu(j!)\ge-j/10\ge-22j/30$. The bound follows by multiplication and integrality of valuations.

For $l\ge0$ put

$$
E_l=l+\nu(l!)-\left\lfloor\frac{17+22l}{30}\right\rfloor.
$$

This nondecreasing sequence starts at zero and tends to infinity. Expanding $\beta z=\exp(5x^{22}/11)R$ gives

$$
T_i(q)=\sum_{l=0}^{i}\binom il A_l(q),\qquad
A_l(q)=\frac{11^l l!}{5^l}[x^{n_l}]R,
\qquad \nu(A_l(q))\ge E_l.
$$

In particular every $T_i(q)$ is integral at 11. Let $L$ be the largest $l$ with $E_l< B$. Binomial inversion gives $A_l=\sum_{i=0}^l(-1)^{l-i}\binom li T_i$. Truncating $H(q)$ and using the alternating partial sum formula for binomial coefficients yields

$$
\boxed{ H(q)\equiv\sum_{i=0}^L\binom qi\binom{L-q}{L-i}T_i(q)\pmod{11^B}. }
\tag{1}
$$

This also holds when $q\le L$, in which case only the $i=q$ term remains. Generalized binomial coefficients for negative upper indices are integers. The standard factorial valuation estimate gives $L=30B/11+O(\log(2B))$.

## 2. Doubling the precision

At integer arguments $H(q)=(\sigma(q)/5)^q F_{17}(q)$ by the definition of $F_{17}$. Write $a(q)=(\sigma(q)/5)^q$. Since $\sigma(q)$ is a polynomial integral at 11, nonconstant coefficients divisible by 11, one has $a(q+u11^j)\equiv a(q)\bmod 11^{j+1}$ for $u\ge0$. This follows by the binomial theorem, using $\sigma(q)/5\equiv1\bmod 11$.

Suppose $q$ is correct modulo $h=11^j$, $j\ge1$. The integral power series $F_{17}$ gives

$$
H(q+uh)\equiv H(q)+u(H(q+h)-H(q))\pmod {h^2}
$$

since the changing unit multiplies values divisible by $h$. Also $D=(H(q+h)-H(q))/h\equiv5\bmod 11$ by the affine reduction. Thus the lift through $B\le2j$ digits is

$$
q_{\rm new}\equiv q-H(q)D^{-1}\pmod{11^B}.
$$

For this formula $B>j$, and $D$ is needed only modulo $11^{B-j}$. The two evaluations in (1) therefore double precision from the initial $q=3\bmod 11$.

## 3. Integer implementation

Set $v(d)=\nu(d!)$, $u_d=11^{v(d)}[x^d]z$. The [C++ implementation](root.cpp) uses

$$
u_0=1,\qquad
u_d=\frac{f(m-d)}{d/11^{\nu(d)}}\sum_{i<d}11^{v(d-1)-v(i)} k_{d-i}u_i .
$$

All divisions are by units. For a divide-and-conquer split at $b$, multiply each source $i< b$ by $11^{v(b-1)-v(i)}$, convolve with the jump kernel, then multiply the target $d\ge b$ by $11^{v(d-1)-v(b-1)}$. This factors each power exactly. For

$$
V_i=11^{v(n_i-1)}[x^{n_i}]\beta z,\qquad
e_i=v(n_i-1)-i-v(i)
$$

the conversion to $T_i$ is

$$
T_i=(V_i/11^{e_i}) (i!/11^{v(i)})5^{-i}.
$$

All $e_i$ are nonnegative since $v(16+22i)\ge2i+1+v(i)$. Working throughout modulo $11^{B+\max_{i\le L} e_i}$ suffices. Each final exact division is checked. The series $\beta$ uses the derivative identity of the [interpolation proof](../eleventh/layers.md). The packed convolution uses blocks wide enough for $n_L$ products of unreduced residues. The final stage uses $B=512$, $L=1397$, $n_L=30751$ and 1538 guard digits. The first eight digits agree with the independent finite difference calculation of the preceding note.

## 4. Combining the lift with the good primes

Let $a=17+22(\alpha\bmod11^{512})$, $M=22\cdot11^{512}$. A positive zero in this branch must be $m=a+My$ for an integer $y\ge0$. Let $P$ be the product of the 52 largest good primes in the [tables through 10000](../eighth/method.md). Each requires $m\equiv0,-1\bmod p$ by the prime-step formula. Thus with the least nonnegative residues

$$
a_0=-aM^{-1}\bmod P,\qquad b_p=-(M P/p)^{-1}\bmod p
$$

one has

$$
y/P\equiv a_0/P+\sum_{p\mid P}\epsilon_p b_p/p\pmod 1,\qquad\epsilon_p\in\{0,1\}.
$$

Indeed multiply by $P$ and reduce modulo each $p$.

For $Q=2^{64}$ replace each of these 53 fractions $t$ by $\lfloor Qt\rfloor$. Their selected sum modulo $Q$ is $s$. The discarded scaled sum lies in $[0,53)$. The [exact search](root_crt.cpp) computes the minimum and maximum possible $s$, using only unsigned 64-bit arithmetic. It splits the choices into 24, 24 and 4, putting the constant in the first list. For each sum $c$ in the smallest list and each sum $a'$ in the first, the two extremal possibilities among the second list are the cyclic successor (allowing equality) and strict predecessor at $-c-a'$ modulo $Q$. Scanning the sorted first list in decreasing order in two pieces makes these queries monotone. This exhausts all $2^{52}$ choices without storing all sums.

The [output](root_crt.txt) gives $s_{\max}+53\le Q$, so no wrap is possible after reintroducing the discarded fractions. In particular

$$
m\ge a+M P s_{\min}/Q>10^{722}.
$$

The [driver](root_crt.py) uses exact integer arithmetic for the weights and the last comparison.

## 5. Reproduction

From this directory with Python 3.10+, a C++17 compiler and GMP, run

~~~sh
c++ -std=c++17 -O3 root.cpp -lgmpxx -lgmp -o /tmp/verify-root
/tmp/verify-root 512 > /tmp/verified-root.txt
diff -u root.txt /tmp/verified-root.txt
python3 -B root_crt.py | diff -u root_crt.txt -
python3 -B anchors.py | diff -u anchors.txt -
~~~

The 512-digit calculation takes several minutes. The CRT scan uses about 256 MiB for the two large sorted lists. The smaller command `/tmp/verify-root 8` checks agreement with the original eight digits. The CRT script reads the saved 512-digit lift. Recompute it first for an independent check.
