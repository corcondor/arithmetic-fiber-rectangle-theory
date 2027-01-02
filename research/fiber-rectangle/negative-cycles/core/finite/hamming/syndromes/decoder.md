# A finite Reed–Muller test of the scalar excess

This is a consequence of [the carry-count proof](tight.md), with the same notation, attribution and unrefereed status. It concerns Yuta Shibahara's proposed use of information theory. It is important to distinguish two index sets. The companion *Syndromes* note applies Boolean monomials to the **positions of summands** $k$ at fixed depth. Here the check functions use the **bits of the depth** $m$ itself and return information about the sum **after** ordinary addition.

## 1. Local checks

Fix an integer $n\ge100$ and take the lower $2n$ bits of the depth as a label. Use $A=6$ in §3 of the carry-count proof. For a parameter $x$ write

$$
P_j(x)=\max\big(\{v(N(x)-d):0\le d<j\}\cup\{v(T(x)+d):1\le d\le j\}\big).
$$

Return an abstention symbol if $P_n>n/100$. Otherwise form the finite ratios $K_n$ of that proof. A second abstention is returned if $v(K_n)\ge n/50$. For all other labels the output is $l=v(K_n)$.

**The output is a function of the label alone.** The first test is unchanged when $x$ changes by a multiple of $2^{2n}$. In the eligible case (2) there gives

$$
v(D_n(x))\le n/32+2n/100<n/16.
$$

The numerator $G_n$ has Gauss valuation at least $-14$ and $D_n$ at least zero in the disk coordinate. Two parameters of the same label have disk coordinates congruent modulo $2^{2n-6}$. Subtracting the two quotients therefore gives

$$
v(K_n(x)-K_n(y))\ge 2n-20-n/8>n/50.
$$

This also proves termination: computing $K_n$ to absolute precision $2^{\lceil n/50\rceil}$ suffices, and the Laurent bounds of the companion paper make the coefficient calculations finite. No inversion at a pole is used. By (3), every reported $l$ is at least $-n/100$.

Each output indicator $F_l$ has an exact Reed–Muller representation on the $2n$ bits $z_i$,

$$
F_l(z)=\bigoplus_{S\subseteq\{0,\ldots,2n-1\}}
\left(\bigoplus_{U\subseteq S} F_l(\mathbf 1_U)\right)\prod_{i\in S}z_i .
$$

This follows by Boolean subset inversion. The substantive reduction is locality in the input bits regardless of the size of the depth. No sublinear bound on the degree in those $2n$ bits or on the size of the truth table is asserted.

## 2. Deterministic validation at any depth

Let the output be an integer $l$. Suppose $h_m< \infty$ and

$$
P_j(m)\le j/100\qquad (n<j\le 100h_m).
\tag{1}
$$

Then

$$
\boxed{\quad v(c_m)=h_m+l,\qquad L_m\ne0 .\quad}
$$

Indeed for those $j$, (3) of the carry-count proof gives valuation at least $j/30-j/100>n/50$ for each of the two normalized shifted terms. For $j>\max(n,100h_m)$ use the original binomial formula, whose normalized terms have valuation at least $j/30-h_m>n/50$ even if an individual ratio is undefined. Hence the error cannot cancel the returned digit. The test in (1) is vacuous if $h_m\le n/100$. The integer $h_m$ can be counted by the bits of $r$ and $T(m)$ until no incoming carry remains above the highest bit of $r$.

## 3. How often does validation fail?

Let $a_n$ be the fraction of the $2^{2n}$ labels giving either abstention. Then $a_n\to0$. The first abstention has Haar probability at most $4n2^{-n/100}$. For the second, $K_n\to K$ almost everywhere and $K\ne0$ almost everywhere by §5, so the associated indicators converge to zero almost everywhere. Moreover the upper natural density of depths with integer output but invalid (1), or infinite $h_m$, is at most

$$
\sum_{j>n}4j2^{-j/100}.
$$

Indeed (4) bounds $h_m$ by $8\log_2 X$ outside $o(X)$ exceptions. Apply the union bound from §6 up to $800\log_2 X$. Thus an arbitrarily small fixed fraction of the depth's bits, or even a fixed finite initial string selected for a given target error rate, suffices to predict the **excess** on almost all depths, with the above separate deterministic validation when required.

This is not a zero-free theorem for every depth. A hypothetical isolated zero could always be among the abstentions or fail (1). The main carry count itself is not a function of the low label alone.

## 4. Reproducible scalar checks

Use [check_decoder.py](check_decoder.py) with the companion [laurent.py](laurent.py) and [verify.py](verify.py) in the same directory. The comparison command is
```sh
python3 -B check_decoder.py | diff -u check_decoder.txt -
```
With $n=1500$ the [transcript](check_decoder.txt) gives the following values.

| Depth $m$ | Carries $h_m$ | Excess $l$ | $v(c_m)$ |
|---:|---:|---:|---:|
| 9 | 9 | $-6$ | 3 |
| 41 | 3 | $+1$ | 4 |
| 89 | 5 | $0$ | 5 |
| $2^{42}+41$ | 4 | $+1$ | 5 |

The first three checks include an independent comparison with the rational dual recurrence. The last uses the Laurent bounds and the guarded approximation alone. The two depths $41$ and $2^{42}+41$ illustrate how the main carry count and the excess can change separately. The threshold matters even in this small example. With $n=1400$, the depth $41$ would be rejected since $v(T+231)=15>14$.

Here are details on the finite precision of the test. Set $s=\lceil n/50\rceil$, $d=\lfloor n/100\rfloor$ and $b=s+d$. The computation of $2^d K_n$ uses arithmetic modulo $2^b$. For the parameters take

$$
p\ \ge\ b+\max(d,\lfloor\log_2 n\rfloor+1)
$$

bits. The script uses this right hand side as the working precision $w$ for the Laurent coefficients and adds guard bits up to $p$ for $H$, with $p-w>\log_2(5p)$. The factors $H_i/i$ in the primitive therefore have enough precision for $|i|\le5p$. For $|i|>5p$, the bound $(|i|-2)/5-\log_2|i|>w-1$ implies that the quotient is zero at working precision. The log correction may stop after $2w$ terms, and $\exp(J)$ after degree $w-1$, by $v(J)\ge2$. Dividing $J$ by 4 before taking powers loses two bits, restored by $4^i/i!$ for every $i\ge1$.

For either ratio and a length $j\le n$, every denominator factor has valuation at most $d$ on accepted labels. Replacing each parameter by its residue modulo $2^p$ changes the denominator product by a relative error of valuation at least $p-d$. In a numerator product the same replacement has absolute error of valuation at least $p+v(j!)-\lfloor\log_2 j\rfloor$. Indeed the difference of products telescopes at one changed factor, leaving consecutive blocks of lengths $a$ and $j-1-a$. Their valuation is at least $v(a!)+v((j-1-a)!)\ge v(j!)-\lfloor\log_2 j\rfloor$, by counting multiples of each power of 2. Since the denominator has valuation at most $v(j!)+d$, both estimates suffice for $s$ accurate absolute bits of the ratio. This holds even if a chosen representative makes the numerator exactly zero. An actual zero denominator always triggers rejection.

The script checks $h_m$ only when $m$ fits in the computed precision and addition has no outgoing carry at its top. It also requires $h_m< p$ for the extra tests in (1), so every checked threshold is below the available precision. Beyond $n$, it suffices to check the two new factors at each length since the threshold is nondecreasing. A failed precision check returns an abstention, never a claim of vanishing.
