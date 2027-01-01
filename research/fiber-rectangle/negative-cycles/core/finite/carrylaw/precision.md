# From the first L carries to the exact valuation

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Proof proposal.
We use the [fixed-pole representation](../hamming/syndromes/sharp.md)
and the [disk inequalities](../hamming/syndromes/disks.md).
A short initial part of the disk tree suffices for a probability
estimate. Using an intermediate level also improves the exponent
at Shibahara's original digit threshold.

## 1. The last carry

Keep the [notation of the Gaussian theorem](gaussian.md). Work
first on $1\le m\le2^L$ with uniform probability. For the
2-adic binomial with nonnegative integral lower argument $r$,
$$
 \nu(B_m)=\sum_{j\ge1}\mathbf1_{\{[r]_j+[s]_j\ge2^j\}}.
$$
Indeed the $j$-th contribution counts the multiples of $2^j$ among
$s+1,\ldots,s+r$ minus $\lfloor r/2^j\rfloor$. This interpretation
includes an infinite value if a factor is zero. Write $U=\nu(B_m)-C^*$.
For $j>L$, $r$ has no further digits. A carry can continue only
if the next digit of $s$ is one. In particular for every integer
$K\ge1$,
$$
 U\ge K\quad\Longrightarrow\quad
       [s]_{L+K}\ge2^{L+K}-2^L.
$$
For $1\le K\le L$ we claim
$$
 \Pr(U\ge K)\le 2^{-K}+O\left(L^2 2^{K-(L+K)/4}\right).      \tag{1}
$$
Set $n=L+K$. On $\mathbb Z/2^n$ let $I$ indicate the interval
$1,\ldots,2^L$ and $J$ the last $2^L$ residues. Expand
$2^K\mathbb E_{m\bmod2^n} I(m)J(s(m))$. The zero frequency of
$J$ gives $2^{-K}$. For a nonzero frequency $b$ of $J$, the
complete sum including any frequency of $I$ is
$O(2^{-(n-\nu(b))/4})$ by (3) of the [Fourier argument](gaussian.md).
The normalized Fourier coefficients of $I$ have sum of absolute
values $O(n)$. Also
$$
 \sum_{b=1}^{2^n-1}|\widehat J(b)|\,2^{\nu(b)/4}=O(n).
$$
Indeed for $b$ up to the midpoint the coefficient is $O(1/b)$.
Sum first over exact valuation $v$ to obtain $O(n2^{-3v/4})$,
then reflect the other half. This proves (1). No independence
of the carry at level $L$ and higher digits was assumed.

## 2. Stop the disk calculation before level L

Put $u_1=4$, $u_{j+1}=\lfloor 2^{u_j/2}\rfloor+1$,
$J(t)=\#\{j:u_j<t\}$, $B^{\rm cut}_t=(t-4)J(t)$.
This superscript keeps the threshold distinct from the binomial.
In this note write $W_t=B^{\rm cut}_t$. Set
$$
 4\le t\le L,\qquad K\ge1,\qquad
 n=4(W_t+L+K+2),\qquad D_0=2^{L-1},\quad k=\min(n,D_0).
$$
Here and below all cutoffs are integers.

**Lemma.** Apart from at most $2k\,2^{L-t}$ depths in the full
interval, every $m$ with $U<K$ satisfies
$$
     \boxed{-t\ \le\ \nu(c_m)-\nu(B_m)\ \le\ W_t.}             \tag{2}
$$
In particular $c_m$ is then nonzero. We use the same notation
as in the disk proof, with its $D$ equal to $D_0$ above. Thus
$S=m-\Lambda/2$, $q_a=\nu(\rho_a)$,
$e_a=\nu(S-a)$,
$$
 P_n=\prod_{a=1}^{k}(S-a),\qquad
 G_n=P_n\left(U_{D_0}+\sum_{a=1}^k\frac{\rho_a}{S-a}\right),
$$
where the product defines an analytic expression. In particular
$U_{D_0}$ is the odd-valued regular part and is unrelated to
the number $U$ of extra carries. By
[the disk proof, §§3–4](../hamming/syndromes/disks.md), at level
$t$ the difference of the Gauss valuations of $G_n,P_n$ is at
most $W_t$. Those arguments keep $D_0$ fixed. Their induction at
level $j$ uses the first $\min(j^2,D_0)$ poles, then all poles,
and the removal of terms after $n$ is valid since
$7(n+1)/8+1/2-t>W_t$. They do not require $D_0=2^{t-1}$.
The lower bound $-t$ follows from the termwise estimates
$q_a\ge5$ and $\nu_{\rm Gauss}(S-a)\le t$ on the scaled disk.
The function $S$ is an isometric bijection.

Discard the level-$t$ disks on which the last index of minimum
Gauss valuation of $G_n$ is positive. There are at most $k$ by
the child-degree inequality starting at level 4. Also discard
the disks containing a pole position for some $a\le k$. There
are at most $k$ more. Outside these disks the normalized numerator
and denominator are constant nonzero modulo two. Thus the Gauss
difference is the pointwise valuation, and every $e_a<t$ for
$a\le k$.

It remains to justify omitting **all** larger poles at integer
arguments. If $a\le r/2$, the numerator of $B_m$ contains the
factor $2(S-a)$. Every level above $L$ for which this factor is
divisible by $2^j$ contributes to $U$. Hence $1+e_a\le L+U$
when $1+e_a>L$, so $e_a\le L+K$ under the hypothesis. Thus
$q_a-e_a>W_t$ for such $a>k$. For $a>r/2$ the full extra
correction, including a possible zero denominator, is
$-C_a(m)$ by [§2 of the disk proof](../hamming/syndromes/disks.md).
For $a>k$ its valuation is at least $3a/8-3/2>W_t$ whenever
there is a remaining index. Therefore the valuation of the
truncated quotient is unchanged. This proves (2) including the
special-point convention.

## 3. Quantitative transfer

Take $t=K=\lceil (A+4)\log_2 L\rceil$, for a fixed $A>0$ and
sufficiently large $L$. Since $J(t)=O(1+\log^* t)$, (1)–(2) give
$$
 \boxed{
 \Pr\{|C-C^*|>C_A\log_2 L\,(1+\log^*L)\}=O_A(L^{-A}).
 }                                                            \tag{3}
$$
Count a zero of either $c_m$ or $B_m$ as an exception. The same
holds over $1\le m\le X$ in any fixed arithmetic progression,
with $L=\lceil\log_2 X\rceil$, since restriction costs only a
bounded factor. This proves the transfer used in (1) of
[gaussian.md](gaussian.md) without any density theorem. The
argument for (3) uses only the complete Fourier sum, which
has a direct proof independent of this note.

**Consequences.** For any $\delta>0$ and $A>0$,
$$
 \#\{m\le X: |\,\nu_2(L_m)-3(m-1)\,|
                    > L^{1/2+\delta}\}\ll_{\delta,A} X L^{-A}.  \tag{4}
$$
Indeed all fixed even moments of $(C^*-R)/\sqrt L$ are bounded by
the digit proof. Use a moment of order $p>A/\delta$, Markov's
inequality and (3). The same proof gives (4) for $C-L/2$ or
$C-G-L/4$. The power threshold is larger than the scale of the
central limit. These bounds concern exceptional counts, not
moments of an infinite-valued random variable.

## 4. A smaller threshold for sparse exceptions

Define $A(L,H)=\#\{1\le m\le2^L:\nu(c_m)>H\}$. The return from
integer pairs to (2) can use any estimate on the graph of
$\Lambda$. For the large cutoffs here we can replace $U<K$ in
the proof by the condition
$$
  \nu(y-\Lambda(m))<K\quad\text{for all }|y|\le2^{L+2},
                   \quad y\in\mathbb Z.                        \tag{5}
$$
Indeed $y=2m-2a$ bounds $1+e_a$ for every true index.
All the contributions beyond the $L$-th column come from at most
one true index since $r<2^L$. Thus $U<K$. Use
[the independent monomials argument, §§3–4](../binaryresidue/near.md)
with $K$ any integer sequence for which $K/L\to\infty$. For each
$\eta>0$ the number failing (5) is
$O_\eta(2^{(1/13+\eta)L})$. The degree for $\eta$ is fixed before
letting $L$ grow. Consequently
$$
 \boxed{
  A\left(L,\left\lceil \frac{12}{13}W_L\right\rceil+L+1\right)
                =O_\epsilon(2^{(1/13+\epsilon)L}).}             \tag{6}
$$
To verify the constants fix $0<\eta<\min(1/10,\epsilon/3)$,
take $t=\lfloor(12/13-\eta)L\rfloor$ and
$K=\lfloor\eta W_L/2\rfloor$. For large $L$, $K/L\to\infty$,
$W_t\le(12/13-\eta)W_L$, and
$n2^{L-t}=O_\epsilon(2^{(1/13+\epsilon)L})$.
Use $\nu(B_m)\le L+U$. The finitely many small scales can be
absorbed into the implicit constant. In particular (6) holds at
the **unchanged** threshold $W_L+L+1+400(L+2)$ from
[Shibahara's earlier disk proof](../hamming/syndromes/disks.md).

With the [additional NF input](../binaryresidue/two.md), use
$t=\lfloor(1-\eta)L\rfloor$ instead to obtain
$A(L,W_L+L+1)=O_\epsilon(2^{\epsilon L})$. The claim (6) does
not require that input. No estimate here rules out a single exact
integer zero. In particular the old estimate specifically for
exact zeros [in the cusp argument](../cusp/README.md) concerns a
smaller set.
