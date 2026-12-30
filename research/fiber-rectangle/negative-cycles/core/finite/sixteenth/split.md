# A necessary splitting condition at every small prime

Original idea by Yuta Shibahara (corcondor). Joint work of Yuta Shibahara and AI. 31 December 2026. Unrefereed.

**Theorem.** Let $m\ge2$, and suppose the original $L_m(t)$ is a nonzero rational multiple of a norm from a quadratic field $E$ (rational functions allowed). Then **every prime**
$$
                 5\le p\le m,\qquad p\ne11
$$
splits in $E$. In particular, among all quadratic fields of absolute discriminant **strictly below 285369159**, the only nonconstant example, at any order, is $m=3$ for $E=\mathbb Q(\sqrt{481})$.

The last statement strengthens the independent bound in [norms.md](norms.md). It uses no asymptotic estimates about primes.

## 1. All scales together

If $p$ does not split, there is a unique valuation above $p$ in $E$. For an inert prime the initial polynomial of $L_m(p^s X)$ must be a norm over the residue extension up to scalar, for each $s\ge1$. For a ramified prime it must be a square up to scalar: divide the rational function by a power of a uniformizer so its minimum coefficient valuation (numerator minus denominator) is zero. The removed norm is a scalar. Conjugation acts trivially on the residue field, so the two normalized factors have the same reduction. In both cases every linear factor has even multiplicity and the degree is even.

The column calculation in [scales.md, Section 1](scales.md) applies verbatim for any such $p$, since $3$ and $33$ are units. First suppose $m=r+pq$, $1\le r\le p-2$. Here $q\ge1$. We give a version of the ordinary-row argument requiring **no finite table** and no parity assumption on $q$.

Set $Q_s=\lfloor q/p^{s-1}\rfloor$ and
$$
 n_s(b)=\#\{1\le j\le Q_s:j\equiv b\bmod p\},\quad b\in\mathbb F_p^\times.
$$
At scale $s$, the free left columns give distinct factors $1-11(r+1)X/(2b)$ with multiplicities $n_s(b)$. Other nonzero roots occur only when $s$ is even. Their multiplicities are sums of $n_{s/2}(b)$ from the factors $1-3rX/(2b^2)$. Induction from $s=1$ forces each $n_s(b)$ even. For $s=1+\lfloor\log_p q\rfloor$ however, $1\le Q_s<p$ and $n_s(1)=1$. This contradiction also works for any common divisor $d>1$ in place of 2, giving the same ordinary-row obstruction for every unramified extension degree.

For $m=p^N z-\epsilon$ with $\epsilon=0,1$ and $p\nmid z$, apply [scales.md, Section 3](scales.md) replacing 40 by $p-1$. When $z\ge p$ the leading digit test and the second scale give a simple root. For $z<p$ and $\epsilon=1$ there is a simple root if $z>1$. If $z=1$, $m=p^N-1$ is even, so the original degree $m-1$ is odd, impossible for a norm. For $z<p$ and $\epsilon=0$ the singleton makes the initial degree $2z-1$ odd. This completes the proof of the necessary condition.

## 2. An exact finite bound on discriminants

For $m\le103$, use the [odd-degree factor certificates](odd_factors.txt) with [their proof](norms.md). They apply to **every** quadratic field. For $m>103$ the necessary condition implies that $\Delta=\operatorname{disc} E$ is a nonzero square modulo each of the 24 primes from 5 to 103 other than 11.

The [verifier](split.py) first lists the simultaneous nonzero square classes for the first six primes. Their product is $M=3380195$ and there are 28512 surviving representatives $0<a<M$. In each annulus $kM<|\Delta|<(k+1)M$ test both $a+kM$ and $a-(k+1)M$. Endpoints are impossible since 5 divides them. Retain only nonzero squares at all remaining primes, and check the fundamental discriminant criterion by exact trial division. Minimize absolute value over the entire first successful annulus. The [output](split.txt) gives exactly
$$
                      \Delta=-285369159.
$$
This is the first discriminant to pass the 24 tests. It does not supply an example of a polynomial norm. The strict bound in the theorem follows. The proof for any fixed field and sufficiently large $m$ in [norms.md](norms.md) still applies beyond this bound.
