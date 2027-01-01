# The two remaining ternary discs for the equal-weight scalar

This unrefereed supplement by ChatGPT uses Yuta Shibahara's scalar and the notation of [the first ternary disc](tern1.md), in particular (3) and (4) there. Write $S_m=L_m/(4^{m-1}(m-1)!)$. Together the two notes prove $S_m\in\mathbb Z_3$ **for every positive integer** $m$. We use only the indicated coefficient formulas. No nonvanishing assumption is made.

## Theorem

For $m\equiv0,-1\bmod3$ put $\alpha=f r_m/3-m$, with $r_m=[w^{-1}]R_m$ on the corresponding disc. Then $S_m/9$ is integral at 3 and its residue is as follows. The variable $r$ in the table is a nonnegative integer and $m$ is positive.

| $m$ | Parameter | $S_m/9\bmod3$ |
|---|---|---|
| $9r$ | $u=\alpha/3$ | $\binom{u-1}{r-1}$ |
| $9r+6$ | $u=\alpha/3$ | $\binom{u-1}{r}$ |
| $9r+2$ | $v=(\alpha-1)/3$ | $-\binom{v}{r}$ |
| $9r+3,9r+5,9r+8$ | | $0$ |

Thus in the first three rows the ternary digit test for a binomial unit detects exactly when $v_3(L_m)=v_3((m-1)!)+2$. On the last row the bound improves by one. All statements concern the point $c=1$ of the marked polynomial. A zero residue does not settle the question of an exact zero.

## 1. Laurent lifts at $m=3n$ and $m=3n-1$

Let $w=1+z$, $d=1+z^3$, $x=zd$, $h_z=1+4z^3$ as in [tern1.md](tern1.md). The initial $U$ modulo 3 for the two discs is $z$ and $z+z^2$, respectively. The linearizations of $U-KG$ modulo 3 are $1-Q$ with $Q=zD(D-1)$ and $Q=z(D+1)^2$, respectively, where $D=z\partial_z$ in this characteristic. Both operators $Q$ have cube zero by acting on monomials. Thus $1+Q+Q^2$ gives their inverse. In the Laurent variable $w$ this costs at most six in height since $D=(w-1)\partial_w$. The height proof of the first disc applies with this cost in place of five. The positive-index digit bounds $300j-80$ for $U$, $300j+8$ for $R_m$ still hold.

Now $R_m\equiv1,w$ respectively modulo 3. In particular $3\mid r_m$. For $i\ne-1$ the inequality required here is $v_3([w^i]R_m)\ge v_3(i+1)$. It follows from the height estimate at valuations at least 7 and from the finite Laurent check below for the other valuations, by the same Newton interpolation as in the first disc. Define

$$
 I=\sum_{i\ne -1}[w^i]R_m\frac{w^{i+1}-1}{i+1}.
$$

It is integral in the completed Laurent ring. Its reduction modulo 3 is determined by $R_m$ modulo $3^7$. Indeed the higher digits all have strictly larger valuation than the denominator by the height bound. Thus as an integer-valued function of $n$, $I$ modulo 3 can be represented by a polynomial of degree at most six in the Newton binomial basis. To see this even if division introduces denominators, first interpolate $[w^i]R_m$ modulo $3^7$ on $0,\ldots,6$. Its differences are all divisible by the required power of 3. Divide by $i+1$ only after forming the differences. Exponents with $v_3(i+1)\ge7$ contribute zero by the height bound.

## 2. Extracting the residue classes

In (3) of the first note, the two factors $w^{fr_m}$ and $d^{-m}$ combine to $d^\alpha(w^3/d)^{fr_m/3}$. Since $w^3/d\equiv1\bmod3$ and $3\mid r_m$, the second factor is 1 modulo 27 on the first disc and modulo 9 on the second. At these precisions $\exp(fI)\equiv1+fI$, as $v_3(f)$ is at least two and one, respectively. Hence

$$
 \frac{S_m}{m+1}\equiv[z^m]\,d^\alpha E_m,\qquad
 E_m=\beta G (h_z/d)(1+fI)
$$

at the respective precisions. Let $[j]E$ denote the subseries of exponents congruent to $j\bmod3$, divided by $z^j$ for $j=0,2$. The exact certificate gives

$$
 \begin{aligned}
 [0]E_{3n}&\equiv -9d^{-3}+3d^{-2}-3(n+1)d^{-1}+3(n+3)\pmod{27},\\
 [2]E_{3n-1}&\equiv -3n\,d^{-1}\pmod9.
 \end{aligned}
$$

The script multiplies by $d^6$ to clear the negative powers at this precision, extracts the appropriate powers of $z$ and replaces $z^3$ by $d-1$. The nine points $n=0,\ldots,8$ suffice by Newton interpolation. Indeed $\beta G(h_z/d)$ has degree at most two in $n$ modulo 27 and at most one modulo 9, with constant reduction modulo 3. For the extra term involving $I$ only its reduction modulo 3 and that of $f/9$ or $f/3$ are needed, with combined degree at most eight. Consequently these tests hold for all $n$.

On the first disc $\alpha=3u$ and $u\equiv-n\bmod3$. Use $C_i=\binom{\alpha-i}{n}$. Then

$$
 \frac{S_m}{3(m+1)}\equiv
 -3C_3+C_2-(n+1)C_1+(n+3)C_0
 =3(C_0-C_3)+\alpha(C_0-2C_1+C_2)\pmod9
$$

by $n C_i=(\alpha-i)(C_i-C_{i+1})$. The right side is divisible by 3. Modulo 3 one has $C_0-C_3\equiv\binom{3u-3}{n-3}$ and $C_0-2C_1+C_2=\binom{3u-2}{n-2}$ with negative lower indices interpreted as zero. Splitting $n$ by its residue modulo 3 gives the stated rows.

On the second disc $\alpha=1+3v$. The power $z^{3n-1}$ is obtained with exponent $n-1$ of $z^3$ after removing $z^2$. Hence $S_m/9\equiv-n^2\binom{3v}{n-1}\pmod3$. Only $n\equiv1\bmod3$ can contribute and this gives the remaining row.

Run [the verification](tern02.py) in the same directory as [tern1.py](tern1.py). The output includes the checks from that file.

~~~sh
python3 -B tern02.py | diff -u tern02.txt -
~~~
