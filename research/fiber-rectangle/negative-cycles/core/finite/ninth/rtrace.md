# The two elliptic traces do not determine which primes are good

Original idea by Yuta Shibahara. Research developed jointly with AI.

Use $R(x)=(x-1)(x-3)(x-4)$ and $S(x)=xR(x)$ from the [four-moment test](../eighth/rate.md). For $p\ge5$, let $a_p,b_p$ be the Frobenius traces of the smooth projective curves $y^2=R(x),y^2=S(x)$ respectively. Both curves have good reduction at these primes. The separate [arithmetic definition](../eighth/README.md) calls a prime good when $E_p=0$.

## Exact constraints

Writing $\chi$ for the quadratic character with $\chi(0)=0$, the traces are

$$
 a_p=-\sum_{x\in\mathbb F_p}\chi(R(x)),\qquad
 b_p=-1-\sum_{x\in\mathbb F_p}\chi(S(x)).
$$

The monic quartic has two rational points at infinity. Its substitution $x=4z/(z-3)$, $Y=(z-3)^2y/12$ gives $Y^2=z(z+1)(z+9)$. Both cubics have full rational 2-torsion. The latter also has the point $(3,12)$ whose double is $(0,0)$, since $z(z+1)(z+9)-(4z)^2=z(z-3)^2$. Thus the two group orders are divisible by 4 and 8 respectively, giving

$$
 a_p\equiv p+1\pmod4,\qquad b_p\equiv p+1\pmod8 .
$$

## Counterexamples

| $p$ | $a_p$ | $b_p$ | $\gamma_p$ | $E_p$ |
| ---: | ---: | ---: | ---: | ---: |
| 7 | -4 | 0 | 1 | 1 |
| 23 | 0 | 8 | 14 | 0 |
| 59 | -4 | -4 | 8 | 0 |
| 61 | 6 | -2 | 0 | 3 |
| 67 | 4 | 4 | 35 | 2 |
| 131 | 4 | 4 | 118 | 0 |
| 191 | 0 | 0 | 165 | 4 |
| 239 | 0 | 16 | 44 | 2 |
| 14407 | 156 | 0 | 9671 | 0 |

The primes 67 and 131 have the same pair of **integer** traces and agree modulo 64, but exactly one is good. This counterexample also survives replacing the first curve by the twist $2Y^2=R(X)$ in the [depth-three maps](rgrid.md), since the twist multiplies $a_p$ by $\chi(2)$, equal at the two primes. At 191 both traces vanish and $\gamma_p$ is nonzero. At 61 the reverse occurs. Here $\gamma_p$ denotes the auxiliary $g_{p+1}\bmod p$ in the prime table.

Of the 1,227 primes from 5 through 10,000, 13 have $a_p=0$, 20 have $b_p=0$, and 3 have both zero. Among the 151 good primes there is one with $a_p=0$ and none with $b_p=0$. The last row above gives a counterexample to extrapolating the latter observation. It was selected by checking vanishing of $b_p$ beyond the table. It is excluded from the counts. These examples exclude the specified deterministic criteria. No statistical independence claim follows.

## Reproduction

Run [rtrace.py](rtrace.py) with Python 3.10+ and assertions enabled. It reads the saved arithmetic tables, computes the point counts for all 1,227 primes and 14407, and checks the leading coefficient at 14407 against [the independent table](../sixth/lead.txt). See [output](rtrace.txt).

The additional arithmetic test at 14407 is a separate computation. Run the [original prime test](../eighth/method.md) from this directory with a C++17 compiler and assertions enabled.

~~~sh
c++ -O3 -std=c++17 -march=native ../eighth/exact.cpp -o /tmp/ninth-prime-test
/tmp/ninth-prime-test 14407 14407
~~~

The resulting line is

~~~text
14407 9671 9605 6479 |
~~~

The empty sets on both sides of the separator, following the four metadata fields, give $E_{14407}=0$.
