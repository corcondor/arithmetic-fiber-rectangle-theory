# Independent companion checks for the 49-step recurrence

These supplementary checks on Yuta Shibahara's problem use the same unequal marks as [the mixed-moment proof](../momenttransfer/Positive_moments.pdf) but a separate Lie element for the computation. ChatGPT developed the checks. They test the formulas of [the 7-adic magnification proof](zoom.md); the infinite conclusion requires its argument.

Let $A=\partial^2 U$. The companion $K_m$ is determined by $\partial K_m=[G_m,U]$. Since $K_A=[\partial U,U]$, its recurrence in the mixed-moment paper reads

$$
 K_1=[\partial^3 U,U]-[\partial^2 U,\partial U],\quad
 K_{m+1}=D_A K_m-[\partial^2 K_m,U]+[\partial K_m,\partial U].
$$

Use the leading symbol without dividing the bracket coefficient by two. Put $U=p+\eta p^t$, $\eta^2=0$. On $i$ labels the exponent of the shift coefficient is $4i-4$ for an iterated $D_A$ acting on $U$ and $4i-3$ for one acting on a companion. Multiplication by $\partial$ raises the exponent by one, each bracket adds two to the sum of exponents. Apply the ordinary bracket rule in the mixed-moment paper to the displayed formulas and use Leibniz to distribute additional applications of $D_A$. Multiplying the coefficient of $\eta$ by $m!$ restores the labelled sum. Thus, by (8) of that paper,

$$
 V_m(t)=\frac{(-1)^m}{2^{m+1}mt}[\eta]K_m(p+\eta p^t)
$$

where the evaluation of shifts and coefficient variable is at one. The code only evaluates positive integer $t$.

For each tested depth with $q=\lfloor(m-1)/7\rfloor$, interpolate the numerator of $B_m(z)$ at $z=0,\dots,q+1$. Coefficients of higher powers of $z$ are all divisible by $7^{q+2}$ and reduction by the monic node polynomial preserves that divisibility. This verifies the polynomial reductions without identifying distinct polynomials that happen to induce the same function over the residue field. The script checks 20 instances of the 49-step recurrence, including both $7\to56\to105$ and $49\to98\to147$, and the two exceptional families beginning at 13 and 29.

Run [companion7.py](companion7.py) under Python 3.10+ with assertions enabled. Supplying an optional positive number of worker processes runs the node calculations in parallel. The coefficient strings in [companion7.txt](companion7.txt) are in ascending order.

~~~sh
python3 -B companion7.py 3 | diff -u companion7.txt -
~~~
