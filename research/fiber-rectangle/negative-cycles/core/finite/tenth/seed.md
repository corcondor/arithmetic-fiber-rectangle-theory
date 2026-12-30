# What the fixed cubic family can determine about an odd Lie seed

Original idea by Yuta Shibahara. Research developed jointly with AI. Research note, not peer reviewed.

## 1. The same differential equation for an entire family of Lie words

Consider the words $G_{r,b}=\operatorname{ad}_{\sigma_3}^{r-1}\sigma_b$ for odd $b\ge 3$. Let $L_{r,b}=h_{r,0}$ in the [interval recurrence](../fourth/intervals.md). The original problem has $b=5$. In this comparison the length-three cut stays fixed throughout. The final Lie generator and the associated weight vary. The examples belong to the original cut calculus, although they do not all represent the same observable.

Let $W=x+W^2W'-2xW(WW')'$, $\partial=\partial_x$, $D=x\partial$, $\mathcal E=W\partial$ and $C=\partial(W^3\partial)$. Put $\theta=(b-5)/4$. The natural seed and triangular operator are

$$
 \boxed{B_b=\mathcal E^{b-2}W,\qquad P_b+\theta I=(I+2C)(D+\theta I).}
$$

For every depth $r$,

$$
 L_{r,b}=4^{r-1}[x^r](P_b-(r-1)I)\cdots(P_b-I)B_b .
$$

To prove this, use the generating functions of [the change of coordinate](../sixth/next.md), with $D_t=t\partial_t$,

$$
 G=\sum_{m\ge1}\frac{g_m t^m}{4^{m-1}(m-1)!},\qquad
 A_r=\sum_{m\ge r}\frac{h_{r,m-r} t^m}{4^{m-1}(m-r)!}.
$$

The interval recurrence for $g_m$ has no dependence on $b$. Thus $x=G(t)$ and $D_tG=W(x)$ are common to all the words. The initial value $A_1=D_t^{b-1}G$ gives the asserted $B_b$. At $m=i+l$ the interval recursion adds $2l(b-5)(m^2-l^2)$ to the coefficient $4i(2m^2-l^2)$ of the $b=5$ operator. The factor $4$ from the powers of $4$ in the denominators gives the additional operator on $A_r$

$$
 \frac{b-5}{2}\big[D_t^2((D_tG)\,\cdot)-(D_t^3G)\,\cdot\big].
$$

Since $D_t=\mathcal E$ in the new variable, the expression in square brackets takes $f$ to $\mathcal E^2(Wf)-(\mathcal E^2 W)f=\partial(W^3\partial f)$. Adding $(b-5)C/2$ to the known $P_5=D+2CD$ gives the claimed factorization. The leading term of $x$ is $t$, so leading coefficients are unchanged. In particular $b=5$ is the unique seed in this family for which the shift $\theta$ is zero.

## 2. A sharp bound after removing the two generator scalings

For $b\ge5$ odd, set $Q_b=L_{1,b}L_{3,b}/L_{2,b}^2$. Rescaling $\sigma_3,\sigma_b$ by arbitrary nonzero constants $a,c$ multiplies $L_{r,b}$ by $a^{r-1}c$, leaving $Q_b$ unchanged.

**Theorem.** Across these odd indices, $L_{3,b}$ strictly increases from $1728$ and $Q_b$ strictly decreases from $4/3$ to zero. In particular, after normalizing each word family to $L_1=1,L_2=-36$, one has $0<L_3\le1728$ with equality exactly for $b=5$.

**Proof.** Write $U=2^{b-1}, V=3^{b-1}$. The first entries of the common recurrence are $g_1=1,g_2=-4,g_3=192$. Consequently $h_{1,0}=1,h_{1,1}=-4U,h_{1,2}=192V$. At depth two,

$$
 h_{2,0}=-4U+6b-2,\qquad
 h_{2,1}=192V-4(20b-44)-4U(16b+56).
$$

The step $h_{3,0}=h_{2,1}+(16b+56)h_{2,0}$ gives

$$
 M_b=-L_{2,b}=4U-6b+2,\qquad
 N_b=L_{3,b}=192V-(128b+448)U+96b^2+224b+64 .
$$

For $b=3$ the two values are zero, as the bracket of $\sigma_3$ with itself vanishes. The first nontrivial cases are

| $b$ | $L_{1,b}$ | $L_{2,b}$ | $L_{3,b}$ | $Q_b$ |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 1 | −36 | 1728 | $4/3$ |
| 7 | 1 | −216 | 60288 | $314/243$ |
| 9 | 1 | −972 | 859968 | $5972/6561$ |

Now $M_{b+2}-4M_b=18(b-1)>0$. Subtraction gives

$$
 N_{b+2}-N_b=1536V-(384b+2368)U+384b+832>0\qquad (b\ge5),
$$

$$
 16N_b-N_{b+2}=1344V-(1536b+4352)U+1440b^2+2976b+128>0\qquad (b\ge7).
$$

In the first line the positive exponential term exceeds the negative term in magnitude already at $b=5$. In the second line the corresponding comparison at $b=7$ is $979776>966656$. Each step of two multiplies the positive exponential by $9$ and the competing term by less than $6$. Thus $Q_{b+2}<Q_b$ for every odd $b\ge7$, and the table handles the step from $5$ to $7$. Finally $Q_b\sim12(3/4)^{b-1}$. The normalized third value is $36^2 Q_b$.

## 3. The normalization is the excess factor in the triangular deletion

There is a geometric way to perform this normalization without inserting a prescribed value of $L_2$. Let $d=(b-1)/2$ and $k=d-2\ge0$. Write $a,c$ for the two positive gaps in an ordered triple of distinct real branch labels and put $U=a^2,V=c^2,T=(a+c)^2$. Let $h_k(U,V,T)=\sum_{i+j+l=k}U^i V^j T^l$. The depth-two cyclic deletion with terminal exponent $b-1$ satisfies

$$
 \Phi_{2,b}=(T-U)V^d+(U-V)T^d+(V-T)U^d
 =\Phi_{2,5}\,h_k(U,V,T).
$$

Indeed the generating function of the left side in $d$ is
$\Phi_{2,5} z^2/((1-Uz)(1-Vz)(1-Tz))$, by adding three geometric series. On every ordered real triple the extra factor is positive. Thus the zero test for the square-lattice level is the same for every odd seed $b\ge5$. Over complex triples the polynomial $h_k$ can introduce additional zeros.

On the quadratic grid $A_i+xA_i(K-A_i)=i$, with $K=3$ or $4$, take the triple $A_0,A_1,A_2$. At $x=0$ the two gaps equal 1. The natural extra factor there is

$$
 H_b=h_k(1,1,4)=\sum_{i=0}^{d-2}(d-1-i)4^i
     =\frac{4^d-3d-1}{9}=\frac{L_{2,b}}{L_{2,5}}.
$$

Since $\Phi_{2,5}(0)=0$, dividing by $H_b$ normalizes the first derivative of the triangular deletion to the original one. Rescale the repeated generator by $H_b^{-1}$ in every bracket, keeping the terminal seed fixed. At depth three the resulting coefficient is $L_{3,b}/H_b^2$.

For the marked triple, let $V_0=ac(a+c)$ and $D_0=a^2+ac+c^2$. The [marked cubic calculation](marks.md) gives
$j=256D_0^3/V_0^2=1728+(8\Phi_{2,5}/V_0^2)^2$.
Writing $\eta=(c-a)/(a+c)$ gives $j=64(3+\eta^2)^3/(1-\eta^2)^2$. The expansion $A_i=i+i(i-K)x+O(x^2)$ implies $\eta=x+O(x^2)$, so $[x^2]j=3j(0)$. Hence the theorem yields the sharp bound in this marked coordinate

$$
 \boxed{0<\frac{L_{3,b}}{H_b^2}\le\frac13[x^2]j=j(0),
        \qquad\text{equality exactly for }b=5.}
$$

All seeds in the comparison have exactly the same real zero test on triples and the same first derivative after normalization. They still give different depth-three coefficients. Among these seeds $b=5$ is the unique one whose extra factor $h_k$ is constant as a polynomial in squared gaps.

## 4. Logical scope

The fixed auxiliary Hamiltonian, its marked real trajectory, the frozen periods and the square-lattice fiber all depend on the same $W$. They are identical throughout this calculation. In particular they cannot, on their own, recover even the scale-free ratio $Q_b$ uniformly across these genuine seeds. The bound isolates the original $b=5$ word by an extremal property intrinsic to the interval recurrence. The strict inequalities use no CM hypothesis. For the specified seed and quadratic grid, the [second variation theorem](bridge.md) gives the exact geometric equality.

[seed.py](seed.py) compares the triangular construction to the direct interval recurrence through depth 20 for every odd $3\le b\le33$, then checks the formulas through depth three for all odd $3\le b\le257$. See the [exact output](seed.txt). These checks are independent of the proof of the infinite inequalities.
