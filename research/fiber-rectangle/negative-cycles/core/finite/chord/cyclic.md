# A separate finite certificate for a tail of threes

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Unrefereed. Shibahara's question concerns the first digits surviving
ordered observations. This matrix calculation by AI is separate
from the [rank-one proof at arbitrary odd weight](terminal.md).

Write $h$ for the [scaled word bit](unbalanced.md). In this proof
we include $x=0$ as a tangential word. Let
$H(x,n)=h(X^xY(X^2Y)^n)$ with $x,n\ge0$.

**Proposition.**
$$
 H(x,n)=\mathbf1_{x+n>0}\mathbf1_{xn\ {\rm even}}
                          \binom{x+n-3}{2n}\pmod2 .
$$
Here binomials with negative top use the binomial series.
In particular the exceptions at $x=0$ are ones at $n=1,2$ only.
We prove this by a finite comparison in the polynomial ring
$\mathbb F_2[z]$, with a degree bound independent of $x,n$.

## 1. The lower block

Let $X_0$ be the $3\times3$ shift with ones just above the
diagonal on $0,1,2$, $Y_0$ the matrix with one entry 1 in
position $(2,0)$, and $r=(1,0,0)$. Substitute
$$
 X=\begin{pmatrix}z&0\\0&X_0\end{pmatrix},\qquad
 Y=\begin{pmatrix}0&r\\0&Y_0\end{pmatrix}
$$
in (1) of the word note. Then
$F=\left(\begin{smallmatrix}1&f\\0&R\end{smallmatrix}\right)$,
$E=\operatorname{diag}(e,E_0)$, where
$e=\sum z^j t^{[j]}$ and $E_0=I+tX_0+t^{[2]}X_0^2$.
Each entry $[t^{[k]}]R_{i,j}$ is zero unless $j=i+k\bmod3$.
It is 1 at that column precisely at these degrees:
$$
 \begin{array}{c|l}
  0&0,3,4,7,8,11\\
  1&0,2,4,6,10\\
  2&0,2,3,4,6,7,12,15 .
 \end{array}
$$
To check the certificate, form the displayed $R$, take its inverse
with constant part $I$ and multiply to check
$R'=RE_0R^{-1}Y_0RE_0+Y_0 R$. The **whole** calculation lies
in the first 16 divided degrees, a subalgebra by the no-carry rule.
The comparison includes degree 15 of the differential equation.
Uniqueness now proves the assertion at all degrees, even beyond 15.
This is the function `certificate` in [the checker](cyclic.py).

## 2. The linear system and an ordinary series

Write $g=e f,\ H_*=RE_0,\ T_*=R^{-1}Y_0 H_*$. Direct block
multiplication gives
$$
 \begin{aligned}
 f'&=e r H_*+(g+fE_0)T_*+rR,\\
 g'&=zg+rH_*+(f+gE_0)T_*+e r R,\qquad e'=ze .
 \end{aligned}
$$
Thus $v=(f,g,e,1)$ has dimension 8 and satisfies $v'=v B(t)$
with $B$ supported in divided degrees 0 through 15. The initial
value is $(0,0,1,1)$ in block notation. Write $v_k,B_k$ for
divided coefficients. For $0\le i<16$,
$$
       v_{16l+i+1}=\sum_{j\subseteq i} v_{16l+i-j} B_j
$$
where the subset symbol means a submask. Therefore $v_{16l+i}$
is determined by $v_{16l}$ via a fixed matrix $P_i$, independent
of $l$, for $0\le i\le16$.

Read the first component, the column at position 0 of the tail.
Using the **ordinary** time variable $T$, its series is the same
component of
$$
             v_0(I-T^{16}P_{16})^{-1}\sum_{i=0}^{15} P_i T^i.
$$
The denominator has degree at most 128 and constant 1, the
numerator degree at most 127 by the adjugate. The coefficient
of $T^{x+1+3n}z^x$ is $H(x,n)$ by the unique entry into the cycle.

## 3. The comparison

The proposed closed form gives $T P(T^3,Tz)$ with
$$
 P(y,u)=\frac{u}{1+u}+y+y^2+
       \frac{yu^4+y^2u^5/(1+u)}{(1+u)^4+y^2u^2}.
$$
Indeed away from the first three exceptional rows $n=0$ or
$(x,n)=(0,1),(0,2)$, the nonzero possibilities begin at $x=n+3$.
The row series is $u^{n+3}/(1+u)^{2n+1}$ for even $n\ge2$ and
$u^{n+3}/(1+u)^{2n+2}$ for odd $n$ by retaining even $x$.
Each pair of further steps multiplies by $u^2/(1+u)^4$.

After substitution the candidate denominator has degree at most 9
in $T$ and constant 1, and the numerator degree at most 16.
Hence the cross product difference has degree at most
$\max(127+9,128+16)=144$. The function `check_rational_series`
compares orders 0 through 144 inclusive from the linear system
against the binomial formula, tracking **all** coefficients of $z$
by bitsets. They agree. This proves the identity. $\square$

[Exact program](cyclic.py) · [Output](cyclic.txt) ·
[All index orders and the final depth criterion](terminal.md)
