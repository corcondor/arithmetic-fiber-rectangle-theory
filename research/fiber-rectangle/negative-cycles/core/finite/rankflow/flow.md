# Period three and the leading coefficient on a radical branch

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed proof.
This concerns the **original repeated bracket**, not a free change
of its coefficients. It will give a [linear bound](linear.md) on
the detection degree through reduction at 3.

## 1. The formula

On the ordered list $0,\ldots,m$, use the following symmetric entries:
$$
 q_{ij}=\frac14\left(s_i\sqrt{1-2i\tau}
                        -s_j\sqrt{1-2j\tau}\right)^2 ,
 \qquad s_i\in\{1,-1\}.
$$
Take all square roots with constant 1. On two indices put
$H(i,j)=q_{ij}^2$. For a list $I$ of length at least three put
$$
 H(I)=\sum_{j\in I}(q_{j^-j}-q_{jj^+})H(I\setminus j),
                                                               \tag{1}
$$
with cyclic neighbors in $I$. Write $H_m=H(0,\ldots,m)$ **only
in this note**. It is the interval polynomial of
[the full grid](../eighteenth/moment.md), scaled as specified below.
Here $m\ge2$ and $c$ is the number of sign changes around the cycle,
including the closing edge.

Choose a periodic sign pattern: just the indices congruent to $1$
modulo 3 are negative for $m\equiv0,2$, and just those congruent to
$2$ are negative for $m\equiv1$. The outermost indices have the same
sign. Set $r=\lfloor m/3\rfloor$ and
$T_r=(-6)^{r-1}(2r-1)!!$ when $r\ge1$.

**Theorem.** For $m\ge3$ the series starts at degree $c/2$ with
$$
 \boxed{
 \begin{array}{c|c|r}
 m & c/2 & [\tau^{c/2}]H_m\\ \hline
 3r   &r   &(m+1)T_r\\
 3r+1 &r   &-2(m+1)T_r\\
 3r+2 &r+1 &2(1-m^2)T_r
 \end{array}}                                                  \tag{2}
$$
For $m=2$ this degree is 1 and the coefficient is 2.
These are coefficients on a **different** branch. They must not be
identified with the sought $L_m$ on the unflipped branch.

For example $m=3,\ldots,11$ give
$4,-10,-48,-126,288,2268,5400,-11880,-129600$.
We prove (2) by turning cyclic deletion into a trace derivative.
The table refers to $\tau$, not $1/(4u)$.

## 2. From cyclic deletion to a trace

Here all matrices may first be taken on a finite interval of indices,
with independent entries in $U$. Let $Q(U)_{ij}=q_{ij}U_{ij}$,
$S=Q^2-Q$ as maps and, with a new time $t$, solve
$$
       \dot U=[Q(U),U],\qquad \mathcal H(U)=\tfrac12
                                    \operatorname{tr} U S(U).
$$
Time derivatives at zero are purely algebraic. The modified seed
$q^2-q$ gives the same answer as $q^2$ for $m\ge2$, since the
linear seed gives zero on every triangle.

The gradient uses $\operatorname{tr}(C\,dU)$. If it is $C$,
the gradient after one differentiation along the flow is
$$
           D_Q C-Q([C,U])+[C,Q(U)],                            \tag{3}
$$
where $D_Q$ differentiates along the vector field. Indeed the Hessian
is symmetric and $Q$ is self-adjoint for the trace pairing.
Applying (3) to $S(U)$ shows inductively that entry $ab$ of the
gradient of $\mathcal H^{(m-1)}$ is a sum over length-$m$ paths from
$a$ to $b$, weighted by (1). Each internal insertion comes from
$D_Q$ and the last two terms of (3) give the two endpoint deletions.
Thus, at a unit forward shift, differentiation of the trace
with respect to the reverse edge $(a+m,a)$ gives the cyclic
polynomial on the consecutive list starting at $a$.
This argument uses the actual bracket recurrence at every step.

Call blocks preserving the sign even and the others odd. Write
$U=A+\tau^{-1/2}B$ with $A$ even and $B$ odd, and use
$I=\operatorname{diag}(i)$, $\delta M=[M,I]$, so
$(\delta M)_{ij}=(j-i)M_{ij}$. Put 1 on all forward edges in
the appropriate unscaled $A,B$, and vary one reverse edge there.
Each term in the derivative just described acquires the factor
$\tau^{-c/2}$. On even edges $q=O(\tau^2)$ and on odd edges
$q=1-\tau(i+j)+O(\tau^2)$. Consequently the scaled flow is
regular in $\tau$; its constant system and the constant trace are
$$
       \dot A=\delta(B^2),\qquad \dot B=[B,A],\qquad
       \mathcal H_0=-\operatorname{tr} I B^2.                   \tag{4}
$$
For instance the leading commutator $[B,B]/\tau$ is zero and
$-[IB+BI,B]=[B^2,I]$. The derivative of $\mathcal H_0$ is
$-\operatorname{tr} I[B^2,A]=\operatorname{tr} A\,\delta(B^2)$.
Thus **after one time derivative** we may replace $\mathcal H_0$
by $\tfrac12\operatorname{tr} A^2$. In particular the wanted
coefficient is the initial variation of this latter trace at
time derivative $m-1$. The same scaling proves the lower bound
$c/2$ on the order for arbitrary signs.

## 3. Periodic reduction

Work now with signs $+,-,+$ repeated, indexed by residues $0,1,2$.
A period-three entry of displacement $l$ is encoded by a matrix
entry times $z^l$, from its starting residue to its ending residue.
Products compose, $\delta=z\,d/dz$, and the trace per period
is $[z^0]\operatorname{tr}$. At each fixed time degree the width
is finite. Varying an entry $z^{-m}$ in this algebra differentiates
with respect to one reverse edge per period. Its derivative of the
trace per period is exactly the result for **one** reverse edge:
in the closed walks through the varied edge, translate that edge
to its fixed representative. Conversely each walk so obtained has
a unique translate whose distinguished starting vertex for the
trace is in the chosen period. Equivalently, use a finite string
of periods in (4), divide by their number and let that number go
to infinity. For fixed $m$ only a bounded number of endpoints are
lost. In this argument the nonperiodic $I$ has already disappeared.

Order the two plus indices as $(0,2)$ and place the minus index last.
Use the initial shift. In (4) write
$$
 A_{\rm full}=\begin{pmatrix}A&0\\0&0\end{pmatrix},\qquad
 B=\begin{pmatrix}0&b\\ c&0\end{pmatrix},\qquad
 A(0)=zE_{21},\quad b(0)=z e_1,\quad c(0)=z e_2^{\top}.
$$
Here $c$ now denotes a row. Only traceless variations of $A(0)$
are needed. The scalar $cb$ is conserved and zero, so the lower
diagonal block stays zero. The $2$ by $2$ block is traceless, and
$$
        \dot A=\delta(bc),\qquad
        \dot b=-A b,\qquad \dot c=cA.                           \tag{5}
$$
The trace density is $E=\tfrac12\operatorname{tr} A^2$; $A^2=E\,1$.
The required variations of $A(0)$, in the three rows of (2), are
$$
   z^{-m}\tfrac12(E_{11}-E_{22}),\qquad
   z^{-m}E_{12},\qquad z^{-m}E_{21}.                             \tag{6}
$$
Indeed the starting residues in the three cases are $0,2,0$.
The middle one, starting at 2, has its unique negative class at
relative position 2. In the first case the two diagonal derivatives
are opposite. To check this without a symmetry assumption, varying
the plus block by a scalar Laurent multiple of the identity changes
$b,c$ by opposite scalar exponential factors, keeps $bc$ fixed and
adds the same scalar to $A$. Thus its first variation of $E$ is zero
at a traceless input. So the half-difference is the first diagonal
derivative.

## 4. A scalar equation and its linearization

Define
$$
       K=c A b,\qquad D=c\,\delta b,\qquad U=E+D.
$$
The letter $U$ from now on is scalar. Since $cb=0$,
$\dot K=c\,\delta(bc)b=0$ and
$$
       \ddot b=U b,\qquad \ddot c=U c,\qquad
       \dot D=-c(\delta A)b,\qquad
       \dot E=\delta K+\dot D.
$$
Here $D(0)=0$, even for (6). Hence
$$
       U=E_0+t\delta K+2D,\qquad E=(U+E_0+t\delta K)/2.
$$
Three differentiations give
$D'''=4U\dot D+2\dot U D+2K\delta U$:
use $D''=2UD+2\dot c\,\delta\dot b$ and $\dot c\,b=K$.
Eliminating $D$ yields
$$
 U'''=6U\dot U-4U\delta K-2\dot U(E_0+t\delta K)+4K\delta U .
                                                                  \tag{7}
$$
At the unperturbed shift $K=z^3$, $E_0=0$ and
$U(0)=0,\ \dot U(0)=K,\ U''(0)=0$. Thus $U=tK$ by (7) and
uniqueness of the formal time series. In particular each entry of
$b,c$ at this base solution obeys the Airy equation in scaled time.

Write $V$ for the first variation of $U$, $e$ for that of $E_0$ and
$\kappa$ for that of $K$. The coefficient of $\dot V$ in (7)
vanishes at this solution. With $K=z^3$ the exact linearization is
$$
     V'''=K(4\delta-6)V-2Ke+ t K (12-6\delta)\kappa .             \tag{8}
$$
All entries in the following table are obtained from (6),
$E_0=\tfrac12\operatorname{tr} A(0)^2$, $K=c(0)A(0)b(0)$,
$\dot U(0)=\delta K-2c(0)(\delta A(0))b(0)$ and
$U''(0)=4\dot c(0)\,\delta\dot b(0)$:
$$
\begin{array}{c|cccc}
 m\bmod3&e=V(0)&\kappa&\dot V(0)&V''(0)\\ \hline
 0&0&0&0&2(m+1)z^{3-m}\\
 1&z^{1-m}&0&0&0\\
 2&0&z^{2-m}&(m+2)z^{2-m}&0 .
\end{array}
$$
Thus the starting variations in time derivatives $2,3,4$ in the
respective cases are
$$
  2(m+1)z^{3-m},\qquad -4(m+1)z^{4-m},\qquad
  4(1-m^2)z^{5-m}.
$$
Each later step of three derivatives applies $z^3(4\delta-6)$.
By derivative $m-1$ the exponent has reached zero. The product of
the multipliers on the initial exponents $-3(r-1),\ldots,-3$ is
$(-6)^{r-1}(2r-1)!!$. Taking half for $E$ gives (2).
At $m=2$ take the first derivative of
$(V+e+t\delta\kappa)/2$ directly. This finishes the proof.

The Airy equation here is a formal auxiliary equation derived from
the periodic choice of signs. It is not an assertion that the
finite spin Hamiltonian itself is an Airy operator.
