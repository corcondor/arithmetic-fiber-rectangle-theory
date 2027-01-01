# The outer differential identity

**Yuta Shibahara (corcondor) × AI**, 1 January 2027. Unrefereed.

At the lower end of [the partial fraction formula](left.md) an
invariant subspace kills the residues. At the upper end the following
change of seed exposes a factor $m+1$. It will be used in
[the odd-depth calculation](odd.md). We keep $D=x\partial_x$ and
$T_m(y)$ from the first note. Within this note $b$ denotes $v/c$
and **not** $2m-\Lambda(m)$.

## 1. An identity with an explicit error term

Use the outer coordinate
$$
 u=W,\quad y=1-u a(u),\quad x=u y,\quad
 c=y/u,\quad t=u c^2=1/K,\quad b=v/c,\quad\delta=t\partial_t.
$$
The same $t$ occurs in [the radius calculation](radius.md).
For integers $m\ge1,\ i\ge1$, put
$$
 r=2m-i-\Lambda(m),\qquad
 Z=u^{-m}y^{m-i}G e^J=t^{-i}c^{m+i}G e^J.
$$
Then
$$
 \boxed{\displaystyle
 B_i^+(m)=(-1)^{m+1}\frac{m+1}{2}
   [t^{i+1}]\,c^{m+i+1}G e^J(1+2\delta)b
      +r\,\mathcal E,\qquad 2\mathcal E\in\mathbb Z_2.}      \tag{1}
$$
Here $(1+2\delta)$ acts on $b$ alone. In particular the error
vanishes at an exact upper resonance.

**Proof.** All residues below use the determination at the outer
end. Write $\langle g\rangle=\operatorname{Res}_x g\,d\log x$,
meaning that the differential is expanded in the chosen coordinate
and its coefficient of $dt/t$ taken. There is no division by the
degree of $x$ in this notation. Let $A=Z/G$, $H=D\log y$ and set
$P=D-rH$, $P^*=D+rH$, so $-P$ is adjoint to $P^*$. The formula
for $J$ gives $(P+m)A=f(m)U A$. From the equation defining $G$,
$$
 (P+m)Z=f(-P)(K Z),\qquad
 A(1-2m(m+1)U)=Z+2(-P)(m+1-P)(K Z).
$$
By $B_i^+=[y^i](1-y^{-1})^{-m}T_m(y)$ and $y-1=-u a(u)$,
$$
 (-1)^{m+1} B_i^+
  =\langle C(Z+2(-P)(m+1-P)(K Z))\rangle .                    \tag{2}
$$
The sign includes $d\zeta=-dy$.

For $B=(W\partial_x)^3 W$ an explicit primitive gives
$$
 \beta=\frac{W^2 V'-V^2/2}{x}
       =K Dv+\frac{b v}{2},\qquad (D+1)\beta=B.
$$
Here $V=WW'=u v$, with $V'$ taken in $x$. Indeed
$\partial_x(W^2 V'-V^2/2)=V V'+W^2 V''$.
In (2) put $C_r=C+2(P^*+1)K P^* C$. The right side of (2)
equals $\langle C_r(Z+2P^2(KZ))\rangle$. To check this, expand
$C_r$, move $P^*+1$ onto the other factor and use
$(1-P)(Z+2P^2(KZ))=(m+1)Z$. Similarly
$$
 (m+1)\langle\beta Z\rangle
   =\langle (P^*+1)\beta \,(Z+2P^2(KZ))\rangle .
$$
At $r=0$ the seed identity says $C_0=B$. In general
$$
 C_r-(P^*+1)\beta
     =r\big(2H K D C+2(P^*+1)(K H C)-H\beta\big).
$$
Every factor on the right in parentheses is integral at the outer
end except possibly $\beta$, which costs at most one binary digit.
This proves the stated error bound, including $r=0$.

Finally $D=(2-3t b)\delta$, $D\log u=t b$ and $v=bc$.
Since $t=u c^2$,
$$
 \beta\,d\log x
   =t^{-1}\left(\delta v+\tfrac12 v\,\delta\log u\right)d\log t
   =\frac{c}{2t}(1+2\delta)b\,d\log t .
$$
This proves (1).

## 2. Details about outer expansions

Here and in the next section a Laurent series is called bounded
if its coefficient $p_j$ has $\nu(p_j)\ge w(j)$ with
$w(j)=\frac34\max(j,0)$. Such series form a ring. Use first a circle
with $\nu(u)=-\epsilon$, $0<\epsilon<3/4$ rational, so the series
converge and the coordinate $t=u c^2$ has leading monomial $u$.
In fact $c=u^{-1}-a(u)$ has leading constant 1 there.
All reciprocals of $c$ use this expansion. The inverse change
takes bounded series to bounded ones, as seen from
$$
 [t^j]p(u(t))=[u^j]\,p(u)c^{-2j}(1+2u c'/c).
$$
This identity follows by residues. Alternatively the inverse is
obtained by iterating $u=t/c(u)^2$ on the circle: the nonconstant
terms of $c$ have norm less than one there. The same reasoning
applies to $y=u c$. In particular the series $a,v,c,b,K$ are
bounded in $t$, as is $C/u$. Powers of $u$ and $y$ themselves
have the corresponding shifted bounds. All factors in (2)
are integral in ordinary coefficient norm: this also follows on
letting $\epsilon$ decrease to zero. The operator $D$ preserves
that integrality. For the formula with $e^J$ start with $\epsilon$
positive and sufficiently small, using the estimates of
[the one-end theorem](left.md). This requires no assertion of
convergence of $e^J$ at the boundary of the larger disk.
Integration by parts is valid since a total differential
has zero residue on the chosen annulus.

## 3. Reducing the moving series to a fixed one

Set $Q=2^a$ with $a\ge2$, $m=Qk-1$ with $k$ positive and odd,
$i=2Q-2$ and $N=i+1=2Q-1$. Put
$$
 G_*=G(-1),\qquad G_*=1-2(1+D)^2(KG_*).
$$
The following precision suffices:
$$
 [t^N]c^{m+i+1}\big(G e^J-G_*\big)(1+2\delta)b
            \ \in\ 2^{\lceil 3N/4+2\rceil}\mathbb Z_2 .       \tag{3}
$$
For $G-G_*$ the iteration gives both ordinary and scaled valuation
at least $a$, since $m$ and $-1$ coincide modulo $Q$.
For the scaled estimate $D$ costs $3/4$ and $K$ gains $3/4$.
Thus the term $2D^2(KG)$ still gains $1/4$ and the parameter
differences in the other terms retain all $a$ digits. This also
proves that $G,G_*$ are bounded.

For the exponential use the truncated weight
$w_N(j)=\frac34\min(N,\max(j,0))$. This function is subadditive.
We claim $\nu([y^l]J)\ge2+w_N(l)$. For $l\le0$ use (5) of
[the one-end theorem](left.md) and $\nu(f)=a+1$, which give
at least $a$ digits even after integration. The same bound holds
for the constant by summation. For $0<l\le N$ use $\nu(l)\le a$
and $\nu(H_l)\ge3l/4+3/2$ in the notation of that proof.
For $l=2Q$ the bound follows from
$\nu(H_{2Q})\ge3Q/2+2$. For $l\ge2Q+1$ use
$1+(3/4-1/(8Q))l>2+3N/4$ as in that proof. Exponentiating
preserves the bound for $e^J-1$ since $\nu(h!)\le h-1$.
It is also preserved on changing to $t$ since $y=t/c$
and $c^{-1}$ is bounded. Indeed the contribution of exponent
$l$ at exponent $j$ gains at least $w(j-l)$, and the sums
converge on the smaller circle. This proves (3).

Consequently the remaining calculation can be done in the scaled
ring at $Y=\rho^3 t$, $\rho^4=2$, **modulo four**, by extracting
one coefficient of $c^{m+i+1}G_*(1+2\delta)b$. Only the fixed
series, not the full moving exponential, is put in that ring.
