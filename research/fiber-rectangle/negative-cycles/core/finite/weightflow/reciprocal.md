# From the equal-weight coordinates to a series for the reciprocal of pi

**柴原勇太 (Yuta Shibahara, corcondor) × AI**, 2 January 2027 JST.
Shibahara asked about $L_3=1728$, the square lattice, the mean-field
return time and recovering arithmetic data. This note combines those
questions with the [moving measurement](moving.md). The analytic input
is classical. This is an unrefereed change of coefficients and an
independent check on normalization, with no claim of a new speed record.

## 1. Integer coefficients from the original Lie coordinates

Let $y=tF$ solve $y-y^2=t$ at zero. Put
$$
 x(t)=y(16t^2)/y(t),\quad
 H(x)=\frac2\pi K_{\rm par}(x),\qquad
 H(x(t))^2=\sum_{n\ge0}D_n t^n .
$$
From the integral period change of variables,
$H(x(t))=1+4tP(t)$ with $P(t)=\sum_{j\ge0}p_j(16)t^j$. Hence
$$
 D_0=1,\qquad D_n=8p_{n-1}+16\!\!\sum_{i+j=n-2}p_i p_j
 \qquad(n\ge1).
$$
By [the positive measure](period_law.md), $0<p_i\le16^i$. Thus
$$
 0<D_n\le16^{n-1}(n+7),\qquad
 D_n/8\equiv\mathbf 1_{\{n=1\ {\rm or}\ s_2(n)=2\}}\pmod2
       \quad(n\ge1),
$$
the last assertion by [the binary law](period_bits.md). The list begins
$1,8,80,1032,13616,188168,2644040$.

One can compute $D_0,\ldots,D_N$ using just the normalization
$F_0=F_1=1$ and the values $L_3,L_5,\ldots,L_{N+1}$ for $N\ge3$.
Use $F_2=L_3/576-1$. For $m\ge5$ evaluate the deletion formula at
$tF$ using the coefficients through $F_{m-3}$ only. Denote that
evaluation by $B_m$. By [the triangular identity](moving.md),
$$
 F_{m-2}=\frac{B_m-L_m}{12(3m-4)((m-1)!)^2(m+1)!/m}.
$$
In particular the numerator is divisible by the denominator.
The linear term in $F_{m-2}$ at this stage has a minus sign. The
period map from $F_1,\ldots,F_{N-1}$ is triangular integral. This gives
the claimed $D$'s. Ramanujan-type series with these coefficients
therefore apply to this exact lattice without changing the pair $(3,5)$
or specializing any free spin weight.

## 2. Evaluation at a sequence of algebraic points

Use [Legendre's identity](https://dlmf.nist.gov/19.7.E1) and
[the differentiation rules](https://dlmf.nist.gov/19.4), or the
Wronskian of $K_{\rm par}(x),K_{\rm par}(1-x)$. At $x=1/2$ they give
$$
 \frac14 \left.\frac{d}{dx}H(x)^2\right|_{1/2}=\frac1\pi.
$$
The symbol $x$ here is the square of the DLMF modulus. For dependent
variables $x_0=x$, put
$$
 s_j=\sqrt{1-x_j},\qquad x_{j+1}=\left(\frac{1-s_j}{1+s_j}\right)^2,
 \qquad A_r=\prod_{0\le j<r}\frac2{1+s_j}.
$$
By the [descending Landen transformation](https://dlmf.nist.gov/19.8.E12),
$H(x)=A_rH(x_r)$. Invert $x(t)$ at $x_r$ as follows:
$$
 16v(1-v)^2=x_r(1-x_r v),\qquad t_r=v(1-v),\qquad 0<v<1/8 .
$$
For $0<x_r\le1/2$ the left side minus the right side is strictly
increasing on $[0,1/8]$ and changes sign. At the root,
$v\le(1/2)/(16(7/8)^2)=2/49<1/16$. Thus $y(t_r)=v$ and
$y(16t_r^2)=x_r v$, on the desired branch in each case. In particular
$0<16t_r<1$. Write
$$
 J_r=\frac{16(1-v)(1-3v)+x_r^2}{(1-2v)(1-2x_r v)}
       =x'(t_r),\qquad
 a_r=\frac12 A_r A'_r,\qquad b_r=\frac{A_r^2 x_r'}{4J_r}.
$$
The primes on $A_r,x_r$ mean derivatives in the **initial** argument
$x$. In $J_r$ the prime refers to the explicitly named map $t\mapsto x(t)$.
All values are subsequently taken at $x=1/2$. Then
$$
 \boxed{\displaystyle
     \frac1\pi=\sum_{n\ge0}D_n\left(a_r+b_r\frac{n}{t_r}\right)t_r^n .}
$$
Indeed, differentiate $A_r^2\sum D_n t_r^n$ in $x$ at $1/2$.
The weights are nonnegative and $b_r>0$. At $r=0$, $a_0=0$.
All of these weights are algebraic without any period as input.

## 3. Certificate and interpretation

For $z=16t_r$, the remainder after $D_N$ is nonnegative and at most
$$
 a_r \frac{(N+8)z^{N+1}}{16(1-z)^2}
 +b_r \frac{2(N+1)(N+8)z^N}{(1-z)^3}.
$$
Apply the bound of §1 at $n=N+1+j$, using
$n\le(N+1)(j+1)$ and $n+7\le(N+8)(j+1)$, then sum the two geometric
derivatives. The code encloses all nonrational quantities in intervals
with integer endpoints in units of $2^{-1250}$. It solves the cubic at
both ends of the input interval by bisection, using monotonicity in
the parameter as well. For an independent interval use
$\pi=16\arctan(1/5)-4\arctan(1/239)$ with alternating bounds.

At $N=10$ the code starts with the eight Lie coordinates at
$3,5,6,\ldots,11$, obtains $D_0,\ldots,D_{10}$ by deletion, then
checks the enclosure. The numbers of common digits **after** the
decimal point for $r=1,2,3,4$ are respectively $13,42,103,223$.
At larger $N$ the script uses the Catalan coefficients directly and
caps the display at 319. See [program](reciprocal.py) and
[transcript](reciprocal.txt).

As $r$ grows the Landen steps themselves supply increasing precision:
$x_{j+1}=x_j^2/(1+s_j)^4$. In fact the term with $D_0$ alone tends
to $1/\pi$ by the same derivative formula. To see this, $x_j\to0$
and $x_j'\to0$ by the differentiated recurrence, while $A_j$ remains
bounded by $H(1/2)$, and $J_j\to16$. This explains why four steps
can be used with so few Lie coordinates. The digits measure the accuracy
of the combined identity, **not** information stored exclusively in
those integers. Neither individual $L_m\ne0$ nor an improvement to an
irrationality exponent follows from the series.
