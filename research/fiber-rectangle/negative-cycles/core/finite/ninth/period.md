# From the real period to a binomial sum modulo a prime

Original idea by Yuta Shibahara. Research developed jointly with AI.

## 1. The period being computed

Take the auxiliary [Hamiltonian](trajectory.md) at fixed parameter $u_0>0$. Use $a=u_0r,\ b=u_0v$ and write $\tau$ for time in this frozen system. Then
$$
 \frac{da}{d\tau}=b,\qquad
 \frac{db}{d\tau}=2a(1-a),\qquad
 \frac{b^2}{2}-a^2+\frac23a^3=h .
$$
At $-1/3<h<0$ the well around $a=1$ has a periodic orbit. Let $T$ be its full period, set $A=1+6h$ and $z=(1+A)/2=1+3h$. These are scaled energies. The path of the nonautonomous system and the motion on a frozen cubic are different.

Put $y=a-1$ and $q=y\sqrt{1+2y/3}$ on the branch $y>-1$. Then the potential is $-1/3+q^2$. Writing $d=\sqrt{z/3}$, the two legs of the orbit give
$$
 T=\sqrt2\int_{-d}^d\frac{y'(q)\,dq}{\sqrt{d^2-q^2}}.
$$
The substitution $q=d\sin\theta$ shows real analyticity throughout $0<z<1$. Lagrange inversion gives
$[q^{2n}] y'(q)=\binom{-n-1/2}{2n}(2/3)^{2n}$.
The even sine moments divided by $\pi$ are $\binom{2n}n/4^n$. Consequently
$$
 F(z)=\frac{T}{\pi\sqrt2}=\sum_{n\ge0}
 \frac{\binom{6n}{3n}\binom{3n}{n}}{432^n}z^n
 ={}_2F_1(1/6,5/6;1;z).
 \tag{1}
$$
The coefficient in the integral is $\binom{-n-1/2}{2n}\binom{2n}n/27^n$. Its ratio to the preceding coefficient at $n\ge1$ is $(n-5/6)(n-1/6)/n^2$. This proves (1) near zero and then on the whole interval by analytic continuation along the real line.

## 2. Square lattice and the number 1728

At $z=1/2$ the variable $Z=2a-1$ makes the turning points $0,\sqrt3$ and $6b^2=3Z-Z^3$. Direct integration yields
$$
 T_*=\sqrt6\int_0^{\sqrt3}\frac{dZ}{\sqrt{3Z-Z^3}}
 =\frac{\sqrt6}{2\,3^{1/4}}B(1/4,1/2)
 =\boxed{\frac{3^{1/4}\Gamma(1/4)^2}{2\sqrt\pi}}.
 \tag{2}
$$
The beta integral uses $Z^2/3$ and the last equality uses the gamma reflection formula. A rational enclosure in [period.txt](period.txt) gives $T_*=4.88019900173922805144551420798658\ldots$. In [period.py](period.py) the positive terms of $F(1/2)$ decrease by a ratio below $1/2$, so twice the first omitted term bounds the tail. The bounds for $\pi$ use the alternating arctangent series in Machin's identity, and those for $\sqrt2$ use the integer square root.

For $0\le z\le1/2$ the elliptic invariant $j=1728/(4z(1-z))$ gives
$$
 \boxed{ F(z)^2=\sum_{n\ge0}\frac{(6n)!}{(3n)!(n!)^3}\frac1{j^n}. }
 \tag{3}
$$
Indeed $F(z)={}_2F_1(1/12,5/12;1;4z(1-z))$ on this branch. Substitution into $z(1-z)F''+(1-2z)F'-5F/36=0$ and the value 1 at zero prove the transformation. [Clausen's formula, DLMF 16.12.2](https://dlmf.nist.gov/16.12#E2) squares the transformed function. The resulting upper parameters are $1/6,5/6,1/2$, the lower ones are $1,1$, and consecutive ratios give (3). At $z=1/2$ take the monotone limit. For $z>1/2$ the series in (3) instead returns $F(1-z)^2$. The invariant alone loses this choice of period.

At the square lattice we obtain
$$
 \sum_{n\ge0}\frac{(6n)!}{(3n)!(n!)^3\,1728^n}
 =\frac{\sqrt3\,\Gamma(1/4)^4}{8\pi^3}.
$$
The normalization of $j$ and the branch point of the quadratic transformation account for the number 1728 here. The integer $L_3$ has a separate derivation in [the grid calculation](grid.md).

## 3. Two arithmetic tests with different inputs

Let $p\ge5$ be prime, $m=(p-1)/2$, $\ell=\lfloor p/6\rfloor$. Denote by $F_p$ the truncation of (1) through $n=p-1$. Modulo $p$ its terms above $\ell$ vanish, by the ratio formula. Since the two upper parameters reduce to $-\ell,\ell+1$ in some order,
$$
 F_p(z)\equiv P_\ell(1-2z)=P_\ell(-A)\pmod p,\qquad
 \mathfrak h_p(h)\equiv(-2)^m F_p(z)\pmod p .
$$
Here $P_\ell$ is the Legendre polynomial, and $\mathfrak h_p$ is the Hasse invariant of the very cubic in Section 1, proved by coefficient extraction in [the polynomial first integral](curvature.md). At $z=1/2$ it vanishes precisely for $p\equiv3\bmod4$. For a nonsingular fiber the same quantity modulo $p$ is the Frobenius trace in these coordinates. See also [Z.-H. Sun, Legendre polynomials and supercongruences](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/159/2/82338/legendre-polynomials-and-supercongruences).

At this level $F_p(1/2)=\sum_{n<p}\binom{6n}{3n}\binom{3n}n/864^n$. [Z.-W. Sun, Corollary 1.3](https://arxiv.org/pdf/1011.6676#page=7) gives two stronger congruences for the full truncation:
$$
 F_p(1/2)\equiv0\pmod{p^2}\quad(p\equiv3\bmod4),\qquad
 (z\partial_z F_p)(1/2)\equiv0\pmod{p^2}\quad(p\equiv1\bmod4).
$$
These congruences are established results. The truncation length matters at the second digit.

[The calculation](period.py) checks both alternatives on all 1,227 primes in the [original data](../eighth/README.md), checks the Hasse formula against direct point counts, and compares with the extra-residue count $E_p$. The two groups give 82 good primes among 609 split primes, and 69 among 618 inert primes. At $p=7$ and $23$ the CM trace is zero in both cases, but $E_7=1$ and $E_{23}=0$. At $5$ and $193$ both primes split, but only 193 is good. Thus split versus inert cannot determine goodness. This finite comparison makes no assertion about statistical independence.

## 4. A scaling test for the value of the third coefficient

Multiply the nonlinear part $W^2W'-2xW(WW')'$ of the original equation by $1/\kappa$ with $\kappa>0$. The resulting solution is $W_\kappa(x)=\kappa W(x/\kappa)$. Set $u=(1-W_\kappa W_\kappa'/\kappa)/r$. The corresponding Newton equation is $r''=2\kappa r(1-ur)$, as one can also see from $r_\kappa(u)=\sqrt\kappa\,r_1(\sqrt\kappa u)$. At fixed $u$ the energy curve after scaling $b=uv/\sqrt\kappa,\ h=u^2H_\kappa/\kappa$ is unchanged. Its midpoint still gives $j=1728$.

Retain the original triangular seed and operator as functions of the substituted series. The [three-coefficient identity](grid.md) instead gives
$$
 L_3(\kappa)=16(900/\kappa^2-984/\kappa+192).
$$
For example $\kappa=1/2$ gives $29184$. This is a deformation test of the two constructions. It shows that the existence of the square-lattice fiber alone cannot explain the value of the bracket. No deformation of the original spin model is assumed.
