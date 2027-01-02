# Recovering the second 7-adic digit on eight nonunit classes

Research question and direction by Yuta Shibahara (corcondor). The proof and finite algebra checks were developed with ChatGPT. Unrefereed. This result concerns the original integer values $L_m$ with no deformation. It uses the same normalization as the [first-digit argument](../kernel/layers/README.md).

## 1. Statement

Put $v=\nu_7$ and

$$
T_m=\frac{L_m}{4^{m-1}(m-1)!(m+1)},\qquad m=t+7^h k,\qquad h\ge4.
$$

The following theorem requires no bound on the order of the bracket. One part requires the multiplier to be shorter than the trailing string of zero digits of $m-t$.

**Theorem.** First, $T_{7^h}\equiv7\pmod{49}$. Next choose any listed value of $e$ with its corresponding $t,a$, with $k=e+7^a j$, $j\ge0$.

$$
\begin{array}{cccc}
t & a & e & T_{t+7^he}/7\bmod 7\ \text{(in order)}\\ \hline
0 & 2 & 29,37,38,39,43 & 4,1,2,1,1\\
-1 & 1 & 4,5,6 & 4,5,1
\end{array}
$$

1. On all eight classes, $T_m$ is divisible by 7 for **every** $j\ge0$. The last column gives the exact first nonzero digit for $j=0$.
2. On **each** of these classes, for every positive integer $n$ there exists a single $n< j\le20n$ for which $v(T_m)=1$ **simultaneously for all** $h\ge4$ satisfying $e+7^a j<7^h$.

Whenever $v(T_m)=1$, this gives the exact formula

$$
v(L_m)=v((m-1)!)+v(m+1)+1<\infty.
$$

The fixed first digit in part 1 therefore conceals infinitely many nonzero values. The statement does not exclude zeros when the second digit also vanishes.

[Certificate](seven.py) and [output](seven.txt). Run **python3 -B seven.py** with python-flint 0.9.0 and assertions enabled. The computation consists of a fixed number of pullback coefficients and rational function identities, with no scan of the $L_m$.

## 2. A uniform second-digit formula

Write $E=x\partial_x$, $D=z\partial_z$, $f(m)=2m^2(m+1)$,

$$
X=-\frac{2z(z-3)^5(z+1)}{3(z-1)^3(z+2)^4},\qquad
\mathcal B=(1,-1,2,-2,3),\qquad \ell_b=1-z/b.
$$

Use $W,V,K,\beta,U(m),G(m)=U(m)/K$ from the first-digit argument. To specify these series, $W=x+W^2W'-2xW(WW')'$, $V=WW'$, $K=W^3/x^2$, $\beta=(W^2V'-V^2/2)/x$ and

$$
U=KG,\qquad G=1-2\big((3m^2+2m)-(3m+1)\Theta+\Theta^2\big)U,
\qquad \Theta=E+f(m)U.
$$

Inside $\Theta$ the last term acts by multiplication. Use brackets with subscript $X$ for substitution $x=X(z)$. Define

$$
J_X=DX/X,\quad \theta_m=J_X [U(m)]_X,\quad
\Phi_t=J_X X^{-t}[\beta G(t)]_X,\quad
c_b(m)=-\operatorname{Res}_{z=b}\theta_m\,dz/z .
$$

Here $c_b(m)$ denotes the limit of the residues of the rational representatives at each precision, exactly as in the first-digit proof. A pole in the same residue disk can be moved to its fixed lift by a geometric expansion, preserving the total residue. Let $\widehat b$ denote the Teichmüller lift, so $\widehat b^7=\widehat b$ and $\widehat b\equiv b^7\bmod49$. The table below gives residues and the weights of a second rational function, in the order $\mathcal B$.

$$
\begin{array}{ccc}
t & c_b(t)\bmod49 & \eta_b(t)\bmod49\\ \hline
0 & 11,29,0,47,11 & 0,27,0,3,19\\
-1 & 23,24,0,36,15 & 24,0,0,46,28
\end{array}
$$

Set

$$
\psi_t=\sum_{b\in\mathcal B}\eta_b(t)\frac{z}{\widehat b-z},\qquad
F_m=X\prod_{b\in\mathcal B}\ell_b^{f(m)c_b(m)/(m-t)} .
$$

Exponents in $\mathbb Z_7$ denote integral binomial series at zero. For every $k\ge1$, with **no restriction on the length of $k$**, we have

$$
\boxed{T_{t+7^h k}\equiv\operatorname{CT}_z\psi_t F_m^{-7k}\pmod{49}.} \tag{1}
$$

**Proof.** Denote coefficient selection by $\mathcal C(\sum a_i z^i)=\sum a_{7i}z^i$, also on Laurent series with a finite negative part. First we verify

$$
\mathcal C^s\theta_t=\sum_b c_b(t)z/(\widehat b-z),\qquad
\mathcal C^s\Phi_t=\psi_t\pmod{49}\qquad(s\ge3).
$$

Here equality of the first expression is also understood modulo 49. By Sections 2–3 of the first-digit proof, rational representatives have poles only at $\mathcal B$, the two roots of $z^2-2z-2$, and infinity. Both series are regular at zero and have constant term zero. At digit zero the formulas for $U_0$ and $w_0$ there give pole orders at most 13. More explicitly, up to scalar the reduced denominators of $\theta_t$ for $t=0,-1$ are

$$
(z-3)^{10}(z-1)(z+1)^8(z+2)^5,\qquad
(z-3)(z-1)^{11}(z+1)^2(z+2)^4,
$$

and those of $\Phi_t$ are

$$
(z-3)^{13}(z+1)^7(z+2)^4(z^2-2z-2)^2,\qquad
(z-1)^{12}(z+2)^7(z^2-2z-2)^2.
$$

All four are proper fractions at this digit. For the next digit the bounds of that proof give height at most $180+69=249$ for both series. Indeed at digit $i=0,1$ the baseline heights after charging $180i$ are at most $3,10$ for $W,U$, with losses $5,10$ for $\partial_x,E$ plus the digit charge if the differentiation coefficient has positive digit. Thus $\beta$ costs at most $27$, $G(t)$ at most $30$ since $f(t)=0$, and $z X' X^{-1-t}$ at most $12$. Constants or the use of common denominators preserve these bounds. The pullbacks are regular at zero, so any apparent pole there cancels.

Take partial fractions in the unramified extension splitting the quadratic. Distinct reduced poles have unit differences. Shifting the simple locations to their Teichmüller lifts modulo 49 raises the order at the second digit by at most one from the first-digit terms. The multiplicative Teichmüller representatives of the two quadratic roots are interchanged by seventh powering. For a pole term $(1-z/u)^{-r}$ the coefficient at $343i$, $i\ge1$, is

$$
u^{-343i}\binom{343i+r-1}{r-1}.
$$

The binomial is $1\bmod49$ for $r\le13$ and $1\bmod7$ for $r\le249$, by its product expansion. The polynomial part gives no positive coefficient. Therefore $\mathcal C^3$ has an image given by at most seven terms $z/(u-z)$ with distinct reduced poles. The first seven positive coefficients determine the weights by a Vandermonde matrix with unit determinant. The function **check_pullbacks** checks these seven coefficients for each series against the displayed weights with zero weights at both quadratic roots. In $\theta_t$ the weights at the split poles are indeed the negatives of the residues, since $(1-z/u)^{-r}dz/z$ has residue $-1$ at $u$. The resulting split partial fractions are fixed by $\mathcal C$. This proves the assertions for every $s\ge3$.

The exponential representation and the integral bound in Section 5 of the first-digit proof give

$$
T_m=\operatorname{CT}_z J_X X^{-t}[\beta G(m)]_X
F_m^{-7^h k}\exp(f(m)R_m),\qquad R_m\in7^{-1}z\mathbb Z_7[[z]].
$$

In this equation $R_m$ denotes only the remainder of the primitive. We have $G(m)\equiv G(t)\bmod49$ by polynomial dependence, and $\exp(f(m)R_m)\equiv1\bmod49$ since $v(f(m))\ge4$. Any integral Laurent series $A$ satisfies $A(z)^{7^h}\equiv A(z^{7^{h-1}})^7\bmod49$, by seventh powering a congruence modulo 7. Apply this to $F_m^{-k}$ and then apply $\mathcal C^{h-1}$ to $\Phi_t$. This proves (1). At $t=0,k=1$, $F_m/X$ is a $7^h$-th power of an integral series with constant one, so through degree 7 its inverse seventh power is $1\bmod49$. The last check of the certificate gives $\operatorname{CT}\psi_0 X^{-7}=7\bmod49$.

## 3. Dividing after the first digit vanishes

For each line of the first table let $r=7^a$. Use the rational function

$$
F_0^\circ=(-81/8)\,z\prod_b\ell_b^{d_b},\qquad
(d_b)_{b\in\mathcal B}=
\begin{cases}
(-3,1,0,-4,5)&t=0,\\
(-6,0,0,19,-14)&t=-1 .
\end{cases}
$$

Thus $F_0^\circ=X$ when $t=0$. In this section abbreviate $F_0^\circ$ to $F_0$, including when $t=-1$. For each $m$ in the theorem,

$$
F_m=F_0 V_m^{7r}
$$

with $V_m$ an integral product of powers of $\ell_b$ having constant one. Indeed for $t=0$ the extra exponents are divisible by $7^h$. For $t=-1$, $2m^2 c_b(m)\equiv2c_b(-1)\bmod7^h$ by the congruence property of the residues. Adding the exponents of $X$ and reducing modulo 49 gives precisely the second row.

Define rational functions, reducing modulo 49 before the indicated division by 7, by

$$
S=\mathcal C^a(\psi_t F_0^{-7e}),\qquad
H=(F_0(z)^7/F_0(z^7)-1)/7,\qquad
J=DF_0/F_0 .
$$

The function **descend** verifies $\mathcal C S\equiv0\bmod7$ for all eight choices. After this division use the following quantities over $\mathbb F_7$:

$$
A=\mathcal C S/7,\quad B=\mathcal C(S H),\qquad
R=\frac{A-D(B/J)}{J}.
$$

The certificate uses exact rational operations. For a denominator with exponents $d_i$ in $z,\ell_b$, take $Q$ with exponents $\lceil d_i/7\rceil$ and write the fraction as $P/Q^7$. Since $Q^7\equiv Q(z^7)\bmod7$, one has

$$
\mathcal C(P/Q^7)\equiv
\mathcal C\big(P(2Q(z^7)-Q^7)\big)/Q^2\pmod{49}.
$$

The denominator is normalized to have a nonzero reduction. Division of the numerator by 7 is valid when every coefficient is divisible by 7. For $H\bmod7$ one adds the individual errors of the constant and each $\ell_b$, multiplied by their exponents, since products of two such errors disappear.

**Coefficient formula.** Let $Z_m$ be the inverse series of $F_m$ in characteristic 7. Then

$$
\boxed{\displaystyle T_m\equiv0\pmod7,\qquad
\frac{T_m}{7}\equiv[x^j]V_m(Z_m)^{-7e}R(Z_m)\pmod7.} \tag{2}
$$

To prove this, in (1) separate $F_m^{-7e}F_m^{-7rj}$. We have modulo 49

$$
F_m^{-7e}\equiv F_0^{-7e}V_m(z^{7r})^{-7e},\qquad
F_m^{-7rj}\equiv F_m(z^r)^{-7j}.
$$

Applying $\mathcal C^a$ gives the constant term of $S V_m(z^7)^{-7e}F_m(z)^{-7j}$. The quotient $F_m(z)^7/F_m(z^7)$ equals $1+7H$ modulo 49 because the corresponding quotient for $V_m$ is raised to the $7r$-th power. A last application of $\mathcal C$ now gives

$$
T_m\equiv\operatorname{CT} V_m^{-7e}(\mathcal C S-7jB)F_m^{-j}\pmod{49}.
$$

Hence divisibility holds. After division by 7, $D V_m^{-7e}=0$ and $DF_m/F_m=J$ in characteristic 7. Taking the constant term of $D(V_m^{-7e}(B/J)F_m^{-j})$ replaces $jB$ by $D(B/J)$. The change of variables $x=F_m(z)$ gives (2) by formal residue substitution, which may also be performed on integral lifts before reduction. No poles at the origin remain in $R$, as checked by the certificate.

When $k<7^h$, the series on the right of (2) can be made independent of $m$. Set $F=X$ if $t=0$, and $F=X\prod_b\ell_b^{2c_b(-1)}$ if $t=-1$. Write $F=F_0 V_*^{7r}$ using the exponents divided by $7r$ as above, and $Z=F^{-1}$ for compositional inverse. Then $F_m/F$ is a $7^h$-th power and $V_m/V_*$ is a $7^{h-a-1}$-th power of units with constant one. Modulo 7 their effects on $Z_m$ and $V_m^{-7e}$ therefore start beyond degree $j<7^{h-a}$. This proves

$$
\frac{T_m}{7}\equiv [x^j]Y(x),\qquad Y=V_*(Z)^{-7e}R(Z)
\quad (e+7^a j<7^h).
\tag{3}
$$

In particular $Y(0)=R(0)$ gives the last column of the table.

## 4. Why no class has arbitrarily large multiplicative gaps

Fix $n\ge1$. Suppose $Y$ in (3) has no nonzero coefficient at any $n< j\le20n$, and let $P$ denote its truncation at $n$. We have $Y-P=O(x^{20n+1})$.

If $t=0$, then $V_*=1$ and $R(z)-P(X(z))$ has order at least $20n+1$ at zero. Its numerator after clearing denominators has degree at most $13+7n$, since the rational degree of $R$ is at most 13 by the certificate. This is impossible. Indeed $R$ has a pole at $z=2$ and $X$ is regular there. This argument gives the bound $7n+13$ on the first nonzero index after $n$ on this side.

For $t=-1$ the exponents $c_b(-1)$ need not be rational. Use the logarithmic derivative to remove the unknown seventh power. Write $\mathcal E=x\,d/dx$ and set

$$
M=\frac{DR}{JR},\qquad N=\frac{DM}{J}.
$$

Then $\mathcal E Y/Y=M(Z)$ and $\mathcal E(\mathcal E Y/Y)=N(Z)$. For $e=4,5,6$ the pairs of rational degrees $(l,s)=(\deg M,\deg N)$ are respectively $(4,8),(4,8),(5,10)$. Both functions are regular at zero. The two numerators in reduced fractions have greatest common divisor $z$, the numerator of $M$ has degree $l$ and $M'(0)\ne0$. These are the last rational checks of the certificate. In particular $M,N$ together vanish on the projective line only at zero.

Here is a justification that $M,N$ generate the rational function field over $\mathbb F_7$. Write $M=A_1/B_1$, $N=A_2/B_2$ in reduced form. The polynomials in $u$

$$
A_1(u)-M(z) B_1(u),\qquad A_2(u)-N(z) B_2(u)
$$

have greatest common divisor of degree one over $\mathbb F_7(z)$. Indeed the first has leading coefficient a unit at $z=0$ and can be made monic there. Multiplication by the second in the quotient by the first is a matrix over the local ring at zero. After setting $z=0$ its kernel has dimension one, by the numerator gcd. Its generic kernel dimension is at most one and is at least one since $u=z$ is a common root. The monic gcd computed over the subfield $\mathbb F_7(M,N)$ is unchanged on extending scalars, so is $u-z$. Thus $z$ itself belongs to that subfield.

Now the resultant in $u$ of $A_1(u)-vB_1(u)$ and $A_2(u)-wB_2(u)$ is a nonzero polynomial of bidegree at most $(s,l)$ in $(v,w)$. It is nonzero because for generic $v$ there are finitely many possible $u$ and hence only finitely many $w$. It vanishes at $(M(Z),N(Z))$. Set

$$
v=\mathcal E P/P,\qquad w=\mathcal E v.
$$

Since $P(0)=Y(0)\ne0$ these rational functions agree with $M(Z),N(Z)$ through degree $20n$. Their denominators can be taken as $P,P^2$ with numerators of degrees at most $n,2n$. Clearing denominators in the resultant therefore gives a polynomial of degree at most $(s+2l)n\le20n$ with a zero of order at least $20n+1$. It vanishes identically.

We have $v'(0)\ne0$ since $M'(0)\ne0$ and $Z'(0)\ne0$. Hence $v$ is nonconstant and the first polynomial in the resultant has full degree over $\mathbb F_7(x)$. There is a common root $u$ in its algebraic closure. Coprimality of each numerator with its own denominator gives $M(u)=v$, $N(u)=w$. Since $u$ is nonconstant, the rational reconstruction of $z$ from $M,N$ applies to $u$, so $u$ is a rational function of $x$. Differentiate $M(u)=v$ to get

$$
M'(u)\mathcal E u=w=N(u)=u M'(u)/J(u),\qquad
\mathcal E u=\frac{u(1-u)(u+2)}{2(1+u)}.
$$

Here $M'(u)\ne0$ and $J(z)=2(1+z)/((1-z)(z+2))$ by the listed exponents. This is impossible. A nonconstant rational function on the projective line takes the value $-1$ over the algebraic closure. At that point the right side has a pole, whereas the left side is regular, even at infinity because $\mathcal E=-y\,d/dy$ for $y=1/x$. This contradiction proves the gap bound and hence part 2 of the theorem.

The proof gives families within the nonunit part of both exceptional series. Higher vanishing digits can occur, and the argument does not force a finite valuation for every multiplier.

