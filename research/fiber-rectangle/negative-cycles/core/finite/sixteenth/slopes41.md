# Two 41-adic branches at the original equation and their full local Newton polygons

Original idea by Yuta Shibahara (corcondor). Research developed jointly with AI. 31 December 2026. Unrefereed.

The [two candidate rows](../fourteenth/branch41.md) in ordinary residues at 41 each admit a joint analytic deformation in the index and the nonlinear coefficient. Their zero sets have the same first slope and different next digits. The other roots reducing to the original equation have an explicit distribution determined by the base-41 digits of the quotient of the index.

## 1. Results

Write $p=41$, $\nu=\nu_p$ with $\nu(p)=1$ and $\nu(0)=+\infty$, $m=r+pa$ with $1\le r\le39$, $a\ge0$. We count roots of $L_m(t)$ in an algebraic closure of $\mathbb Q_p$, with multiplicity. Here $t$ multiplies the nonlinear term of the ODE as in [the polynomial pencil](../fifteenth/pencils.md). The original integer is $L_m=L_m(1)$.

**Theorem.** In the open disc $\nu(t-1)>0$ there are no roots unless $r=22,38$. For either exceptional row there are precisely $a$ roots in this disc. Write $a=e+2T$ with $e=0,1$.

* For $e=0$ all $a$ roots satisfy $1/2\le \nu(t-1)\le21/40$.
* For $e=1$ exactly $a-1$ roots satisfy those bounds. The remaining root is simple and lies in $1+p\mathbb Z_p$. It is $1+pV$ with $T=\tau_r(V)$, where $\tau_r$ is a bijective isometry of $\mathbb Z_p$ with analytic inverse. Coefficientwise modulo $p^2$,

$$
\begin{aligned}
 \tau_{22}(V)&\equiv32+3V+41(3+36V^2),\\
 \tau_{38}(V)&\equiv22+3V+41(39+5V+13V^2).
\end{aligned} \tag{1}
$$

For **every** $V\in\mathbb Z_p$, in the two exceptional rows,
$$
 \boxed{\nu(L_m(1+pV))=\nu((m-1)!)-T-\nu(T!)
  +\begin{cases}0&e=0,\\ \nu(T-\tau_r(V))&e=1.\end{cases}} \tag{2}
$$

At $V=0$ any ordinary integer zero in these rows therefore requires $e=1$ and $T\equiv155$ or $1621\bmod1681$ for $r=22$ or $38$, respectively. Deciding whether either 41-adic number $\tau_r(0)$ is a nonnegative integer remains open here. These results concern the ordinary residues $p\nmid m(m+1)$.

**Digit formula for the remaining $a-e$ roots.** Write $a=\sum_i a_i p^i$ in base $p$. The following two rules add multiplicities. Put $s=2\nu(t-1)-1$.

1. For each $i\ge0$ put $(a_i-(a_i\bmod 2))p^i$ roots at $s=(1-p^{-i})/(p-1)$.
2. For each $i\ge1$ such that $\sum_{j\ge i}a_j$ is odd, put $\epsilon=(-1)^{a_{i-1}}$ and $n=(p-\epsilon)p^{i-1}$. Put $n$ roots at
$$
 s=\frac{1}{p-1}+\frac{p-2+\epsilon}{(p-1)n}.
$$

Thus $a=41$ gives 40 roots of valuation $21/40$ in $t-1$ and one inner root. At $a=42$ all 42 roots have valuation $11/21$. At $a=82$ all 82 have valuation $21/41$. For $a=41^h$ the resulting $h$ groups of size $40\cdot41^{i-1}$, $1\le i\le h$, each form one irreducible factor over $\mathbb Q_{41}$, besides the simple inner root.

## 2. Polynomial input

Use $D=x\partial_x$, $W_t=x+t(W_t^2W_t'-2xW_t(W_tW_t')')$, $K_t=W_t^3/x^2$, $J=W_tW_t'$ and $\beta_t=(W_t^2J'-J^2/2)/x$. Both $K_t$ and $\beta_t$ are obtained by multiplying coefficient $i$ at $t=1$ by $t^{i-1}$. Put $f(m)=2m^2(m+1)$, $\phi_m(u)=-2(3m^2+2m-(3m+1)u+u^2)$. The [integral exponent identity](../eleventh/layers.md) applies verbatim with the new input,
$$
\begin{aligned}
 G&=1+\phi_m(D+f(m)U)U,\quad U=K_tG,\quad N_i(m,t)=f(m)[x^i]U,\\
 S_m(t)&=\frac{L_m(t)}{4^{m-1}(m-1)!(m+1)}
 =[x^m]\beta_t G\exp\left(\sum_{i\ge1}N_i(m,t)x^i/i\right).
\end{aligned} \tag{3}
$$
Every $N_i$ is an integral polynomial in $m,t$. By the [prime-step formula](../seventh/deformation.md) and the [polynomial path identity](../fifteenth/pencils.md),
$$
 L_m(t)\equiv L_r(t) M_r(t)^a\bmod p,\qquad
 M_r(t)=-4(N_p(r,t)-N_1(r,t))\bmod p. \tag{4}
$$

The [finite check](slopes41.py) finds no zeros of $L_r(1)$ and just the two stated zeros of $M_r(1)$ among the 39 rows. Write $d_j=[x^{jp}]U-[x^j]U$ at $(r,1)$, $\sigma$ the least positive residue of $f(r)d_2/2$, $D_r=\partial_tN_p(r,1)$ and $C_0=S_r(1)\bmod p$.

| $r$ | $d_1$ | $d_2$ | $d_3$ | $\sigma$ | $D_r$ | $C_0$ |
|---:|---:|---:|---:|---:|---:|---:|
|22|0|27|18|34|15|29|
|38|0|17|22|22|11|1|

Since $N_1=f(m)$, $M_r'(1)=-4D_r\ne0$ in each row. The multiplicity at 1 in (4) is exactly $a$. This counts roots in the open disc even if the degree drops on reduction. Factor into linear factors over a splitting field and normalize each to have maximum coefficient norm one. Each root outside the closed unit disc leaves a constant factor under reduction. The integral roots leave their reductions, with multiplicities.

For the rest of the proof take $r=22$ or $38$. Put
$$
 C(x)=\prod_{1\le i<p}\mathcal A(x^i)^{N_i(r,1)/i},\quad
 \mathcal A(x)=\exp\left(\sum_{j\ge0}x^{p^j}/p^j\right),\quad
 h_i=[x^i]D\log C,\quad E_i=\frac{N_i(m,t)-h_i}{i}.
$$
The [Möbius product](../eleventh/layers.md) proves integrality of $C$. For $i<p$ we have $h_i=h_{ip}=N_i(r,1)$. Equation (3) becomes $S_m(t)=[x^m]\beta_tGC\exp(\sum E_i x^i)$.

## 3. Joint interpolation

Set $m=r+p(e+2T)$, $t=1+pV$. For integer $T\ge0$ define
$$
 F_e(T,V)=p^T T!\,\sigma^{-T} S_m(1+pV).
$$
We claim this extends to an integral restricted power series in two variables, with
$$
 \nu([T^iV^j]F_e)\ge\frac{19}{60}(i+j-e). \tag{5}
$$
A restricted series has coefficients tending to zero in $p$-adic norm as total degree increases.

Subtract $\sigma/p$ from $E_{2p}$ and leave all other $E_i$ unchanged, denoting the result by $E'_i$. Put $R'=\beta_t G C\exp(\sum E'_i x^i)$. Removing the single exponential of degree $2p$ gives the extension
$$
 F_e=\sum_{\ell\ge0}p^\ell T_{\underline\ell}\sigma^{-\ell}
 [x^{r+(e+2\ell)p}]R',\qquad T_{\underline\ell}=\prod_{j=0}^{\ell-1}(T-j).
$$
At the required integers only $\ell\le T$ contributes.

For a polynomial take the minimum of coefficient valuations minus $\gamma$ times total degree, denoted $v_\gamma$. Set $c=1/40$, $b=(1+c)/3=41/120$, $\gamma=1-2b=19/60$, so $\gamma+c=b$. Integrality in (3) gives $v_\gamma(\beta_tGC)\ge0$ coefficientwise in $x$. For $p\nmid i$, $v_\gamma(E'_i)\ge0$, improved to $1-\gamma$ for $i<p$. For $i=p,2p$ the bound is $-\gamma$ by $d_1=0$ and the choice of $\sigma$. For $i=jp$, $j\ge3$ it is $-1-\nu(j)$. Consequently for $u\ge1$,
$$
 v_\gamma((E'_i)^u/u!)\ge -bu\lfloor i/p\rfloor+c .
$$
Indeed $\nu(u!)\le c(u-1)$ and $1+\nu(j)+c\le bj$ for $j\ge3$ (for $j\ge p$ use $\nu(j)\le j/p$). Products containing at least one exponential term give the following lower bound in summand $\ell$,
$$
 (1-\gamma-2b)\ell-be+c\ \ge\ -\gamma e .
$$
The products containing none have nonnegative bound. Using any slightly smaller positive $\gamma'$ in place of $\gamma$, keeping $b$ fixed, makes the coefficient of $\ell$ strictly positive. This proves convergence. The bounds at $\gamma$ pass coefficientwise to the sum, proving (5) and integrality.

In particular the reduction modulo $p$ has degree at most $e$, and modulo $p^2$ at most $e+3$. Evaluation on $T,V\ge0$, $T+V\le e+3$, determines the latter by finite differences, since every factorial used in interpolation is a unit. The [exact transcript](slopes41.txt) gives
$$
\begin{array}{c|cc}
 r&F_0\bmod41&F_1\bmod41\\\hline
 22&29&7+19T+25V\\
 38&1&26+10T+11V .
\end{array} \tag{6}
$$
Both coefficients of $V$ are $C_0D_r$. In particular $F_0$ is a unit and $F_1$ has unit slopes in both variables. If the slope in $T$ has representative $B$, iteration of $T\mapsto T-F_1/B$ is a strict contraction on the unit ball of restricted series in $V$ by (6). Its fixed point $\tau_r(V)$ is the unique zero in $T$. Interchanging the variables gives its inverse. Both maps have integral coefficients and are 1-Lipschitz, hence are isometries. The difference quotient of $F_1$ in either variable is always a unit, even over the ring of integers of the completed algebraic closure. This proves simplicity, (2), and the assertions inside $\nu(t-1)\ge1$. Substituting $T=g+3V+pH(V)$ into the interpolated polynomial modulo $p^2$, with $g=32,22$ respectively, gives (1).

The coincidence of the two slopes $3\bmod41$ uses the coordinates $T,V$ fixed here. Their next digits differ. These calculations do not establish a complex multiplication explanation for that residue.

## 4. A Hermite polynomial determines all the exterior slopes

Let $\pi^2=p$, $\nu_\pi=2\nu$, $t=1+\pi w$. Put
$$
 R=\beta_t G C\exp\left(\sum_{p\nmid i} E_i x^i\right),\qquad
 R_k=\pi^k[x^{r+kp}]R,\quad \eta_j=\pi^j E_{jp}.
$$
In coefficientwise $\pi$-adic valuation,
$$
 R_0\equiv C_0,\quad \eta_1\equiv D_r w,\quad \eta_2\equiv\sigma\pmod\pi,\quad
 \nu_\pi(R_k)\ge k-2k/(p-1)\quad(k\ge1),\quad
 \nu_\pi(\eta_j)\ge j-2-2\nu(j)\quad(j\ge3).
$$
The last two bounds imply divisibility by $\pi$. For $R_k$, the factors of the exponential indexed by $i<p$ are integral since $E_i$ is divisible by $\pi$. The total number of factors with $i\ge p$ in any term is at most $k$, giving the bound on factorial losses. The first three reductions use $m\equiv r\bmod p$, $d_1=0$ and the definition of $\sigma$. Then
$$
 P_a(w)=a!\pi^a S_m(1+\pi w)
 =a![Z^a]\left(\sum_{k\ge0}R_k Z^k\right)
             \exp\left(\sum_{j\ge1}\eta_j Z^j\right).
$$
Every multiplier $a!/\prod n_j!$ with $k+\sum jn_j=a$ is integral. Modulo $\pi$,
$$
 P_a(w)\equiv C_0 H_a(D_rw),\qquad
 H_a(X)=\sum_{\ell+2b=a}\frac{a!}{\ell!\,b!}X^\ell\sigma^b.
$$
The leading coefficient is a unit. The reduction has degree $a$, so precisely $a$ roots satisfy $\nu_\pi(w)\ge0$. These account for the entire disc counted in Section 2.

For $0<s<1$ give $w$ weight $s$ and each coefficient its $\nu_\pi$ valuation. The least weight of $P_a$ is exactly
$$
 \min_{\ell+2b=a}\left(2\nu\left(\frac{a!}{\ell!\,b!}\right)+s\ell\right). \tag{7}
$$
Moreover all least-weight monomials equal the corresponding terms of $C_0H_a(D_rw)$ up to coefficients of higher valuation. Indeed replace each block of size $j\ge3$ by $\lfloor j/2\rfloor$ pairs and one singleton if odd, and do the same to the block $k$ if $k>0$. The resulting factorial denominator $\ell!b!$ is divisible by $\prod n_j!$ because $\ell\ge n_1$ and $b\ge\sum_{j\ge2} n_j$. Each replaced block originally cost at least 1, strictly greater than its replacement cost of at most $s$. In unreplaced terms the initial monomials come from $C_0,D_rw,\sigma$ since $s<1$. They have distinct $\ell$, ruling out cancellation.

As $s$ increases, the downward jumps in the minimizing exponent $\ell$ count roots with $\nu_\pi(w)=s$. This follows either from the Newton polygon or by factoring the polynomial and adding the least weights of its linear factors. At $s=0$ take $a$ as the initial exponent because the reduction has degree $a$. A root of $\nu_\pi(w)=s$ has $\nu(t-1)=(1+s)/2$.

## 5. Solving the Newton polygon by digits

Let $s_p$ denote digit sum and write $\ell+2b=a$ with base-$p$ digits $\ell_i,b_i,a_i$. Put $c_0=0$ and let $c_{i+1}\in\{0,1,2\}$ be the carry leaving digit $i$,
$$
 \ell_i+2b_i+c_i=a_i+pc_{i+1}.
$$
Set $u=1/(p-1)$ and $A_i=u+(s-u)p^i$. By the factorial digit-sum formula the expression in (7) is
$$
 \frac{a-s_p(a)}{p-1}+\sum_i A_i\ell_i+\sum_{i\ge1}c_i. \tag{8}
$$
In fact $s_p(\ell)+2s_p(b)-s_p(a)=(p-1)\sum c_i$.

**First range $0<s\le u$.** The $A_i$ form a nonincreasing sequence. With no carries the minimum chooses $\ell_i=a_i\bmod2$ for $A_i>0$ and $\ell_i=a_i$ for $A_i<0$. A carry cannot improve this. At the nonnegative weights the advantage from changing the least possible digit parity is at most $2u\sum c_i$, since each carry can affect at most two digits. If $h$ is the first index of negative weight, the change in the remaining sum compared with $\ell_i=a_i$ is
$$
 \sum_{i\ge h} A_i(pc_{i+1}-c_i-2b_i)
 = -A_h c_h+\sum_{i>h}c_i-2\sum_{i\ge h} A_i b_i\ \ge0,
$$
using $pA_{i-1}-A_i=1$. Thus paying $\sum c_i$ strictly increases (8) if any carry is present. The change when $A_i$ crosses zero gives rule 1, including the endpoint $s=0$.

**Second range $u<s<1$.** Now all $A_i$ are positive and increasing. A choice of carries fixes the parity of each digit $\ell_i$. For outgoing carry at most 1, the least digit with that parity is feasible whenever the carry choice is feasible. Indeed for $c_{i+1}\le1$ the right side $a_i+pc_{i+1}-c_i$ is at most $2p-1$. We include carry 2 in a direct minimization. For $d=0,1,2$ write $B_i(d)$ for the least cost through digit $i$ with outgoing carry $d$, charging each incoming carry once and omitting the constant in (8). Allow $+\infty$ if impossible. We prove
$$
 B_i(2)\ge B_i(0),\qquad
 B_i(d)=B_{i-1}(0)+((a_i+d)\bmod2)\,q_i\quad(d=0,1),\qquad
 q_i=\min(A_i,1+(-1)^{a_{i-1}}q_{i-1}) \tag{9}
$$
with $B_{-1}(0)=0$, $q_0=A_0$. In particular $|q_i|\le A_i$. At digit 0 all feasible digits with outgoing carry 2 have the same parity as those with outgoing carry 0, proving the base case.

Inductively an incoming carry 2 cannot minimize for $d=0,1$ since using incoming carry 0 instead preserves parity, permits the least digit and strictly lowers cost. For $a_i+d$ even, incoming carry 0 gives the minimum because the alternative adds at least $1+A_i-A_{i-1}>0$. For $a_i+d$ odd both choices are feasible, giving exactly (9). The bound on $|q_i|$ follows from $|q_{i-1}|\le A_{i-1}<A_i$. For $d=2$, each incoming choice has digit cost at least the cost for the same parity with $d=0$. If the latter is infeasible for incoming carry 1, then $a_i=0$ and this choice costs at least $1+A_i-A_{i-1}$ more than $B_{i-1}(0)$. An incoming carry 2 is dominated by incoming carry 0 at $d=0$. Thus $B_i(2)\ge B_i(0)$, as claimed.

For each $i\ge1$ and odd $a_i+d$, the switch from incoming carry 0 to 1 occurs exactly when
$$
 A_i=1+\epsilon A_{i-1},\qquad \epsilon=(-1)^{a_{i-1}}.
$$
Indeed for $A_{i-1}\le 1/2$ every lower position has $q_j=A_j$ by induction. For $A_{i-1}>1/2$ we have $A_i=pA_{i-1}-1>1+A_{i-1}$, forcing the carry. The switching value of $s$ is precisely that of rule 2. At this value $A_{i-1}\le2/40$ and $A_i>1/2$, so all higher positions have already switched and all lower ones have yet to switch. The incoming carry at each higher position is thus the parity of that digit plus its outgoing carry. Descending from the highest digit with initial outgoing carry 0 shows that the switch at $i$ occurs in the minimizing path exactly when $\sum_{j\ge i}a_j$ is odd. It removes $p^i$ from $\ell$ and adds $\epsilon p^{i-1}$. This proves rule 2.

After the final switch the minimizing exponent is $\ell=e$ and the last possible $s$ is $2/40$. Together with Section 3 this proves the theorem. For $a=p^h$ only rule 2 applies, with $\epsilon=1$ at every $1\le i\le h$. In that case
$$
 \nu(t-1)=\frac{(p^i+1)/2}{40p^{i-1}}
$$
is reduced since $(41^i+1)/2$ is prime to 2, 5 and 41. Every conjugate has the same valuation. The degree of a root must be a multiple of its valuation denominator by taking the norm of $t-1$. The multiplicity equals that denominator, proving irreducibility and simplicity in each group.

## 6. Independent checks

Run the three Python 3.10+ scripts in this directory with assertions enabled.

* [slopes41.py](slopes41.py) computes the discrepancy table and reductions from (3) and the reversed triangle. It tests both inverse graphs modulo $41^2$ on all 1681 residues. See [output](slopes41.txt).
* [digits41.py](digits41.py) compares the digit formula against the direct lower convex hull of all points of (7) for $0\le a\le4000$ and $a=41^i-1,41^i,41^i+1$ for $i=2,3,4$. See [output](digits41.txt).
* [boundary41.py](boundary41.py) checks the transition from $a=39$ to $a=41$ directly in the original deformed triangle. See [output](boundary41.txt).

For the last check, $F_1(T,V)=T!\sigma^{-T}P_a(\pi V)/(a!\pi)$ for $a=1+2T$. At weight $s=1/20$ in (7) the singleton term $\ell=1$ is minimal. Only $\ell=41$ can tie it, and this happens exactly when $T\bmod41\ge20$. Rescaling to $V$ therefore gives
$$
 \nu([V^j]F_1)\ge19(j-1)/40,\qquad
 \frac{[V^{41}]F_1}{41^{19}}\equiv
 -C_0D_r\,T_{\underline{20}}\sigma^{-20}\pmod{41}.
$$
The sign uses $40!\equiv-1\bmod41$. Higher terms have valuation at least 20. The $41$st forward difference at zero divided by $41!$ extracts the coefficient modulo $41^{20}$ because on $V^j$ this functional gives the integral Stirling number of the second kind. To evaluate the reversed triangle $jz_j=f(m-j)[x^j](K_t z)$ with $z_0=1$, keep old values scaled by $p^{\nu((j-1)!)}$ and divide only by the unit part of $j$. The working modulus $p^{21+\nu((m-1)!)-T}$ suffices for $T=19,20$. The resulting normalized coefficients change from 0 to 20 at row 22 and from 0 to 17 at row 38.

