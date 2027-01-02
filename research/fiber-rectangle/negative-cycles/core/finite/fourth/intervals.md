# A finite calculation for the repeated cut of length three

Fix an odd $b\ge3$. In equations (6) and (7) of the third correction take $t=3$. The argument below proves that all grid coefficients strictly below $x^{r-1}$ vanish, including contributions from every shorter interval. It supplies a cubic-time integer recurrence for the next two coefficients. For $b=5$ it also gives infinite families of depths with nonzero cut. The modular certificates concern the integer leading coefficient, before multiplication by any factorial or rational prefactor.

## 1. Interval derivations

Use indices $0,\ldots,r,\infty$ in order, with formal coordinates $Y_0,\ldots,Y_r$. The last symbol is a sentinel. Let $U$ be a strictly upper triangular matrix of independent variables and $E$ the matrix with entries one immediately above the diagonal and zero elsewhere. For finite $i< j$ put

$$
A(U)_{ij}=(Y_j-Y_i)^2 U_{ij},\qquad
B(U)_{ij}=(Y_j-Y_i)^{b-1} U_{ij}.
$$

Both maps set the final column to zero. For a polynomial matrix $C(U)$ let $D_C$ act by the Leibniz rule on entries of $U$, fixing coordinates, with $D_C U=[C,U]=CU-UC$. Abbreviate $D_{A(U)}$ to $D_A$.

The coefficient of $U_{is}U_{sj}$ in $D_A U_{ij}$ is the left gap squared minus the right gap squared, with the latter zero if $j=\infty$. A derivative acting on the monomial of a path inserts one vertex in any one of its gaps. On setting $U=E$, only the fully subdivided path survives. Reading the inserted vertices in reverse order gives the deletion history of (6). The leftmost derivative is the first cut, and so the precise binomial combination of cuts on the grid is

$$
F_r=(\operatorname{ad}_{D_A}^{r-1}D_B)(U_{0\infty})\big|_{U=E}.
$$

Direct use of the Leibniz rule gives

$$
[D_A,D_C]U=[D_A C-A([C,U])+[C,A(U)],U].
$$

Define $C_1=B(U)$, $C_{n+1}=D_A C_n-A([C_n,U])+[C_n,A(U)]$. Each $C_n$ has zero final column. Hence $F_r=(C_r(E))_{0r}$ since the final edge contributes one and the other term of the commutator has zero final column.

## 2. Closed intervals and reversal

Write $G_l$ for the entry of $D_A^{l-1}U$ at $E$ across a finite interval of $l$ unit steps. This is the deletion sum on page 11 of the third correction. Write $H_{n,p}$ for the corresponding entry of $D_A^p C_n$ across $m=n+p$ steps. Only these interval lengths contribute by homogeneity in the matrix entries. Let $H_{n,p}[a,b]$ and $G_l[a,b]$ mean the same polynomials using the translated set of labels from $a$ to $b$. Put $Q_{ij}=(Y_j-Y_i)^2$. We have $H_{1,p}[0,p+1]=(Y_{p+1}-Y_0)^{b-1}G_{p+1}[0,p+1]$.

For $M=n+p+1$ the Leibniz rule above yields

$$
\begin{aligned}
H_{n+1,p}[0,M]&=H_{n,p+1}[0,M]\\
&+\sum_{j=0}^p\binom pj\big\{
H_{n,j}[0,i]G_l[i,M](Q_{iM}-Q_{0M})\\
&\hspace{39mm}+G_l[0,l]H_{n,j}[l,M](Q_{0M}-Q_{0l})\big\},
\end{aligned}
$$

where $i=n+j$ and $l=p-j+1$. This is also a direct recursion in the coordinate polynomials. Reversing the finite list of step lengths gives sign $(-1)^{m-1}$ on $H_{n,p}$. Indeed $G_l$ has sign $(-1)^{l-1}$ by reflecting the deletions. In the displayed recurrence reflection interchanges the two products with the extra sign from the $Q$ differences. The coordinate degree of $H_{n,p}$ is $d_m=2(m-1)+b-1$.

Specialize to $Y_s-\lambda Y_s^2=s$, $Y_s(0)=s$. A translation of the interval by $j$ replaces the grid by $Y_s(\lambda/D_j^2)/D_j$ in its relative coordinates, $D_j=1-2\lambda Y_j=\sqrt{1-4j\lambda}$. Reversal of an interval based at zero gives $Y_s(-\lambda/D_m^2)/D_m$. Thus, if the expansion starts at least at order $m-1$, comparing terms through degree $m$ in the reversal identity gives

$$
H_{n,p}[0,m]
=h_{n,p}\lambda^{m-1}(1+m(4m+b-5)\lambda)+O(\lambda^{m+1}).
$$

This holds even if $h_{n,p}=0$. Translation by $j$ changes $m(4m+b-5)$ to $(m+2j)(4m+b-5)$. For $G_l$ the analogous coefficients are $g_l$ and $(l+2j)4(l-1)g_l$, with

$$
g_1=1,\qquad
g_m=-2m\sum_{i=1}^{m-1}\binom{m-2}{i-1}g_i g_{m-i}\big(i(m-i)+2(2i-m)^2\big).
$$

## 3. Leading coefficients

The order bound follows by induction in $n$, for every $p$. It holds for $n=1$ by $G_{p+1}$. In the recurrence the two products first have potential order $M-2$. The coefficients cancel since $Q_{iM}(0)=Q_{0l}(0)=l^2$. At order $M-1$ the two gap differences together contribute $4il^2$. The shift of the factors contributes

$$
\{8i(l-1)-2l(4i+b-5)\}(l^2-M^2).
$$

Hence, with $M,i,l$ as before,

$$
\begin{aligned}
h_{1,p}&=(p+1)^{b-1}g_{p+1},\\
h_{n+1,p}&=h_{n,p+1}+\sum_{j=0}^p\binom pj
\big[4i(2M^2-l^2)+2l(b-5)(M^2-l^2)\big]h_{n,j}g_l.
\end{aligned}
$$

For $A_s(x)=Y_s(x/(1+(r+1)x)^2)/(1+(r+1)x)$ this gives

$$
F_r(x)=h_{r,0}x^{r-1}(1-(4r+b-5)x)+O_r(x^{r+1}).
$$

In particular at $b=5$, the scalar of (7) at $h=4r+2$, $w=3r+2$ is exactly

$$
-\frac{8r\,r!}{r+1}h_{r,0}.
$$

The integer calculations in `intervals.py` agree with all coefficients through order $r$ of `../third/higher.py` for $b=5$ and depths $2$ to $10$. The script uses $O(R^3)$ integer operations through depth $R$, without any fixed bound on integer size. The supplied log uses `python -B intervals.py 256`. All $255$ leading coefficients from $r=2$ to $256$ are nonzero. Their signs vary.

## 4. Certifying infinite families at fixed b = 5

The following proof uses sequences over a prime field $\mathbb F_q$. Write $(Df)_t=f_{t+1}$, $(Xf)_t=t f_t$ and $(f*g)_t=\sum_{j=0}^t\binom tj f_j g_{t-j}$. Consider sequences satisfying $f_{t+q(q-1)}=f_t$ for all $t\ge q$. This space has dimension $q^2$ and is closed under $D,X,*$. The first two assertions about the operators are immediate. For the last, a basis is

$$
e_{a,j}(qk+i)=\mathbf{1}_{i=j}a^k,\qquad 0\le i,j<q,\quad a\in\mathbb F_q,\quad 0^0=1.
$$

These sequences belong to the space by Fermat's theorem, and for each fixed residue their first $q$ values give an invertible Vandermonde matrix. By expanding $(1+x)^{qk+i}=(1+x^q)^k(1+x)^i$ in the field one gets

$$
e_{a,i}*e_{b,j}=\begin{cases}\binom{i+j}i e_{a+b,i+j}&i+j<q,\\0&i+j\ge q.\end{cases}
$$

For $G(t)=g_{t+1}$, $V_i=(X+1)^iG$ the recurrence is

$$
G(0)=1,\qquad DG=-2(X+2)(4V_2*G-3V_1*V_1).
$$

For each selected prime, form the candidate in this space with its first $q^2$ entries set by the recurrence. The only equation left to check in these $q^2$ coordinates is the last shift, where $G(q^2)=G(q)$. The equality is then valid as an infinite sequence by closure, and uniqueness identifies it with the reduction of the integer recurrence. This step is tested explicitly for each prime.

Put $H_n(t)=h_{n,t}$, $Z_n=(X+n)H_n$. For $b=5$ the recurrence becomes

$$
H_1=(X+1)^4G,\qquad
H_{n+1}=DH_n+4\{2(X+n+1)^2(Z_n*G)-Z_n*V_2\}.
$$

This uses only the same closed operations. The state $(n\bmod q,H_n)$ therefore evolves deterministically in a finite space. The script `congruences.py` checks equality of whole states, then examines every value in the preperiod and a complete cycle. For example at $q=5$ the states at $n=6$ and $16$ coincide, and $h_{r,0}$ is nonzero for all $r\ge2$ congruent to $1$ or $2$ modulo $5$.

For each prime let $B_q$ be the complement of the residue classes certified this way. By the Chinese remainder theorem the union of the certified sets has natural density $1-\prod_q |B_q|/q$. This is a lower bound on the lower natural density of the depths with nonvanishing leading coefficient. No conclusion of vanishing is drawn for depths outside the union. In particular a modular zero of a leading coefficient alone would have no such implication.
