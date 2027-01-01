# 奇素数での行数条件と、二つの重みを同時に動かせる無限族

柴原勇太の単一反復括弧の非消滅予想と一般化の提案を基に、ChatGPT が導出した未査読の証明案。等重みでの整数評価そのものを扱う。以下の記号は同梱の一般括弧の作用素表示に従う。

## 結論

$m\ge2$、$a,b\ge3$ は異なる奇数。$A=(a-1)/2,\ B=(b-1)/2,\ C=A+1$ とし、

$$
h=(a+1)m+b-a,\qquad c_m=\frac{L_m^{(a,b)}}{4^{m-1}(m-1)!}
$$

と置く。$p$ は奇素数である。ある $j\ge1$ について

$$
 m\le p^j,\qquad p^j\mid C(m-1)+B=(h-2)/2 \tag{1}
$$

と仮定する。このとき $c_m\in\mathbb Z_{(p)}$。さらに

$$
 a-1=k(p-1),\qquad b-1=2+t(p-1),\qquad p\nmid m
$$

なら、$n=m-1$ として

$$
 \boxed{c_m\equiv(-A)^n\binom{(pk+1)n+pt+2}{n}\pmod p.} \tag{2}
$$

従って $p\nmid A$ であり、$n$ と $pkn+pt+2$ の $p$ 進展開を足す際に繰り上がりがなければ、$\nu_p L_m^{(a,b)}=\nu_p((m-1)!)$。ここでは (2) の十分条件を満たさないときの消滅を主張しない。

**系。** 任意の整数 $s\ge1,\ t\ge0$ に対し

$$
 m=1+\frac{49^s-1}{16},\qquad b=3+6t,\qquad a=31+96t
$$

とすれば

$$
 \boxed{c_m\equiv\big(-3(1-t)^3\big)^s\pmod7.}
$$

したがって $t\not\equiv1\pmod7$ なら等重みで非零。例えば $t=0$ では $(31,3)$ を固定したまま、深さ $4,151,7354,\ldots$ を一括して扱う。このとき $b=3$ なので先の二進行数条件の適用外である。

## 1　任意の奇素数と二つの重みでの簡約

$d=a-1,\ e=b-1,\ D=x\partial_x,\ V=W\partial_x$ とする。作用素表示は

$$
 \begin{aligned}
 W&=x+WV^{d-1}W-CxV^dW,\\
 \mathcal A g&=V^d(Wg)-(V^dW)g,\\
 P&=D+\mathcal A(CD+B-C),\\
 c_m&=\frac1{(m-1)!}[x^m]\prod_{r=1}^{m-1}(P-r)V^e x .
 \end{aligned}
$$

$W=x+O(x^2)$ は各非線形項で次数の低い係数のみが使われることから整数係数で一意に決まる。$\mathcal A$ は次数を上げるので、$T=I+C\mathcal A$ は単項式の切断基底 $x,\ldots,x^m$ で整数可逆である。$\rho=C(m-1)+B$ とおき

$$
 P-m=T(D-m)+\rho\mathcal A,\qquad K=T^{-1}\mathcal A
$$

と書く。対角成分が $1,\ldots,m$ であるから $\beta P=m\beta,\ \beta_m=1$ となる左固有ベクトルが有理数上で一意に決まり、スペクトル射影により $c_m=\beta(V^e x)$。$\gamma=\beta T$ に対し

$$
 \gamma_m=1,\qquad (m-i)\gamma_i=\rho\sum_{l>i}\gamma_l K_{li}.
$$

$1\le i<m$ なら $\nu_p(m-i)<j$。従って (1) のもとで降順帰納法により $\gamma_i\in p\mathbb Z_{(p)}$ となる。ここまでは $d,e$ に追加の合同条件がない。特に

$$
 c_m\equiv [x^m]T^{-1}V^e x \pmod p . \tag{3}
$$

## 2　標数 $p$ における有限次元の作用

$d=k(p-1)$ とする。$\mathbb F_p[[x]]$ で

$$
 U=1-AxU^{pk+1},\qquad R=AU^{pk},\qquad U=(1+Rx)^{-1}
$$

を取る。$U(0)=1$ の一意解であり $R\in\mathbb F_p[[x^p]]$。以下 $W=xU$ が先の方程式を満たすことを確認する。候補 $V=UD$ を $\mathbb F_p((x^p))$ 上の $p$ 次元空間 $\mathbb F_p((x))$ で扱う。基底 $1,x,\ldots,x^{p-1}$ では $D$ は対角、$x$ を掛ける行列は一巡すると $x^p I$ になる。従って

$$
 \det(\lambda I-V)
 =\frac{\lambda^p-\lambda+\lambda^p R^px^p}{1+R^px^p}
 =\lambda^p-U^p\lambda .
$$

実際、分子では $\lambda(1+Rx)-D$ の対角積と一巡する積だけが残る。よって $V^p=U^pV$。$V$ の像上では $V^{p-1}$ は $U^p$ の乗算に等しい。$x=V(x+Rx^2/2)$ なので $x,W$ はともに像に入り、

$$
 V^{d-1}W=U^{pk}x,\qquad V^dW=U^{pk}W .
$$

これらを $W$ の右辺に入れると $x-AxU^{pk}W=W$。従って確かに $W=xU$ である。

$[g]_0$ を指数が $p$ の倍数の項だけが残る射影とする。$D$ の像はこの射影の核なので、$V$ の像は $[g/U]_0=0$ で特徴づけられる。$[1/U]_0=1$ より $g\mapsto[g/U]_0$ は $\ker V$ への射影である。したがって

$$
 V^d g=U^{pk}\big(g-[g/U]_0\big),\qquad
 \mathcal A g=-U^{pk}[xg]_0 .
$$

特に $\mathcal A^2=0$、$T^{-1}=I-C\mathcal A$。$p\nmid m$ なら (3) で $\mathcal A$ は第 $m$ 係数に寄与しない。$e=2+t(p-1)$ より、$V^e x=U^{pt}V^2 x=xU^{pt+3}$ である。最後には $R'=0$ を用いた。

## 3　係数と繰り上がり

$N=pk+1,\ u=pt+3$ とする。$U=1-AxU^N$ を整数上に持ち上げ、ラグランジュ反転を適用する。$n\ge1$ で

$$
 [x^n]U^u=(-A)^n\left(\binom{Nn+u-1}{n}-(N-1)\binom{Nn+u-1}{n-1}\right).
$$

この形では $p\mid n$ でも除算による問題がない。$p\mid N-1$ によって (2) が従う。二項係数の非零判定は $(1+z)^{p^i}\equiv1+z^{p^i}$ を用いて各桁に分解すればよい。

系では $p=7,\ k=5+16t,\ A=15+48t,\ B=1+3t,\ C=16B$ なので $\rho=B\,49^s$、$j=2s$ で (1) が成立する。$n=3(1+49+\cdots+49^{s-1})$ で $m\equiv4\pmod7$。二項係数の上側を $49^s$ で見ると

$$
 (7k+1)n+7t+2
 \equiv36n+2\equiv12(1+49+\cdots+49^{s-1})\pmod{49^s}.
$$

従って下位から二桁ずつの組は上側が $(5,1)$、下側が $(3,0)$。各組の倍率は $\binom53\equiv3\pmod7$。$n\equiv3s\pmod6$ と $A\equiv1-t\pmod7$ により $(-A)^n\equiv(-(1-t)^3)^s$。$A$ が7の倍数でも両辺は零なので同じ式が成立する。以上で系を得る。

[検算プログラム](odd.py) は別表示の整数漸化式から $p^{1+\nu_p((m-1)!)}$ を法として計算し、(2) と系を検査する。[保存出力](odd.txt) は有限検算であり、証明は上記の恒等式である。
