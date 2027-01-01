# 外側の重みが深さを超える全ての反復括弧

柴原勇太（corcondor）の一般化した単一反復括弧予想についての、計算機援用を含む未査読の証明案。以下の導出と検算は ChatGPT による。

**定理。** $m\ge2$、$a,b\ge3$ は異なる奇数とする。標準格子上の等重みの整数評価に対して
$$
 \boxed{a>m\quad\Longrightarrow\quad
 \operatorname{sgn} L_m^{(a,b)}=
 \begin{cases}
  +1&b-a<m,\\
  (-1)^{m-1}&b-a\ge m.
 \end{cases}}
$$
末尾の重み $b$ に上限はない。$m=1$ では全対で $L_1=1$。元の対 $(3,5)$ の $m\ge3$ にはこの定理は適用できない。

記号は [線形領域の証明](linear.md) に従い $d=a-1,\ s=d+2,\ r=m-1,\ T=b-a$。仮定は $d\ge m$ である。[大きな深さの証明](alltails.md) により $m\ge3000$ は純粋な不等式で解決済み。$d\ge12m$ も線形領域の定理から従う。従って以下では
$$
 2\le m\le2999,\qquad m\le d<12m<36000
$$
だけを扱う。無限に多くの $T$ は下記の一様な比較で処理する。

## 1　小さな重みの直接証明

[整数計算](finite.cpp) は線形領域の出発点である [整数漸化式](region.md) を多倍長整数で実行し、次の範囲で主張の符号を確認した。$d,T$ は偶数で $T=0$ を除く。

| $d$ | $T$ | 深さ |
|---|---|---|
| $2\le d\le32$ | $2-d\le T\le10d$ | $2\le m\le d$ |
| $34\le d\le68$ | $2\le T\le d-2$ | $2\le m\le d$ |

合計1921対での54179個の符号を、各々の整数の正負で判定する。[実行結果](finite.txt) を参照。$d\le32$ で $T>10d$ なら $2m\log(4m)\le2d\log128<10d$ なので線形領域の末尾に関する定理が適用できる。以上で $d\le32$ は完了し、$0<T<m$ の場合は $d\le68$ が完了した。

## 2　局所誤差の係数を小さくする

ここから $d\ge34$ とする。[最後の誤差での分解](sublinear.md) の $D_m,P,Z,N_M,N$ を用いる。$m\le d$ より $m^2s2^{-d}<1/8$、$2(1+\log m)/s<1/2$ なので同じく $D_m,b_m\ge1/2$。次を使う。
$$
 J_M=\max(2,M-1),\qquad
 E_{m,d}(t)=\sum_{M=2}^m
 \frac{6M^2 3^M\binom m{M-1}}{J_M^d}\,M^t.
$$
**主張。** $E_{m,d}(0)$ は $T<0$ の誤差 $|Z-D_mP|$ の上界、$E_{m,d}(T)$ は $T>0$ の上界。さらに $T\ge m$ なら $|Z-D_mP|/N\le E_{m,d}(m-1)/m^{m-1}$。

実際、[前の経路分解](sublinear.md) 第3節で $D_u-D_{u-1}$ に寄与する項は高々 $u-2$ 個なので、$v=\max(j,2)$ として
$$
 |D_j-D_m|\le2\sum_{i\ge v} i^{1-d}\le
 2v^{1-d}\left(1+\frac{v}{d-2}\right)\le6v^{1-d}.
$$
作用の差の出力位置 $M$ での絶対行和は $2M^2 J_M^{-d}$ 以下である。位置 $M$ の初期値の誤差も $6M^2J_M^{-d}N_M$ 以下で、$M=2$ では初期位置1の誤差を合わせてもこの範囲に入る。第 $n+1$ 行に現れた誤差の前後で、それまでの増幅は $3^M$ 以下、その後の経路数を位置 $M$ で足すと
$$
 \sum_{n=0}^{M-1}\binom{m-n-1}{m-M}=\binom m{M-1}.
$$
初期位置1からの経路は一本なので、位置2からの上界で覆える。これで誤差の上界は上の $E$ の式で $M^t$ を $N_M$ にしたものになる。$N_M\le M^{\max(T,0)}$、また $T\ge m$ なら [大きな深さの証明](alltails.md) 第2節で得た $N_M/N\le(M/m)^{m-1}$ を使い主張を得る。

## 3　末尾の差が深さ以上の場合

$T\ge m$。$K=\lceil T/s\rceil$ なら $T-K\ge r$ である。線形領域の第4節の $F^{(r)}$ の評価で、積分を $[1-r/T,1]^r$ に制限する。$x=1+\sum t_i$ のこの箱での平均は $m-r^2/(2T)\ge m(1-r/(2T))$。$T-r\ge1$ なので $x^{T-r}$ の平均は平均の $T-r$ 乗以上である。$(1-r/(2T))^{T-r}\ge\exp(-r/2)$ は $\log(1-z)\ge-z/(1-z)$ から従う。よって、体積 $(r/T)^r$ と $r!\binom{T-K}r\ge((T-K)/\exp(1))^r$ により
$$
 \frac{D_m(-1)^rP}{N}\ge
 \frac18\left(\frac rm\right)^r(1-K/T)^r\exp(-3r/2)
 \ge\frac18\exp(-3r/2-3)>\frac{1}{200\cdot5^r}.
$$
ここで $(r/m)^r\ge\exp(-1)$。$K=1$ なら $(1-K/T)^r\ge(r/m)^r$、$K\ge2$ なら $K/T\le2/s$ と $r\le d$ より $(1-K/T)^r\ge\exp(-2)$。

$m\ge81$ なら [大きな深さの証明](alltails.md) の (1) と $M/J_M\le3/2$ から
$$
 200\cdot 5^r |Z-D_mP|/N
 \le160m^6(45/m)^m<1 .
$$
最後は $m=81$ で成立し左側の上界は以後減少する。$2\le m\le80$ では、$d_0=\max(m,34)$ として
$$
 200\cdot 5^{m-1} E_{m,d_0}(m-1)<m^{m-1}
$$
を有理数で確認した。$E$ は $d$ について非増加なので十分である。

## 4　負の差

$T=-q<0$。線形領域の第5節の一様分布の積を用いる。$\ell=\lceil\log_2(2d)\rceil$ と置く。$q>2\ell$ なら $r2^{1-q}<1/(2d)\le1/s$ より $A_{q-1}-((q+2)/s)A_q\ge1/s$。$q\le2\ell$ のとき、[経路分解](sublinear.md) 第4節で得た $A_q\le(1+\log d) A_{q-1}$ を使う。

* $q\le4$ なら $6(1+\log d)/(d+2)<4/5$。また $d\ge200$ なら $\ell\le2\log d$、$(4\log d+2)(1+\log d)/(d+2)<4/5$ である。いずれも左辺は指定範囲で減少する。従って被積分関数は $A_{q-1}/5\ge1/(5d)$ 以上。
* $34\le d<200$、$6\le q\le2\ell$ の残りでは $t=1,\ m=d$ による下界
$$
 A_{q-1}(t)\ge
 \sum_{j=1}^d(-1)^{j-1}\binom{d-1}{j-1}j^{1-q}\ge\frac{q+2}{d+2}+\frac1{5d}
$$
の後半を有理数で確認した。前半は積の期待値で指数を大きくすると値が減少するためである。

正測度の質量は $1/(m-1)$ 以上なので $P\ge1/(5d^2)$。従って $10d^2 E_{m,d}(0)<1$ で十分である。$34\le d<200$ は $m$ を $d$ に置き換えた上界で確認し、それ以外は次節の一斉評価で扱う。

## 5　小さな正の差と一斉評価

$0<T<m$ では第1節より $d\ge70$ だけを考える。$\delta=T/s<1$、$\alpha=2/s$。線形領域の第3節のベータ展開から $k=T$ の項を選び、$h_T\ge(1-\delta)/T$、$\mathrm B(1-\alpha,\delta)\le4/\delta$、$(T-\alpha)^T\ge T^T/2$ を使うと
$$
 P\ge\frac{T^T}{8d(d+2)^2\binom{d+T}T}.
$$
$70\le d<90$ では $16d(d+2)^2\binom{d+T}T E_{d,d}(T)<T^T$ を全ての偶数 $2\le T<d$ について有理数で確認した。

$d\ge90$ では、各位置 $M$ について
$$
 \binom{d+T}T\left(\frac MT\right)^T
 \le\left(\frac{2\exp(1)dM}{T^2}\right)^T
 \le\exp\left(2\sqrt{2dM/\exp(1)}\right)
 < 2^{(5/2)\sqrt{dM}}.
$$
最後は $2\sqrt{2/\exp(1)}<(5/2)\log2$ による。従って $90\le d<36000$ を整数区間 $[l,u]$ に分け、$n=\min(u,2999)$ として
$$
 \sum_{M=2}^n
 \frac{16u(u+2)^2\cdot6M^2 3^M\binom u{M-1}
 \cdot 2^{1+\lfloor (5/2)\sqrt{uM}\rfloor}}{J_M^l}<1
$$
を確認すれば十分である。この不等式は第4節の $10d^2 E_{m,d}(0)<1$ も含む。$l<150$ では $u=l$ とし各項を $2^{-40}$ の整数倍へ上から丸める。$l\ge150$ では $u=l+\lfloor l/10\rfloor$ とし、各項が $1/n$ より小さいことを分子のビット長と $J_M\ge 2^{\lfloor\log_2 J_M\rfloor}$ で確認する。区間を順に並べた118個で全体を覆う。以上で定理を得た。

## 再現方法

第3節から第5節までの [不等式の検査](inequalities.py) は整数と有理数だけを使用する。[検査結果](inequalities.txt) を参照。第1節の符号の直接検査は C++17 と GMP を用いる。数値の上限を広げてから無限を推測する手続きは使わず、解析的に残った有限部分を明示して検査した。

~~~sh
g++ -O3 -std=c++17 finite.cpp -lgmpxx -lgmp -o finite
./finite | diff -u finite.txt -
python3 -B inequalities.py | diff -u inequalities.txt -
~~~
