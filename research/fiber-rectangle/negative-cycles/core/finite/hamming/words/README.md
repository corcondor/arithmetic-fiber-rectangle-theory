# 反復 Lie 括弧の完全相殺が強制する二進語

2027年1月2日　柴原勇太（corcondor）の研究　｜　AI共同研究稿・未査読・未形式化

[日本語論文・白黒17頁](Bit_windows.pdf) ｜ [XeLaTeX](Bit_windows.tex) ｜ [一括検算](reproduce.py) ｜ [二進展開と統計](windows.txt) ｜ [前稿](../escape/Critical_words.pdf)

電荷をハミング距離で捉え、整数加算後の相殺を決めるビットを問う情報理論的な着想と、二進平方根の部分語・正規性・代数関係を調べる提案は柴原勇太による。ChatGPT が二つの留数計算法、必要条件と間隔の証明案、実装、作図と執筆を担当した。

## 何を示したか

$G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ の整数評価 $L_m$ を考える。$b=\nu_2(m)$、$D=2^b$ と置く。以下の零点の主張は $b\ge9,\ m<52D^2$ の領域に対するものである。

- $L_m=0$ なら $b\ge2038$、$20D^2< m<40D^2$。各指数で零点は高々一つである。
- この領域の零点を指数順に並べると $b_{i+1}-b_i\ge2026$、$b_{i+3}\ge3b_i-14$。元の $20D^2< m<24D^2$ に限定し並べ直すと $b_{i+3}\ge3b_i-10$。前稿の三点条件は $b_{i+2}\ge2b_i-5$ であり、隣接二点の条件とは異なる。
- 元の二枝では任意の連続2026指数にある4052臨界点のうち少なくとも4051点が非零。開始指数は任意の9以上の整数でよい。これは二進の必要条件に基づく。固定した奇素数で検出できる個数については [前稿](../escape/README.md) を参照。
- 領域内に零点が無限個あるなら、$g$ は無理数であり $R(0),R'(0)$ の少なくとも一方は超越数である。後半は Schlickewei の部分空間定理を使う。

**未解決**　実際の $g$ の無理性と正規性、無限列の部分語複雑度の漸近成長、残る一つの候補の一様な排除、領域外を含む全次数非消滅は未証明である。

## 完全相殺の必要条件

[元の非線形方程式と留数](../../binaryresidue/radius.md)から、$c=R(0)/4$ として二つの二進数を定める。

$$
g^2=5/c,\qquad g\equiv1\bmod4,\qquad
Y=-5(c+R'(0)/4)/c^2,\qquad J=(15-Y)/128 .
$$

$\mathsf S$ は最下位の一桁を捨てる操作とする。$K_0=m/D$、$k=\sigma K_0\equiv1\bmod4$ とする符号を取り、$J_+=J,J_-=-1-J$ と置く。零点なら

$$
\nu_2(k-g-\sigma2^{b-1}Y)=2b-3,\qquad
\nu_2(\mathsf S^{b+6}g-J_\sigma)=b-9.
$$

従って $g$ の第 $b+6$ 桁から $J$ またはその反転とちょうど $b-9$ 桁一致し、直後の第 $2b-3$ 桁は異なる。二つの零点に必要な区間が重なると、$J$ とそのシフトの最初の不一致位置から最初の指数が決まる。これを使い指数差1から2025を一様に排除した。

$Y$ を固定し $g$ を自由な二進整数に置き換えると、一次近似の条件が無限回成立する集合のハウスドルフ次元はちょうど $1/2$ である。さらに定数項以外の全ての解析係数を固定して零点に必要な精度を使うと次元は0となる。この次元だけでは元の定数の所属は判定できない。

## 実際に確定した桁

[原点からの計算](primary.cpp)と [逆変数からの計算](exterior.cpp) で $R(0),R'(0)$ は各2051ビット一致した。$g$ は2048ビット確定した。[整数値](digits.json) ｜ [独立な十六進表示](primary.txt)

| 部分語長 | 1 | 4 | 8 | 9 | 10 | 12 | 16 | 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 先頭2048桁で確認した種類数 | 2 | 16 | 256 | 506 | 905 | 1644 | 2010 | 2029 |
| 経験エントロピーを語長で割った値 | .9999 | .9988 | .9893 | .9801 | .9621 | .8818 | .6854 | .5493 |

長さ20の全2029窓が相異なる。無限列についても $p_g(l)=2^l$ が $1\le l\le8$ で確定し、$l\ge20$ で $p_g(l)\ge2029$。最終的に周期的なら、前周期と周期の和は2038以上。長さ9で未観測の6語が将来も現れないとは主張しない。

[整数格子の基底](bases.json) ｜ [高さの検査結果](heights.txt) ｜ [生成と検証](heights.py)。次数8以下かつ係数の最大絶対値が $2^{225}$ 以下の非零整数多項式に $g$ を根とするものはない。LLL は基底の探索に使い、結論は整数の Gram 行列式で検証する。

## 検算

このディレクトリで Python 3.10 以上、C++17、GMP とその C++ 開発用ヘッダを用いる。次のコマンドで二つの C++ ソースを一時ディレクトリにコンパイルし、双方の留数、[三次係数](jet_three.txt)、[ビット条件](windows.py)、格子証明書を再検証する。浮動小数点は経験エントロピーの表示だけで使う。

~~~sh
python3 -B reproduce.py
~~~

LLL による探索自体を再現する場合は次を実行する。

~~~sh
python3 -B heights.py digits.json --write regenerated.json
python3 -B heights.py digits.json --verify regenerated.json
~~~

PDF は Noto Serif CJK JP、Noto Sans CJK JP、DejaVu Sans Mono と XeLaTeX で生成し、次を二度実行する。

~~~sh
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Bit_windows.tex
~~~

## 依拠した結果

- [前稿の臨界点](../escape/README.md) ｜ [二項係数による付値判定](../dyadic.md) ｜ [逆関数の係数評価](../../binaryresidue/inverse.md)
- J.-H. Evertse, [The p-adic Subspace Theorem](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf), Theorem 1.1, 2011. 有限個の有理部分空間への帰着に用いた。
- B. Adamczewski and Y. Bugeaud, [On the complexity of algebraic numbers I. Expansions in integer bases](https://adamczewski.perso.math.cnrs.fr/ComplexityI.pdf), Annals of Mathematics 165 (2007), §6, Theorem 1B. 代数的無理数の二進部分語複雑度についての比較に用いた。
