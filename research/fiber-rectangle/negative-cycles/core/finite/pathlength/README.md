# 閉じた経路には積分が一つ余計に要るか

**柴原勇太（corcondor）と AI の共同研究**　2027 年 1 月 2 日　未査読・未形式化

[日本語稿 20 頁](Paths.pdf) ｜ [TeX](Paths.tex) ｜ [開いた経路の構成](ordinary.md) ｜ [条件付きの下限](theorem.md) ｜ [符号グラフへの移行](transfer.md) ｜ [原稿の出典と適用範囲](../crossings/sources.md)

## 特異点を避ける

出発点は、柴原が提案した順序を残す長方形と、OpenAI の曲線周期の原稿を符号グラフに応用する課題である。AI が経路の構成、下限と移行の証明案、検算を担当した。開いた経路の両端も閉路の基点も通常点とする。長さは一つの反復積分に現れる微分形式の個数で、必要な積分の本数や実行時間とは区別する。

* **開いた経路**　重さ $w$、深さ $\le d$ の通常の多重ゼータ値を、折れ線 $0\to(1+i)/2\to1$ 上の長さちょうど $w$ の積分で表せる。[分割を使った証明](ordinary.md)と[極の数の改良](alphabet.md)により、全ての重さで高々 $10(d+1)$ 個の有理数の極を共用できる。係数の分母は奇数にできる。[後続稿](../chord/README.md)では極と端点の取り方を変え、二文字に減らす。
* **閉路**　[前稿の正方形](../weightflow/onepath.md)を使い、基点 $1/2$ に戻る一つの閉路で長さ $w+1$ までのデータから復元する。[最終段の線形観測](readout.md)で必要な数を調べる。いずれの構成にも下記の O、D は使わない。
* **下限**　[仮定 O と D](theorem.md) はそれぞれ OpenAI の[周期の軌道に関する第 7.3 定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L3210-L3223)と[三点を除いた射影直線の算術像に関する結果](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/build/main.tex#L877-L1145)の指定部分。両方を前提に限り、積に分解できない重さ $w\ge3$ の成分があれば、この二つの長さは全ての滑らかなアフィン曲線を許しても最小となる。複素数での下限は条件付きである。例えば $\zeta(3)^2$ では最高の必須生成元は重さ 3 で、総重さ 6 から最短長を読めない。

[一般曲線の相対経路](relative.md) ｜ [円と端点](sphere.md) ｜ [片側の端点の除去](open.md) ｜ [整係数での降下](integral.md) ｜ [射影の分解](projectors.md) ｜ [重さと深さの同時制約](budgets.md)

## 符号グラフから来る係数

横磁場の最初の分裂係数を固定したグラフで取り出した後、行数 $h$ を固定して $N^{-r}$ の係数を取る。その指定されたモチーフ版を $S_{h,r}$ とする。[移行式](transfer.md)では、深さ $r$、重さ $w$ の方向 $F$ に沿う微分が
$$
 \partial_F(S_{h,r}/c_h)=
 -\frac{2r!}{r+1}(w+r-2)L_F
 [z^{h-w-r}]\frac{\mathcal M((r+1)z)}{\mathcal M(z)^{r+1}},
 \qquad \mathcal M(z)=\frac{\pi z}{\sin(\pi z)} .
$$
右端の級数は全ての非負偶数次で正である。消えた方向は行数を増やしても同じ次数では戻らない。一度残った方向はその後の全ての偶数行で残る。この違いは [Lie 方向を替える方法](../raising/README.md)と[一つ括弧を加える方法](../onebracket/README.md)で使う。

## 検算

[二経路の比較](numerical.md) ｜ [重さ 8](ordinary.txt) ｜ [重さ 11](depth3.txt) ｜ [移行式](transfer.txt) ｜ [符号表の二次項との照合](check_second.txt)

負閉路研究のディレクトリで次を実行する。通常の 9 本と、計算時間の長い重さ 11 の単独実行を分けた。数値的一致から最短性や代数的独立性は導かない。

~~~sh
python -B -X utf8 check.py --pathlength
python -B -X utf8 check.py --pathlength-full
~~~
