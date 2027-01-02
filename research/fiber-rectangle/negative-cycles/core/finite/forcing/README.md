# 二つの共鳴と有限時刻の極

**研究主導・原案は柴原勇太（corcondor）。柴原勇太と AI の共同研究。** 2027 年 1 月 2 日。未査読・未形式化。

[日本語研究稿](Force.pdf) ｜ [TeX 原稿](Force.tex) ｜ [前稿の留数と曲率](../orbittrace/README.md) ｜ [反復括弧と観測](../twoheights/README.md) ｜ [論文調査と応用先](../crossings/sources.md)

元の反復括弧 $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ の整数評価 $L_m$ を調べる作用素には、運動方程式 $\rho''=2\rho-2u\rho^2$ が付随する。形式解 $\rho\sim1/u$ を素数で還元した曲線で、無限遠の候補を有限時刻の極の留数によって区別する。前稿では未処理だった $p\equiv5\bmod6$ の極に、別の尺度が必要となる。

## 何が新しく分かったか

**1　有限時刻の分類。** 時間と従属変数を変換して $\ddot X=6X^2+g(\tau)$ とする。$z=u^2$ と置くと
$$
 \ddot g=0\ \longleftrightarrow\ P(z)=1250z^2-9375z+14553=0,
 \qquad
 g=0\ \longleftrightarrow\ Q(z)=625(z-1)^2+266=0
$$
（$u\ne0$）。前者は古典的なローラン展開の第六段の条件であり、後者から正標数に固有の枝が出る。$f=\lfloor p/6\rfloor$ とする。全非自明成分を通じて通常の枝は重複度込みで原則 $4f$ 枚。$p\equiv5\bmod6$ ではさらに符号を含む四時刻に、原則として各指数 $f+1$ の点がある。法 227 の $z=186$ の両符号だけは、通常の 37 枚が 36 枚に減り、追加の分岐指数が 38 から 39 に増える。法 2689 の $P$ の重根も重複度で処理する。

* [座標変換、一般点の単純性、零時刻を含む極の拡大](normalize.md)
* [中心の固定、未決定の二行と通常の極の正確な個数](chart.md)
* [第二の尺度、合流、分数べきと留数](scale.md)

**2　全素数の検査上限。** $p\ge13$、$r\in\mathbb F_p\setminus\{0,-1\}$、$j(r)$ は[前稿](../orbittrace/height.md)の最初の係数の差の番号とする。[有限の極における行列式](bound.md)から
$$
 j(r)<\infty\quad\Longrightarrow\quad j(r)\le(p^2-1)/6-1-2f .
$$
前稿より $2f$、元の二つの重みによる評価より合計 $3f$ 段改善する。第三候補ではさらに無限遠の寄与 $\sum_{i\ge2}(i-1)N_{2i}$ を引ける。主成分に属する極の事前判定は不要である。

**3　有限個の素数での分類。** [復元式 (12)](recovery.md) と [群の計算](groups.md) によれば、$13\le p\le257$ で $p\equiv5\bmod6$ の 26 素数全てで、主成分は次数 $1+pf$ を持ち、その幾何学的ガロア群は対称群となる。最大は法 257 の $S_{10795}$。前稿の 24 素数と合わせると計 50 素数で、37 と 79 の 2 例は既知の有理関数、残る 48 例は全次数に達する。これを全ての素数へ外挿していない。

**限界。** $j(r)$ の有限性を判定する上限は、$L_m$ の零点の深さの上限を意味しない。特定の重みを付けた観測の非消滅から等重みでの非消滅を結論していない。二進根が正整数そのものとなる可能性は残っている。

## 再現

このノートの三階層上にある negative-cycles ディレクトリで、Python 3、SymPy、python-flint と C++17 コンパイラを使用する。単独では --forcing を、前稿と一緒に照合するには次の一行を使う。

~~~text
python -B -X utf8 check.py --orbittrace --forcing
~~~

| 検算 | 使用するプログラムと出力 |
|---|---|
| 外力、終結式、合流点、上限の整数部分 | [transformation.py](transformation.py) ・ [結果](transformation.txt) |
| 法 227 での 38 点の差分 | [collision.py](collision.py) ・ [結果](collision.txt) |
| フロベニウス軌道の全ての選択 | [scenarios.py](scenarios.py) ・ [候補数](scenarios.txt) |
| 一つの軌道を独立に動かす条件 | [shapes.py](shapes.py) ・ [階数](shapes.txt) |
| 法 17 の二次拡大での符号 | [quadratic.py](quadratic.py) ・ [結果](quadratic.txt) |
| 残る 25 素数の判別式 | [phase.py](phase.py) ・ [検算値](phase.txt) |

前稿と同じ [留数の計算](../orbittrace/moments.cpp) と [終結式の補間](../orbittrace/resultant.cpp) を共有する。検算は 2 つの合同類を処理できるように拡張した。PDF はこのディレクトリで xelatex -no-shell-escape Force.tex を 2 回実行して作る。日本語用 Noto CJK フォントを使う。

## 文献と貢献

* [Kruskal・Joshi・Halburd の特異点解析、式 (2.17)–(2.19)](https://www.ucl.ac.uk/~ucahrha/Publications/Pond-97.pdf#page=16) を参考に、外力の二階微分を有限時刻を選ぶ条件として使った。パンルヴェ性は仮定していない。
* [Voloch の特性 $p$ のゼータ関数、§2](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7911.pdf#page=2) にも現れる三次曲線の隣り合う二係数を使う。ここで必要な打ち切りテイラー係数は本文で計算した。
* 群の議論は [Jones が記す Jordan の定理](https://arxiv.org/pdf/1209.5169#page=1)、交点数は [Martínez と Sombra の定理 2.9](https://www.maia.ub.edu/~sombra/publications/Arithmetic_BKK/arith_BKK.pdf#page=9) と前稿に基づく。
* 指標の直交性、標準基底、ハミング距離、複数の観測、1728 と虚数乗法、三次式と平均場、左右の楕円曲線、41 と二次体を結ぶ問いは柴原勇太が提案した。本稿の座標変換と局所解析、証明案の展開、実装、検算は AI が担当した。引用した外部の著者は本稿の共著者ではない。
