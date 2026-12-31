# 負閉路と量子トンネルを結ぶテータ関数

[研究の索引](../../../README.md) ｜ [研究概要 PDF](NCV_theta_ja.pdf) ｜ [続編　モンスター群の作用と反復括弧の非消滅](extension/README.md)

2026年12月31日、柴原勇太（corcondor）原案に基づく AI 共同研究、未査読。先行研究上の優先権は主張しない。元の [第III部](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/soliton.tex) の閉路公式と弱磁場の経路和を入力とする。各節は単独で読めるように書いた。節ごとに記号を定義し直している。13スピンは正積側から負積側を引く。別例の二部グラフの符号順はその節に従う。

## 主な関係

$M_a$ は同じ $2a+1$ 頂点を使う負のハミルトン閉路を $a$ 本選ぶ方法の総数。$2a$ 行の交換のとき
$$
 \Delta b_{3a}=\frac{2^{2a-2}((a-1)!)^2}{((2a-2)!)^a}\Delta M_a
 =4(2a-1)!(a-1)!\log_2R_*(i).
$$
$R_*$ は電荷のテータ積の比。特に4行のとき、三角形対のテータ級数 $\Theta^\triangle$、辺のテータ級数 $\Theta^{\rm edge}$、虚数乗法の整数 $\mathcal M$、反転経路の有理関数 $F$ と組み合わせて
$$
 \boxed{\Delta M_2=\Delta b_6=[q^{11}]\Delta\Theta^\triangle
 =-\frac{[Q^6]\Delta\Theta^{\rm edge}}{128}
 =2\nu_{29}(\mathcal M_+/\mathcal M_-)
 =\frac{[z^4]F(z)}{8\beta_{4,N}}.}
$$
最後の式に限り弱磁場の設定を仮定する。$q=e^{2\pi i\tau}, Q=e^{\pi i\tau}$。13スピンでは全て48に等しい。$F(1)=\Delta\gamma_N/A_N$ では高次の効果も含む。$\gamma_N$ は弱磁場の分裂の先頭係数である。

| ファイル | 内容 |
|---|---|
| [charges/README.md](charges/README.md) | 一般の偶数行の有限差分、電荷のテータ積、四次・六次からの $j$、レイ類体での復元定理、8等分点 |
| [charges/thermal.md](charges/thermal.md) | 辺の格子、零横磁場の熱分配関数、2A・2B、自由エネルギー交点のガロア群 |
| [cross_cm/README.md](cross_cm/README.md) | 三角形対、符号付きトレース、環類体、強磁場と弱磁場、29進付値 |
| [cross_cm/family.md](cross_cm/family.md) | 奇素数長、5閉路のノルムと共有頂点数、4行の場合の対称差による別証 |
| [cross_tunnel/README.md](cross_tunnel/README.md) | テータ対数の期待値、素数次、モーメントからの $j$、全 $N\ge9$ における四次の一様下界 |
| [cross_monster/README.md](cross_monster/README.md) | 頂点素な閉路の組と指標。全長の負閉路数が一致する二部グラフを区別する例 |
| [cross_monster/tunnel.md](cross_monster/tunnel.md) | 反転経路の閉歩道、82状態の検算、ねじれた分母公式による全次数の係数 |
| NCV_theta_ja.typ | 6頁の概要版の Typst 原稿 |

## 再現方法

Python 3.10 以上で、展開したこのディレクトリから次を実行する。パッケージのバージョンは今回の検算環境に合わせた。PDF の組版には Typst と Noto CJK フォントを別途用いる。

~~~sh
python3 -m pip install mpmath==1.3.0 sympy==1.14.0 python-flint==0.9.0
python3 -B run.py
~~~

7本の出力を同梱した記録と比較する。5閉路の特異モジュラスの計算には python-flint の誤差保証つき複素球を使う。電荷の共役値の逆変換とテータ微分の数値照合は mpmath による近似検算であり、証明は本文の解析的な議論による。グラフの個数、反転経路和、有限体での因数分解は整数・有理数または有限体上で計算する。

## 適用範囲

電荷のテータ積と辺のテータ級数は異なる構成であり、同じ対象を数え直している箇所は各証明で特定した。モンスター加群の指標は補助生成関数の係数として現れる。物理的なヒルベルト空間がモンスター群の表現を持つことは導いていない。温度の対応は零横磁場の模型に限られる。単一反復括弧の全次数非消滅や一般化リーマン予想は仮定も証明もしていない。
