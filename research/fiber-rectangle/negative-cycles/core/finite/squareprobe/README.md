# 正の三角形相関から反復括弧をどう取り出すか

[日本語論文・白黒](Positive.pdf) ｜ [TeX](Positive.tex) ｜ [元の14頁](../hamming/Odd_forests_and_brackets.pdf) ｜ [発想と帰属](../../../ORIGINS.md) ｜ [検算の一覧](#検算と再現)

2027年1月1日。研究の原案、電荷をハミング距離で捉えること、負三角形の辺共有を許すこと、正測度と単一反復括弧の非消滅を結ぶ問いは柴原勇太（corcondor）による。柴原勇太と AI の共同研究。以下は未査読の導出で、Lean 未形式化。数値は模型の計算で、物理実験は行っていない。

**柴原の単一反復括弧非消滅予想は未解決。** 今回、元論文の二種類の測度から標準模型の指定した係数を取り出す式を得た。正測度の比較までできても、射影後の符号は決まらない。

## 一対の測度と標準模型

$h=4m+2=2d$、$m\ge2$、$k=m+1$、$N=2^{h-1}+3+2t$、$t\ge0$ とする。
$\Gamma_\pm^0$ は列積 $\pm1$ の全列型を用い、可変列対を反対の定数列対に戻したときの、標準模型の分裂係数 $\gamma_\pm/A_N$。$x=\tanh^2(|X_+-X_-|/N)$ 上で、可変列対の正測度を元論文の記号に従い $\mu_\pm$ と書く。$\rho=\mu_- -\mu_+$ と置く。

$$
  \boxed{\displaystyle
   \int(1-x)^d\,d\rho=\Gamma_-^0-\Gamma_+^0,\qquad
   \mathscr D_m\!\int p\,d\rho
       =-\frac{2^{h+1}h!(h-2)m!}{m+1}\,p(0)L_m.}
$$

最初は有限サイズでの恒等式である。二つ目で $\mathscr D_m$ は、既稿のモチーフ版への持ち上げで $N^{-(5m+2)}$ の係数を取り、重み $3m+2$、深さ $m$ に $G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$ を作用させる。$p$ は任意の固定した有理係数多項式。$-$ から $+$ を引くのは、平衡スピンを掛けると元の列積が反転するためである。[恒等式と射影の証明](fixed.md)

背景の電荷を全てゼロにした基準測度を $\mu_*$ とすると、固定した $h$ で区間 $0<x<1$ 全体に一様に

$$
  \frac{d\rho}{d\mu_*}(x)=
    \frac{2^{h+1}(h-1)!\zeta(h)}{N^h}
        \left(1+O_h(N^{-1})\right).
$$

さらに相対誤差は、十分大きな $n=N-2$ で絶対定数 $A,C$ を用いて $C h^A(4/3)^h/\sqrt n$ で押さえられる。**追加の定数列対がない場合にも**、$4/(3\sqrt2)<1$ なので十分大きな行数で差は全区間に台を持つ正測度となる。例外の候補は高々有限個。その上限を数値で与えたわけではない。[行数と距離に関する一様評価](uniform.md)

この範囲では $\rho$ のシフト付きモーメント行列は全て正定値になる。ところが各成分に $\mathscr D_m$ を施すと、正のシフトなら零行列、シフトなしでも左上の成分以外は全てゼロになる。残る一個の非消滅が元の予想である。別の符号因子を伴う積分表示が存在しないとまでは言えない。

## 空でない三角形観測だけで復元する

$2s$ 行の集合 $C$ を選び、残りの $h-2s$ 行で列積を指定する。$C$ 上では符号を自由に取るので列数は同じである。可変列 $w$ の上の完全マッチングの負三角形の符号積を観測する。

$$
 R_s=(-1)^d\,\mathbb E_w
 \left[\left(\prod_{i\in C} w_i\right)
       \left(\Gamma_{C^c,+}(w)-\Gamma_{C^c,-}(w)\right)\right].
$$

$s=0$ では元の測度差の質量 $R_0=\int d\rho$ が戻る。十分大きなサイズではすべての $R_s>0$ であり、次の式が成り立つ。

$$
 \boxed{\displaystyle
 \mathscr D_m\sum_{s=1}^{m+2}\binom{h-1}{2s}R_s
     =-\mathscr D_m R_0
     =\frac{2^{h+1}h!(h-2)m!}{m+1}L_m .}
$$

係数は特定の一行を避けて観測行を選ぶ個数。14行では、三角形を1〜5個使う観測から $L_3=1728$ が戻る。$s=0$ を含めた正の総和の射影はゼロで、その中に全深さで正負両方の射影がある。$R_s$ ごとにどの行の列積を指定するかを変える。[補集合の証明と14行の例](complement.md)

## 反復括弧の生成式で初めて得られるもの

$S=\sum c_i$、$\mathcal P_m$ は内部モーメントから各座標の二乗因子と既知の定数を除いた多項式で、$\mathcal P_m(\mathbf1)=L_m/4^{m-1}$。削除式から $\partial_1\cdots\partial_k(S\mathcal P_m)=0$ となる。従って二乗因子を除いた後なら、**一つの変数をゼロにした制限だけで全体を復元できる**。また、$S=0$ 上の法線方向の微分を $m-1$ 階まで使う別の復元がある。[フック型 Schur 多項式による証明](hooks.md)

この制約を使うと、可変列対を一つに固定し、背景の選び方に確率を与えるだけでも、三角形一つから等重みを復元できる。共通の基準と二つの背景分布を構成し、$x\,d(\mu^\pm-\mu^0)$ を全許容サイズで正測度にしつつ、質量の射影を互いに逆向きに指定できる。上の $\mu_\pm$ とは区別する。[一変数の構成](scalar.md) ｜ [14行の各8個の平方](scalar14.txt)

## ほかの取り出し方と限界

| 問い | 結果と証明 |
|---|---|
| 元の等重みをどのように平均で読むか | [積分核](kernel.md)と[実際の符号表](spin.md)。全深さで一つの正の相関から $16(-1)^{m+1}D_m(2m)!L_m$ を読む。$D_m=2^{2m+1}m^2(m-1)!$。 |
| 同じ背景で独立な可変列対は何対必要か | [鋭い範囲](pairs.md)。分配した行を全て使うとき、非零の例があるのは $\lceil(m+1)/2\rceil\le b\le m+1$。等重みそのものを復元する条件とは違う。 |
| 列対の個数からどう復元するか | [既稿の一次係数](../momenttransfer/centered.md)を[独立な列対の積分](replicas.md)で復元する。偶数深さでは最後の一対を省略できる。 |
| 等重みが消えると何が残るか | [モーメント行列](gram.md)。等重みの自己積がゼロでも交差項は非零。$3^m$ 次の部分行列の慣性を決定。 |
| 別の奇数重みや例外元を区別できるか | [両端の係数と階数](weights.md)。同じ重みの二系列を分離する検査と例外。 |
| 正値性を保つ背景の作り方は一意か | [全ての真部分行で一致する二つの分布](universal.md)と[複数の射影](simultaneous.md)。同一の観測を正に保ちながら両符号を作る。個々の一組のグラフへの主張とは区別する。 |
| 必要なラベル数をどう数えるか | [形式的な基底と最小性](labels.md)。使用する線形関係の範囲を限定して証明。 |
| 14行で二つの次数を同時に読めるか | [各9個の平方による構成](calibration.md)と[各8個による一変数の構成](scalar.md)。別々の格子検算からともに $16/3$。 |
| 実数としての独立性まで従うか | [モチーフ版の証明と実数への移行条件](periods.md)。実数版は全重みにわたる Hoffman 語の一次独立性を外部仮定として明記。 |

## 検算と再現

このフォルダから3階層上の研究索引のある場所で実行する。Python 3.10 以上、SymPy を使う。各プログラムはこのフォルダ内で単独でも実行できる。保存出力は UTF-8 のテキスト。assert を有効にする。

```sh
python -B -X utf8 check.py --square-probes
python -B -X utf8 check.py --hashes
```

| 検査 | プログラムと出力 |
|---|---|
| 元の二つの測度差、全区間での有限証明 | [fixed_density.py](fixed_density.py)・[結果](fixed_density.txt) |
| 補集合の観測、反転経路、単項式別の恒等式 | [complement.py](complement.py)・[結果](complement.txt) |
| 観測する列対数の差分 | [replicas.py](replicas.py)・[結果](replicas.txt) |
| 一変数の測度差、有限の反転経路 | [scalar_finite.py](scalar_finite.py)・[結果](scalar_finite.txt) |
| 14行、1次モーメントに対する背景と独立復元 | [scalar14.py](scalar14.py)・[結果](scalar14.txt)、[scalar_grid.py](scalar_grid.py)・[結果](scalar_grid.txt) |
| 14行、完全マッチングに対する背景と独立復元 | [design14.py](design14.py)・[結果](design14.txt)、[recover14.py](recover14.py)・[結果](recover14.txt) |
| 平方による同時指定とラベル数 | [cone_check.py](cone_check.py)・[結果](cone_check.txt)、[label_rank.py](label_rank.py)・[結果](label_rank.txt) |
| 完全マッチングの相関、有限の反転経路 | [spin_check.py](spin_check.py)・[結果](spin_check.txt) |
| 内部モーメントと法線方向の復元 | [grid_check.py](grid_check.py)・[結果](grid_check.txt)、[hooks.py](hooks.py)・[結果](hooks.txt) |
| 二座標の計算、異なる重みでの分離 | [opposite.py](opposite.py)・[結果](opposite.txt)、[symbols.py](symbols.py)・[結果](symbols.txt)、[two_grids.py](two_grids.py)・[結果](two_grids.txt) |

同じコマンドで[5進近似の別稿](../subpower/README.md)の [three_poles.py](../subpower/three_poles.py) も照合する。既稿の深さ上界、外部の数論の一般定理、連続極限の一様評価そのものを有限検算で証明したことにはならない。

日本語 PDF の再組版には XeLaTeX、Noto Serif CJK JP と Noto Sans CJK JP の Regular/Bold、Latin Modern Mono を使用。フォントがシステムにある状態でこのフォルダから次を2回実行する。

```sh
xelatex -no-shell-escape -halt-on-error Positive.tex
```
