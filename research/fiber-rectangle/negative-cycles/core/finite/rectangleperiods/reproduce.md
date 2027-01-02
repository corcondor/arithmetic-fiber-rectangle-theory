# 長方形から読む反復括弧とゼータ値

2027年1月1日　研究主導・問題設定　柴原勇太（corcondor）  
今回の数式の導出、証明案、原稿作成と検算　ChatGPT

本稿は[算術繊維長方形理論](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/92c2eeb4840a36ac5f025b3c21ddd1214cea4b7c/research/fiber-rectangle)の重み・深さ方向への応用を検討した未査読の研究ノートである。数式の基礎とした既稿と外部文献は本稿13頁にまとめた。リポジトリ全体の監査や優先権調査は行っていない。

## 先に読む箇所

- 本稿の TeX は `NCV_rectangles_and_periods_ja.tex`。前稿の PDF と TeX（`NCV_general_brackets_ja`）には、二つの重み、行スピン数、漸化式と微分作用素の導出がある。組版には XeLaTeX、Noto Serif CJK JP、Noto Sans CJK JP、DejaVu Sans Mono、TikZ 等が必要。目次情報を反映するため2回コンパイルする。
- 元の評価の一般化には本稿2、5、11頁を参照。特に11頁では異なる全ての奇数対で深さ3の正値性を示した。法41での12頁の分類は長方形差分についての結論である。
- 複数の観測を組み合わせる目的には3、4、9、10頁を参照。元の評価に対する等重みでの全深さ非消滅は未解決。
- 6頁では長方形の列から二つの行列式を作る。7頁の非可換な積は順序を加えた別の観測。8頁の検査値はモチーフ版への持ち上げを指定している。数値の大小だけからモチーフ版の独立性を推論していない。

## 検算の内容

| プログラム | 確認すること |
|---|---|
| [check.py](check.py) | 二次格子、整数漸化式、微分作用素の三通りで照合 |
| [depth3.py](depth3.py) | 11頁の式を記号計算で検証、729対の特殊化、法41の全205類と各20通りの末尾 |
| [spectrum.py](spectrum.py) | 復元、最小漸化式の候補、Hankel 行列式と Smith 標準形 |
| [trees.py](trees.py) | 木と集合分割の合同式、複数深さの非消滅、参考として有限体上の楕円曲線の点数 |
| [period.py](period.py) | 切断式432件、指数積と対数の135件、奇数調和数。末尾の小数は参考値 |
| [rect_theory/reconstruct.py](rect_theory/reconstruct.py) | [三点値と六点上の復元の証明](rect_theory/reconstruct.md) |
| [rect_pad/rectangle.py](rect_pad/rectangle.py) | [二進下界と深さが2の冪の場合の証明](rect_pad/rectangle.md) |
| [rect_phys/weighted.py](rect_phys/weighted.py) | [二端点の記号、混合モーメントの導出、16行の識別の証明](rect_phys/weighted.md) |

## 再現手順

Python 3.10 以上。検算時に SymPy 1.14.0 と mpmath 1.3.0 を使用。展開したディレクトリの最上位から Bash で実行する。

```bash
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
set -eo pipefail
for f in check depth3 spectrum trees period rect_theory/reconstruct rect_phys/weighted rect_pad/rectangle
do
    python3 -B "$f.py" | diff -u "$f.txt" -
    echo "$f verified"
done
```

同名の .txt が保存した標準出力である。検算には assert を使うので -O を付けない。数値例は環境によって末尾の桁が変わり得る。楕円曲線の点数例と41での階数低下に因果関係を仮定しない。有限の検算と全称命題の証明は区別する。
