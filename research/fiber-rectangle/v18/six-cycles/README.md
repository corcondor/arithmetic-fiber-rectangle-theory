# 長方形の混合差分と負6閉路数

算術繊維長方形論の第XVIII部補論を出発点にした研究ノート。未査読・Lean未形式化です。

- NCV_rectangles_and_six_cycles.pdf と同名の TeX 原稿に、四列積による分類、列の本数を減らす構成、完全グラフ上の負6閉路数の公式を収録しました。
- verify_rectangular_cycles.py は Python 3.10 以降の標準ライブラリで動作します。最小頂点を始点にし、向きを一つに決め、単純無向閉路を列挙します。基準の符号と、反転する列を表すビットの集合を合わせて集計します。各関数での計数には長方形の公式を使いません。
- verification.txt は検算結果です。関数を表示したビット列は左からラベル 0,1,2,3 の順です。K9 と K17 の検算では f(0)=0 としています。K9 は全長、K17 は長さ3から6の検算です。重複度を付けた大きな例の類数は定理から計算した値です。

検算は python3 verify_rectangular_cycles.py で実行してください。assert を有効にするため -O は付けません。組版は XeLaTeX で行い、Noto Serif CJK JP と Noto Sans CJK JP を使います。

参照した研究稿
https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/73220a0ca5e25ff9d193ccc717a6f6e960e04b63/research/fiber-rectangle/v18/characters.tex
