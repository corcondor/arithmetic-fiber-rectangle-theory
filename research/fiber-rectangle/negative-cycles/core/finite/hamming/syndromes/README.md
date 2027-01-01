# ハミング符号と反復括弧の繰上がり

柴原勇太（corcondor）の研究とハミング符号の応用提案に基づき、ChatGPT が証明案・検算・組版を作成した。未査読で、全次数非消滅の証明は含まない。

**電荷をハミング距離として読み、負三角形の多体相関からハミング符号へ進み、リード・マラー符号の高次検査を元の微分作用素の漸化式と組み合わせるという情報理論上の着眼と研究方針は、研究を主導した柴原勇太（corcondor）本人による。**

[日本語稿・白黒10頁](Syndromes_JA.pdf) ｜ [TeX](Syndromes_JA.tex) ｜ [引用論文と研究の経緯](sources.md) ｜ [検算](verify.py) ｜ [保存出力](verify.txt) ｜ [ローラン係数](laurent.py)

## 検算

Python 3.10 以上の標準ライブラリのみを使う。最適化オプションを付けずに実行する。

    python3 -B verify.py
    python3 -B verify.py | diff -u verify.txt -

- constants は5、6、10頁のローラン係数の有限計算。法32でパラメータを 1 mod 4 の全剰余に渡って確認する。R の二値は法65536で求める。係数は法ごとに整数係数多項式なので有限検査が適用できる。
- direct は m=1,…,89 について別系統の有理数演算で W, f と双対行を直接構成する。下位9桁について単項式検査からの復元、ハミング球の被覆、4の位で各球の復元、整数の繰上がりを検算する。このテスト範囲は定理の適用範囲を制限しない。
- distribution は下位語の個数を、code は [7,4,3] の全16語と下位語7,9の直積を検算する。大きい深さでの付値分布は証明式から算出し、L を直接再計算していない。
- 9頁の間隔評価は本文の一般証明による。コードは証明支援系による形式検証ではない。

## 版面と資料

Syndromes_JA.tex を XeLaTeX で2回処理する。フォントは Noto Serif CJK JP, Noto Sans CJK JP, DejaVu Serif, DejaVu Sans Mono。印刷用の図は TikZ で作図した。

前稿 Dual_digits の双対行と Laurent 多項式計算を再利用した。laurent.py は下記の residue.py から出力を H,z,w,U,微分作用素に拡張したもの。H の定数係数が R となる。w の反復は法2で線形化の二乗が零であることから2回で1桁以上、G の反復は係数2から1回で1桁以上進む。どちらも最終方程式への代入で検算する。

- https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/1b89b0f0a1c98ce76c1c02f40fdc7a9710833468/research/fiber-rectangle/negative-cycles/core/finite/hamming/dyadic.md
- https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/1b89b0f0a1c98ce76c1c02f40fdc7a9710833468/research/fiber-rectangle/negative-cycles/core/finite/hamming/residue.py
- R. W. Hamming (1950), https://doi.org/10.1002/j.1538-7305.1950.tb00463.x
- E. Abbe, A. Shpilka, M. Ye, https://arxiv.org/abs/2002.03317
- S. Kaji, T. Maeno, K. Nuida, Y. Numata, https://arxiv.org/abs/1506.02742
