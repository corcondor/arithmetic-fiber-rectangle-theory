# 引用文献と導出の対応

**電荷をハミング距離として読み、負三角形の多体相関からハミング符号へ進み、リード・マラー符号の高次検査を元の微分作用素の漸化式と組み合わせるという情報理論上の着眼と研究方針は、研究を主導した柴原勇太（corcondor）本人による。** ChatGPT が証明案を組み立て、検算コード・図・原稿を作成した。独立査読や優先権の認定は行っていない。

## 符号と整数加算

1. R. W. Hamming, [Error Detecting and Error Correcting Codes](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x), Bell System Technical Journal 29 (1950), 147–160. [日本語稿](Syndromes_JA.pdf) 3–4頁の位置検査に対応する。列番号は 1 から $2^\ell-1$。深さを超える位置に 0 を詰める。4頁の六つは検査の**群**の個数で、各群では位置の各桁と全体の偶奇を調べる。
2. E. Abbe, A. Shpilka and M. Ye, [Reed–Muller Codes: Theory and Algorithms](https://arxiv.org/abs/2002.03317v2), §II-A, Definition 1. 3頁 (5) は位置番号に対する次数 1 から $j$ までの平方自由単項式の評価行を使う。定理2は微分作用素から従う (1), (4) によって復元候補を制限している。
3. S. Kaji, T. Maeno, K. Nuida and Y. Numata, [Polynomial Expressions of Carries in p-ary Arithmetics](https://arxiv.org/abs/1506.02742v3), §3, Example 1. 二進加算の基本対称式を参照した。先行研究は同プレプリント v3 の著者注も参照。
4. W. Kositwattanarerk and F. Oggier, [Connections Between Construction D and Related Constructions of Lattices](https://arxiv.org/abs/1308.6175v2), Corollary 3 の周辺。各桁での成分積と繰上がりの背景資料。この文献から完全相殺の不可能性を仮定していない。

## この研究で使った原典と実装

- [研究の発端と分担](../../../../ORIGINS.md) ｜ [負三角形と奇数次数の森](../README.md) ｜ [有限サイズ補正からの経路](../../README.md)
- [二進解析の先行稿](../dyadic.md) ｜ [先行実装](../residue.py) ｜ [導出に使った版](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/1b89b0f0a1c98ce76c1c02f40fdc7a9710833468/research/fiber-rectangle/negative-cycles/core/finite/hamming/dyadic.md)
- [TeX 原稿](Syndromes_JA.tex) ｜ [微分漸化式・単項式検査・整数加算](verify.py) ｜ [ローラン係数](laurent.py) ｜ [期待出力](verify.txt)

5頁での指数関数は $z=0$ の形式級数として解釈する。係数の両端が二進的に零に収束するローラン級数として使うときは、6頁の対数補正を施した表示を用いる。符号語の最小距離を調べる8頁の構成と、3頁で各項の位置を復元する検査では、符号を適用する対象が異なる。
