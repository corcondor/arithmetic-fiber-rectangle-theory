# ハミング符号と反復括弧の繰上がり

柴原勇太（corcondor）の研究とハミング符号の応用提案に基づき、ChatGPT が証明案・検算・組版を作成した。未査読で、全次数非消滅の証明は含まない。

**電荷をハミング距離として読み、負三角形の多体相関からハミング符号へ進み、リード・マラー符号の高次検査を元の微分作用素の漸化式と組み合わせるという情報理論上の着眼と研究方針は、研究を主導した柴原勇太（corcondor）本人による。**

[日本語稿・白黒10頁](Syndromes_JA.pdf) ｜ [TeX](Syndromes_JA.tex) ｜ [引用論文と研究の経緯](sources.md) ｜ [検算](verify.py) ｜ [保存出力](verify.txt) ｜ [ローラン係数](laurent.py)

## 再検証と新しい評価

[随伴・各項の監査](audit.md) ｜ [分布・移行・指定桁の監査](review.md) ｜ [正方向の多項式恒等式](poles.md) ｜ [留数と指定桁の短縮](sharp.md) ｜ [円板による証明](disks.md) ｜ [高さによる判定](height.md)

原稿 PDF は初稿のまま保存した。移行定理 §2 の変化量について、付値の下界であることを明記した。元の結論に必要なのはこの下界である。

- **任意の深さで成立すること。** $q$ 桁を $8q+23$ 項以内で計算できる。さらに $Q_m=3m\log_2 m+O(m)$ の明示的な桁数で、零か非零かを判定できる。必ず 1 が出るという主張は別に証明する必要がある。
- **最初の 1 が現れる桁。** [二進円板による分類](disks.md) では、印を付けた少数の剰余類と一つの大きい添字への接近を除いて上限を得た。後者には単純根との距離公式がある。
- **長い相殺の個数。** [円板による系](disks.md) と [局所補間による別証](localized.md) は、ある絶対定数 $C$ に対して $v(c_m)\ge C\log_2 X(1+\log^*X)$ となる $1\le m\le X$ を $O(X^{106/351})$ 個に抑える。零点だけの既存上界は下記を参照。

## 整数の和で何が残るか

[日本語稿](Syndromes_JA.pdf) の続編。$v=\nu_2,\ v(0)=+\infty$ とし、$c_m=L_m/(4^{m-1}(m-1)!)=\sum_k A_{m,k}$ と書く。$g$ は全項のうち最も低い 1 の位置、$h$ は補助二項係数の繰上がり数である。どちらも最下位を第0桁とする。以下は未査読の証明案で、Lean による形式化は行っていない。

| 問い | 得られた結論 | 証明・実装 |
|---|---|---|
| 最初の項はどの桁か | 全深さで $g=s((m-1)\mathbin{\&}T)$。この桁に立つ項の位置を一つ明示できる | [随伴方程式と高次検査 §7](branch.md)・[検算](branch.py) |
| 和でも 1 が残るか | $\min(v(c_m),g+2)=\min(h,g+2)$。従って $h\le g+1$ なら非零 | [負方向の項の排除と2桁の証明](branch.md) |
| 何度も伝播するときはどうか | 下位語 9, 41, 89 と16桁の反復構成で $v(c_m)=h-6,h+1,h$。任意の二元符号を埋め込める | [構成と証明](transfer.md)・[検算](transfer.py) |
| 最小の桁から $q$ 桁を読むのに何項必要か | 全ての $m,q\ge1$ で高々 $8q+23$ 個のずらした二項係数で足りる。分母が零でも適用できる | [短縮の証明](sharp.md)・[精度の証明](window.md)・[コード](window.py)・[出力](window.txt) |
| 検出までに何桁進むか | $1\le m\le X$ で $(v(c_m)-g)/\log_2 X$ は確率で $1/4$ に収束する。一定桁の検出では一般に足りない | [桁数の証明 §4](window.md)・[二進分布の補遺](tight.md) |
| 下位語だけでどこまで予測できるか | 付値と $h$ の差を有限の二進ラベルから予測し、別の条件で保証できる | [深さのビットに対する検査](decoder.md)・[コード](check_decoder.py) |

**例。** 深さ89の4の位では4個の位置の XOR が零になる。二次検査で位置を復元してから整数で足すと、和で最初に残るのは32の位である。この例から作れる深さ $73\,131\,884\,633$ では $g=4,\ h=8,\ v(c_m)=8$ となる。同じ移行定理は桁数を制限しない。[基準値](transfer.txt)・[移行後の照合](window.txt)

## 極端に長い相殺と零点

[全体での上界](global.md) は $v(c_m)\ge X^{1/4}/30$ となる $m\le X$ を、完全相殺を含めて $O(X^{106/351})$ 個に抑える。**零点だけ**の上界では [既稿の区間定理](../../cusp/README.md) の方が強い。ここで数えた集合には、非零でも二進付値が極端に高い例が含まれる。[二つの合同類](jet.md)・[適用範囲の拡張](jet_general.md)・[係数行列の検算](jet_certificate.py)・[出力](jet_certificate.txt)

全正整数での非消滅には、残った一個の深さについても、いつか整数和に 1 が現れることを保証する必要がある。分布の極限と零点数の上界だけでは足りない。

## 続編の再現手順

このディレクトリから次を実行する。最初のコマンドは前稿を含む9本の出力を照合する。2行目は指定桁だけの検査である。後者は桁数に応じて大きな表を使う。

```sh
python3 -B ../../../../check.py --syndromes
python3 -B window.py | diff -u window.txt -
```

## 前稿の検算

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
