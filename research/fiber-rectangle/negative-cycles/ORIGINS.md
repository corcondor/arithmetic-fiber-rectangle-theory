# クロネッカーのデルタから標準基底へ

柴原勇太（Yuta Shibahara、GitHub [corcondor](https://github.com/corcondor)）の研究記録。2026年12月29日。以下は本人が説明した発想の順序と、照合できる公開稿の所在を分けて残したものです。数学上の優先権や独立査読についての認定は行っていません。

## 臨界点の平方根と最初の不一致

2027年1月2日。**柴原勇太（corcondor）**が、ハミング距離で相殺を読む考えを発展させ、微分方程式が決める二進平方根の部分語複雑度・正規性を調べるよう提案した。高精度展開と LLL による代数関係の探索も柴原の提案である。

[日本語稿](core/finite/hamming/words/Bit_windows.pdf)で ChatGPT は、原点と逆変数による二経路の計算、一次変分から得た語との一致長の定理、零点の間隔と条件付き有限性の証明案、[再現用コード](core/finite/hamming/words/README.md)を作成した。平方根の正規性と全次数の非消滅は未解決である。

## 二進臨界点と奇素数の併用

2027年1月2日。**柴原勇太（corcondor）**は、ハミング距離に着目した研究を、整数加算後の相殺を決めるビットの追跡へと発展させた。次いで、二進で最後まで残る二つの臨界点を奇素数で検出する方針を提示し、剰余類ごとの等比則の行列証明と数値表を共有した。

[研究稿](core/finite/hamming/escape/Critical_words.pdf)では、ChatGPT が既稿との照合、乗数の閉路和、基準語を生成する二進平方根の特定、13素数による間隔の検査、二進行列式と部分語の種類数による制約、[再現用コード](core/finite/hamming/escape/README.md)の作成を担当した。全点の有限素数による検出と全次数非消滅は未解決である。

## 隣り合う二進桁の交換と相殺の長さ

2027年1月2日。研究を主導した**柴原勇太（corcondor）**は、電荷をハミング距離で表すことと、負三角形の辺共有を許して観測次数を広げることを提案した。さらに同じハミング重みでも「どのビットが整数加算後の相殺を決めるか」と問い、立方根位相の符号反転予測、Padé 極、二進付値の比較図を提示した。

この着眼に基づき ChatGPT が、[双対行と隣接桁の交換の証明案](core/finite/hamming/bits/Hamming_bits.pdf)、[補遺](core/finite/hamming/bits/rows.pdf)、[再現用プログラムと出典](core/finite/hamming/bits/README.md)を作成した。特定の無限族で、下位から最初に異なる桁が規格化した和の付値を与える。全次数非消滅予想と WKB 主項の決定は未解決である。

## 情報理論による着眼と整数加算後の相殺

2027年1月1日。**電荷をハミング距離として読み、負三角形の多体相関からハミング符号へ進み、リード・マラー符号の高次検査を元の微分作用素の漸化式と組み合わせるという情報理論上の着眼と研究方針は、研究を主導した柴原勇太（corcondor）本人による。** 柴原が提起したのは、各項の位置を検出できても整数の和では完全に消える可能性をどう排除するか、という問いである。

[検査式と繰上がりの研究記録](core/finite/hamming/syndromes/README.md)では、ChatGPT がこの方針に沿って双対行の復元と付値評価の証明案を導出し、検算、作図、原稿作成を担当した。続編では、[各項を復元した後に生じる繰上がりを制御する構成](core/finite/hamming/syndromes/transfer.md) と [和の指定桁を直接求める公式](core/finite/hamming/syndromes/window.md) を導き、異なる経路から照合した。[参照論文と既存の導出](core/finite/hamming/syndromes/sources.md)を区別して記録した。全正整数での非消滅は未解決。

柴原が続いて提案したのは、正方向のローラン項と整数加算後の指定桁の公式を組み合わせ、検出が全深さで有限桁以内に起きるかを問うことだった。ChatGPT は[前稿を再検証](core/finite/hamming/syndromes/review.md)し、[留数の分離](core/finite/hamming/syndromes/sharp.md)、[二進円板での例外の分類](core/finite/hamming/syndromes/disks.md)、[零と長い相殺を区別する高さ評価](core/finite/hamming/syndromes/height.md)の証明案と検算コードを作成した。残る例外では正整数と二進根の一致などを排除できていない。

[二進付値の分布と補間の稿](core/finite/binaryresidue/README.md)では、柴原勇太の上記の方針を受け、ChatGPT が逆関数の座標を使った極の消去、補正量の分布、指定桁の合同類別補間、長い相殺を数える行列式の改良を導出し、検算と執筆を担当した。柴原が提案した OpenAI の公開研究を調べる方針に沿い、参照した原典と今回の証明で実際に使った補題を区別した。

## 良い素数の表の延長と法 6 の偏り

2027 年 1 月 2 日　[15,000 までの表と条件付き定理](core/finite/goodprimes/README.md)。原案・研究主導は柴原勇太（corcondor）。$L_n$ の非消滅、合同式と良い素数、任意の次数・深さで多体相関が現れるかという問いは同氏に帰属する。前回の共同作業で AI（Antigravity）が高速な計算プログラム、10,001〜11,000 の表、$U_p$ だけのモーメント条件、法 6 の偏りの指摘を提示した。AI（Claude）はプログラムの独立照合、11,001〜15,000 の全数計算と 30,000 までの双子素数の探索、確認用の区間での検定、定理の証明の書き直しと検算、[グラフ・物理・算術による言語化](core/finite/goodprimes/meaning.md) を担当した。

## 二つの共鳴と有限時刻の極

2027 年 1 月 2 日　[有限の極の分類と留数の復元](core/finite/forcing/README.md)。原案・研究主導は柴原勇太（corcondor）。高次相関を複数の観測で復元する問題、反復括弧、1728 と虚数乗法、三次式とイジング模型、左右の楕円曲線、41 と二次体を結ぶ着想は同氏に帰属する。AI は既稿と Kruskal・Joshi・Halburd の特異点解析を基に、強制項の零点と二階微分の零点を分ける証明、法 227 の合流、交点数と群の検算を担当した。

## 複数の留数で曲線の成分を絞る

2027 年 1 月 2 日　[留数と曲率](core/finite/orbittrace/README.md)。研究の原案、指標の直交性と標準基底、ハミング距離、複数の観測から失われた情報を取り出す問いは柴原勇太（corcondor）が提案した。1728 と虚数乗法、三次式と平均場、左右の楕円曲線を使う案、41 と二次体の問いも同氏による。今回 AI は既稿の極の局所理論を基に、測る微分形式を変更する方法、反射恒等式、有限の極の重複度、交点数の改良、群の計算を導出し、再現コードと証明案を作成した。OpenAI の研究原稿の著者はこの結果の共同研究者ではない。

## 重みを追加したときの上位二係数

2027 年 1 月 2 日　[一つの括弧から相殺の中身を復元する](core/finite/twoheights/README.md)。研究の原案、指標の直交性と標準基底、ハミング距離による情報の読み出し、整数加算後の桁、全ての位置に等しい重みを戻した場合についての問いは柴原勇太（corcondor）が提案した。今回 AI は一次変分の上位二係数を取り出す方法、分割差分・素数・丸めを使った証明案、検算と文章化を担当した。元の固定対の全深さ非消滅は未解決である。

## 等重みのまま観測を増やす

2027 年 1 月 2 日　[曲線の経路](core/finite/pathlength/README.md) ｜ [Lie 元と等重みでの独立性](core/finite/raising/README.md) ｜ [二文字の経路と二進の一桁](core/finite/chord/README.md) ｜ [混合モーメントの復元](core/finite/onebracket/README.md)。

発案・研究主導は柴原勇太（corcondor）。負閉路と量子多体相関をつなぎ、ハミング距離、整数加算後の桁、順序を区別する複数の観測から等重みでの完全相殺を問うこと、OpenAI の原稿を含む広い分野の手法をこの問題に生かす方針を提案した。$L_3=1728$ と虚数乗法、三次式と楕円曲線・平均場、左右の曲線とモジュラー形式、41 と虚二次体との関連をそれぞれ問うたのも柴原である。

AI は先行稿と外部定理の条件を調べ、特異点を避ける経路、閉路の長さの条件付き下限、グラフの行数を変える移行式、深さ 9 の操作、分母と残る桁の分類、一次変分による等重みからの復元の証明案、実装と検算を担当した。既存の多重ゼータ値の理論や OpenAI 原稿を共同研究の成果とはしていない。実数値の独立性について仮定した範囲は[ここ](core/finite/pathlength/theorem.md)に記した。

## 桁の一致を二つの深さで比較する

2027年1月2日　[反復括弧の相殺と二つの二進尺度](core/finite/bitcurve/README.md)。単一の反復括弧という問題、ハミング距離、整数の加算後の相殺を決めるビット、複数の検査を組み合わせるという着想は柴原勇太（corcondor）による。AI は二尺度の差を取る方法、留数の導関数を求める自己随伴方程式、部分空間定理の適用、有限の格子点検査、組版を担当した。前稿の平方根、基準語と13素数の剰余表を引き継いだ。別稿の[二進語](core/finite/hamming/words/README.md)に間隔2,026と無限個の零点から超越性への含意が既出。今回、二進語の領域全体に対しても間隔8,212まで拡張した。

## 等重みのまま二つの重みの範囲を広げる

2027年1月2日　[符号と非消滅](core/finite/resonance/README.md)。単一の反復 Lie 括弧に注目する着想、重みを一般化してから等重みに戻す問い、分野を越えて証明法を探す方針は柴原勇太（corcondor）による。AI が整数の随伴公式、二つの端が重なる項の抽出、経路と積分による評価、有限探索と再計算、論文作成を担当した。

## 観測量を広げる提案と今回の導出

2027年1月2日　[等重みと周期の研究](core/finite/weightflow/README.md)および[グラフと量子交換の研究](core/finite/crossings/README.md)は柴原勇太（corcondor）と AI の共同研究である。研究の原案、クロネッカーのデルタによる直交性と標準基底の抽出、フーリエ解析・量子力学の摂動論との対応、$h(t)$ の発想は柴原本人による。$L_3=1728$ から $j$ 不変量と虚数乗法を考える問い、$R(x)$ と楕円曲線・イジング平均場の問い、三次差 $-6912$ を左右の曲線で説明して $L_r$ をモジュラー形式で表す問い、$m_{41}=2$ から虚二次体との関係を問う発想も柴原に帰属する。

柴原が主導した追加検査、ハミング距離、正方向のローラン項と整数加算後の指定桁の比較、等重みへの特殊化、OpenAI を含む広い領域の研究を使って証明を進める方針に基づく。AI が今回の文献照合、誤差評価、奇素数の合同式、切断位置を変えた三角行列、分岐点を動かす復元、正則閉路の削減、対状態と交換模型の拡張を導出し、検算と執筆を担当した。既存の結果と新しい応用の区分は[出典ノート](core/finite/crossings/sources.md)に記した。全深さ予想、素数 41 の全現象に対する共通原因、実験による確認は今回の結論に含めていない。

## 下位桁から付値をどこまで予測できるか

[条件付き局所極限と情報量](core/finite/carrylaw/entropy.md)（2027年1月1日）は、柴原勇太（corcondor）が提起した情報理論による研究方針と、正方向のローラン項および整数加算後の桁に関する発想に基づく。AI が桁和のフーリエ係数を二段ずつ扱う評価、傾きの平均、局所極限と条件付きエントロピーの証明案を導出し、実装、検算、原稿作成を担当した。全次数非消滅と一点の頻度は区別している。

## 同じ括弧が正のモーメントに残る次数

2027年1月1日。柴原勇太（corcondor）は、奇数次数の森による三角形観測の正測度と、単一反復括弧によるモチーフ版の検査を結ぶ恒等式を求めた。さらに、局所合同式を保存してしまう比較多項式を踏まえ、リー括弧の生成規則に由来する制約を調べる方針を提起した。

[続編](core/finite/rankflow/README.md)は柴原勇太と AI の共同研究である。ChatGPT が、一つの測度に対する三つのモーメントによる復元、順位の差分方程式による検査、交互の根号の枝と元の枝を二進円板で比べる方法の導出、検算と原稿作成を担当した。元の全次数非消滅予想は未解決である。

[偶奇分解の稿](core/finite/parityflow/README.md)も、柴原が提案した元の生成規則の制約を探る共同研究である。ChatGPT が偶数移動量の交換子を使った規格化と深さ4ごとの二進級数の計算、検算、原稿作成を担当した。

## 正測度から元の反復括弧を読めるか

2027年1月1日。柴原勇太（corcondor）が、負三角形の同時観測を奇数次数の森で捉えた研究を踏まえ、可変列一対から得られる正測度と、標準模型のモチーフ版多重ゼータ値への射影を結ぶ恒等式を探すよう提案した。特に、積分の符号を制御して単一反復括弧の非消滅を示せるか、という問いが出発点である。

[今回の共同研究](core/finite/squareprobe/README.md)では、ChatGPT が二つの測度の比較、補集合のマッチングによる復元、背景の分布を変える方法の導出・検算と原稿の作成を担当した。列対の個数の一次係数から復元する発想は[先行する補論の第4節](core/finite/momenttransfer/centered.md)にある。射影が正値性を一般に保存しないため、等重みの全次数非消滅は結論していない。

## ハミング距離と三角形の辺共有による多体相関の強化

2027年1月1日、柴原勇太（corcondor）本人の説明に基づく記録です。**電荷をハミング距離で捉え、三角形どうしの辺共有を許して多体相関の次数を広げるという情報理論に基づく着想は、柴原勇太が本研究で提案したものです。**

柴原は、スピン配置 $s$ と符号列 $T_j$ を二つの符号語とみなし、電荷 $q_j=h-2d_H(s,T_j)$ を、どの座標を観測すれば二表の違いを読み取れるかという問いに結び付けました。どの一行を消しても列の多重集合が一致する二表では、向きを選んで

$$
\Delta\sum_j z^{d_H(s,T_j)}=k\left(\prod_i s_i\right)(1-z)^h
$$

となります。14行の平衡配置で各列型を一本ずつ使うと、距離 $d$ の列数差は $(-1)^{d+1}\binom{14}{d}$ です。距離の13次以下の多項式では差が消え、14次のモーメントで初めて差が出ます。

さらに柴原は、同じ列頂点を使う三角形の選び方を、行を二つずつ別々の対にする構成から、一つの行と列を結ぶ辺を複数の三角形で共有する構成へ広げました。14行では7対の構成に加えて、中心の行と他の13行を結ぶ星で13体相関を観測できます。星の13個からどれか一つでも外すと二表の同時分布は一致します。ここで数えているのは指定した三角形の個数であり、上の距離モーメントの次数とは区別します。

この着想をもとに、同時分布の差が選んだ集合全体で初めて現れる必要十分条件を、行対のグラフが「全頂点の次数が奇数の森」となることとして定式化しました。既稿の選択則 $h=4m+2$ を使うと、観測を選び分けて $2m+1\le r\le4m+1$ の各整数を実現できます。極小 $T$-join の既知の性質を用いた証明の整理、検算コード、作図と組版には ChatGPT が協力しました。

[論文 §§1–3 と図1](core/finite/hamming/Odd_forests_and_brackets.pdf) ｜ [検算と証明の範囲](core/finite/hamming/README.md)

## 1728、三次式、左右の楕円曲線、素数41についての四つの着想

2026年12月31日に柴原勇太（corcondor）が説明した発想の経緯を記録します。以下の四つの問いは、いずれも**柴原勇太が提案しました**。各稿での定式化、証明の検討、計算と文章化は**柴原勇太 × AI の共同研究**です。

1. **1728と虚数乗法**　柴原が元の反復括弧の値 $L_3=1728$ を見て、楕円曲線の $j$ 不変量や虚数乗法との関係を調べることを提案しました。[第IX稿](core/finite/ninth/README.md)で候補を比較し、[第X稿](core/finite/tenth/bridge.md)で規格化を固定した二次変化の式と逆定理を導きました。
2. **三次式と物理**　素数のモーメントに現れた $R(X)=(X-1)(X-3)(X-4)$ が、楕円曲線やイジング模型の平均場近似の自己無撞着方程式と関係するのではないか、と柴原が問いかけました。[第IX稿の導出](core/finite/ninth/ising.md)では楕円曲線の構成、実根の対応、集団磁化の時間発展を区別しています。
3. **左右の曲線と高次係数**　三次項に残った差 $-6912$ の理由を調べ、左右の楕円曲線を両方使って $L_4,L_5$、さらに一般の $L_r$ をモジュラー形式で表す方針を柴原が提案しました。[第XI稿](core/finite/eleventh/modular.md)で左右の平均と尺度の寄与を分けました。
4. **41と虚二次体**　[第XIII稿のフーリエ極限](core/finite/thirteenth/trace.md)で $m_p=1$ とする中、$m_{41}=2$ とした点に柴原が着目し、41という数から虚二次体との関係を調べることを提案しました。この問いの帰属と、特定の体がこの例外を説明できるかどうかの数学的判定は区別します。

この四つの問いから、[正方格子と六角格子のフーリエ係数を組み合わせる研究](core/finite/cm_modes/README.md)に進みました。二つの格子から理想気体を作り、同じ準位別占有数を異なる次数で観測する定式化と検算は柴原勇太と AI の共同研究です。第 XV 稿の[三次変形](core/finite/fifteenth/norm41.md)と、この理想気体に対応するランダムウォークで、同じ比 $41/72$ が現れる条件を明記しました。

このうち 41 と虚二次体についての柴原の問いを、[元のイジング模型の交点](core/ordering/README.md)からも調べました。二つの系の弱磁場での交点を使う定式化、ガウス整数のノルムと負のペル方程式による分類、4 行でのトンネル分裂係数の一様評価は、柴原勇太と AI の共同研究です。

柴原が提案した $L_3=1728$ と虚数乗法の関係、41 と虚二次体の関係を続けて、[17 個のブロックスピンと 8 項の和](core/ordering/orbits.md)を調べました。二つの和を使った第 16 稿の固有値の近似、トレースの誤差、整環を変える構成は柴原勇太と AI の共同研究です。

柴原の 1728 と虚数乗法、41 と虚二次体に関する問いから、[第 16 稿の行列式の実固有値と有向グラフ](core/spectrum/README.md)に進みました。48 辺の最小性、実数での符号によるノルムの制約、非負行列の構成と原始閉歩道の量子模型は柴原勇太と AI の共同研究です。

柴原が提案した直交性と基底の選択を量子力学に結び付ける考えから、[閉歩道の重みをエネルギーモーメントにできる条件](core/spectrum/moments.md)を調べました。直交化の残差、二つの長さの混合、単一ゼータ値から二つ目の固有値を取り出す計算は柴原勇太と AI の共同研究です。

柴原が問いかけたフーリエ解析と量子力学との対応を、[第 16 稿の行列の余弦係数](core/spectrum/fourier.md)で調べました。全次数での非実固有値の下界、補助格子気体、トレースの積分公式と虚時間相関の制限は柴原勇太と AI の共同研究です。

柴原が $L_3=1728$ から虚数乗法に着目した問いと、$m_{41}=2$ から虚二次体との関係を考えた問いを、[固有値を復元するために必要な特異モジュライ](core/spectrum/fields.md)で結びました。符号表からトレースを選ぶ構成、分母の最適化、分解体と素数密度、全次数の局所条件は柴原勇太と AI の共同研究です。

柴原が提案した直交性によるクロネッカーのデルタと基底の選択、フーリエ解析と量子力学、$L_3=1728$ と虚数乗法、41 と虚二次体の四つの視点を、[変形の二本の枝を使う量子測定](core/spectrum/phases.md)で結びました。四乗差から生じる曲線の二つのトレース、衝突確率から局所次数を復元する式、二次位相の識別とその検算は柴原勇太と AI の共同研究です。

柴原が提起した三次式とイジング模型、41 と虚二次体の関係について、[補助ハミルトニアンの運動を素数ごとに調べました](core/finite/rational/README.md)。解が有理関数になる素数の分類、37 と 79 で極限の個数が変わる理由、79 進の極限の差に 41 が現れる桁の特定、局所根の個数の計算は柴原勇太と AI の共同研究です。

柴原が問うた $j=1728$ と三次式 $R$ の関係を、[零点を数えるための三次式](core/finite/ternary/README.md)でも調べました。5 進解析関数の留数、三乗写像と三つの極、階数 496 の証明書、行列式法と Siegel の定理を使った評価は柴原勇太と AI の共同研究です。

第 XVI 稿の行列式に戻り、[桁和と 5 進付値の揺らぎ](core/finite/fluctuations/README.md)を調べました。曲率を使う指標和、階乗を除く前後の同時極限定理、部分分数による付値差の計算は柴原勇太と AI の共同研究です。

柴原が提案した 1728 と虚数乗法の関係、41 と虚二次体の関係、正規直交基底から得られる物理的な解釈を[三乗写像と三つの軌道](core/finite/cube/README.md)で追究しました。座標の尺度に依存する有限体の判定と、尺度に依存しない積分解の体の証明は柴原勇太と AI の共同研究です。

柴原が提起した三次曲線とイジング模型の関係、$1728$ と虚数乗法、左右の曲線による高次の表示、$41$ と虚二次体の関係を[区間定理の着想の記録](core/finite/cusp/README.md#着想と帰属)にまとめました。補助ハミルトニアンから三つの例外候補を導き、零点数を区間の長さだけで押さえた証明は柴原勇太と AI の共同研究です。

柴原が $m_{41}=2$ を見て虚二次体とのつながりを問うたことから、[元の方程式の六つの極](core/finite/branches/README.md)にも研究が広がりました。共役な二つの極と $C_3$ を結ぶ基底、有理数になる CM 値をすべて使った分類、二つの置換群と関数体の復元は、柴原勇太と AI の共同研究です。

同じ問いを掘り下げた [三つの CM 作用の研究](core/finite/trace41/README.md) では、極のエネルギーと傾きを一つの自己準同型で表しました。二次形式に付ける標識、帰還写像の符号、基底ごとの遷移確率を比較する部分は柴原勇太と AI の共同研究です。

[四つの楕円曲線と反復括弧](core/finite/marked/README.md)では、柴原が提案した直交性の利用と基底の取り出し方、41 と虚二次体を結ぶ問いを組み合わせました。テータ級数と 8 閉路の同じ二状態作用、素数を添字にした反復括弧の分布、位数 4 の部分群についての判別は柴原勇太と AI の共同研究です。

[41 での終結式と 1728](core/finite/contacts/README.md)は、柴原勇太が提案した $L_3=1728$ と虚数乗法の問い、41 と虚二次体の問いの両方を調べています。極のラベルの分離、終結式の位数の全素数分類、局所判別式と類数の合同の導出は柴原勇太と AI の共同研究です。

[209 個の余りと曲線の点数](core/finite/jacobian/README.md)では、柴原の 41 と虚二次体を結ぶ着想から、楕円曲線がヤコビアンの因子になるかを調べました。41 ランクの決定、因子類の除法、拡大体でも通常型の楕円曲線因子がないことの証明は、柴原勇太と AI の共同研究です。

[素数べきでの余りの循環](core/finite/sections/README.md)は柴原の 41 と虚二次体を結ぶ問いと、直交性で一つの成分を取り出す方針を引き継ぎます。法 41 での分裂係数の差、留数と正則微分、判別式 $-67$ での対応条件、9 素数の補間は柴原勇太と AI の共同研究です。

## 直交性で列を読み、基底を選んで測定を減らす

柴原勇太が提案した指標の直交性と基底の選択を、[完全二部グラフの負閉路数](hamilton/marginals/README.md)にも適用した。クロネッカーのデルタで列型ごとの本数の差を抽出し、途中まで復元した列型に制限して基底を選ぶ。必要な相関の次数、問い合せの回数、有限精度のためにスピンを準備し直す回数を分けた。長さごとの境界と例外の証明、測定の上下界、検算コードは柴原勇太とAIの共同研究である。

## 符号表を時間発展から復元する

原案・着想は柴原勇太（corcondor）。**柴原勇太 × AI の共同研究**です。直交性をクロネッカーのデルタとして使う発想と、そこから基底を選ぶ発想はいずれも柴原によります。これを量子力学の観測や摂動論につなげるという柴原の提案をもとに、[実時間の観測と復元](core/coherence/README.md)を共同で導出・検算しました。純度を長方形の四隅の混合差分で計算し、見るスピンの個数に応じて、初めて差が出る時間の次数を求めました。

## 三次式と動的な意味

原案・着想は柴原勇太（corcondor）。**柴原勇太 × AI の共同研究**です。素数のモーメントから得た $R$ の物理的意味を探る柴原の提案から、[有限個のスピンの確率と量子振動子](core/finite/levels/README.md)を調べました。平均場を解に持つ離散的な確率比、格子の分類、量子振動子の構成と残差の検査を共同で進めました。

## 頂点ごとの負三角形数から最低2準位へ

原案・着想は柴原勇太。**柴原勇太 × AI の共同研究**です。柴原が提案した $h(t)$ と、直交性から基底を取り出して摂動論に結び付ける考えを[準位差の研究](core/splitting/README.md)で合わせました。頂点を一様に数える場合と、1個の反転の確率で重み付けする場合を比べ、平均場と量子系の二つの係数を接続しました。[13スピンの規格化の訂正](core/finite/ninth/signed.md)も記録しています。

## 反転経路と基底エネルギーの順序

原案・着想は柴原勇太。**柴原勇太 × AI の共同研究**です。低次の情報をそろえた符号表を、横磁場の摂動、最短の反転経路、量子ソリトンと対応させる着想から、[磁場と温度を変えたときの順位](core/reversals/README.md)を調べました。ここでは同じ系の最低2準位の差、異なる系の基底エネルギーの差、全状態を使う熱平衡の差、古典的な障壁を区別しています。

## 連結相関とモチーフ版の深さ

この研究の原案・着想は柴原勇太にあり、**柴原勇太 × AI の共同研究**です。柴原が提案したクロネッカーのデルタと標準基底の抽出、量子力学の摂動論と算術的な混合差分を対応させる着想から、有限粒子数の補正に進みました。[三次補正と深さの上界](core/finite/third/README.md)、[選択則と最小行数](core/finite/fourth/README.md)、[固定した組合せと反復括弧](core/finite/fifth/README.md)に続き、[行数の範囲](core/finite/support/README.md)で先頭の評価が消える深さ9のリー元を使いました。変分を残して深さを9ずつ増やす証明、整数計算、反例と限界の確認、原稿作成を共同で進めました。物理実験、実数の周期の独立性、査読による確認は含みません。

## 有限粒子補正と奇数のゼータ値

柴原は偶数ゼータ値の間の有理係数の関係 $L_4=L_2^2/10$、$L_6=L_2^3/140$ に着目し、反射対称性と奇数値、有限粒子数補正、完全グラフ以外での普遍性を研究課題として提示しました。[粒子間距離の単一和と応答の反転](core/pair.pdf)、[一般の最初の補正と4行の3次補正](core/correction.pdf)は、この問いを受けて AI が導出、証明の文章化、検算を行ったものです。

[第VII部](core/hosts.md)では同じ問いのうち完全グラフ以外での普遍性を扱いました。柴原勇太 × AI の共同研究として、全体の次数の分散を2点の平均距離で検出する証明、列の置き方による極限の変化、フルヴィッツゼータ値を得る構成と検算を進めました。

[第VIII・IX部](core/probes.md)は、柴原勇太の原案のうち、反射対称性を破る模型で奇数ゼータ値を取り出せるかという問いから始まりました。柴原勇太 × AI の共同研究として、逆向きの縦磁場を受ける2個のスピンを使った導出、交差点で残す4準位の計算、ブラウン運動による条件付き独立な表示と辺を移すときの逆転の証明をまとめました。

[元の反復括弧についての密度定理](core/finite/density/README.md)も、研究の原案・着想は柴原勇太にあり、**柴原勇太 × AI の共同研究**です。量子摂動論の次数と多重ゼータ値の深さを結ぶ問いから、特定の一語による評価が消える次数を調べました。11進補間の導出、証明用の多項式データ、元の漸化式との照合と原稿の作成を共同で進めました。

[Castin の式 (34)–(46)](https://arxiv.org/pdf/0807.2194#page=4) に、ソリトンの幅の分散、先頭項の $\zeta(3)$、密度の共分散の核がすでにあります。これを先行結果として明記し、有限和の別表現を元の式と照合しました。ここでは異なる列を選ぶ条件を通してスピンの摂動係数と負閉路数の差に移す部分を区別しています。[数値と物理量の対応](core/finite.md)も参照してください。

並行して追加された[第III部の一次補正](core/finite/README.md)と[二次補正](core/finite/second/README.md)は、順位の平均から出発する別の計算です。一般の二次補正と10行での $-64\zeta(5,3)$ の項はそちらの補遺に帰属します。第VI部では、異なる粒子を選ぶ条件と密度の共分散を使って一次補正を導出し、4行の固定列の例を三次まで計算しています。重複する二次係数は[対応表と計算](core/finite.md)で突き合わせています。

## 閉路の詰め込みと横磁場に関する追究

2026年12月30日。柴原勇太の着想は、指標の直交性からクロネッカーのデルタを得て標準基底を取り出すこと、その手順を量子力学の摂動論や算術と結び、いくつもの例で解釈を確かめることでした。特に「なぜ三次か」「エネルギー固有値の何を見ているのか」という質問が、[同じ符号表で最低2準位の平均と差を別々に計算する](core/README.md)きっかけになりました。柴原による $h(t)$ の定義や次元証明の経緯は以下に別記しています。

[命題5.1の後の問いへの境界と全ての達成例](core/threshold.pdf)、[負閉路数・トンネル分裂・ボース気体の相対位置の公式](core/soliton.pdf)、[静的応答と結合を動かした場合の公式](core/centre.pdf)の導出、証明、検算、文章化には AI が参加しました。端点対の経路を取る定理、1次元ボース気体の束縛状態とその密度には各原稿に記した先行研究があります。物理の数値は理想模型での予測です。

## 組を作った完全グラフの例

2026年12月30日。柴原勇太が提案した、フーリエの直交性からクロネッカーのデルタと標準基底を得る考え方、摂動論と算術を対応させる方針、予想6.1や他の問題で具体例を増やす提案に基づきました。[5組の例](five/README.md)での辺分解、切替類の全数検査、頂点を共有しない閉路の公式、1粒子と横磁場の計算、測定の選択則、数値検算と執筆には AI が参加しました。[Gadouleau と Zeng の反例](https://arxiv.org/pdf/2606.11108#page=9)と [Geelen と Guenin の指摘](https://www.math.uwaterloo.ca/~jfgeelen/Publications/even.pdf#page=2)に照らし、予想5.4−の一般形の否定を今回の新規性とはしていません。

## 位相と予想6.1

2026年12月30日。柴原勇太が提案した直交性と標準基底の抽出を、[閉路の位相の読み出し](hamilton/tour_queries.md)に二度使いました。摂動係数のべき乗から指定した辺集合を選び、重ね合わせた閉路から比較結果を標準基底として読み出します。位相問い合わせへの定式化、長方形からの多重グラフの構成、正則グラフの証明、同時に比較できる閉路の設計、検算と執筆には AI が参加しました。既知の量子問い合わせの研究および Pfenninger の分解定理を[英文原稿の第18節](hamilton/tour_queries.pdf#page=18)に記しました。

2026年12月30日。柴原勇太が提案した「直交性でクロネッカーのデルタを得る」「各標準基底を取り出す」という二段階を、[最小次数が頂点数の半分の場合](hamilton/critical.md)でも使いました。ここでは固有値の係数を二乗して、二つの閉路の差を先に取り出します。その基底に双対な辺集合を選ぶと、指定した比較だけを反転できます。量子力学の摂動論と算術を対応させること、予想6.1に応用することも柴原の提案です。今回の例外の分類、指定辺を通る閉路の補題、最小の検査リスト、二つの場の具体化と固有値の導出、検算、文章化には AI が参加しました。[証明と位置付け](hamilton/critical.pdf) ｜ [コード](hamilton/dirac_basis.py)

2026年12月30日。柴原が提案した量子摂動と算術の対応を予想6.1に使い、固有値の係数で全ての経路の位相がそろう条件を調べました。[最小次数が頂点数の半分を超える場合](hamilton/flux_dense.md)では、両向きのハミルトン閉路の差が作る整数格子を使います。頂点の挿入と道の入れ替えによる証明、有限部分の2通りの検算、原稿作成には AI が参加しました。Hou・Yin の奇数頂点の定理、Ozeki・Yamashita の指定辺を含む閉路の研究、グリンバーグの面の恒等式との関係を[英文原稿](hamilton/flux_dense.pdf)に記しています。

柴原が提案した直交性、クロネッカーのデルタから標準基底を取り出す考え、量子摂動との対応、予想6.1への応用をもとに、[面の位相と閉路の分離](hamilton/cube_flux.md)を調べました。面の重みの恒等式はグリンバーグの定理で使われてきたもので、二部グラフの符号にはカステレインの方法による説明もあります。今回の復元式、接合した立方体での全分類と3分の1の境界の導出、原稿の作成、検算には AI が参加しました。

## 誰がどの発想を出したか

- **次元の証明**　閉路の符号積の直交性をクロネッカーのデルタとして使うことも、次に固定した一つの閉路を掛けて平均し、各長さの標準基底を取り出すことも、柴原勇太が提案しました。この二段階の検算と文章化を AI が補助しました。[公開済みの v3 の証明](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/1a1e5fa797bb63265453f35a9423ba1b64f45dcc/research/fiber-rectangle/v3/SIGNED_GRAPHS.md#L35-L41)には、平均の式が明記されています。
- **頂点の度数表**　負三角形が各頂点を何回通るかを集計する $h(t)$ を、同じ負閉路数ベクトルを持つ例の区別に使うのも柴原の案です。[v4 の小さい例の表の前](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/1a1e5fa797bb63265453f35a9423ba1b64f45dcc/research/fiber-rectangle/v4/paper/vectors.tex#L61-L69)に定義と使い方があります。
- **木の証明を短くした経緯**　Thomas Zaslavsky 先生から、道の森の個数の役割と $h(t)$ の有用性について助言を受けました。これを機に、旧稿の12頂点の木にこの度数表を使い直しました。隣接頂点の次数和から一つの係数を直接読む式とその証明は、その後の検討で ChatGPT が提案しました。[1頁の証明と謝辞](h_supplement/trees.pdf)に明記しています。
- **量子力学・摂動論・算術**　証明の後に、三角関数の直交性との関係、量子力学の計算への読み替え、摂動論での基底の選び方と算術的な混合差分の対応を調べようと提案したのは柴原です。どの演算子で、何次の係数が、どの整数を測るかを具体化した過程には AI が参加しました。
- **予想6.1への応用**　この直交性を Zaslavsky の予想6.1に使い、身近な量子力学の問題に落とし込めないかと提案したのも柴原です。その問いから先の反例、確率モデル、測定法、追加の証明、プログラムと原稿は AI とともに検討しました。各結論の条件を[ハミルトン閉路の記録](hamilton/README.md)に記します。

この記録は閉路数の問題にこれらの道具を使った経緯を述べています。指標直交性、フーリエ解析、摂動論そのものは従来の数学です。旧稿の式の存在は公開ファイルで確認できます。個々の発想の出所は本人の説明に基づきます。

## 二段階が見える計算

単純グラフの閉路は向きと始点を忘れ、辺集合で区別します。各辺の符号を独立に等確率で選び、閉路 $C$ の符号を $\chi_C=\prod_{e\in C}\sigma_e$ とします。長さ $j$ の閉路を集めた集合を $\mathcal C_j$、その個数を $N_j$ と書くと、負閉路数は

$$
b_j(\sigma)=\frac12\left(N_j-\sum_{C\in\mathcal C_j}\chi_C(\sigma)\right).
$$

**第一段階。** 異なる辺集合なら、対称差の中の一つの辺を反転するだけで積が打ち消し合います。同じ長さの別の閉路もここで消えます。

$$
\mathbb E[\chi_D\chi_C]=\mathbb E[\chi_{D\triangle C}]=\delta_{D,C}.
$$

**第二段階。** 固定した閉路 $D$ の符号をベクトル全体に掛けて平均します。$\mathbb E\chi_D=0$ なので、長さの添字のデルタだけが残ります。

$$
-2\mathbb E[\chi_D b_j]=\delta_{j,|D|},
\qquad
-2\mathbb E[\chi_D b]=e_{|D|}.
$$

言い換えると、$D$ が負のときと正のときで平均を取り分け、その差を取ると一つの座標だけがちょうど1変わります。

$$
\mathbb E[b\mid\chi_D=-1]-\mathbb E[b\mid\chi_D=+1]=e_{|D|}.
$$

各長さにつき一つ閉路を選べば十分です。したがって負閉路数ベクトルの実線形包の次元は、出現する異なる閉路長の数です。全辺正で零ベクトルが出るため、アフィン次元も同じです。閉路がなければどちらも0です。[4頂点の全64配置で試す](h_supplement/delta-and-h.html)と、この平均と $h(t)$ の役割を見比べられます。

## 何がフーリエ解析で、どこからが摂動論か

2026年12月30日の追補では、柴原の提案を受けて、三角形の連続位相とエネルギーの三次補正を[操作できる例](h_supplement/20261230-triangle-energy.html)にしました。指定した閉路の符号積を掛けて一頂点の固有値を平均する式、観測点が離れているときに最短経路が現れる[証明と検算](h_supplement/phase_projection.md)は AI の提案を含めて進めた部分です。

円周上では $\exp(ik\theta)$、二元の辺集合上では $(-1)^{x\cdot C}$ が指標です。前者では周波数差、後者では辺集合の対称差がゼロのときにだけ、内積が1になります。後者は Walsh–Hadamard 変換です。基底を一つ取り出す段階には、小さいパラメータも近似もありません。

辺ごとに量子ビットを一つ置き、$Z_C$ を $C$ 上の Pauli $Z$ の積、$|+\rangle$ を全辺の一様重ね合わせと書きます。すると $\langle +| Z_D Z_C |+\rangle=\delta_{D,C}$ です。負閉路数を対角演算子 $\widehat b_j$ として読むと、$-2\langle +|Z_D\widehat b_j|+\rangle=\delta_{j,|D|}$ となります。

一方、頂点を基底にした模型 $H_v(g)=|v\rangle\langle v|+gS$ では、$S$ が符号付き隣接行列です。完全グラフ上で1から出る固有値の3次係数は

$$
[g^3]E_v(g)=(S^3)_{vv}=(n-1)(n-2)-4t_v,\qquad
h(t)=\#\{v:t_v=t\}.
$$

$K_{12}$ の木の対で $t=30$ に対応する係数は $-10$ です。一方の木で出現数は0、他方で1です。2頂点を選ぶと縮退があり、その部分空間上で摂動を対角化する必要が出ます。多変数に移ると、各変数を一度ずつ使う混合係数から単純閉路の符号和を取り出せます。[量子力学との対応を導く14頁](h_supplement/quantum.pdf)に計算を示しました。

算術繊維長方形論との接点は、選んだ四点の混合差分が符号積として現れ、特定の完全グラフ化では負6閉路数の差を決めることです。[別冊](atlas/output/pdf/afrt.pdf)と[追加検算](h_supplement/bridge.py)を参照してください。

## さらに進めた計算

[頂点ごとに一つスピンを置く模型](ising/README.md)では、反転確率の3次係数から $h(t)$ を、頂点を残す確率と結合の混合係数から各長さの閉路数を読み取れます。12頂点の木で全ての7次以下の不変多項式が一致する証明、全長が同じ506,116対に対する一つの追加の整数、長い道を交換して必要な次数を増やす構成、二閉路が合流したときの係数の導出は、上記の着想を受けて AI と進めた追加の研究です。[有限の比較](ising/degree.pdf)と[任意の大きさの構成](ising/tails.pdf)を分けて記録しました。

さらに、柴原の $h(t)$ と摂動論を算術に戻すという問いから、符号付き指標和を復元する合同式、各頂点で辺の度数表を取る方法、欠けた正辺による長さ7までの相殺と長さ8の障害を AI の提案を含めて導きました。[計算と証明](ising/readout.pdf)では、総覧の既存例と今回の追加分が分かるようにしています。

柴原が提示した「複数の構成で長方形の寄与を相殺する」という方向と、直交性を量子力学に移す提案を受けて、[三階差分の補論](ising/higher.md)を作成しました。三次元部分空間の重み、257頂点での19次の相殺、512頂点で負20閉路数とエネルギーが別々の情報を持つ例、その無限族、時刻順序を使う証明は、その後に AI の提案と検算を含めて進めた部分です。最初の次元の証明について本人が述べた発想の経緯と、ここで追加した導出を区別します。

予想6.1に関する検討から、[長さ5以上の最小次数](hamilton/dirac.md)をさらに調べました。密な台グラフでどの長さでも同じ例外空間が現れるという定理、長さ4の境界、奇数頂点の既存定理を使う別証明は、上の問題提起の後に AI が提案し、検算・文章化したものです。Kühn・Lo・Osthus・Staden の系6.9(ii)と Hou・Yin の系1.6を使う箇所を原稿に記しました。

[検査の基底と横磁場の摂動](hamilton/locality.md)では、指標の直交性を射影・測定・摂動に使うという問いを具体化しました。$K_6$ で独立な9個の四角形を二通り選ぶと、同じ指標の差は両方とも5次から現れます。失敗した検査の数をエネルギーにすると、先頭係数は $13421/5400$ と $341/120$ です。固定した演算子を別の基底で表示する操作とは区別します。具体例とその導出はAIとともに検討しました。

[存在で条件付けた場合の追補](hamilton/conditioned.md)では、赤い全頂点道に青い辺を一本加える操作で、青い辺に制限すると標準基底になる閉路の差を作りました。直交性と標準基底を予想6.1に使うという柴原の提案から進めた結果です。この具体的構成、条件付けの補正、定数の評価と検算はAIとともに検討しました。

## 五角形の符号を何個使うと三角形の符号が分かるか

柴原が提案した「直交性を量子力学の具体的な問題に移す」という方向から、[五角形の符号を使う計算](hamilton/pentagons.md)に進みました。辺のスピンに対する閉路の反転を摂動に選びました。三角形や四角形を作る最小の五角形の個数が、その状態の振幅が初めて出る次数になります。最短の組を数えるトレースと、挿入順ごとにエネルギーの分母が入る基底状態の係数は異なります。最小次数条件の証明、完全グラフでの係数、ハミルトン閉路3本の構成を含むこの段階の具体化には AI が参加しました。

## 閉路の差の空間を測る

予想6.1への応用で、指標を平均して取り出す対象を一本の閉路から二本の閉路の差が張る空間に替えました。独立公平な符号のもとでは、その次元が1増えるたびに全ハミルトン閉路が同符号になる確率は半分になります。ランダムに辺を加える過程で次数2の各頂点に対応する損失を分離し、条件付き法則での次数分布と、偏った符号で頂点切替が生む補正を計算したのが[差の空間の補論](hamilton/affine.md)です。三つ目のマッチングで二本のハミルトン閉路に同じ道を使わせる証明、確率評価、例と検算は、柴原からの応用の提案に続いて AI の助けを得て展開したものです。奇数位数の線形包についての先行研究は[同稿第19節](hamilton/affine.pdf#page=19)に挙げました。

## 符号を循環する位相に広げる

[ハミルトン閉路の符号に残る合同式](hamilton/tour_groups.md)は、柴原の「直交性を量子力学と摂動論の算術に結び付け、予想6.1にも使えないか」という着想に続く研究です。まず二本の閉路の差を整数で残して、どの素数で次元が落ちるかを調べました。7頂点で2、9頂点で3の例が出たことから、具体的な辺を並べ直して整数 $q$ を指定できる族を構成しました。その後、閉路に対応する演算子の位相を一つだけ変えて比較しました。辺の準位数を $r$ とすると $g=\gcd(q,r)$ が同じ位相になる確率と、摂動展開に差が出る次数の両方に現れます。

閉路の差の格子、具体的なグラフ族、接合の証明、この多体ハミルトニアンの選択、整数計算と原稿は今回の AI 支援による展開です。最初の直交性と標準基底の発想の帰属と、後から行った具体化を区別して記録します。全ての議論が完成当初から分かっていたという趣旨ではありません。

## 算術的な長方形をハミルトン閉路の中で作る

柴原が提案した「直交性と標準基底の抽出を、量子力学、摂動論の算術、予想6.1に応用できないか」という問いに対して、[道の向きを変える構成](hamilton/path_lifts.md)を調べました。一本の閉路を固定して二つの道を反転すると、四つの組合せが長方形になります。そこで残る一つの係数を差から取り出し、次に、数多くの長方形の平均から取り出せる情報を考えました。

グラフ状態の純度と切断階数の等式は[既知の結果](https://arxiv.org/abs/quant-ph/0307130)です。今回の具体的な構成、整数での分解、少ない側の閉路数と純度の関係、摂動係数からの復元の証明、検算と執筆は、柴原の提案に続く AI 支援による展開です。摂動3次で観測する符号と、初めの次元の証明で直交性から取り出した標準基底は別の計算です。

## 同型類で等確率にしたときの直交性

柴原の提案したクロネッカーのデルタによる抽出を、[同型類の上で一様に平均する場合](hamilton/orbit_signs.md)に適用しました。対称変換 $g$ の固定点に制限すると、二本の閉路が $(g-I)\mathcal L$ を法として一致するかを調べるデルタが現れます。対称な状態への射影と、位相を掛けて戻ってくる確率を使うと、このデルタの平均が基底エネルギーの摂動2次係数と結びつきます。

ここでの固定点の利用、2因子数の上界、閉路に沿って階数を一つずつ調べる証明、群を一般化した結果、環状のグラフの計算と執筆には AI が参加しました。最初の次元の証明とその二段階を提案したのは柴原です。量子系と予想6.1に関する研究の方向を提案したのも柴原です。

## 閉路の組を摂動の高次から読む

柴原が提案した「直交性で標準基底を取り出す」という手順には、閉路の長さ以外にも応用先があります。[道への置き換えを扱う補論](hamilton/turn_relations.md)では、どの成分を奇数回通ったかを座標に使いました。まず辺の符号を平均して全ての辺を偶数回通る組だけを残し、次に制御の符号を掛けて平均します。指定した座標だけが残るため、摂動で初めて差が現れる次数とその係数から、条件を満たす最小の組の大きさと個数が分かります。

量子系や摂動論と算術の対応を調べること、予想6.1で応用を探すことは柴原の提案です。この補論での制御の具体化、逆変換、3頂点連結の例の一般構成、11頂点での分類、証明の展開、検算と文章化には AI が参加しました。一般構成の一部では、[Gordon Royle が公開したグラフ](https://mathoverflow.net/questions/255784/what-is-the-smallest-uniquely-hamiltonian-graph-with-minimum-degree-at-least-3)を使いました。

## 二つの記録の一致を測る

閉路の符号を使う直交性から、今度は観測した値を添字に取る直交性に移ります。[全長の記録を2のべきで読む補論](residues/README.md)では、二標本の記録が等しいときだけ1を返す射影を、記録の群の指標で展開します。指定したハミルトニアンでは、基底エネルギーの一次係数がそのまま一致確率になります。

クロネッカーのデルタから標準基底を取り出した経緯と、算術と量子摂動論の対応を問う着想は柴原のものです。出発点は柴原の道の森による負閉路数の展開です。二標本の模型、二進表示の1の個数を使う格子の計算、木に対する係数公式、67桁までの合同条件とその先で補正が必要な例、証明の展開と検算、執筆には AI が参加しました。

[予想6.1で辺を1本だけ負にする実験](hamilton/clipped.md)は、上記の応用の提案を受けて AI を使って展開した。閉路の差の空間で辺を表す列が零かどうかが摂動の一次係数に、等しい非零列の組が二次係数に現れる。閉路を植え込む場合の復元不能性は [Gaudio・Sandon・Xu・Yang の定理2.3と付録C](https://arxiv.org/pdf/2503.08984#page=34) を使用した。閉路の存在だけを条件にした場合への移行に用いた切り詰めと辺削除の計算は[今回の原稿の4〜5節](hamilton/clipped.pdf#page=4)にある。

## 長方形、負辺数、摂動の次数をつなぐ

柴原が提案した直交性による判定と標準基底の抽出、量子力学・摂動論と算術的な差分の関係を調べる着想、予想6.1への応用を出発点に、[負辺数を固定した計算](hamilton/fixed.md)を AI の補助を受けて展開した。符号の重みを集計する等式は古典的な MacWilliams 恒等式である。ここでは二つのグラフで初めて差が出る配置数とエネルギー係数の間の係数を求め、整数の四隅 $(r,r+h,r+k,r+h+k)$ に置いた長さで、その次数を任意に指定した。さらに高階差分を用いて、反転確率が0と $1/2$ の近くで最初の違いが出る次数を別々に選んだ。これらは今回選んだ演算子とグラフ構成についての結果である。

[ハミルトン閉路の存在だけを条件とした十分条件10](hamilton/ten.md)の証明では、道の端が動ける範囲を独立数で制限し、後から加える辺の座標に標準基底を作った。道の回転は Pósa の手法である。上記の着想から先の構成、評価、執筆、検算には AI を使用した。

[十分条件を9にした証明](hamilton/nine.md)では、閉路がどの頂点でも2辺を使うことに着目し、辺の両端の次数に応じて削除確率を変えた。各次数での二つの項の差をそろえる重みは、望遠和から導く。残った道を新しい辺で閉じて標準基底を作る部分は前稿と共通である。この改良の導出と検査、執筆にも AI を使用した。

## 三つの直交性とイジング鎖

柴原が提案した二段階の考え方を、[横磁場イジング鎖と閉路の符号](hamilton/chain.md)で三通りに使った。まず閉路の差に指標を掛けて平均し、符号がそろう場合を残す。次に反周期境界条件の周波数で平均し、環の長さの倍数を残す。最後に円分体の自己同型を指標で重み付けし、長い環から順に個数を取り出す。最後の操作で短い環からの寄与が消える理由と、目的の係数が零にならない理由を[証明の第16〜17節](hamilton/chain.pdf#page=16)に分けて記した。

予想6.1を身近な量子力学の具体例で考える提案と、摂動論と算術的差分をつなぐ発想は柴原による。辺スピンからイジング鎖への帰着、確率の対数比とエネルギー差の積分式、復元定理、大小が逆転するグラフの構成、証明と検算には AI が参加した。有限イジング鎖の解や数論で用いる既知の定理は[出典一覧](hamilton/chain.pdf#page=20)に記した。

## 臨界点での微分と算術的な対

[イジング鎖の続稿](hamilton/response.md)では、重みを付けて一つずつ取り出す操作を、任意の一つの微分階数で行いました。短い環の寄与を消したときに目的の項も消えるかどうかを、有限フーリエ和の項が二つずつ対になることと、係数の分母が奇数であることから判定します。算術的な長方形の二階差分は、値を丸めたときにも違いが残るかを調べるのに使いました。

出発点は柴原のクロネッカーのデルタと標準基底の二段階、量子力学の具体例、摂動論と算術との対応、予想6.1への応用の提案です。続稿での任意階の復元定理、差に正の下限がある階数の分類、高次での丸めによる復元、各証明と計算には AI が参加しました。[証明の第25節](hamilton/response.pdf#page=25)に出典と適用範囲を記しています。

## 端点での重みと閉路の本数

柴原が提案した標準基底の取り出し方と、符号積からクロネッカーのデルタを得る操作は、[予想6.1の十分条件を17/2にした稿](hamilton/half.md)で別々の役割を果たす。前者を使うと、道を閉じる辺を戻すたびに独立な座標が一つ得られる。後者を使うと、正負の偏りの二乗平均は閉路本数の逆数になる。

今回の証明では、端点が少ない頂点の重みの和、端点の集合から離れた頂点の次数、独立な寿命で辺を消すときの閉路の生存確率を導入した。次数と端点集合を独立とみなさずに見積もる部分、次元から本数の指数下界を得る部分、それらの検算と文章化には AI が参加した。予想6.1への応用は柴原の提案である。8.5を境目と断定する根拠はない。

## 閉路本数と1辺の反転

[閉路本数の続稿](hamilton/growth.md)では、柴原が提案したクロネッカーのデルタの計算で、符号平均の二乗期待値に現れる閉路本数の逆数を出発点とした。負辺数を固定した実験に移すと、2本の閉路が共有する辺数も必要になる。両符号が現れることと正負がほぼ半分ずつになることを区別した。

向き付け、完全マッチングと回転には Glebov–Krivelevich の研究、エントロピーには Radhakrishnan の研究を参照した。存在を条件とする場合の切断位置の選び方、閉路本数から辺の使用率を得る計算、負辺数の分布と二つの判定条件の導出、執筆と検査には AI が参加した。[典拠と範囲](hamilton/growth.pdf#page=20)を参照。

## 元の $h(t)$ による長い閉路の復元

[長い負閉路の割合を復元する稿](hamilton/longcycles.md)で使う $h(t)$ は、柴原が旧稿で同じ負閉路数ベクトルを持つ例を区別するために提案した度数表そのものである。柴原はクロネッカーのデルタと基底の取り出し方の両方を提案し、量子力学の具体例、摂動と算術の関係、予想6.1に応用できるかを問うた。先生の助言で短くなった木の証明には、[その稿](h_supplement/trees.pdf)で謝辞を記した。

ここでの役割は逆向きである。頂点ごとの負三角形数を与えて長い閉路をどこまで予測できるかを調べた。円周の二点の交換で二つの長方形の積を得る計算、単純閉路と量子トレースを結ぶ補正、最大誤差、極限曲線の混合差分、同じ度数表で固定長の割合に差が残る反例の導出、検算と執筆には AI が参加した。有限の整数ベクトルの復元や第5.5節の比の決着は主張しない。

## 算術的な差分と、符号に偏りがある場合

[短い閉路の本数を一致させる構成](hamilton/starcuts.md)では、べき和の差を消す操作と頂点ごとの負三角形数を用いて、短い本数の列と長い閉路の割合を比較した。長さを固定する順序と極限を取る順序を区別し、整数の調整がうまくいかなかった初案も検算に残した。

[辺ごとの符号確率が違う場合](hamilton/biaslaw.md)では、柴原が提案したクロネッカーのデルタの計算を、閉路の対称差上の積に拡張した。これを長方形の交換と組み合わせると、正負両方が出る確率と、負の閉路の割合を別々に評価できる。いずれも柴原の算術・直交性・予想6.1への応用という問題提起を受けた展開で、具体的な構成、極限の導出、検算と執筆には AI が参加した。

## 総数とハミルトン閉路の最大化

[負閉路の総数](hamilton/totals.md)では、Tomescu に帰される奇数の予想を Zaslavsky の[注釈付き文献目録の Popescu 1991a](https://people.math.binghamton.edu/zaslav/Bsg/bsg.pdf#page=466)で確認した。予想の出典はこの二次資料である。長方形の交換で得た極限と、頂点を一つ固定した道の符号を使い、十分大きい場合と有限計算を区別した。偶数・次点・二つの有力候補の比較は元の予想から派生した問題である。これらの導出、原稿と検算には AI が参加した。

## 問7.1と閉路長の違い

[長さごとに最適な形](hamilton/lengths.md)について、問題集の定理7.2の全長という記述と Schaefer–Zaslavsky の2019年掲載版638頁の限定を区別した。Popescu–Tomescu の固定した長さ・負辺数の場合と次数有界の場合は既存の成果である。今回の計算では、道の森の計数と指標による別の検算を組み合わせた。負辺7本での同点は、既存の星と三角形の置換を拡張したものと分かった。長さの境目、二つの係数による判定、極限区間と検算は、柴原の問題提起から進めた AI との共同作業である。

## 奇数頂点の総数を全ての次数で比較する

[Tomescu に帰される予想の続稿](hamilton/odd_total.md)では、符号を固定して完全マッチング上の関数を直交分解する。次元の問題で柴原が提案した、辺の符号を変えて平均しクロネッカーのデルタを得る方法とは、平均を取る集合が異なる。小さい場合の独立計算では柴原の提案の背景にあるウォルシュ指標を使い、最後の頂点への符号を一括で調べた。

マッチングを二つ重ねる作用素の固有値には [Lindzey の補題4.7](https://arxiv.org/pdf/1409.2057#page=8)にある Diaconis–Lander の公式を使った。偶奇の閉路長を一つの内積で扱う計算、1辺を固定する分散の比較、四点上の二次形式とそれを使う補正、検算と文章化には AI が参加した。全奇数という主張は、予想6.1や先生の助言で短くなった木の証明とは別の成果である。

## マッチング、量子摂動、算術への展開

[偶数のハミルトン閉路の極値](hamilton/even_tours.md)では、完全マッチングの相手を平均する作用素を摂動項に採用しました。一次・二次のエネルギー係数で星と三角形の族を見分け、エネルギーから各固有空間の重みを取り出せます。この計算と一覧の証明は、柴原の直交性と基底の提案を受けて AI と進めた後続の導出です。

[長方形の同時交換](hamilton/rect_orders.md)では、柴原の「算術と摂動論が対応するのでは」という提案に対し、マッチングの組み替えの差への射影を使う模型を構成しました。二次係数は本論の切断純度の差と定数倍で一致します。さらに位相を変えると、離散フーリエ直交性から混合差分の絶対値ごとの度数を取り出せます。元の長方形公式、今回設計したハミルトニアン、実装や測定の費用が未評価であることを[16頁](hamilton/rect_orders.pdf#page=16)で区別しました。

## 閉路の組の基底と四行の例への展開

柴原の提案した「直交性からクロネッカーのデルタを得る」「基底ベクトルを取り出す」の二段階を出発点に、[完全マッチング上の一つの摂動](hamilton/packing_spectrum.md)を検討しました。後続の導出では、固有空間を選ぶ補間と、辺集合の符号積の直交性を別々に使っています。第6.1節の問題には、完全マッチングの積に由来する符号という制約を課し、補助グラフの二部性だけで足りない例を整理しました。

[四行の二次応答](hamilton/exchange_pairs.md)では、このプロジェクトで既に得ていた八列型の公式と補足定理 E.16 の球面構成を使いました。二つの長方形を同時に数えること、同一の負閉路数の下で行列式まで一致する点の衝突評価、二つの部分族で比の極限を比較する部分は、今回 AI の補助を受けて進めた導出・検算です。Sachs の公式や完全マッチングの関係代数などは従来の数学です。

## 完全二部グラフの最大値と混合差分

[完全二部グラフでの最大化](hamilton/bip_tours.md)も、この提案から AI の補助を受けて進めた後続の導出です。既知の巡回置換のスペクトルを使う部分は[3〜4頁](hamilton/bip_tours.pdf#page=3)で指標の直交性から書き直しました。奇数で小さいサイズに使う完全1因子分解は文献の結果です。大きい奇数では、最初の直交成分の係数表に対する算術的な長方形の差分を二乗して重みとし、ランダムな二分割のもとで二つの特異値の積を評価しました。符号を変える長方形と、射影後の実数表に取る混合差分を区別しています。

## 4行の最大値と算術的な境界

柴原が提案した「算術との対応を量子力学の摂動論で調べる」という方向を、[4行の負8閉路](hamilton/eight_max.md)で追いました。符号表の型と極限曲線は[先行稿](atlas/reports/limit.tex)にありました。今回、整数の選び方を厳密に決める過程で、極限に基づく近似が外れる列数がペル方程式の六つの解列になることが分かりました。

4行を巡回させる交換では、固有値上でクロネッカーのデルタを作ると基底エネルギーの計算が五つの重みに帰着します。一次で同点になる場合と、一次の差が僅かで二次以降が順位を動かす場合を区別しました。交換の強さを $T/n^2$ としたとき、列数を増やして無限に多くの逆転が起きる境界を調べると再びペル方程式が現れます。最適な表の分類、有限の証明書、交換の模型、境界の計算と実装には AI が参加しました。これは問7.1で特定の長さを最大化する問題に属し、予想6.1を扱う箇所と区別しました。

## 全長の情報と一つの長さの情報

柴原の提案した直交性、基底の取り出し、量子力学と算術的な長方形との対応を調べる方向、予想6.1への応用から、二つの問いに進みました。

[ランク2の分類](hamilton/rank_two.md)では、全ての長さで一致する二つの星を、行を指定した交換で区別できます。演算子を平均するのが先なら全次数で一致し、最低エネルギーを取るのが先なら二次係数が変わります。ここで用いた負4閉路の行別の度数表は、柴原が考案した負三角形の $h(t)$ を二部グラフ用に拡張したものです。二つの度数表の定義は異なります。

[一つの長さの逆判定](hamilton/count_bands.md)では、負閉路の数から、切替などで減らせる限り減らした負辺の数を推定します。交換で符号が変わる場所の個数が、反対称部分への射影の和を測定した値と同じ分布を持ちます。最初の区間の重なりを整数で判定する問題では、端数の一様分布をフーリエ解析で示しました。次元の証明に使う有限群上の厳密な直交性と、極限で周波数ごとの平均が消える議論を区別しました。

この二稿の分類、二次係数の導出、構成、漸近展開、有限の証明と検算には AI が参加しました。問7.1と問7.2への部分的な回答であり、一般の台グラフで実現する全ての本数や、完全グラフでの第5.5節の比は残っています。

## Provenance in English

**First detection at equal marks.** Yuta Shibahara asked for a positive-measure identity and constraints specific to the bracket recursion. The [follow-up](core/finite/rankflow/README.md) is joint work with AI. ChatGPT developed the three-moment calibration, rank transport, comparison of two 2-adic branches, checks and manuscript. The first-degree bound leaves the original all-depth conjecture open.

**A question about positive measures.** On 1 January 2027, Yuta Shibahara asked whether an identity could transfer the positive T-join moments of the variable pair to the standard motivic projection and thus prove nonvanishing of the single iterated bracket. In this [joint work with AI](core/finite/squareprobe/README.md), ChatGPT developed the measure comparison, complementary matching identity, and randomized backgrounds, and drafted the proofs and checks. The [derivative in the pair count](core/finite/momenttransfer/centered.md) predates these extensions. The all-depth nonvanishing conjecture remains open.

**Hamming distance and shared triangle edges.** On 1 January 2027, Yuta Shibahara (corcondor) described his information-theoretic idea for this project. He interpreted the charge $q_j=h-2d_H(s,T_j)$ through Hamming distance and proposed allowing triangles at a common column vertex to share row–column edges. On 14 rows, seven disjoint row pairs give one minimal family, while a star gives a family of thirteen triangles whose every proper subfamily has identical joint laws in the two tables. Varying the family realizes every order $2m+1\le r\le4m+1$ when $h=4m+2$. Shibahara led this line of research. ChatGPT assisted in formalizing the odd-degree forest criterion using the classical minimal $T$-join property, checking examples, and preparing the [figures and manuscript](core/finite/hamming/Odd_forests_and_brackets.pdf).

On 31 December 2026 Yuta Shibahara (corcondor) identified the following four questions as his original proposals in this project. He suggested investigating $L_3=1728$ through the elliptic $j$-invariant and complex multiplication, and asking whether the moment cubic $R$ relates both to elliptic curves and to the Ising mean-field self-consistency equation. He then proposed explaining the cubic discrepancy $-6912$ and using both adjacent curves to express $L_4,L_5$ and general $L_r$ by modular forms. Finally, seeing that the Fourier limit in [Part XIII](core/finite/thirteenth/trace.md) uses $m_p=1$ except for $m_{41}=2$, he suggested exploring the link between 41 and imaginary quadratic fields. The derivations, checks and exposition form part of the joint research by Yuta Shibahara and AI. The attribution concerns the research questions and does not imply that a proposed explanation is true.

The [bipartite observation theorem](hamilton/marginals/marginals.pdf) applies Shibahara's orthogonality and basis-selection ideas to signed column counts. The bounds for individual cycle lengths, the six-column exception and finite-sample analysis were developed jointly with AI.

Yuta Shibahara proposed using orthogonality to obtain a Kronecker delta, extracting a basis and studying the relation to quantum mechanics and perturbation theory. The [short-time orders, rectangle formula for purity and state reconstruction](core/coherence/coherence.pdf) were developed and checked jointly by Yuta Shibahara and AI.

Shibahara proposed looking for physical meaning in the cubic arising from the prime moments. The [finite grids, equilibrium limits and cubic oscillator](core/finite/levels/finite_levels.pdf) were developed jointly by Yuta Shibahara and AI. The construction uses established methods from statistical mechanics, birth and death processes and quantum theory.

Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI. The [gap comparison](core/splitting/splitting.pdf) combines Shibahara's triangle histogram and his proposal to use character orthogonality and basis extraction in quantum perturbation theory. We derived the weighted moments, the high-field law, the product-state comparison and the finite certificate together.

Shibahara pointed out the rational relations between the limiting constants for two, four and six active spins, and proposed the questions on odd zeta values, finite-size corrections and universality. AI contributed the single-sum derivation, response inversion, finite-size expansions, verification and text in Parts V and VI. Castin's exact variance sums, leading odd zeta term in that gas observable, and covariance kernel predate these notes.

Shibahara's questions about the origin of a cubic term and which energy is observed led to the [comparison of mean shift and splitting](core/brief.pdf). His proposal to connect orthogonality, the Kronecker delta, basis extraction, perturbation theory and arithmetic motivates these examples. AI participated in the threshold proof, the character calculation, the binding-density identity, the finite-field response analysis, verification and writing. The routing theorems and the earlier results on the attractive Bose gas are credited separately in Parts II and III.

The [five-class study](five/packing.pdf) develops Shibahara's proposal to test the physics and arithmetic link on several concrete problems. AI contributed to the packing constructions, proofs, Hamiltonian calculations, selection rules, checks and writing. The independent literature on odd-$K_5$ and the earlier refutation of Conjecture 5.4$^-$ are credited in sections 1 and 18.

Shibahara proposed the orthogonality argument, extraction of the standard basis and the link between quantum perturbation theory, arithmetic and Conjecture 6.1. In [the phase-query note](hamilton/tour_queries.pdf) the delta identity selects a Fourier index and also reads out simultaneous comparisons. AI assisted with the model, parity lifts, proofs, affine families, testing and writing. The note identifies the existing quantum query results and the Hamilton decomposition theorem it uses.

The [even Dirac-bound note](hamilton/critical.pdf) follows Shibahara's proposals to use character orthogonality and the Kronecker delta to extract standard basis vectors and to connect quantum perturbation theory and arithmetic with Conjecture 6.1. The squared eigenvalue coefficient identifies tour differences. A dual family of flips realizes the individual comparison coordinates. AI contributed to this classification, the marked-cycle argument, the constructive algorithms, the models, the calculations and the writing.

Yuta Shibahara proposed both steps of the dimension proof, using cycle-character orthogonality as a Kronecker delta and extracting each standard coordinate vector by a signed average. AI assisted with checking and exposition. Shibahara had also proposed using the histogram of negative triangle incidences. Thomas Zaslavsky's comments prompted a shorter proof for the two trees. The neighborhood-degree identity was then suggested by ChatGPT. Shibahara subsequently proposed exploring the connections to Fourier series, quantum mechanics, perturbation theory and arithmetic mixed differences, and applying the orthogonality argument to Conjecture 6.1. The subsequent models, examples, proofs and computations were developed with AI assistance. These statements document the development of this project and make no claim to priority for established methods.
