# 負閉路数、算術的な長方形と量子力学

2027年1月2日　柴原勇太（Yuta Shibahara）の研究記録。各主張に対応する証明、検算用の入力、プログラム、出力をまとめました。[分野横断統合論文（英文 14 頁・日本語 9 頁）](unified/README.md) ｜ [English guide](GUIDE.md) ｜ [3 論文日本語要約](papers/README_ja.md) ｜ [発想と帰属](ORIGINS.md) ｜ [再現手順](REPRODUCE.md) ｜ [研究全体の要約 PDF](atlas/output/pdf/summary.pdf) ｜ [先行公開稿](https://doi.org/10.5281/zenodo.25634127)

**[統合論文：符号付きグラフの負閉路数・量子トンネル分裂・反復 Ihara 括弧の数論幾何](unified/README.md)**（2027年1月2日）　[英文 amsart・14頁](unified/paper/main.pdf) ｜ [日本語学術版・9頁](unified/paper/main_ja.pdf) ｜ [検算・図版生成コード](unified/scripts/generate_figures.py)。符号付きグラフの $\mathbb{F}_2$-フーリエ解析（Zaslavsky 問 6.1・6.3、$K_{4,8}$、パリティ分離族 $T_\pm$ の Walsh–Hadamard 証明）、横磁場イジング模型のトンネル分裂とモチーフ多重ゼータ値、非自励三次ハミルトン系による区間零点上界と $\mathbb{Z}/p\mathbb{Z}$ ガウス和による類数符号定理の 10 行証明、および $C_m$ の非エルミート・スペクトルと閉歩道オイラー積を 1 編の査読誌水準論文に統合した。

[反復 Lie 括弧の完全相殺が強制する二進語](core/finite/hamming/words/README.md)（2027年1月2日）　[日本語稿・17頁](core/finite/hamming/words/Bit_windows.pdf) ｜ [二進展開と検算表](core/finite/hamming/words/windows.txt) ｜ [再現](core/finite/hamming/words/reproduce.py)。柴原勇太の情報理論的着想から、平方根と一次変分が指定する最初の不一致桁を求めた。元の二枝では任意の連続2026指数（開始指数9以上）の4052臨界点中、少なくとも4051点が非零。正規性と全次数非消滅は未証明。

[反復 Lie 括弧の二進臨界点と奇素数による非消滅判定](core/finite/hamming/escape/README.md)（2027年1月2日）　[日本語稿・13頁](core/finite/hamming/escape/Critical_words.pdf) ｜ [検算の一括実行](core/finite/hamming/escape/reproduce.py)。柴原勇太の提案に基づき、二つの基準語を一つの二進平方根から求めた。指数9以降の任意の連続32指数にある64臨界点のうち少なくとも63点を、固定した13素数で検出する。全点の有限被覆には平方根に出現するビット列の種類数に制約が必要となる。

[ハミング距離と反復 Lie 括弧の相殺を決めるビット](core/finite/hamming/bits/README.md)（2027年1月2日）　[日本語稿・15頁](core/finite/hamming/bits/Hamming_bits.pdf) ｜ [補遺・8頁](core/finite/hamming/bits/rows.pdf) ｜ [桁の構成](core/finite/hamming/bits/first_bit.py)。柴原勇太の情報理論による着眼から、隣接する二桁の交換で最低付値の二項の位置を保ちながら、規格化した和の付値の差を任意に指定できることを示した。第7の符号反転も二経路で検算した。全次数非消滅は未解決。

[独立した英文3稿](papers/README.md)　[研究概要・3頁](papers/From_cycle_counts_to_tunnelling.pdf) ｜ [負閉路ベクトルの改訂稿 v9・17頁](papers/ncv_preview_v9.pdf) ｜ [Zaslavsky の問6.1と6.3・10頁](papers/Hamiltonian_signs_and_positive_cycles.pdf)。v9 付録の Lean 形式化は同稿の結果に限ります。問6.3の正閉路については位数と最小次数の仮定を明記しました。単一反復括弧の全次数非消滅予想は未解決です。

[長方形と反復括弧、等重みへの特殊化](core/finite/rectangleperiods/README.md)（2027年1月1日）　[日本語改訂稿・17頁](core/finite/rectangleperiods/NCV_rectangles_and_periods_ja.pdf) ｜ [全深さで有効な重みの範囲](core/finite/rectangleperiods/specialization/region.md) ｜ [行数と二進付値](core/finite/rectangleperiods/rows/carry.md) ｜ [復元時の相殺](core/finite/rectangleperiods/specialization/return.md)。深さ2〜16では異なる全奇数対で非零。固定した $(3,5)$ の全次数非消滅は未解決。

[良い素数の表を 15,000 まで　双子素数と法 6 の偏り](core/finite/goodprimes/README.md)（2027 年 1 月 2 日）　[$U_p$ だけの条件付き定理](core/finite/goodprimes/moments.md) ｜ [グラフ・物理・算術による言語化](core/finite/goodprimes/meaning.md) ｜ [表](core/finite/goodprimes/primes.txt)。全 1,752 素数で $U_p$、$W_p$ を求め、良い素数は 228 個（13.0%）。両端が良い双子素数は 15,000 以下で 5 組、15,001〜30,000 で 2 組。計算前に分けた区間で、良い素数の割合が $p\bmod6$ で異なることを確かめた（両側 $p=0.004$）。$U_p=\varnothing$ の素数の無限性に十分な三つ・二つのモーメント条件を証明した。

[二つの共鳴と有限時刻の極](core/finite/forcing/README.md)（2027 年 1 月 2 日）　[日本語稿](core/finite/forcing/Force.pdf) ｜ [極の分類](core/finite/forcing/scale.md) ｜ [留数の復元](core/finite/forcing/recovery.md) ｜ [全素数の上限](core/finite/forcing/bound.md)。二つの二次式で極を分類し、$p\ge13$ の整数上限を旧稿から計 $3\lfloor p/6\rfloor$ 段下げる。前稿と合わせ $13\le p\le257$ の 50 素数で主枝の次数を決定した。

[留数で選ぶ微分方程式の枝](core/finite/orbittrace/README.md)（2027 年 1 月 2 日）　[日本語稿](core/finite/orbittrace/Orbit.pdf) ｜ [最初の非零差の上限](core/finite/orbittrace/height.md) ｜ [有限の極](core/finite/orbittrace/finite.md) ｜ [ガロア群](core/finite/orbittrace/groups.md)。無限遠にある各枝の寄与から従来の整数上限を $\lfloor p/6\rfloor$ 段下げる。24 素数で主枝の次数を分類し、22 例で対称群を決定した。

[一つの括弧から相殺の中身を復元する](core/finite/twoheights/README.md)（2027 年 1 月 2 日）　[日本語稿 20 頁](core/finite/twoheights/Heights.pdf) ｜ [全奇数対の二係数定理](core/finite/twoheights/proof.md) ｜ [二進の桁](core/finite/twoheights/unconditional.md) ｜ [混合モーメントの復元](core/finite/twoheights/decode.md)。16 行の例は、元の値が零と分かっていれば、20 行の追加一回で 477453312 を復元できる。

[等重みのまま混合モーメントを読む](core/finite/onebracket/README.md)（2027 年 1 月 2 日）　[日本語稿 16 頁](core/finite/onebracket/Track.pdf) ｜ [16 行の復元式](core/finite/onebracket/readout.md) ｜ [整数零点の上界](core/finite/onebracket/zeros.md)。位置を一つ動かした値 477453312 を等重みの三つの括弧から再現する。$(3,5)$ では深さ $r\ge4$ の語に任意の異なる $r-1$ 個の奇数生成元を一つずつ追加すると、少なくとも一つは非零。最初の一つを指定する予想は未解決。

[一本の弦と整数の分母](core/finite/chord/README.md)　[日本語稿 23 頁](core/finite/chord/Chord.pdf) ｜ [加算後の一桁 19 頁](core/finite/chord/Binary.pdf) ｜ [切断順の Smith 標準形](core/finite/chord/smith.md)。特異点を避ける二文字での多重ゼータ値、$\zeta(5,3)$ の有理定数、二進の一桁に残る深さを扱う。

[等重みで深さを九つ上げる](core/finite/raising/README.md)　[日本語稿 20 頁](core/finite/raising/Raising.pdf) ｜ [奇数添字の全データとの比較](core/finite/raising/uneven.md)。行数 $h$ と補正次数 $r$ を動かすモチーフ版の独立性。指定した一語の非消滅も周期写像の単射性も仮定しない。

[経路を閉じる費用](core/finite/pathlength/README.md)　[日本語稿 20 頁](core/finite/pathlength/Paths.pdf) ｜ [曲線上の最小経路長](core/finite/pathlength/theorem.md) ｜ [負閉路からの移行](core/finite/pathlength/transfer.md)。通常点での開いた経路と閉路による復元。数値としての最小性・代数的独立性は OpenAI の二原稿の指定した結果 O、D を仮定する。

[反復括弧の相殺と二つの二進尺度](core/finite/bitcurve/README.md)（2027年1月2日）　[日本語論文・13頁](core/finite/bitcurve/Scales.pdf) ｜ [有限検査の証明](core/finite/bitcurve/certificate.md) ｜ [部分空間定理による帰結](core/finite/bitcurve/subspace.md)。$(3,5)$ の桁交換族で二つの零点があれば、指数差は少なくとも 8,212。偶数側は指数 8,192、奇数側は 4,096 まで、指定した乗数の範囲で非消滅。全深さは未解決。

[等重みで残る反復括弧の符号](core/finite/resonance/README.md)（2027年1月2日）　[日本語論文・16頁](core/finite/resonance/Signs.pdf) ｜ [対数の条件](core/finite/resonance/logarithmic.md) ｜ [有限範囲の検算](core/finite/resonance/finite.md)。相異なる奇数 $a,b\ge3$ について $m\le1024$ または $m\le2a+1$ で非消滅。深さごとに可能性の残る順序対は $O(m\log m)$ 個以下。固定対 $(3,5)$ の全深さは未解決。

[等重みの非消滅と復元](core/finite/weightflow/README.md)（2027年1月2日）　[日本語稿・20頁](core/finite/weightflow/RecoveryMap.pdf) ｜ [末尾の重み](core/finite/weightflow/terminal.md) ｜ [外側の重み](core/finite/weightflow/localized.md) ｜ [一閉路](core/finite/weightflow/onepath.md) ｜ [全順序対](core/finite/weightflow/dual.md)。$b-a\ge12m$ の非消滅と、$m\ge512$ で例外となる倍数を明記した $a-1\ge4m/\log m$ の判定。分岐点を動かして周期から任意の素数べきで格子を復元する。$(3,5)$ の全深さ非消滅は未解決。

[閉路と量子交換の検出次数](core/finite/crossings/README.md)（2027年1月2日）　[日本語稿・16頁](core/finite/crossings/Sectors.pdf) ｜ [OpenAI の原稿と周辺文献](core/finite/crossings/sources.md) ｜ [計算例](core/finite/crossings/observations.html)。対状態の周辺分布、ハミルトン閉路の符号、$T$ 結合と中心化交換の三倍則、時間を二つ使った閉路数の合同式を扱う。

[下位桁の情報量と付値の局所極限](core/finite/carrylaw/README.md)（2027年1月1日）　[日本語稿・15頁](core/finite/carrylaw/Digits.pdf) ｜ [一点の頻度](core/finite/carrylaw/local.md) ｜ [条件付き予測](core/finite/carrylaw/entropy.md) ｜ [全数集計](core/finite/carrylaw/census.txt)。元の整数の付値が $3(m-1)$ となる深さは $X$ 以下に漸近的に $X/\sqrt{\pi\log_2 X}$ 個ある。下位半分の桁から得られるずれの情報は極限で 0.5 ビット。長い相殺の例外数を同じ桁数で $O_\epsilon(X^{1/13+\epsilon})$ に抑えた。全次数非消滅は未解決。

[単一反復括弧の二進付値と相殺の分布](core/finite/binaryresidue/README.md)（2027年1月1日）　[日本語稿](core/finite/binaryresidue/Residues.pdf) ｜ [長い相殺の個数](core/finite/binaryresidue/near.md) ｜ [指定桁の表](core/finite/binaryresidue/packet.md) ｜ [付値差の分布](core/finite/binaryresidue/law.md)。整数加算後の二進付値が二項係数の予測と一致する深さの自然密度は約95.1283%。長い相殺が残る深さを数える指数は、従来と同じ明示的な桁数なら $8/45$、閾値の定数を調整すれば任意の $\epsilon>0$ に対し $1/13+\epsilon$ とした。個々の整数零点の排除は未解決。

[ハミング符号と反復括弧の繰上がり](core/finite/hamming/syndromes/README.md)（2027年1月1日）　[日本語稿・10頁](core/finite/hamming/syndromes/Syndromes_JA.pdf) ｜ [引用論文・原典](core/finite/hamming/syndromes/sources.md) ｜ [検算コード](core/finite/hamming/syndromes/verify.py)。柴原勇太の情報理論による着眼から、各項の高次検査と整数加算後の非消滅を区別した。続編では[全深さでの最小項付値](core/finite/hamming/syndromes/branch.md)、[繰上がりが伝播する符号語の構成](core/finite/hamming/syndromes/transfer.md)、[和の指定桁の公式と検出に必要な桁数](core/finite/hamming/syndromes/window.md)を扱う。全次数の予想は未解決。

[前稿の再検証](core/finite/hamming/syndromes/review.md) ｜ [固定留数と指定桁の短縮](core/finite/hamming/syndromes/sharp.md) ｜ [相殺が長引く二種類の深さ](core/finite/hamming/syndromes/disks.md) ｜ [完全相殺の有限判定](core/finite/hamming/syndromes/height.md)。全ての深さで $q$ 桁を高々 $8q+23$ 個のずらした二項係数から求める。二進円板による停止桁の上界には例外が残る。

[単一反復括弧の偶奇分解と検出次数](core/finite/parityflow/README.md)（2027年1月1日、[日本語稿](core/finite/parityflow/Even.pdf)）。等重み、同じ括弧での最初の検出次数は、奇数 $m\ge3$ で $5m-1$ 以下、偶数 $m\ge6$ で $5m-2\nu_2(m)$ 以下。深さが4の倍数のとき、係数の二進付値を考慮した法2での級数を決定した。左端 $4m+2$ が常に最初かどうかは未解決。

[正の相関が単一反復括弧を検出する次数](core/finite/rankflow/README.md)（2027年1月1日、[日本語18頁](core/finite/rankflow/Selection.pdf)）。可変列一対の正測度を一つ固定し、三つのモーメントで $L_m$ を取り出した。等重みの内部位置の経験母関数では、同じ括弧を検出する最初の次数が $m\ge3$ で $4m+2$ 以上 $6m-2-2\nu_2(m)$ 以下となる。常に左端で検出されるかは未解決。[混合モーメント稿の旧補題を訂正](core/finite/momenttransfer/README.md)。

[正の三角形相関から反復括弧をどう取り出すか](core/finite/squareprobe/README.md)（2027年1月1日、[日本語26頁](core/finite/squareprobe/Positive.pdf)）。可変列一対の二つの測度を比べ、標準模型の分裂係数の差を有限サイズで復元した。測度差は十分大きなサイズで正になり、指定した射影には多項式の定数項だけが残る。補集合を使うと空でないマッチングの正の重み付き和で $L_m$ を読める。射影後には全深さで両符号が現れ、単一反復括弧の全次数非消滅は未解決である。[5進の近似条件を満たす整数対の別稿](core/finite/subpower/README.md)も収録。

[反復括弧の深さと重みを結ぶ二つの式](core/finite/adjacent/README.md)（2027年1月1日）。柴原勇太の提案に沿って挿入の補正項を導き、二段の式と反射対称性を保つ比較の必要十分条件を示した。任意の $n\ge1$ で $L_{7n-1},L_{7n+1}$ の7進付値の小さい方は $n$。中央の全次数非消滅は未解決。[日本語9頁](core/finite/adjacent/Neighbors.pdf) ｜ [比較の限界と証明](core/finite/adjacent/repair.md)

[等重みの二重根と反復括弧の非消滅](core/finite/equalmark/README.md)（2027年1月1日）。柴原勇太が提案した二進・7進と一次変分の併用から、残る候補で49ステップの多項式漸化式を導いた。二つの孤立候補で三重以上の根を排除し、三進で等重みの非消滅を示す無限族を広げた。二重根の全深さでの排除は未解決。[白黒9頁](core/finite/equalmark/Equal_weight.pdf)と検算を収録。

[ハミング距離とモチーフ版の混合モーメント](core/finite/momenttransfer/README.md)（2027年1月1日）。柴原勇太の情報理論による着想から、$4m+2$ 行を $2m+2,2,\ldots,2$ に分けると元の $G_m$ が全深さで検出する正の混合モーメントを得た。一つの重みの既約分母が偶数の場合にも全深さで非零となる。射影は正値性を保たず、等重みの非消滅予想は未解決。白黒の論文15頁と検算を収録。

[負三角形の同時分布と単一反復括弧](core/finite/hamming/README.md)（2027年1月1日）では、**柴原勇太の情報理論に基づく着想**から、電荷をハミング距離で捉え、三角形の辺共有によって14行での観測を7体から13体まで広げました。極小の観測を全頂点が奇数次数の森に分類し、星による電荷の復元と複数の列対に対する分裂係数の符号を示しました。元の $L_m$ は二進表示の 1 が12個以下なら非零です。[桁和の証明](core/finite/hamming/fold/README.md) ｜ [二進](core/finite/hamming/dyadic.md)・[三進](core/finite/hamming/rays.md) の零点の分離 ｜ [白黒論文・14頁](core/finite/hamming/Odd_forests_and_brackets.pdf)。全次数の非消滅は未証明です。

[三次式の接触次数と単一反復括弧の7進根](core/finite/curvaturejets/README.md) では、任意の整数零点が存在すれば[異なる14素数で第1差が消え、少なくとも1素数で第4差まで消える](core/finite/curvaturejets/anchors.md)ことを示しました。また[任意の固定倍率 $k$](core/finite/curvaturejets/rays.md) で $L_{7^hk}L_{7^hk-1}=0$ となる正整数 $h$ は有限個です。二系列の完全相殺と二つの7進根の非負整数性は排除できていません。[英文研究ノート 35頁](core/finite/curvaturejets/Cubic_contacts_and_seven.pdf)

[ゼータ値を含む一次変分と単一反復括弧の7進根](core/finite/zetabridge/README.md) では、$\zeta(3),\zeta(5)$ の係数列から全ての $m$ で $L_m(t)$ を復元し、二根での厳密な付値公式と結びました。$7\mid m$ または $49\mid m+1$ の内部の8種類の部分系列で、任意の深さ $h\ge4$ に対する[非零項の一様な個数下限](core/finite/zetabridge/branching.md)を示しました。二系列全体の非消滅と二根の非負整数性の排除は未解決です。[英文研究ノート 33 頁](core/finite/zetabridge/Zeta_variation_and_seven.pdf)

[単一反復括弧の複素作用と符号変化](core/finite/oscillation/README.md) では、無限に多くの区間 $[N,2N]$ で、公差 $d\le\gamma N^{2/3}$ の全剰余類に同時に $\gg N^{1/3}$ 回の符号変化があることを示しました。複素経路上の分枝を指定し、算術条件、局所補正の楕円周期、補間の変分に出るゼータ値を調べました。大域的な主要項の決定と全正整数での非消滅は未解決です。[前稿 12 頁](core/finite/oscillation/Bracket_sign_intervals.pdf) ｜ [検証と拡張 39 頁](core/finite/oscillation/Actions_and_sign_changes.pdf)

[元の作用素の一次依存性と局所加法群](core/finite/kernel/affine.md) では、$11\nmid m$ の全ての正整数で共鳴多項式の二次までに非零項があることを示しました。[双対積の微分](core/finite/kernel/pairnew/README.md) と [超越的な形式解の構成](core/finite/kernel/parama/README.md) を収録しています。元の $G_m$ の全次数非消滅は未証明です。

[正整数での共鳴方程式](core/finite/kernel/formal.md)では、$11\mid m+1$ で付値の20層ごとに整数零点を高々33個に抑え、[8種類の層で非消滅](core/finite/kernel/eleven/README.md)を示しました。[双対性と微分ガロア群](core/finite/kernel/galois/README.md)、[曲率の第2差](core/finite/kernel/symbolp/README.md)も収録しています。元の $G_m$ の全次数非消滅は未証明です。

[二系列と二つの7進根](core/finite/kernel/residual.md)では、$7\mid m$ または $49\mid m+1$ の全ての深さで核の傾きの付値を $\nu_7((m-1)!)$ 以上に強め、[一次変分の根](core/finite/kernel/frequency/README.md)と結びました。[任意の反復側の双対性](core/finite/kernel/dual/README.md)と[共鳴方程式の代数解の分類](core/finite/kernel/dual/resonance.md)も収録しています。元の一語の全次数非消滅は未証明です。

[反復 Ihara 括弧の算術評価の核](core/finite/kernel/README.md)を、ある深さで消える場合と以後も消え続ける場合に分けて分類しました。$H_m=\{E,G_{m-4}\}$ は全ての $m\ge5$ で評価が非零です。元の $G_m$ は値と指定した一次変分が同時には消えません。値だけの全次数非消滅は未解決です。

[有限サイズでのトンネル分裂の符号交替](core/finite/alternation/README.md)では、各列型を指定した積ごとに一度ずつ用い、共通の定数列を足す族で、全偶数行・全許容列数の符号を計算機援用で証明しました。12 行と 14 行をともに 8207 スピンまで比較し、二重括弧の母関数を楕円曲線の $j$ 不変量で表しました。[図解 8 頁](core/finite/alternation/notes.pdf)

[共通列と複数コピーの符号交替](core/finite/background/README.md)では行和を保つ任意の共通列に拡張し、制約を外した場合の 15 スピン反例を示しました。[16 行・32,785 スピン](core/finite/background/number16.md)、[深さ 3 以上の多重ゼータ値と楕円曲線](core/finite/background/tower.md)、[元の反復括弧の 5 進非消滅](core/finite/background/rays.md)も扱います。

[負閉路の多体相関、テータ関数と量子トンネル](core/finite/theta/README.md) ｜ [研究概要 6 頁](core/finite/theta/NCV_theta_ja.pdf) ｜ [証明と検算](core/finite/theta/charges/README.md)

13 スピンの比較で、負六角形の差 48 は同じ 5 頂点を通る負五角形の対の差、三角形対のテータ級数の第 11 係数の差、特異モジュラスの差から作る整数比の 29 進付値の 2 倍に一致します。任意の偶数行への閉路公式、電荷分布の類体論的復元、反転経路とムーンシャインの関係も収録しました。

[モンスター群の作用と反復括弧の整数零点](core/finite/theta/extension/README.md) ｜ [28次の補助多項式による証明書](core/finite/theta/extension/finite/README.md)

元の13スピンに非自明な作用は存在しません。41スピンに拡張すると、共役類 2A と 2B の指標を使って元の分配関数を復元できます。負閉路の相関と二次指標から零点の必要条件を導き、局所補間と補助多項式で偶数は $10^{1218}$ まで、奇数は $10^{1224}$ までの非消滅を証明しました。全次数の予想は未解決です。

[任意の添字に対する同時条件と曲率の極](core/finite/theta/extension/uniform/README.md)

法60で選ぶ二つのずらしに対し、惰性素数の奇数乗と六差消滅の関係を示しました。共役極での曲率行列式の付値を計算し、主分枝の消滅次数を逆数の体トレースから復元しました。全次数非消滅に残る条件を明記しています。

**何が見え、何が消えるか。** 各辺に正負を付け、単純閉路をその符号積で二つに分けます。負の本数を長さ別に並べると、どの長さの成分も独立に取り出せます。一方、異なる配置で全成分が一致することもあります。一つの頂点や辺を通る本数、二つの閉路が共有する頂点、摂動係数を使って、どこで違いが現れるかを調べました。

## 素数 41 で終結式の位数が 1728 になる理由

[日本語解説](core/finite/contacts/README.md) ｜ [英文証明 31 頁](core/finite/contacts/contacts.pdf) ｜ [直接計算](core/finite/contacts/confirm.txt) ｜ [類数の検算](core/finite/contacts/class_sign.txt)

$p\ge13$ の時間方程式で、極を無限遠に取った終結式の原点での位数が 1728 となる素数は 41 だけです。内訳は正規化した写像の微分から 366、枝の交点から 1356、最高次係数から 6 です。$p\equiv11\pmod{12}$ では、判別式から虚二次体の類数を法 4 で読み取れます。

## 分裂係数の余り 209 個から曲線の点数を復元する

[日本語解説](core/finite/jacobian/README.md) ｜ [英文証明 42 頁](core/finite/jacobian/jacobian.pdf) ｜ [入力と出力](core/finite/jacobian/pencil.txt) ｜ [拡大体での検査](core/finite/jacobian/factors.txt)

補助ハミルトニアンから得た曲線のゼータ関数の分子を法 41 で復元しました。ヤコビアンの 41 ランクは 78 です。代数閉包上でも通常型の楕円曲線因子はなく、41 ランク 31 以上の絶対単純因子が重複度 1 で現れます。明示した因子類を $41^h$ で割れる最小の拡大次数は $5\cdot41^h$ です。

## トンネル分裂の係数で 41 個の余りが一巡する

[日本語解説](core/finite/sections/README.md) ｜ [英文証明 44 頁](core/finite/sections/sections.pdf) ｜ [素数べき](core/finite/sections/powers.txt) ｜ [留数と正則微分](core/finite/sections/regular.txt)

$S_m=L_m/(4^{m-1}(m-1)!)$ と置くと、$S_{41^a}\bmod41$ の最小の最終周期は 90 桁の整数 $41D$ です。$a\ge2$ で指数を $D$ 進めると $8\cdot16^{a-2}$ ずつ増えます。乗数 $k$ を入れた $S_{k41^a}$ では、余りが一様に現れない最初の例は $k=92$ です。全次数非消滅の問題では、ゼロになり得る添字に対する 6 素数の条件を 9 素数に広げました。

## 四つの楕円曲線を反復括弧から見分けられるか

[日本語解説](core/finite/marked/README.md) ｜ [英文証明 50 頁](core/finite/marked/marked.pdf) ｜ [独立検算](core/finite/marked/direct.txt)

次数が素数のとき、標識を付けた四つの曲線で $L_\ell$ の 41 進極限分布が一致します。位数 4 の部分群を保存したかどうかで分布に差が生じ、等確率の二択を一度の観測で当てる最良の正答率は極限で約 62.86 % です。曲線の 8 閉路と重さ 1 のテータ級数の両方から同じアダマール行列が得られます。

## 極の二つの係数と 41 の虚数乗法

[日本語解説](core/finite/trace41/README.md) ｜ [英文証明 38 頁](core/finite/trace41/trace41.pdf) ｜ [全候補](core/finite/trace41/single.txt)

元の運動方程式に現れるエネルギーと極での傾きを、判別式 $-67$ の一つの自己準同型から復元しました。有理 CM 値 13 個に対する検査では、素数に上限を置かずに 41 だけが残ります。次数 3 の写像を 8 回合成した帰還と、第 XVI 稿の行列から定めた二状態の遷移確率も比較します。

## なぜ 41 か。微分方程式の六つの極と虚数乗法

[日本語解説](core/finite/branches/README.md) ｜ [英文証明 50 頁](core/finite/branches/branches.pdf) ｜ [有理 CM 値の照合表](core/finite/branches/cm_pairs.txt)

法 41 で共役な二つの極から $C_3$ の行列を復元しました。同じ軌道を時間と位置の二乗から見ると、代数次数は 247 と 353 です。反復括弧に使う行列式がどちらの関数体も生成する条件を示しました。

## 元の反復括弧がゼロになる深さを、区間の長さだけで押さえる

[日本語解説](core/finite/cusp/README.md) ｜ [英文証明 56 頁](core/finite/cusp/cusp.pdf) ｜ [剰余の検算](core/finite/cusp/small.txt)

どの長さ $X\ge2$ の区間でも、$L_m=0$ となる正整数は $O((\log(2X))^9\log\log(3X))$ 個です。すべての素数 $p\ge7$ で、差の級数が恒等的に消える候補は $0,-1,-1/6$ に限られます。全次数非消滅は未解決です。

## 三つの軌道から 41 を判定する

[日本語解説](core/finite/cube/README.md) ｜ [英文証明 52 頁](core/finite/cube/cube.pdf) ｜ [三つの軌道](core/finite/cube/orbits.txt)

第 XVI 稿の三次行列から $481$ を固定すると、種数 3 の曲線上の座標が四次位相の三方向をちょうど尽くす有限体は $\mathbb F_{41}$ だけです。尺度を自由に選ぶと 17 も加わります。曲面が楕円曲線の積になる最小の体は $\mathbb Q(\sqrt{-1443})$ です。

## 同じ反復括弧から二つの揺らぎを読む

[日本語解説](core/finite/fluctuations/README.md) ｜ [英文証明 36 頁](core/finite/fluctuations/fluctuations.pdf) ｜ [行列式の検算](core/finite/fluctuations/matrix.txt)

深さ $m$ を $0,-1,-2\bmod5$ の一つから一様に選びます。階乗を除いた値と元の整数の 5 進付値は、中心を引いて桁数の平方根で割ると、相関係数 $\sqrt{2/3}$ の二変量正規分布に収束します。第 XVI 稿の行列式では極限分散が $11/8$ です。

## 元の反復括弧の零点数と三次式

[日本語解説](core/finite/ternary/README.md) ｜ [英文証明 48 頁](core/finite/ternary/ternary.pdf) ｜ [階数の証明書](core/finite/ternary/rank.txt)

深さ $m\le X$ で $L_m=0$ となる個数は、どの $\varepsilon>0$ に対しても $O_\varepsilon(X^{1/31+\varepsilon})$ です。さらに小さい正の指数でも同じ評価が続く区間がいくらでも先に現れます。すべての $m$ での非消滅は未解決です。

## 素数 37 では一つ、79 では二つになる極限

[日本語解説](core/finite/rational/README.md) ｜ [英文証明 47 頁](core/finite/rational/trajectory.pdf) ｜ [桁の検算](core/finite/rational/limits.txt)

補助ハミルトニアンの形式解が法 $p$ で有理関数になる素数 $p\ge5$ を分類しました。37 と 79 では $1\le k< p$、$a\ge1$ に対して $L_{kp^a}$ の付値が決まります。$\nu_{79}(m(m+1))\le2$ で 79 進の局所根は 5,656 個です。正整数の零点にはこれが上界になります。

## 41 元のフーリエ測定と虚数乗法

[日本語解説](core/spectrum/phases.md) ｜ [英文証明 81 頁](core/spectrum/phases.pdf) ｜ [操作できる図](core/spectrum/readout.html) ｜ [点数の検算](core/spectrum/quartic.py)

第 16 稿の二本の枝を対称に組み合わせると、四乗差から $Y^2=X^3+X$ が現れます。係数を変えた二つの測定から $5-4i$ の両成分を読みます。重み 19 の中心を一桁ずつ復元する逆問題では、同じ状態を受け取る場合と入力を選べる場合で識別の限界が異なります。

## 41 と 1728 を固有値から読む

[日本語解説](core/spectrum/fields.md) ｜ [英文証明 42 頁](core/spectrum/fields.pdf) ｜ [類群と密度](core/spectrum/fields.py) ｜ [ガロア群の証明書](core/spectrum/cycles.dat)

三次の二つの固有値は、判別式 −1924 の二つの特異モジュライから、分母に 41 を一つ使えば復元できます。4 次から 257 次では全ての特異モジュライを使っても四則演算で固有値を取り出せません。二次体からのノルム表示については、全次数で使える分解条件と絶対判別式の下界を得ました。

## 複素平面に出る固有値の個数とフーリエ解析

[日本語解説](core/spectrum/fourier.md) ｜ [英文証明 42 頁](core/spectrum/fourier.pdf) ｜ [厳密検算](core/spectrum/fourier.py)

第 16 稿の行列には 5 次以降、少なくとも行列の大きさの平方根の半分だけ非実固有値があります。フーリエ係数の極限から、全ての固定長の規格化した閉歩道数を取り出せます。虚時間相関としての解釈には、四次までで分かる制限があります。

## 閉歩道とエネルギーのモーメント

[直交化が止まる次数](core/spectrum/moments.md) ｜ [英文証明 23 頁](core/spectrum/moments.pdf) ｜ [有理数による検算](core/spectrum/moments.py)

長さ 3〜7 の閉歩道の重みを規格化し、一つの量子状態で測れる五つのモーメントにできるのは反復括弧の 47 次までです。48 次からは二次式の平方の平均が負になります。長さを変えた場合と、エネルギーに上限を設けた場合の境界も決めました。

## 第 16 稿の行列式を表す最少 48 辺のグラフ

[有向グラフと固有値](core/spectrum/README.md) ｜ [英文証明 30 頁](core/spectrum/spectrum.pdf) ｜ [整数・有理数による検算](core/spectrum/spectrum.py)

三次では最小倍率 8 のときにループ 41 本と頂点間の辺 7 本が必要です。一般の次数でも同じ次元の非負行列が作れます。全ての虚二次体からのノルム表示を除外し、5 次から必ず非実固有値が生じることを証明しました。元の評価点での全次数非消滅は未解決です。

## 二つの CM 和と第 16 稿の固有値

[17 個のブロックスピンと 8 項の和](core/ordering/orbits.md) ｜ [英文証明 26 頁](core/ordering/orbits.pdf) ｜ [整数区間検算](core/ordering/orbits.py)

判別式 $-579$ と $-32231$ から同じ実二次体が現れます。8 項と 242 項の和を合わせて $C_3$ の固有値を法 $41^2$ まで再現し、全てのべきのトレースでの誤差を求めました。別の族では虚二次体を固定し導手を変えて、規格化した平方の 41 進精度を任意に高めます。

## 弱磁場の交点から現れる 41

[二つの系の交点と 41](core/ordering/README.md) ｜ [英文証明 32 頁](core/ordering/ordering.pdf) ｜ [有限範囲の証明](core/ordering/sign.cpp)

元の 13 スピンで二群の間の結合比を変えると、基底エネルギーが等しくなる位置は $1+(41/160)g^2+O(g^3)$ です。反復配置と全負列 1 本の族では、この二次係数の既約分子は $(N^2+1)/2$。分子を次のブロック数に使うと $9\to41\to29^2$ となります。4 行の符号交換では、任意の共通列に対して、弱磁場のトンネル分裂の先頭係数の大小が負 6 閉路の本数から決まります。

## なぜ 1728 と 41 が同じ測定に現れるか

[柴原勇太が提案した四つの問い](ORIGINS.md) ｜ [二つの CM 点と理想気体](core/finite/cm_modes/README.md) ｜ [英文証明 87 頁](core/finite/cm_modes/cm_modes.pdf)

正方格子の $1728$ とフーリエ展開の定数項 $744$ の差は $24\cdot41$ です。二つの楕円点を使うと、全素数で使える正の振動子数を構成できます。ここから作った理想気体で、異なる準位別占有数をどの次数で読み分けられるかを調べました。中心を $s$ としたべきによる観測差の増加率は、複素平面で $s$ から $0$ と $1728$ までの二つの距離の大きい方になります。

## 負閉路の本数を知るには何個のスピンの相関が要るか

[日本語の解説と検算](hamilton/marginals/README.md) ｜ [英文証明30頁](hamilton/marginals/marginals.pdf) ｜ [全件照合](hamilton/marginals/cycles.txt)

完全二部グラフ $K_{n,n}$ で正負両方のハミルトン閉路があるかは、$n\ge3$ なら2行ずつの内積で決まります。負の本数を正確に数えるには、$n=2,6,19,68,\ldots$ で必要な相関が2、4、6、8個へと増えます。任意の $K_{h,N}$ の長さ別の境界、6列での負10閉路の例外、列側を観測できない実験で必要な準備回数の上下界を証明しました。

## 13スピンを準備して、閉路数の差48を読み出す

[時間発展の解説](core/coherence/README.md) ｜ [英文証明27頁](core/coherence/coherence.pdf) ｜ [全配置の検算](core/coherence/coherence.txt) ｜ [横磁場と観測する個数](core/coherence/onset.txt)

反対側の9個を観測しないとき、横磁場がゼロなら4個のうち任意の3個以下は全時刻で同じ状態になります。4個の $Y$ の積には時間の4次で差が出ます。横磁場をかけると、3個では6次、2個では7次、1個では8次が最初です。純度の式には長方形の四隅の混合差分が現れます。全ての偶数行で、観測する個数に応じた次数と最適な読み方を調べました。

## 三次式の三つの根を、有限個のスピンで実現する

[格子の最小性と振動子](core/finite/levels/README.md) ｜ [英文証明22頁](core/finite/levels/finite_levels.pdf) ｜ [有理数による検査](core/finite/levels/finite_levels.txt)

$R(X)=(X-1)(X-3)(X-4)$ の3根を一様な磁石の隣接確率が等しくなる位置に合わせます。等間隔で整数を入力するとき、等確率の3組だけなら最小34スピン、0も入れるなら62スピン、0から7までなら284スピンです。同じ $R$ を平均変化に持つ別の振動子も構成し、確率分布が原点の質量を失うときの最小エネルギーを求めました。実際の素数での分布の収束は未証明です。

## 負三角形を数えると、量子系の準位差の逆転が見える

[頂点の重みと逆転の意味](core/splitting/README.md) ｜ [英文証明30頁](core/splitting/splitting.pdf) ｜ [区間と交点](core/splitting/gap_cover.txt) ｜ [平均場の固有ベクトルの訂正](core/finite/ninth/signed.md)

13スピンで二つの系の準位差 $e_1-e_0$ が一致する正の磁場は $g=2.7932905194886613\ldots$ の一度だけです。第1励起エネルギーそのものは全域で正積の表の方が低くなります。各頂点の負三角形数を二乗して足した値の差から負6閉路の差48が得られます。同じ個数に、強磁場での1スピン反転位置の確率を掛けて平均すると、準位差の先頭の差が得られます。一般の偶数行について両方の式を導き、39スピンでも経路を直接調べました。

## 「48」の二つのグラフで、基底エネルギーの順序が逆転する

[日本語で理論と数値をたどる](core/reversals/README.md) ｜ [英文証明35頁](core/reversals/reversals.pdf) ｜ [全区間の検証記録](core/reversals/field_cover.txt)

13スピンの二つの系では、正の横磁場で基底エネルギーが一致するのは $g=5.3345944489924278\ldots$ の1回、横磁化は2回です。磁場ゼロでの温度の交点と絶対零度での磁場の交点を結ぶ、自由エネルギーが等しい点の連結集合があります。反転を最短経路に限ると最小障壁は $32J$ と $24J$、全経路では $28J$ と $24J$ です。一般の偶数行では、同じ定数列対の追加で障壁の順序が何度も入れ替わる例を構成できます。

## 偶数次の応答に奇数のゼータ値が出る

[日本語で式をたどる](core/finite.md) ｜ [2粒子の距離と静的構造因子](core/pair.pdf) ｜ [有限粒子数の補正](core/correction.pdf) ｜ [整数で上下から挟んだ出力](core/correction.txt)

元の8列に定数列を足すと、負6閉路数の差は48のままです。分裂の係数との比 $N^4\Delta\gamma_N/(48A_N)$ は $4\zeta(4)$ に収束し、$1/N$ の係数が $48\zeta(4)-16\zeta(2)-16\zeta(3)$ になります。反射対称な気体で、異なる粒子の位置が一緒に揺らぐ効果です。$N=2049$ の直接計算値は $4.332484680596821$ で、$1/N^3$ までの理論値との差は約 $6.17\times10^{-10}$ です。最初の補正は一般の偶数行で導きました。

2行の表では、交差結合の強さを変えたときの応答から、2つのブロックサイズを組み合わせて奇数・偶数両方の逆数和を復元できます。[14次までの厳密な検算](core/invert.txt)があります。

## 13スピンで、平均エネルギーと準位差を分けて測る

[2頁の英文要約](core/brief.pdf) ｜ [日本語で計算をたどる](core/README.md) ｜ [全8192状態の検算](core/spectrum.txt) ｜ [磁化を直接計算](core/magnetism.txt)

[最初に詰め込みが失敗する値](core/threshold.pdf)を求めました。完全グラフで切替後の最小負辺数を $\ell$、辺を共有しない負閉路の最大本数を $\nu$ とします。$\nu< \ell$ となる最小の $\ell$ は、偶数 $n\ge86$ では $3n/2-4$、奇数 $n\ge109$ では $2n-6$ です。この値を実現する符号も全て記述できます。$0< \ell=o(n^2)$ なら $\nu/\ell\to1$ です。

その形で作った13頂点の2例は、負の長方形120個、$\ell=20$、$\nu=18$ まで一致し、負6閉路で48個ずれます。[横磁場の摂動論](core/centre.pdf)では、最低2準位の平均の差は3次、[準位間のトンネル分裂](core/soliton.pdf)は9次です。結合の一部を半分にすると平均の差は2次になります。分裂の係数を1次元ボース気体の相対位置の積分で表すと、[負閉路数の差との比にゼータ関数の偶数値が現れます](core/soliton.pdf#page=23)。

[有限粒子数補正](core/finite/README.md)では、奇数ゼータ値から多重ゼータ値へ進み、[深さと最小行数](core/finite/fourth/README.md)、[固定したリー元での検出](core/finite/fifth/README.md)を扱いました。[行数の範囲](core/finite/support/README.md)では16行の同じ符号表族で一次から四次まで、順に重み15、14、13、12の成分を検出します。これは指定したモチーフ版の商での結果です。[英文証明](core/finite/support/support.pdf)

[元の反復括弧だけで検出できる次数](core/finite/density/README.md)の割合は、区間をどこに移しても区間長とともに1に近づきます。$121\nmid n(n+1)$ の範囲では例外は全体で高々10個です。例外が一つもないかどうかは未解決です。[英文証明](core/finite/density/density.pdf) ｜ [候補の検算](core/finite/density/layers.txt)

[相互作用グラフを変える](core/hosts.md)と、同じ48でも極限は変わります。違いを置く8頂点だけで接続先を半分にした例では $4\zeta(4)$ が $60\zeta(4)$ になります。グラフ全体の次数のばらつきと、指定した頂点の次数を別々に扱います。[英文証明](core/hosts.pdf) ｜ [数表](core/hosts.txt)

[2個のスピンに逆向きの縦磁場をかける](core/probes.md)と、原点では消える三階と五階の対数微分から $24\zeta(3)$ と $1440\zeta(5)$ を取り出せます。接続の重なりを一つ増やすと、弱い縦磁場では分裂の先頭係数が増え、古典的な交差点の近くでは減ります。[縦磁場と4準位](core/probes.pdf) ｜ [辺を移したときの逆転](core/switch.pdf) ｜ [6スピンの準位差の検算](core/probe_levels.txt)

## 同じ15頂点で三次の意味を比べる

[閉路、粒子、スピンを同じ符号で計算する](five/README.md)。3人ずつ5組に分け、組内を正、組間を負にしました。1粒子の三次係数は三角形から $-34$、横磁場での最低の準位差は3スピンの反転から $\tfrac38Jg^3+O(Jg^4)$ です。一様な磁場で見える最初の周波数は、最低準位差に対応するものの約6倍です。[英文証明と図19頁](five/packing.pdf) ｜ [独立対角化](five/levels.txt)

[予想5.4−の一般形の否定は既報です](https://arxiv.org/pdf/2606.11108#page=9)。5頂点以下で破れるのは全負の $K_5$ の切替類だけです。5組の完全グラフで差が $2n^2/75$ になる無限族と、正負の両方で最大本数を達成する辺分解を示しました。頂点を共有しない場合の公式は任意の符号付き完全グラフに適用できます。[最小例](five/census.txt) ｜ [15頂点の全辺を使う4通りの分解](five/fifteen.json) ｜ [頂点ごとの公式](five/packing.pdf#page=9)

## 予想6.1とハミルトン閉路

[予想6.1と問6.2、6.3の研究稿](hamilton/all_lengths/README.md) ｜ [全長の証明](hamilton/all_lengths/core/README.md)

三角形に入らない辺がなくなる時刻と、平衡・反平衡を除く全符号付けで全長に正負がそろう時刻の一致をランダムグラフで示しました。例外の最大辺数と、指定された符号で負のハミルトン閉路を求める問題の NP 完全性、問6.3の辺除去も扱います。

[正と負の両方があるかを何回の干渉で判定できるか](hamilton/tour_queries.md)。固有値から取り出した閉路の符号和について、基準の符号を掛けた後の何乗で全てのフーリエ成分が現れるかを調べました。これが、閉路の符号を位相として一度に問い合わせる方式での最小回数です。$K_8$ なら1本ずつの符号判定に20回、長方形などの同時比較に7回、一般の位相問い合わせに4回です。十分大きく密な正則グラフでの公式も証明しました。[英文証明18ページ](hamilton/tour_queries.pdf) ｜ [コード](hamilton/tour_queries.py) ｜ [有限検算](hamilton/tour_diameter.txt)

[奇数頂点での最小リスト](hamilton/odd_lift.md)も構成しました。これで最小次数が頂点数の半分以上なら、偶数・奇数のどちらでも、両符号を見つけるために必要な最小本数の閉路を多項式時間で選べます。[実装](hamilton/dirac_basis.py) ｜ [検査結果](hamilton/odd_checks.txt)

**最小次数がちょうど半分の場合も、同符号になる配置を分類しました。** 頂点数 $2k$、最小次数 $k$ 以上で、平衡・反平衡以外を調べる必要があるのは、独立な半分がある場合、2頂点を除くと分かれる場合、三角柱の3種類です。$k\ge4$ なら独立等確率で両符号が現れる確率は少なくとも $1-2^{-k(k-2)}$ で、この下界を達成する例があります。[日本語の解説](hamilton/critical.md) ｜ [英文証明24ページ](hamilton/critical.pdf) ｜ [有限部分の計算](hamilton/critical.txt)

[必要最小限の閉路を選ぶ方法](hamilton/critical.pdf#page=20)では、選んだ比較を一つずつ反転できる辺集合を双対基底として構成します。$K_{20}$ は171本で正負の両方を示せます。両符号の有無だけなら170本です。[Python 実装](hamilton/dirac_basis.py) ｜ [検算結果](hamilton/basis_checks.txt) ｜ [二つの量子模型の固有値](hamilton/critical.pdf#page=23)

**最小次数が頂点数の半分を超えるとき、全てのハミルトン閉路が同じ符号を持つのは、全辺正または全辺負に切り替えられる場合に限ります。** [全ての頂点数での証明](hamilton/flux_dense.md)では、向き付き閉路の位相を比較し、この保証に必要な次数も決めます。符号を連続位相に広げると、さらに5種類の小さな平面グラフで別の解が現れます。[英文の証明](hamilton/flux_dense.pdf) ｜ [2,664件の独立検算](hamilton/flux_verify.txt)

[平面グラフでの符号と位相](hamilton/cube_flux.md)では、ハミルトン閉路を持つ最小次数3以上の平面的な二部グラフ全てに、提案されたリストの外にある同符号の例を与えます。さらに立方体 $t$ 個を三辺で順に接合する族で全例外を分類しました。例外の切替類は $2^t$ 個、等確率で符号を選んだときの割合は $4^{-(t+1)}$ です。[証明と図](hamilton/cube_flux.pdf) ｜ [検算結果](hamilton/cube_flux.txt)

## 頂点ごとの負三角形数から、どこまで分かるか

[負三角形が三次に現れる理由と、離れた閉路の初出次数](h_supplement/phase_projection.md)では、長さ $\ell$ の閉路の符号積を掛けてエネルギーを平均します。観測点までの距離を $d$ とすると、$\ell+2d$ 次で最短経路数の2倍が現れます。[三角形の位相を動かす HTML](h_supplement/20261230-triangle-energy.html)では $2g^3\cos\phi$ と固有値の数値解を比較できます。

**[柴原の $h(t)$ だけから、長い負閉路の割合を復元する](hamilton/longcycles.md)**　完全グラフで $k\to\infty$ なら、ハミルトン閉路を含めて全符号配置に一様な近似式を与えます。負三角形数のヒストグラムは、量子系での各頂点の帰還振幅の3階微分から得られます。補正前のトレースと単純閉路の符号平均の最大絶対誤差の極限は $1/e$ です。[英文の証明22頁](hamilton/longcycles.pdf)には、二つの長方形に分かれる交換、摂動の一次・二次、同じ $h(t)$ でも全ての固定長 $k\ge4$ で差が残る例を収録しました。

[負三角形と負4閉路の本数だけが同じ場合](hamilton/starcuts.md)には、負のハミルトン閉路の割合の差が極限で最大 $1/(2e)$ になります。任意の有限の長さまで整数の本数をそろえたまま、極限で差を残す構成もあります。

[辺ごとに符号の確率が違う場合の予想6.1](hamilton/biaslaw.md)では、$G(n,p)$ にハミルトン閉路があることを条件に、$np\ge17/2$ で両符号の出現と半々になることの必要十分条件を与えます。$np\to\infty$ なら、抽出前の三角形の符号平均から負の割合を予測できます。

## 負辺数をどこまで取り戻せるか

[ランク2の符号表を含む全てのベクトルの分類](hamilton/rank_two.md)では、長さ4・6・8・12だけで全長と同じ区別ができます。残る重複は行の星と列の星の2類に限られます。$K_{15,16}$ の負辺6本と7本の例で、一様な交換では全次数で同じエネルギーになり、行を指定してから平均すると二次係数に $3/224$ の差が現れます。[証明16頁](hamilton/rank_two.pdf)には、任意のランクで長さ4とハミルトン長の割合を比較する不等式と、ランク2で重複する組数が増えても比が1に近づく証明もあります。

[一つの長さの負閉路数から最小負辺数を逆算する](hamilton/count_bands.md)と、隣り合う最小負辺数の区間が初めて重なる位置は、$K_r$ と $K_{r,r}$ のハミルトン長で $\sqrt r$ 程度、長さが半分の近くで $r^{2/3}$ 程度に変わります。[証明21頁](hamilton/count_bands.pdf)では、量子摂動の一次と二次に長方形の個数の平均と分散が現れます。6辺の項とフーリエ解析で整数への丸めがずれる頻度も求めました。区間の重なりと同じ整数を実現することは区別しています。

## 負閉路を最大にする配置

[4行で負8閉路を最大にする配置](hamilton/eight_max.md)を **全ての $K_{4,n}$、$n\ge4$** で分類しました。35列で一つの星と二つの星が同点、36列では一つ、37列からは二つの星が勝ちます。[証明19頁](hamilton/eight_max.pdf)では列数を決める整数式、近似が外れる六つのペル方程式の解列、交換の強さを $g=T/n^2$ としたときに最適配置が無限回変わり始める境界 $T=\sqrt{13}-1$ を求めました。[手元で試すHTML](hamilton/20261229-eight-cycle.html)では、88列で負8閉路20本の差が摂動で逆転する例を比較できます。

[完全二部グラフのハミルトン閉路の最大値](hamilton/bip_tours.md)は **全ての $K_{m,m}$、$m\ge2$** で、負の割合が偶数 $m$ なら $m/(2(m-1))$、奇数 $m$ なら $(m+1)/(2m)$ です。最大にするのは1行の半数を負にした星形で、4行のときはアダマール行列も加わります。これにより $K_{4,4}$ で負8閉路数が最大になる凸包の面も決まります。[証明18頁](hamilton/bip_tours.pdf)では、外積の指標のクロネッカーのデルタ、二つの長方形での交換、混合差分を二乗した重みを使いました。

[偶数頂点のハミルトン閉路の最大値](hamilton/even_tours.md)は**全ての偶数 $n\ge4$** で $n(n-2)!/4$ 本です。切替、頂点の置換と全辺反転を除くと、最大にするのは $n/2-1$ 辺の星と、6・8頂点に限り三角形です。[証明16頁](hamilton/even_tours.pdf)では一次と二次の摂動係数による判定と、4閉路を二つ置けるときの精度も求めました。

[長方形の同時交換と量子摂動](hamilton/rect_orders.md)では、互いに頂点を共有しない $r$ 個の交換と、完全マッチング上での関数の次数を結びます。登録できる長方形を一つ増やしたときの基底エネルギーの差から、負の長方形の集合数を読みます。[証明18頁](hamilton/rect_orders.pdf)では算術繊維長方形論の切断純度の差を二次係数で表し、整数表の混合差分の絶対値ごとの個数をクロネッカーのデルタで抽出します。

[奇数頂点の総数についての Tomescu の予想](hamilton/odd_total.md)に対し、**全ての奇数 $n\ge3$ で全負の切替類だけが最大になる**という証明をまとめました。奇数 $n\ge9$ なら三角形を集計から外しても同じで、奇数 $n\ge15$ なら長い方から4種類だけでも成立します。[証明12頁](hamilton/odd_total.pdf)では完全マッチングの直交分解を使い、11頂点以上を列挙なしで証明します。[有限部分の検査](hamilton/odd_small.py)は3・5・7・9頂点です。

[総数とハミルトン閉路の上位2つの値](hamilton/totals.md)については、十分大きい偶数の首位と、両方の偶奇での次点も求めました。[先行稿20頁](hamilton/totals.pdf)と[13頂点までの別計算](hamilton/total_ext.txt)があります。

[閉路長で星とマッチングの役割が逆転する条件](hamilton/lengths.md)では、問7.1に対し、負辺数を固定した全ての長さの最大・最小の決め方を示します。負辺が8本以下では57頂点から使える表と、[それ以前の例外128件](hamilton/lengths.txt)を記録しました。最小負辺数が頂点数に比例する場合は、取り得る負の割合の極限がどの区間になるかも[証明24頁](hamilton/lengths.pdf)で求めました。

## まず読める四つの計算

1. **クロネッカーのデルタと標準基底。** 辺符号を独立に等確率で選ぶと、$\mathbb E[\chi_D\chi_C]=\delta_{D,C}$ です。固定した閉路 $D$ の符号を負閉路数ベクトル $b$ に掛ければ $-2\mathbb E[\chi_D b]=e_{|D|}$ となります。[証明と提案者の記録](ORIGINS.md)と[4頂点で試す HTML](h_supplement/delta-and-h.html)があります。
2. **12頂点の木を区別する。** 11辺の各部分集合から道の森を数えると二つの木が全長で一致します。負三角形に30回入る頂点の数 $h(30)$ は0と1です。Zaslavsky 先生の助言で短くなった[1頁の証明と謝辞](h_supplement/trees.pdf)と[木の図](h_supplement/trees.html)があります。
3. **ハミルトン閉路の両符号。** 三角柱の上面だけを負にすると3本とも正です。正辺を一本追加した例では正4本と負1本です。二つの完全グラフをつなぐ7頂点の例では6本とも負です。[予想6.1と問6.2の結論](hamilton/README.md)と[14例を切り替える HTML](hamilton/interference.html)を参照してください。
4. **摂動の何次で差が出るか。** スピンの反転確率の3次係数から $h(t)$ が復元できます。基底エネルギーでは8頂点の例が6次、12頂点の木が8次で異なります。道を交換する構成では、任意の $n\ge11$ で初差が $\lceil n/2\rceil$ 次の対を作れます。[横磁場イジング模型と最小次数](ising/README.md)に証明と検算があります。

HTML は保存してブラウザで開くと操作できます。公開した記録は数学の内容と出典に限っています。

## 研究ごとの到達点

| 課題 | 到達点 | 根拠 |
| --- | --- | --- |
| 次元、$h(t)$、量子力学、摂動論、算術の接点 | 指標直交性と基底を得る二段階、符号の演算子表示、縮退のある例、長方形の混合差分が現れる条件 | [着想の経緯](ORIGINS.md)・[頂点を基底にした模型](h_supplement/quantum.pdf)・[横磁場模型](ising/spin.pdf) |
| Zaslavsky の問6.1・予想6.1 | 正だけ、負だけの追加例。固定した台グラフで独立等確率なら例外率は $2^{-a}$、両符号が高確率で出る必要十分条件はハミルトン閉路数の発散。三状態独立モデルでは主要指数も求めた | [日本語解説](hamilton/README.md)・[反例と頻度の証明](hamilton/frequency.pdf)・[偏った確率](hamilton/bias.pdf) |
| 完全グラフで全長の下位 $h$ 桁を読む | 十分大きな $n$ で、法1024では $2^{49}$ 通り。法 $2^{67}$ までの必要十分条件、次の桁での反例、一般の精度での情報量の一次係数 $\kappa=0.799015793058\ldots$ と一致確率の摂動表示 | [日本語の要約](residues/README.md)・[情報量の証明13頁](residues/joint_bits.pdf)・[有限の法の証明11頁](residues/finite_law.pdf) |
| 臨界値で一つの微分値から何が決まるか | 総長が既知ならどの階でも厳密値から全ての環の長さと本数が決まる。長さを均す操作で結べる組で差の絶対値に正の下限がある階数を分類し、絶対誤差1からの復元法も与える | [解説](hamilton/response.md)・[証明25頁](hamilton/response.pdf)・[階数を変える HTML](hamilton/20261229-critical-orders.html) |
| 同符号の確率から横磁場のエネルギーが分かるか | 二つの構成で確率の対数比と基底エネルギー差を積分で相互に復元。総長が既知なら臨界値での厳密なエネルギー一つから環の長さの個数を全て取り出せる | [解説](hamilton/chain.md)・[証明20頁](hamilton/chain.pdf)・[48頂点と114頂点を比較する HTML](hamilton/20261229-tour-ising.html) |
| 負辺を何本選ぶと初めて差が出るか | 任意の $r\ge1$ で、独立な公平符号では閉路の正負の本数が同じ分布を持ち、負辺 $r$ 本で初めて同符号の配置数に $4^r$ の差が出る。指定した模型の摂動係数の差は $(-1)^{r+1}r!4^r$。3正則二部グラフでも実現 | [長方形と摂動](hamilton/fixed.md)・[証明16頁](hamilton/fixed.pdf)・[グラフ生成](hamilton/fixed.py) |
| 反転確率の二つの点で初めて差が出る次数 | $p=0$ で $r$ 次、$p=1/2$ で $8q$ 次を任意の正整数 $r,q$ について独立に指定できる。固定本数の抽出では任意の次数までの補正と両符号の確率の判定式が得られる | [2点での差](hamilton/fixed.pdf#page=10)・[固定本数の極限](hamilton/fixed.pdf#page=14) |
| 道への置き換えで二元体の次元に補正が出る条件 | 最小の11頂点では27例。3頂点連結のまま補正を任意の正の整数にでき、摂動で最初に差が現れる次数を $6,10,14,\ldots$ から選べる | [6本の閉路を手で足す](hamilton/turn_relations.md)・[証明17頁](hamilton/turn_relations.pdf)・[分類表](hamilton/marked_paths.txt) |
| 予想6.1での同型類と切替同型類 | 各類を等確率に選んでも、正のハミルトン閉路の割合が $1/2$ に近づく必要十分条件は閉路数の発散。2因子数の上界、有限アーベル群への拡張と、三つの速さが出る例 | [三角柱で比べる](hamilton/orbit_signs.md)・[証明20頁](hamilton/orbit_signs.pdf)・[4頂点ブロックの環](hamilton/orbit_rings.txt) |
| 予想6.1の例外の個数 | 原文のリスト外で、全て正の最小例は5頂点、全て負は6頂点。三状態を一様に選ぶと、ハミルトン閉路が全て同符号になる条件付き確率は $2^n(2/3)^{\binom n2}$ に漸近。ネックレスに限ると $8(n-2)2^{-n}$ に漸近 | [漸近個数の証明](hamilton/enumeration.pdf)・[全符号の検算](hamilton/small_exceptions.txt)・[8頂点まで](hamilton/exceptions.txt) |
| 最小次数・頂点連結度と例外の形 | 一様三状態では次数3と4の間で、同じ3頂点につながる対から強制的に交互に通る区間に主項が変わる。任意の固定次数と固定した辺密度で境目を導出 | [証明と計数](hamilton/twins.pdf) |
| 存在する辺を一様に1本選んで負にする場合 | 閉路の存在を条件とした $p=c/n$ で、両符号の確率は $c\le1/2$ なら0に収束、$c>1/2$ なら正の下界が残る。最低エネルギーの一次係数からこの確率を復元できる | [辺ごとの確率と閉路数の分布](hamilton/clipped.md)・[証明](hamilton/clipped.pdf) |
| ハミルトン閉路が何本あり、負辺1本で何割変わるか | $c=np\to\infty$ なら $\log H=n(\log c-1+o(1))$ となり、負辺1本で負の割合は約 $2/c$。$c\ge17/2$ で両符号が出る条件と割合が半々になる条件を区別する | [解説](hamilton/growth.md)・[証明20頁](hamilton/growth.pdf) |
| ハミルトン閉路の存在だけに条件付ける場合 | $c=np\ge17/2$ なら高確率でハミルトン閉路の本数は指数的に多く、公平な独立符号で正の割合は指数的に $1/2$ に近づく。$c\to\infty$ では二元アフィン次元と辺数の比が1に近付き、各辺の反転確率が違っても同符号の確率を一つの積で近似できる | [十分条件17/2と閉路の本数](hamilton/half.md)・[証明16頁](hamilton/half.pdf)・[前稿の9](hamilton/nine.md)・[前稿の10](hamilton/ten.md)・[発散する平均次数](hamilton/conditioned.md) |
| 確率 $c/n$ で辺を追加する場合 | ハミルトン閉路を一本置き、符号を等確率で選ぶと両符号が高確率で出る条件は固定した $c>1/2$。境目でも閉路数は有限な分布に収束し、平均は発散する。別の選び方に移す重みは量子状態の平均戻り確率 | [10頁の証明](hamilton/sparse.pdf)・[有限例と確率区間](hamilton/sparse.txt) |
| 予想6.1と横磁場の摂動 | 平衡・反平衡の判定に必要な辺数が4か6となる条件。軽い配置を順に加えた空間の次元から、最初の分裂と最低二準位の差の次数を区別。$K_7$ では6次と9次 | [二つの基底の比較](hamilton/locality.md)・[証明](hamilton/locality.pdf) |
| 道の反転と長方形の観測 | 道への置換で生じる次元の補正は11頂点が最小。純度から少数側の閉路数を評価し、摂動3次までで混合差分を復元。頂点を区別しない場合も道の大きさが全て決まる | [四角形での計算](hamilton/path_lifts.md)・[証明](hamilton/path_lifts.pdf)・[復元の検査](hamilton/symmetric_fields.txt) |
| 任意の整数が現れるグラフと量子摂動 | $2q+3$ 頂点の3頂点連結グラフで、全ハミルトン閉路の和に法 $q$ の合同式が一つ残る。任意の有限アーベル群を接合で実現し、$r$ 準位でのエネルギー差の初出次数を最大公約数で決定 | [日本語](hamilton/tour_groups.md)・[証明と構成図](hamilton/tour_groups.pdf)・[分数での係数](hamilton/tour_energy.txt) |
| ハミルトン閉路の差の次元 | 一様な順に辺を加えると、高確率で最小次数2に達して以降の全時刻で $a=m-n-b$。$b$ は次数2の頂点数。存在だけを条件にした場合のポアソン極限と頂点切替1個による確率補正も証明 | [日本語](hamilton/affine.md)・[証明19頁](hamilton/affine.pdf) |
| 五角形の符号から短い閉路を復元 | 非二部で、非隣接の全対に3個以上の共通隣人がある場合（$n\ge5$）、または非二部で $\delta\ge\lfloor n/2\rfloor$（$n\ge10$）なら、三角形は五角形3個、四角形は2個か4個。最小個数が振幅の初出次数に等しい | [日本語](hamilton/pentagons.md)・[証明と摂動係数](hamilton/pentagons.pdf) |
| 問6.1と問6.2の最小次数 | 平衡・反平衡を除くと、ハミルトン閉路単独で $n\ge4$、長さ5〜$n$ で十分大きい $n$ に対し鋭い保証値は $\lfloor n/2\rfloor+1$。長さ4だけでは $\lfloor(2n-2)/3\rfloor+1$ | [長さ $n$ の証明](hamilton/flux_dense.md)・[複数の長さ](hamilton/dirac.md)・[873,106個の検算](hamilton/dirac.txt) |
| 同じ論文の問6.2 | 平衡・反平衡を除く版で差の空間による判定、鋭い最小次数 $\lfloor3n/4\rfloor$、完全多部グラフと二つの完全グラフを結んだ場合の分類 | [証明](hamilton/hosts.pdf)・[少ない符号の本数](hamilton/minority.pdf) |
| 正負を量子干渉で測る | 正負の本数から戻り確率を求め、全体位相を除く状態識別と区別。横磁場で例外の間の差が出る次数も計算 | [日本語16頁](hamilton/interference.pdf)・[横磁場](hamilton/field.pdf)・[状態の識別](hamilton/copies.pdf) |
| $K_{4,n}$ のベクトルと凸包 | 3成分の式、凸包を生成する有限集合、正規化極限と頂点数の一次項 | [総覧の第1〜6.21節](atlas/output/pdf/ncv.pdf) |
| $M_{12},M_{13}$ | 最大多重度は5、4。14〜16頂点では下界を掲載 | [証拠となる負辺集合](atlas/results/witnesses.json)・[列挙と監査](atlas/README.md) |
| $K_n$ の最大多重度 $M_n$ | $L=\log_2 n$ として $\log_2 M_n\ge(1/11-o(1))n^2/L$。上界も得たが $\log M_n$ の上下には対数因子の差が残る | [要約](atlas/output/pdf/summary.pdf)・[証明](atlas/output/pdf/ncv.pdf) |
| 20次の閉路数と量子力学の違い | $K_{512\cdot4^k}$ で長さ3〜20の負閉路数が同じ二配置。19次以下の全不変多項式が一致し、基底エネルギーは20次で初めて異なる | [具体的な置換と日本語解説](ising/higher.md)・[20頁の証明](ising/nineteen.pdf) |
| 負閉路数が一致する類への追加の不変量 | 8〜13頂点の全506,116対で、行列のべきから作る整数一つで分離。13頂点には11次以下の全不変量でも残る32対がある | [次数の証明](ising/degree.pdf)・[比較表](ising/separation.txt) |
| 大きな完全グラフでの限界 | 全長一致かつ初めて区別できる不変多項式の次数が $\lceil n/2\rceil$ の対。合流した二閉路の摂動係数の一般式 | [構成と証明](ising/tails.pdf)・[整数と有理数の検算](ising/tails.txt) |
| Schaefer–Zaslavsky 第5.5節の比 | 完全二部グラフは一方を固定して2〜4行で1へ、5行以上で0へ。完全グラフでの全長の比は未解決 | [比とグラフの選び方](atlas/README.md)・[原論文第5.5節](https://dlib.si/stream/URN%3ANBN%3ASI%3ADOC-FLBNZGZF/1722aafb-6ba1-4807-8df6-8c905b4c01c4/PDF#page=14) |

[Zaslavsky の原文第6節](https://people.math.binghamton.edu/zaslav/Tpapers/npc.pdf#page=13)は「ほとんど」の確率測度を指定していません。リストにない例外があることと、リストに挙がる非平衡ネックレスにも両符号の例があることを[日本語解説の第7節](hamilton/README.md)で分けて説明しました。

## 長方形を使うと何が測れるか

$q=2^m$ として、アフィン標構の列だけに異なる重複度を持たせると、完全二部グラフ $K_{q+1,\,q+\binom{m+2}{2}}$ 上に同じ負閉路数ベクトルを持つ $2^{q-m-1}$ 個の切替同型類が得られます。[先行の補論の固定版](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/18e4d3054753b46b3ded08ec02aa552105022a9d/research/fiber-rectangle/v18/six-cycles/NCV_rectangles_and_six_cycles.tex)も参照してください。

次に、原点を一つ複製した別の代表を取り、同じ側を正辺で埋めます。混合差分が1のアフィン二平面を、原点を含むものは二重に数え、その和を $D$ とします。基準値を引いた差は

$$
\Delta b_6=-6qD,\quad \Delta\sum_t t^2 h(t)=-3qD,\quad
\Delta e_6=-63qD .
$$

第3項は横磁場イジング模型の基底エネルギーです。[長方形の別冊](atlas/output/pdf/afrt.pdf)に算術と相殺の議論を、[摂動係数の補論](ising/spin.pdf)に三つの差の関係を収録しました。完全二部グラフから完全グラフへ同じ下界を移す際には、どの代表に正辺を足すかが効きます。

[局所観測からの復元](ising/readout.pdf)では、零列と欠けた正辺を調整し、131頂点で7次以下の不変多項式を全て一致させて8次で区別しました。続く[三階差分と量子の係数](ising/higher.md)では、元の全正補完で $h(t)$ の一致から14次まで、辺の度数表を頂点ごとに残すと18次までの全不変多項式の一致が従います。257頂点の例では、三次元部分空間と長方形の重みを組み合わせ、19次での差を厳密に相殺しました。

[二つの負の長方形を同時に数える](hamilton/exchange_pairs.md)と、負閉路数が全て $(88,672,2512)$ で一致する $K_{4,8}$ の二例が340組と356組に分かれます。二次摂動係数の差は $8/105$ です。四行の二つの部分族では、観測値の種類数を切替同型類数で割った比が、この係数を加えると0から1へ変わる場合と、0のままの場合の両方があります。[証明13頁](hamilton/exchange_pairs.pdf#page=13)で対象となる族を指定しました。

[完全マッチングの基底と一つのエネルギー展開](hamilton/packing_spectrum.md)では、互いに頂点を共有しない負の偶閉路の組を、長さの組ごとに復元します。$K_{2m}$ と $K_{m,m}$ で分割数を $p(m)$ とすると、適切な単一閉路交換の和に対し、一次から $p(m)-1$ 次までの摂動係数で足ります。[予想6.1への応用](hamilton/packing_spectrum.pdf#page=10)では、ハミルトン閉路の符号平均と、その閉路に含まれる完全マッチングごとの局所的なばらつきを一次・二次で読みます。

## 比の問題と今回の限界

$V$ を異なるベクトル数、$I$ を切替同型類数、$p$ を同じベクトルの相手がいる類の割合とすると、$p/2\le1-V/I\le p$ です。最大多重度が大きくても、重複が珍しければ比は1に近付きます。同じ次元でもグラフの選び方で比は変わります。完全グラフという一つの列を固定した後に必要なのは、典型的な類に相手がいる確率を評価することです。特別な対が一つ作れること、観測を追加すると分離できることだけではその確率は決まりません。

旧稿からの各テーマ、既に試した探索、成立しなかった強い主張、追加の検算は[総覧の索引](atlas/README.md)と[別冊の第3頁](atlas/output/pdf/afrt.pdf#page=3)にあります。未査読であること、再検査した範囲、過去の全数計算に依拠した範囲を[再現手順](REPRODUCE.md)に記しました。
