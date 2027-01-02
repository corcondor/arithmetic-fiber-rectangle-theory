# 有限粒子数補正に現れる奇数ゼータ値

[第III部](../soliton.pdf) の補遺　｜　[英文証明 9頁](correction.pdf)　｜　[TeX](correction.tex)　｜　[比較図](correction.pdf#page=8)　｜　[経路和](finite_dp.txt)　｜　[母関数の検算](cumulants.txt)

[反復 Lie 括弧の完全相殺が強制する二進語](hamming/words/README.md)（2027年1月2日）　[日本語稿・17頁](hamming/words/Bit_windows.pdf) ｜ [二進展開と検算表](hamming/words/windows.txt) ｜ [再現](hamming/words/reproduce.py)。柴原勇太の情報理論的着想から、平方根と一次変分が指定する最初の不一致桁を求めた。元の二枝では任意の連続2026指数（開始指数9以上）の4052臨界点中、少なくとも4051点が非零。正規性と全次数非消滅は未証明。

[反復 Lie 括弧の二進臨界点と奇素数による非消滅判定](hamming/escape/README.md)（2027年1月2日）　[日本語稿・13頁](hamming/escape/Critical_words.pdf) ｜ [検算の一括実行](hamming/escape/reproduce.py)。柴原勇太の提案に基づき、二つの基準語を一つの二進平方根から求めた。指数9以降の任意の連続32指数にある64臨界点のうち少なくとも63点を、固定した13素数で検出する。全点の有限被覆には平方根に出現するビット列の種類数に制約が必要となる。

[ハミング距離と反復 Lie 括弧の相殺を決めるビット](hamming/bits/README.md)（2027年1月2日）　[日本語稿・15頁](hamming/bits/Hamming_bits.pdf) ｜ [補遺・8頁](hamming/bits/rows.pdf) ｜ [桁の構成](hamming/bits/first_bit.py)。柴原勇太の情報理論による着眼から、隣接する二桁の交換で最低付値の二項の位置を保ちながら、規格化した和の付値の差を任意に指定できることを示した。第7の符号反転も二経路で検算した。全次数非消滅は未解決。

2026年12月30日。柴原勇太の第III部に基づく、AI と共同で検討した未査読の研究記録。以下の証明は第III部の閉路差と反転経路和を出発点にする。Lean 未形式化。数値は理想模型の計算で、実験の測定値は含まない。

[長方形と反復括弧、等重みへの特殊化](rectangleperiods/README.md)（2027年1月1日）　[日本語改訂稿・17頁](rectangleperiods/NCV_rectangles_and_periods_ja.pdf) ｜ [全深さで有効な重みの範囲](rectangleperiods/specialization/region.md) ｜ [行数と二進付値](rectangleperiods/rows/carry.md) ｜ [復元時の相殺](rectangleperiods/specialization/return.md)。深さ2〜16では異なる全奇数対で非零。固定した $(3,5)$ の全次数非消滅は未解決。

[良い素数の表を 15,000 まで　双子素数と法 6 の偏り](goodprimes/README.md)（2027 年 1 月 2 日）　[$U_p$ だけの条件付き定理](goodprimes/moments.md) ｜ [グラフ・物理・算術による言語化](goodprimes/meaning.md) ｜ [表](goodprimes/primes.txt)。全 1,752 素数で $U_p$、$W_p$ を求め、良い素数は 228 個（13.0%）。両端が良い双子素数は 15,000 以下で 5 組、15,001〜30,000 で 2 組。計算前に分けた区間で、良い素数の割合が $p\bmod6$ で異なることを確かめた（両側 $p=0.004$）。$U_p=\varnothing$ の素数の無限性に十分な三つ・二つのモーメント条件を証明した。

[二つの共鳴と有限時刻の極](forcing/README.md)（2027 年 1 月 2 日）　[日本語稿](forcing/Force.pdf) ｜ [極の分類](forcing/scale.md) ｜ [留数の復元](forcing/recovery.md) ｜ [全素数の上限](forcing/bound.md)。二つの二次式で極を分類し、$p\ge13$ の整数上限を旧稿から計 $3\lfloor p/6\rfloor$ 段下げる。前稿と合わせ $13\le p\le257$ の 50 素数で主枝の次数を決定した。

[留数で選ぶ微分方程式の枝](orbittrace/README.md)（2027 年 1 月 2 日）　[日本語稿](orbittrace/Orbit.pdf) ｜ [最初の非零差の上限](orbittrace/height.md) ｜ [有限の極](orbittrace/finite.md) ｜ [ガロア群](orbittrace/groups.md)。無限遠にある各枝の寄与から従来の整数上限を $\lfloor p/6\rfloor$ 段下げる。24 素数で主枝の次数を分類し、22 例で対称群を決定した。

[一つの括弧から相殺の中身を復元する](twoheights/README.md)（2027 年 1 月 2 日）　[日本語稿 20 頁](twoheights/Heights.pdf) ｜ [全奇数対の二係数定理](twoheights/proof.md) ｜ [二進の桁](twoheights/unconditional.md) ｜ [混合モーメントの復元](twoheights/decode.md)。16 行の例は、元の値が零と分かっていれば、20 行の追加一回で 477453312 を復元できる。

[等重みのまま混合モーメントを読む](onebracket/README.md)（2027 年 1 月 2 日）　[日本語稿 16 頁](onebracket/Track.pdf) ｜ [16 行の復元式](onebracket/readout.md) ｜ [整数零点の上界](onebracket/zeros.md)。位置を一つ動かした値 477453312 を等重みの三つの括弧から再現する。$(3,5)$ では深さ $r\ge4$ の語に任意の異なる $r-1$ 個の奇数生成元を一つずつ追加すると、少なくとも一つは非零。最初の一つを指定する予想は未解決。

[一本の弦と整数の分母](chord/README.md)　[日本語稿 23 頁](chord/Chord.pdf) ｜ [加算後の一桁 19 頁](chord/Binary.pdf) ｜ [切断順の Smith 標準形](chord/smith.md)。特異点を避ける二文字での多重ゼータ値、$\zeta(5,3)$ の有理定数、二進の一桁に残る深さを扱う。

[等重みで深さを九つ上げる](raising/README.md)　[日本語稿 20 頁](raising/Raising.pdf) ｜ [奇数添字の全データとの比較](raising/uneven.md)。行数 $h$ と補正次数 $r$ を動かすモチーフ版の独立性。指定した一語の非消滅も周期写像の単射性も仮定しない。

[経路を閉じる費用](pathlength/README.md)　[日本語稿 20 頁](pathlength/Paths.pdf) ｜ [曲線上の最小経路長](pathlength/theorem.md) ｜ [負閉路からの移行](pathlength/transfer.md)。通常点での開いた経路と閉路による復元。数値としての最小性・代数的独立性は OpenAI の二原稿の指定した結果 O、D を仮定する。

[反復括弧の相殺と二つの二進尺度](bitcurve/README.md)（2027年1月2日）　[日本語論文・13頁](bitcurve/Scales.pdf) ｜ [有限検査の証明](bitcurve/certificate.md) ｜ [部分空間定理による帰結](bitcurve/subspace.md)。$(3,5)$ の桁交換族で二つの零点があれば、指数差は少なくとも 8,212。偶数側は指数 8,192、奇数側は 4,096 まで、指定した乗数の範囲で非消滅。全深さは未解決。

[等重みで残る反復括弧の符号](resonance/README.md)（2027年1月2日）　[日本語論文・16頁](resonance/Signs.pdf) ｜ [対数の条件](resonance/logarithmic.md) ｜ [有限範囲の検算](resonance/finite.md)。相異なる奇数 $a,b\ge3$ について $m\le1024$ または $m\le2a+1$ で非消滅。深さごとに可能性の残る順序対は $O(m\log m)$ 個以下。固定対 $(3,5)$ の全深さは未解決。

[等重みの非消滅と復元](weightflow/README.md)（2027年1月2日）　[日本語稿・20頁](weightflow/RecoveryMap.pdf) ｜ [末尾の重み](weightflow/terminal.md) ｜ [外側の重み](weightflow/localized.md) ｜ [一閉路](weightflow/onepath.md) ｜ [全順序対](weightflow/dual.md)。$b-a\ge12m$ の非消滅と、$m\ge512$ で例外となる倍数を明記した $a-1\ge4m/\log m$ の判定。分岐点を動かして周期から任意の素数べきで格子を復元する。$(3,5)$ の全深さ非消滅は未解決。

[閉路と量子交換の検出次数](crossings/README.md)（2027年1月2日）　[日本語稿・16頁](crossings/Sectors.pdf) ｜ [OpenAI の原稿と周辺文献](crossings/sources.md) ｜ [計算例](crossings/observations.html)。対状態の周辺分布、ハミルトン閉路の符号、$T$ 結合と中心化交換の三倍則、時間を二つ使った閉路数の合同式を扱う。

[下位桁の情報量と付値の局所極限](carrylaw/README.md)（2027年1月1日）　[日本語稿・15頁](carrylaw/Digits.pdf) ｜ [一点の頻度](carrylaw/local.md) ｜ [条件付き予測](carrylaw/entropy.md) ｜ [全数集計](carrylaw/census.txt)。元の整数の付値が $3(m-1)$ となる深さは $X$ 以下に漸近的に $X/\sqrt{\pi\log_2 X}$ 個ある。下位半分の桁から得られるずれの情報は極限で 0.5 ビット。長い相殺の例外数を同じ桁数で $O_\epsilon(X^{1/13+\epsilon})$ に抑えた。全次数非消滅は未解決。

[単一反復括弧の二進付値と相殺の分布](binaryresidue/README.md)（2027年1月1日）　[日本語稿](binaryresidue/Residues.pdf) ｜ [長い相殺の個数](binaryresidue/near.md) ｜ [指定桁の表](binaryresidue/packet.md) ｜ [付値差の分布](binaryresidue/law.md)。整数加算後の二進付値が二項係数の予測と一致する深さの自然密度は約95.1283%。長い相殺が残る深さを数える指数は、従来と同じ明示的な桁数なら $8/45$、閾値の定数を調整すれば任意の $\epsilon>0$ に対し $1/13+\epsilon$ とした。個々の整数零点の排除は未解決。

[ハミング符号と反復括弧の繰上がり](hamming/syndromes/README.md)（2027年1月1日）　[日本語稿・10頁](hamming/syndromes/Syndromes_JA.pdf) ｜ [引用論文・原典](hamming/syndromes/sources.md) ｜ [検算コード](hamming/syndromes/verify.py)。柴原勇太の情報理論による着眼から、各項の高次検査と整数加算後の非消滅を区別した。続編では[全深さでの最小項付値](hamming/syndromes/branch.md)、[繰上がりが伝播する符号語の構成](hamming/syndromes/transfer.md)、[和の指定桁の公式と検出に必要な桁数](hamming/syndromes/window.md)を扱う。全次数の予想は未解決。

[前稿の再検証](hamming/syndromes/review.md) ｜ [固定留数と指定桁の短縮](hamming/syndromes/sharp.md) ｜ [相殺が長引く二種類の深さ](hamming/syndromes/disks.md) ｜ [完全相殺の有限判定](hamming/syndromes/height.md)。全ての深さで $q$ 桁を高々 $8q+23$ 個のずらした二項係数から求める。二進円板による停止桁の上界には例外が残る。

[単一反復括弧の偶奇分解と検出次数](parityflow/README.md)（2027年1月1日、[日本語稿](parityflow/Even.pdf)）。等重み、同じ括弧での最初の検出次数は、奇数 $m\ge3$ で $5m-1$ 以下、偶数 $m\ge6$ で $5m-2\nu_2(m)$ 以下。深さが4の倍数のとき、係数の二進付値を考慮した法2での級数を決定した。左端 $4m+2$ が常に最初かどうかは未解決。

[正の相関が単一反復括弧を検出する次数](rankflow/README.md)（2027年1月1日、[日本語18頁](rankflow/Selection.pdf)）。可変列一対の正測度を一つ固定し、三つのモーメントで $L_m$ を取り出した。等重みの内部位置の経験母関数では、同じ括弧を検出する最初の次数が $m\ge3$ で $4m+2$ 以上 $6m-2-2\nu_2(m)$ 以下となる。常に左端で検出されるかは未解決。[混合モーメント稿の旧補題を訂正](momenttransfer/README.md)。

[正の三角形相関から反復括弧をどう取り出すか](squareprobe/README.md)（2027年1月1日、[日本語26頁](squareprobe/Positive.pdf)）。可変列一対の二つの測度を比べ、標準模型の分裂係数の差を有限サイズで復元した。測度差は十分大きなサイズで正になり、指定した射影には多項式の定数項だけが残る。補集合を使うと空でないマッチングの正の重み付き和で $L_m$ を読める。射影後には全深さで両符号が現れ、単一反復括弧の全次数非消滅は未解決である。[5進の近似条件を満たす整数対の別稿](subpower/README.md)も収録。

[反復括弧の深さと重みを結ぶ二つの式](adjacent/README.md)（2027年1月1日）。柴原勇太の提案に沿って挿入の補正項を導き、二段の式と反射対称性を保つ比較の必要十分条件を示した。任意の $n\ge1$ で $L_{7n-1},L_{7n+1}$ の7進付値の小さい方は $n$。中央の全次数非消滅は未解決。[日本語9頁](adjacent/Neighbors.pdf) ｜ [比較の限界と証明](adjacent/repair.md)

[等重みの二重根と反復括弧の非消滅](equalmark/README.md)（2027年1月1日）。柴原勇太が提案した二進・7進と一次変分の併用から、残る候補で49ステップの多項式漸化式を導いた。二つの孤立候補で三重以上の根を排除し、三進で等重みの非消滅を示す無限族を広げた。二重根の全深さでの排除は未解決。[白黒9頁](equalmark/Equal_weight.pdf)と検算を収録。

[ハミング距離とモチーフ版の混合モーメント](momenttransfer/README.md)（2027年1月1日）。柴原勇太の情報理論による着想から、$4m+2$ 行を $2m+2,2,\ldots,2$ に分けると元の $G_m$ が全深さで検出する正の混合モーメントを得た。一つの重みの既約分母が偶数の場合にも全深さで非零となる。射影は正値性を保たず、等重みの非消滅予想は未解決。白黒の論文15頁と検算を収録。

[負三角形の同時分布と単一反復括弧](hamming/README.md)（2027年1月1日）では、**柴原勇太の情報理論に基づく着想**から、電荷をハミング距離で捉え、三角形の辺共有によって14行での観測を7体から13体まで広げました。極小の観測を全頂点が奇数次数の森に分類し、星による電荷の復元と複数の列対に対する分裂係数の符号を示しました。元の $L_m$ は二進表示の 1 が12個以下なら非零です。[桁和の証明](hamming/fold/README.md) ｜ [二進](hamming/dyadic.md)・[三進](hamming/rays.md) の零点の分離 ｜ [白黒論文・14頁](hamming/Odd_forests_and_brackets.pdf)。全次数の非消滅は未証明です。

[三次式の接触次数と単一反復括弧の7進根](curvaturejets/README.md) では、任意の整数零点が存在すれば[異なる14素数で第1差が消え、少なくとも1素数で第4差まで消える](curvaturejets/anchors.md)ことを示しました。また[任意の固定倍率 $k$](curvaturejets/rays.md) で $L_{7^hk}L_{7^hk-1}=0$ となる正整数 $h$ は有限個です。二系列の完全相殺と二つの7進根の非負整数性は排除できていません。[英文研究ノート 35頁](curvaturejets/Cubic_contacts_and_seven.pdf)

[ゼータ値を含む一次変分と単一反復括弧の7進根](zetabridge/README.md) では、$\zeta(3),\zeta(5)$ の係数列から全ての $m$ で $L_m(t)$ を復元し、二根での厳密な付値公式と結びました。$7\mid m$ または $49\mid m+1$ の内部の8種類の部分系列で、任意の深さ $h\ge4$ に対する[非零項の一様な個数下限](zetabridge/branching.md)を示しました。二系列全体の非消滅と二根の非負整数性の排除は未解決です。[英文研究ノート 33 頁](zetabridge/Zeta_variation_and_seven.pdf)

[単一反復括弧の複素作用と符号変化](oscillation/README.md) では、無限に多くの区間 $[N,2N]$ で、公差 $d\le\gamma N^{2/3}$ の全剰余類に同時に $\gg N^{1/3}$ 回の符号変化があることを示しました。複素経路上の分枝を指定し、算術条件、局所補正の楕円周期、補間の変分に出るゼータ値を調べました。大域的な主要項の決定と全正整数での非消滅は未解決です。[前稿 12 頁](oscillation/Bracket_sign_intervals.pdf) ｜ [検証と拡張 39 頁](oscillation/Actions_and_sign_changes.pdf)

[元の作用素の一次依存性と局所加法群](kernel/affine.md) では、$11\nmid m$ の全ての正整数で共鳴多項式の二次までに非零項があることを示しました。[双対積の微分](kernel/pairnew/README.md) と [超越的な形式解の構成](kernel/parama/README.md) を収録しています。元の $G_m$ の全次数非消滅は未証明です。

[正整数での共鳴方程式](kernel/formal.md)では、$11\mid m+1$ で付値の20層ごとに整数零点を高々33個に抑え、[8種類の層で非消滅](kernel/eleven/README.md)を示しました。[双対性と微分ガロア群](kernel/galois/README.md)、[曲率の第2差](kernel/symbolp/README.md)も収録しています。元の $G_m$ の全次数非消滅は未証明です。

[二系列と二つの7進根](kernel/residual.md)では、$7\mid m$ または $49\mid m+1$ の全ての深さで核の傾きの付値を $\nu_7((m-1)!)$ 以上に強め、[一次変分の根](kernel/frequency/README.md)と結びました。[任意の反復側の双対性](kernel/dual/README.md)と[共鳴方程式の代数解の分類](kernel/dual/resonance.md)も収録しています。元の一語の全次数非消滅は未証明です。

[反復 Ihara 括弧の核と一次変分](kernel/README.md)では、通常の核の最小関係式、全ての後続評価が消える条件、内側の重みを動かす判定を与えます。$m\ge5$ で $H_m=\{E,G_{m-4}\}$ 単独は非消滅。元の $G_m$ は二系列を除き、全正整数で零点は高々二つです。[証明](kernel/slopes/README.md) ｜ [判定コード](kernel/classify.py)

続編の [二次補正と二重ゼータ値](second/README.md) では $1/N^2$ まで進めた。10行で $-64\zeta(5,3)$ が現れる。[英文証明](second/second.pdf) ｜ [数表](second/checks.txt)

[三次補正と三重ゼータ値](third/README.md) では四粒子相関を調べ、14行でモチーフ版の深さ3の成分を検出した。[一般の次数と深さ](third/third.pdf#page=2) ｜ [数表](third/ranks.txt)

[全次数の非消滅と最小行数](fourth/README.md) では $4r+2$ 行と、$r\ge4$ での $4r$ 行を扱う。四次では16行で重み12の例外元が効く。[英文証明](fourth/fourth.pdf) ｜ [256次までの検算](fourth/intervals.txt)

[全次数に共通の非消滅証明](fifth/README.md) では、二つのリー元を足した一つの式を全次数に適用。元の反復括弧の非消滅も $10^{100}$ 次までと、2進付値が分かる無限系列で証明した。[英文証明](fifth/fifth.pdf)

[反復括弧の素数判定と付値](sixth/README.md) では元の一語だけで $10^{135}$ 次まで確認し、2進付値の五区間と3進の繰り上がり公式を証明した。[英文研究稿](sixth/sixth.pdf) ｜ [素数の集計](sixth/stats.txt)

[剰余類のモーメントと素数べきに沿う極限](seventh/README.md) では元の一語で $10^{180}$ 次まで証明。全素数で同じ指数列を使える収束定理と、11進で全列の収束が破れる例を得た。元の五つのモーメントの極限は未証明。[英文研究稿](seventh/seventh.pdf) ｜ [667素数の集計](seventh/moments.txt)

[良い素数と双子素数のモーメント](eighth/README.md) では元の一語で $10^{420}$ 次まで非消滅を証明。1万以下で良い素数は151個、両端が良い双子素数は3組。無限性については十分条件を得た。[1,227素数の集計](eighth/count.txt) ｜ [13進の公式](eighth/thirteen.md) ｜ [七つのモーメント](eighth/joint.md)

[反復括弧と楕円曲線、イジング平均場](ninth/README.md) では $L_3=1728$ と虚数乗法の現れる条件を調べ、モーメントの三次式を自己無撞着方程式で実現しました。[図解ゼミ 10頁](ninth/square.pdf) ｜ [13スピンの四次項と負6閉路の差48](ninth/signed.md)

[有限個のスピンで三次式を読む](levels/README.md)では、磁化の隣接確率が等しくなる格子を分類しました。四次の極限分布、1モードの振動子、原点の成分を消すのに必要な最小エネルギーを[英文証明22頁](levels/finite_levels.pdf)にまとめました。

[なぜ反復括弧の係数は 1728 になるのか](tenth/README.md) では三点の楕円曲線の $j$ 不変量を $J(x)$ として、元の格子と規格化で $L_3=J''(0)/6=J(0)=1728$ を導きました。[図解と証明 6頁](tenth/cm.pdf) ｜ [逆定理と有限格子での評価](tenth/bridge.md)

[左右の楕円曲線と元の反復括弧の非消滅](eleventh/README.md) では三次の差 $-6912$ を説明し、一般の $L_r$ をレベル 2 の正則形式のテイラー係数で表しました。$r\le10^{581}$ の非消滅と、非零の添字の自然密度が 1 であることを示しました。[図解 7 頁](eleventh/pair.pdf) ｜ [11 進補間](eleventh/layers.md)

[11 進の根は整数になれるか](twelfth/README.md) では全添字 $r\le10^{740}$ と、任意の $h\ge1$、$1\le c\le10^{56}$ に対する $r=c11^h,c11^h-1$ の非消滅を証明。11、13、17 進で零点数を $O(\sqrt{X\log(2X)})$ に抑えた。非負整数根の排除と全次数の証明は未解決。[図解 7 頁](twelfth/layers.pdf) ｜ [一様排除](twelfth/cofactor.md)

[四つの係数差は同時に消えるか](thirteenth/README.md) では $(p,r)=(5,3),(7,1)$ で全差が消えることを証明し、零点に必要な 24 個の素数をすべて 32000 超に強めた。素因子を制限した任意の大きさの $c$ を排除。11 進根の非整数性と全次数の非消滅は未解決。[図解 7 頁](thirteenth/proof.pdf) ｜ [モジュラー形式](thirteenth/trace.md)

[二つの係数差と素数 41](fourteenth/README.md) では二差の同時消滅を $p^2\mid L_{2p+r}$ に帰着し、3 行を 10 万まで検証した。41 と虚二次体の関係を調べ、19 進の全層を加えて零点数の上界の指数を $3/7$ に改善した。全素数での排除、11 進根の非整数性、全次数非消滅は未証明。[図解 8 頁](fourteenth/notes.pdf)

[微分方程式から素数 41 へ](fifteenth/README.md) では三次の括弧と類群の交代和を法 41 のノルムで結んだ。惰性素数で二つのフロベニウス差の一次独立性を証明し、元の二差の同時消滅を 20 万まで排除した。11 進根を 768 桁まで求めた。全素数での排除、根の非整数性、全次数非消滅は未証明。[図解 11 頁](fifteenth/notes.pdf)

[全次数のノルムと素数 41](sixteenth/README.md) では微分方程式から任意の添字の行列式を構成し、法 41 と 41 進体上のノルムを分類した。三次の二次体を固定したときの四次以降の不可能性を証明した。元の整数評価の全次数非消滅は未証明。[図解 8 頁](sixteenth/notes.pdf)

[固有値 1 と整数零点](seventeenth/README.md) では元の反復括弧で $10^{1153}$ まで非消滅を証明し、零点数の上界の指数を $3/7$ から $1/3$ に下げた。全次数で支配的な固有値を一つ分離した。固有値 1 の完全な排除は未解決。

[長方形から閉路差、トンネル分裂、楕円曲線と曲率へ](eighteenth/README.md) では、二系の交点の間隔から反復括弧の評価を取り出し、非消滅を極の次数の問題に移した。格子関数の代数次数は全ての深さで $2^r$。元の一つの係数の全次数非消滅は未解決。[図解ゼミ 16 頁](eighteenth/notes.pdf) ｜ [8192 配置の検証](eighteenth/direct.md)

[13 スピンを越えて、偶数と奇数の両方へ](sizes/README.md) では、全ての整数サイズ $n\ge12$ で負六角形の差 48 と分裂係数の順序を保つ 4 行の族を構成。12〜29 スピンで最低二準位、10 行・523 スピンで経路和を検算しました。[比較図 5 頁](sizes/notes.pdf)

[有限サイズでのトンネル分裂の符号交替](alternation/README.md)では、各列型を指定した積ごとに一度ずつ用い、共通の定数列を足す族で、全偶数行・全許容列数の符号を計算機援用で証明しました。12 行と 14 行をともに 8207 スピンまで比較し、二重括弧の母関数を楕円曲線の $j$ 不変量で表しました。[図解 8 頁](alternation/notes.pdf)

[共通列と複数コピーの符号交替](background/README.md)では行和を保つ任意の共通列に拡張し、制約を外した場合の 15 スピン反例を示しました。[16 行・32,785 スピン](background/number16.md)、[深さ 3 以上の多重ゼータ値と楕円曲線](background/tower.md)、[元の反復括弧の 5 進非消滅](background/rays.md)も扱います。

[二つの CM 点と理想気体](cm_modes/README.md)では、41 のフーリエ係数と 31 の対を調べる。正の振動子数を作って元の反復括弧を熱平均と素数べきから読み取る。観測差の増加率を二つの楕円点で決定し、72 歩と 41 歩の比較をランダムウォークと分枝過程で説明した。[証明 87 頁](cm_modes/cm_modes.pdf)

[素数 41 と位数 1728](contacts/README.md)では、時間方程式の極をすべて区別し、終結式の最初の項を求めました。判別式の平方類が虚二次体の類数を法 4 で検出する場合も決定しています。[英文証明](contacts/contacts.pdf) ｜ [8 素数での照合](contacts/confirm.txt)

[曲線の点数とヤコビアン](jacobian/README.md)では、分裂係数の 209 個の余りからゼータ関数の分子を法 41 で復元し、41 ランク、拡大体での因子、因子類を割れる最小次数を求めました。[英文証明](jacobian/jacobian.pdf) ｜ [入力と出力](jacobian/pencil.txt)

[トンネル分裂と 41 個の余り](sections/README.md)では、規格化した反復括弧の素数べきでの周期を求めました。留数 54 次元と正則微分 78 次元が固有値 16 で結び付きます。[英文証明](sections/sections.pdf) ｜ [直接計算](sections/direct.txt)

[四つの楕円曲線と反復括弧](marked/README.md)では、ヘッケ作用素と 8 閉路から一つのアダマール行列を得ました。四つの素数集合で 41 進の極限分布が一致し、位数 4 の部分群の像を指定すると分布が二つに分かれます。[英文証明](marked/marked.pdf) ｜ [法 41 の三桁までの独立計算](marked/direct.txt)

[三つの CM 作用](trace41/README.md)では、共役な極の二つの係数を同じ作用から復元し、有理 CM 値を使って素数を分類しました。[英文証明](trace41/trace41.pdf) ｜ [二状態の確率](trace41/spin.txt)

[六つの極と 41](branches/README.md)では、共役な極から第 XVI 稿の行列を復元し、同じ軌道について 247 次と 353 次の対称群を得ました。[英文証明](branches/branches.pdf) ｜ [有理 CM 値による分類](branches/cm_pairs.txt)

[超特異曲線と区間定理](cusp/README.md)では、各素数での三つの例外候補から、任意の区間での $L_m=0$ の個数を対数の九乗と二重対数の積で押さえました。[英文証明](cusp/cusp.pdf) ｜ [小さい素数の判定表](cusp/small.txt)

[三乗写像と 41](cube/README.md)では、種数 3 の曲線の三軌道と四次の位相測定を結び、虚二次体が積分解に必要な理由を示しました。[英文証明](cube/cube.pdf) ｜ [全軌道](cube/orbits.txt)

[反復括弧と桁和](fluctuations/README.md)では、5 進付値の二変量正規極限とブラウン運動、行列式の極限分散、部分分数の補正を計算しました。[英文証明](fluctuations/fluctuations.pdf) ｜ [部分分数](fluctuations/residues.txt)

[元の括弧の零点数と三次式](ternary/README.md)では $Z(X)\ll_\varepsilon X^{1/31+\varepsilon}$ を導き、さらに下極限について三つの極を使って評価しました。[英文証明](ternary/ternary.pdf) ｜ [階数の計算](ternary/rank.txt)

[素数 37 と 79 で変わる極限](rational/README.md)では、補助ハミルトニアンの運動が有限体上で有理関数になる素数を分類し、偶数と奇数の極限が分かれる条件を調べました。[英文証明](rational/trajectory.pdf) ｜ [付値](rational/limits.txt) ｜ [79 進根](rational/exceptions.txt)

[元の反復括弧の零点の密度](density/README.md)では、どの位置から区間を取っても、区間長を大きくすると零点の割合が一様にゼロに近づくことを証明した。$121\nmid n(n+1)$ なら零点は正整数全体で高々10個。[英文証明](density/density.pdf) ｜ [二つの周期](density/jets.txt) ｜ [10個の候補の内訳](density/layers.txt)

[各次数で深さの上限に届く偶数行の範囲](support/README.md) では $h\ge4r$ の全偶数を調べた。$(r,h)=(2,8),(3,12)$ の2例を除き、常に重み $h-r$、深さ $r$ の成分が残る。[英文証明](support/support.pdf) ｜ [整数係数表](support/grid.txt) ｜ [検出例](support/detect.txt)

訂正　下記の一次補正の英文証明3頁で、$\Delta P_h$ を代入する二つの途中式に $h!$ を補った。最終式と数表は変わらない。

## 4行の「48」から何が分かるか

第III部の13頂点の例を出発点にする。4行の符号積が正の8列を集めた表と、負の8列を集めた表を用意し、どちらにも全負の1列を追加する。ここから両方の表に同じ列対 $v,-v$ を足し続ける。どの3行の分布も一致し、負6閉路数の差は常に48になる。

$N$ は列数で、全スピン数は $N+4$。それぞれの最低準位差を $J$ で割り、横磁場 $g$ の $N$ 次係数を $\gamma_+,\gamma_-$ とする。平均を $\bar\gamma=(\gamma_++\gamma_-)/2$ と置く。**二つの係数の差を平均で割る**と、列対の選び方によらず

$$
\widehat R_N=\frac{N^4}{48}\frac{\gamma_+-\gamma_-}{\bar\gamma}
=4\zeta(4)+\frac{48\zeta(4)-16\zeta(2)-16\zeta(3)}{N}
+O\left(\frac{(1+\log N)^6}{N^2}\right).
$$

従って次の極限が得られる。

$$
\boxed{\displaystyle
\zeta(3)=3\zeta(4)-\zeta(2)-
\frac{1}{16}\lim_{N\to\infty}N\big(\widehat R_N-4\zeta(4)\big).}
$$

有限 $N$ の反転経路和は有理数である。上式はグラフを大きくしたときの漸近係数に関する主張。各グラフで先に $g\downarrow0$ として係数を取り出し、その後で $N\to\infty$ を取る。横磁場を固定した熱力学極限、実機での分裂の可測性、ゼータ関数の零点については主張しない。

## 第III部と同じ分母を使う場合

$h=2a\ge2$ を固定し、奇数 $N>2h$ を考える。行どうしは負、列どうしは正、行と列の間は符号表 $T$ で結んだ完全グラフを使う。各行和は $-1$ とし、任意の1行を消した列の多重集合は $T,T'$ で一致するが、全行では異なるとする。$\Delta$ は $T$ での値から $T'$ での値を引く。$b_j$ は向きと始点を区別しない負の単純閉路の本数である。

$$
A_N=\frac{N}{2^{N-1}(N-1)!},\qquad
R_N=\frac{N^h\Delta\gamma_N}{A_N\Delta b_{3a}},\qquad
\widehat R_N=\frac{N^h\Delta\gamma_N}{\bar\gamma_N\Delta b_{3a}}.
$$

$D(T)$ を全ての行対のハミング距離の和とし、$\nu_N=2(D(T)+D(T'))/((h-1)N)$ と置く。この $\nu_N$ は符号表から計算する平均二乗電荷である。負閉路の詰め込み数とは区別する。

$$
\begin{aligned}
R_N&=L_h+\frac{K_h+L_h\zeta(2)\nu_N}{N}
+O_h\left(\frac{(1+\log N)^{h+2}}{N^2}\right),\\
\widehat R_N&=L_h+\frac{K_h}{N}
+O_h\left(\frac{(1+\log N)^{h+2}}{N^2}\right).
\end{aligned}
$$

最初の式は表の選び方に関して一様である。$\nu_N$ が収束しない場合、元の $N(R_N-L_h)$ にも極限がない。平均分裂係数に共通な補正 $\bar\gamma_N/A_N=1+\zeta(2)\nu_N/N+O_h(N^{-2})$ で割ると、この依存性が消える。

### 4行で列対を変える検査

| 両表に追加する列対 | $\nu_N$ | $N(R_N-L_4)$ の極限 | $N(\widehat R_N-L_4)$ の極限 |
| --- | ---: | ---: | ---: |
| 全正列と全負列 | $32/N$ | 6.3996596980 | 6.3996596980 |
| 1行だけ負の列とその反対列 | $(32+4(N-9))/N$ | 34.8852654336 | 6.3996596980 |

どちらも $\Delta b_6=48$ である。分母を $A_N$ に保つと両者の補正係数は $16\zeta(4)\zeta(2)$ だけ異なる。[図と具体例](correction.pdf#page=8)

## 一般式と奇数ゼータ値の出所

$$
L_h=(-1)^a\frac{4\zeta(2a)}{(a-1)!},\qquad
K_h=(-1)^a\frac{4a}{(a-1)!}[z^{2a}]\mathcal B(z).
$$

$$
B(z)=\frac{\tan(\pi z)}{\pi z},\qquad
\mathcal B(z)=\frac{B(z)-1}{2}
-z^2B(z)\left(1+2\sum_{r\ge1}r\zeta(2r+1)z^{2r}\right).
$$

1. **何次まで展開するか**　釣り合った行スピンを $s$ と置き、列電荷 $q_j=s\cdot T_{\cdot j}$ とべき和 $P_r=\sum_j q_j^r$ を使う。全行積の差を $\delta$ とすれば $\Delta P_r=0$（$r< h$）、$\Delta P_h=(-1)^a h!\delta$ になる。$h$ 次からは $P_h$ の係数そのものの有限粒子数補正が残る。$h+2$ 次からは $P_hP_2$ の項が残り、$\nu_N$ を生む。$h=2$ では $P_2^2$ の差をとるため二表の平均が必要である。[証明 2〜3頁](correction.pdf#page=2)
2. **有限粒子数での相関**　粒子位置を独立なロジスティック変数で置き換えると、補正を落とす。有限系では同じ粒子間隔が複数の位置に入る。粒子の重複を許す平均でまず相関を計算し、次に同じ粒子を2回選んだ項を除く。1粒子の有限積の末尾、相関、重複の除去の三つが必要になる。[証明 4〜5頁](correction.pdf#page=4)
3. **奇数が残る理由**　ロジスティック座標の差の絶対値を含む積分を自己相関で評価すると下式になる。分母をずらした2項の差を取ると $z$ の偶数べきが消え、分母の指数は奇数になる。[積分の評価 6頁](correction.pdf#page=6)

$$
\sum_{n=1}^{\infty}
\left(\frac1{(n-z)^2}-\frac1{(n+z)^2}\right)
=4\sum_{r=1}^{\infty}r\zeta(2r+1)z^{2r-1}.
$$

最初の3例は

$$
\begin{aligned}
K_2&=4-4\zeta(2),\\
K_4&=48\zeta(4)-16\zeta(2)-16\zeta(3),\\
K_6&=-153\zeta(6)+72\zeta(4)+24\zeta(2)\zeta(3)+24\zeta(5).
\end{aligned}
$$

$a\ge2$ でこの展開中の $\zeta(2a-1)$ の係数は $(-1)^{a+1}8a(a-1)/(a-1)!$ でゼロにならない。さらに $\beta_a=[z^{2a}]\mathcal B(z)$ は $\beta_1=\zeta(2)-1$、$a\ge2$ では $1-(3/2)^{1-2a}< \beta_a<1$ を満たす。従って $K_h$ と $L_h$ の符号は常に同じである。[留数による評価 7頁](correction.pdf#page=7)

### 多重ゼータ値は必要か

$\zeta(2)\zeta(3)=\zeta(2,3)+\zeta(3,2)+\zeta(5)$ と書けば深さ2の値が現れる。ここでは降順の添字を使う。上の母関数は $\nu_N$ を表のデータとして分けたあと、任意の固定偶数行で **単一ゼータ値とその積だけで十分** であることを示す。ゼータ値の代数的独立性、別の表示の不可能性、次の $1/N^2$ 項については結論しない。

## 数値検証と再現

Python 3.10 以上の標準ライブラリだけを使う。このフォルダで以下を実行する。親の一括検査とは別に実行できる。

~~~sh
python -B finite_dp.py > paths.out
python -B cumulants.py > moments.out
diff -u finite_dp.txt paths.out
diff -u cumulants.txt moments.out
xelatex -no-shell-escape correction.tex
xelatex -no-shell-escape correction.tex
~~~

- [反転経路の計算](finite_dp.py) は残りの経路を電荷の個数でまとめる。正の重みに対し整数の切り下げ・切り上げで各有限和を挟む。$R_N,\widehat R_N$ の区間幅に $N$ を掛けた値が $10^{-26}$ 未満であることを検査する。以下は4行のデータ。[全出力](finite_dp.txt)
- [母関数の計算](cumulants.py) は粒子の順位を重複なしで選び、$[z^h]C_N$ を8次まで別に計算する。$N=9,17$ は有理数計算と照合する。$N=257,\ldots,8193$ の6点では60桁の十進演算を使う。8行について検算したのは母関数の係数である。[全出力](cumulants.txt)

| 列対 | 最大 $N$ | その点の $N(R_N-L_4)$ | その点の $N(\widehat R_N-L_4)$ | 後者の6点外挿 |
| --- | ---: | ---: | ---: | ---: |
| 全正列・全負列 | 32,769 | 6.408418372946 | 6.401463694384 | 6.399659698010 |
| 1行だけ負の列・反対列 | 1,025 | 35.072446851184 | 6.470457498684 | 6.399659693507 |

理論値は $K_4=6.399659698009501643\ldots$。外挿は $1/N$ 上での6点多項式補間をゼロで評価したもの。有限和に対する区間保証は、円周率の近似や外挿誤差まで保証するものではない。

## 前提と文献

- [第III部の原稿と基礎計算](../soliton.tex) の第5、9、16〜23節。補遺の証明は、閉路差と経路和をこの原稿から引用した上で有限粒子数補正を導く。
- [Y. Castin, Internal structure of a quantum soliton](https://arxiv.org/abs/0807.2194)。重心を除いた1次元ボース気体の相対位置と1粒子密度。
- NIST DLMF の [正弦の無限積](https://dlmf.nist.gov/4.22)、[ベータ積分](https://dlmf.nist.gov/5.12)、[ガンマ関数の反射公式](https://dlmf.nist.gov/5.5)。
