# 検算と配布ファイルの照合

[研究の索引](README.md) ｜ [発想と出典](ORIGINS.md) ｜ [検査プログラム](check.py)

[長方形と反復括弧](core/finite/rectangleperiods/README.md)は `bash core/finite/rectangleperiods/verify.sh` で16本の出力を照合します。Python 3.10 以上、SymPy 1.14.0、mpmath 1.3.0、Bash と g++（C++17）を使用します。[有限領域を検査すれば十分な理由](core/finite/rectangleperiods/specialization/region.md) と [二進係数の周期の証明](core/finite/rectangleperiods/rows/README.md) を併記しています。

[良い素数の表](core/finite/goodprimes/README.md)は `python -B -X utf8 check.py --goodprimes` で、15,000 までの表の完全性、最高次係数の照合、双子素数、法 6 の集計、特別な点での零点の数え上げとモーメント定理の検算を照合する。Python 3.10 以上の標準ライブラリのみ。表そのものの再計算は同じディレクトリの README の手順（C++17、OpenMP、AVX2）による。

[二つの共鳴](core/finite/forcing/README.md)は `python -B -X utf8 check.py --forcing` で座標変換、法 227、追加の 26 素数の全ラベルと群を検証する。前稿 `--orbittrace` と同じ依存関係を使う。日本語稿の再生成は `forcing` 内で `xelatex -no-shell-escape Force.tex` を 2 回実行する。

[留数と曲率](core/finite/orbittrace/README.md)は `python -B -X utf8 check.py --orbittrace` で記号計算、全ラベル、有限の極、複数の留数、階数低下、判別式を照合する。`sympy`、`python-flint` と C++17 のコンパイラが必要。日本語稿の再生成は `orbittrace` 内で `xelatex -no-shell-escape Orbit.tex` を 2 回実行する。

[二係数定理と復元](core/finite/twoheights/README.md)は、負閉路研究のルートで `python -B -X utf8 check.py --twoheights` として 10 本の保存出力を照合する。日本語稿は原稿のあるフォルダで `xelatex -no-shell-escape Heights.tex` を 2 回実行する。

[等重みでの復元](core/finite/onebracket/README.md)、[二文字と一桁](core/finite/chord/README.md)、[深さを上げる操作](core/finite/raising/README.md)、[曲線と経路](core/finite/pathlength/README.md)は `python -B -X utf8 check.py --onebracket --chord --raising --pathlength` で 36 本を照合する。Python 3.12.10、python-flint 0.9.0、SymPy 1.14.0 で検算。長時間の [重さ 11 の積分](core/finite/pathlength/depth3.py)は別に `python -B -X utf8 check.py --pathlength-full` を指定する。PDF は各フォルダで対応する TeX 原稿に `xelatex -no-shell-escape` を 2 回適用する。

[反復括弧と二進尺度](core/finite/bitcurve/README.md)は `python -B -X utf8 check.py --bitcurve` で5本の出力を照合する。二つの大きな桁表を生成し直す場合は `python -B -X utf8 core/finite/bitcurve/reproduce.py --large`。多倍長演算に gmpy2 2.3.1 を推奨する。

[等重みで残る符号](core/finite/resonance/README.md)は `python -B -X utf8 check.py --resonance` で3本の出力を照合する。球演算に python-flint 0.9.0 を使用。19素数の検査は保存ログの照合と最後の二組の直接計算を含む。11億組を二つの C++17 実装で再実行するには[全件検算の手順](core/finite/resonance/finite.md)を使う。

[グラフと交換](core/finite/crossings/README.md)と[等重みと周期](core/finite/weightflow/README.md)は `python -B -X utf8 check.py --crossings --weightflow` で13本と14本の出力を順に検証できる。Python 3.12 と SymPy、mpmath を使用。前半は標準ライブラリだけで動く。別途実施した二つの C++17 の計算には [plantri 5.8 とコマンド](core/finite/crossings/splitting.md)が必要。有限列挙と帰納証明の範囲は各稿に明記した。

[条件付き局所極限と下位桁の情報量](core/finite/carrylaw/README.md)は `python -B -X utf8 check.py --carry-law` で3本を実行する。Python 3.10 以上の標準ライブラリと前稿の二進級数、保存済み補間標本を使う。[有限計算の範囲](core/finite/carrylaw/census.md)に各数値の精度と独立検算の範囲を記した。

[二進付値と相殺の分布](core/finite/binaryresidue/README.md)は `python -B -X utf8 check.py --binary-residue` で9本の出力を照合します。Python 3.10 以上の標準ライブラリを使います。[有限精度と丸めの説明](core/finite/binaryresidue/precision.md)、[近似行列式の証明書](core/finite/binaryresidue/near.md)も参照してください。

[ハミング符号と反復括弧の繰上がり](core/finite/hamming/syndromes/README.md)は `python -B check.py --syndromes` で前稿と続編の9本の保存結果を照合します。Python 3.10 以上の標準ライブラリを使い、アサーションを有効にします。

[反復 Ihara 括弧の核](core/finite/kernel/README.md)は `python -B core/finite/kernel/run.py` で23組の保存結果を照合します。Python 3.10 以上と SymPy 1.14.0 を使用しました。

このフォルダを下位フォルダごと取り出して、ここを作業ディレクトリにします。Python 3.10 以降を使い、`-O` や `PYTHONOPTIMIZE` によるアサーションの無効化は避けてください。最初の二行は標準ライブラリで実行できます。

```sh
python -B check.py --hashes
python -B check.py --python
```

引数なしでも上の二つを順に実行します。`--hashes` はこのディレクトリの [SHA256SUMS](SHA256SUMS) と、そこに固定した [atlas/SHA256SUMS](atlas/SHA256SUMS) の全行を検査します。ハッシュは配布時のバイト列を対象にしています。Git での改行変換を防ぐ設定はこの研究フォルダだけに適用しています。

[テータ関数と負閉路](core/finite/theta/README.md)は `python3 -B core/finite/theta/run.py` で 7 本の結果を照合します。追加の依存関係は mpmath 1.3.0、sympy 1.14.0、python-flint 0.9.0 です。

[モンスター群の作用と反復括弧の整数零点](core/finite/theta/extension/README.md)は `python3 -B core/finite/theta/extension/run.py` で7本を照合します。Python 3.10以上、標準ライブラリのみ。局所表との照合コマンドはリンク先にあります。

[任意の添字に対する同時条件と曲率の極](core/finite/theta/extension/uniform/README.md)は `python3 -B core/finite/theta/extension/uniform/run.py` で4本の結果を照合します。64ビット版の Python 3.10 以上と python-flint 0.9.0 を使用します。

[問6.1と問6.3の同時削除定理の検算](hamilton/all_lengths/deletion/simultaneous/README.md#再現方法)には C++17 と Python 3.10 以上を使います。6〜8頂点で二元行列の行の奇数本の従属関係を確認し、三つのハミルトン閉路の例では全符号付けの個数を調べます。

[全長の定理と判定の難しさ](hamilton/all_lengths/README.md)の検算は、`hamilton/all_lengths` 内で `python3 -B core/check.py` と `python3 -B hard/check.py` を実行し、同じ場所にある各 `check.txt` と照合します。Python 3.10 以上の標準ライブラリを使います。

## テーマを選んで実行する

[偶数移動量と検出次数](core/finite/parityflow/README.md)は `python -B -X utf8 check.py --parity-flow` で生成式、有限差分、区間計算の3本を照合します。Python 3.10 以上の標準ライブラリのみを使います。拡張検算は同稿の第4節にあります。

[一つの正測度と最初の検出次数](core/finite/rankflow/README.md)は `python -B -X utf8 check.py --rank-flow` で9本を保存出力と照合します。Python 3.10 以上と SymPy を使います。有限順位の積、モチーフ版で使う多項式、混合モーメント稿の旧補題の反例、二つの枝の展開を含みます。原稿は Noto Serif CJK JP、Noto Sans CJK JP、Latin Modern を用い、各ディレクトリで `xelatex -no-shell-escape -halt-on-error Selection.tex` または `xelatex -no-shell-escape -halt-on-error Positive_moments.tex` を2回実行します。

[正の三角形相関と反復括弧](core/finite/squareprobe/README.md)の検算は `python -B -X utf8 check.py --square-probes` を使います。Python 3.10 以上と SymPy を用意し、この索引のある場所で実行してください。全区間の有限証明、小さい符号表での反転経路、14行での復元、二つの重みの計算など16本と、[5進の近似条件](core/finite/subpower/README.md)の1本を保存出力と照合します。大きな系の直接対角化や、無限族の証明全体の形式検証は含みません。

[終結式と虚二次体の類数](core/finite/contacts/README.md)は `python -B check.py --contacts` で 3 本、`--contacts-full` で python-flint を使う 2 本を加えた全 5 本を照合します。`core/finite/contacts` で `python -B confirm.py --rebuild` とすると C++17 を使って 8 素数で全係数を再計算します。

[曲線の点数とヤコビアン](core/finite/jacobian/README.md)は `python -B check.py --jacobian` で 3 本を照合します。`--jacobian-full` では python-flint による 4 本を加え、全 7 本を実行します。隣の sections に保存した入力を使います。

[素数べきの周期と 9 素数での補間](core/finite/sections/README.md)は `python -B check.py --sections` で 6 本を照合します。`--sections-full` では python-flint を使った 2 本を加えます。C++17 と GMP による大きな証明書の再構築方法は[個別の手順](core/finite/sections/README.md)を参照してください。

[四つの楕円曲線と反復括弧](core/finite/marked/README.md)は `python -B check.py --marked` で環類、写像、位数、テータ級数、係数、根、分布、条件別の判別、前向きの独立計算の 9 本を照合します。Python 3.10 以降の標準ライブラリを使います。

[三つの CM 作用](core/finite/trace41/README.md)は `python -B check.py --trace41` で二つの格子、商写像、CM 値に対する二つの検査、計量と遷移確率の 5 本の結果を照合します。Python 3.10 以降の標準ライブラリを使います。

[六つの極と 41](core/finite/branches/README.md)は `python -B check.py --branches` で有理 CM 値の分類、フロベニウス作用、極の展開、終結式と二つの置換群の証明書を確認します。Python 3.10 以降の標準ライブラリと C++17 のコンパイラを使います。任意の別計算には `python-flint` を使います。

[超特異曲線と区間定理](core/finite/cusp/README.md)は `python -B check.py --cusp` で例外候補、降下法の初期範囲、三次曲線の隣接係数、極の展開と補間の付値差を検査します。Python 3.10 以降の標準ライブラリを使います。

[三乗写像と 41](core/finite/cube/README.md)は `python -B check.py --cube` で行列の還元、イデアルの最小ノルム、点数と軌道、貼り合わせを照合します。Python 3.10 以降の標準ライブラリを使います。

[反復括弧と桁和](core/finite/fluctuations/README.md)は `python -B check.py --fluctuations` で行列式、部分分数と桁の個数を照合します。64 ビット Python 3.10 以降と python-flint を使います。前稿の表の再生成は次の項目にあります。

[反復括弧の零点数](core/finite/ternary/README.md)は `python -B check.py --ternary` で五つの出力を、`python -B check.py --ternary-jets` で階数検査に使った入力表を照合します。64 ビット Python 3.10 以降と python-flint が必要です。表の再生成には時間がかかります。

[素数 37 と 79 で変わる極限](core/finite/rational/README.md)は `python -B check.py --rational` で六つの出力を照合します。64 ビットの Python 3.10 以降と python-flint が必要です。最後は元の経路で八つの値を別に計算するため、実行に時間がかかります。

[41 元のフーリエ測定と虚数乗法](core/spectrum/phases.md)は `python -B check.py --spectral-phases` で五つの出力を照合します。NumPy を使います。枝の係数、拡大体の点数、停留点と一次の差、8,405 例の桁の復元は整数・有理数、元の位相配列のフーリエ変換は浮動小数点による照合です。実行には数分かかります。

[41 と 1728 を固有値から読む](core/spectrum/fields.md)は `python -B check.py --spectral-fields` で類群、分母、素数密度、分岐の別証を、`python -B check.py --cpp fields` で分解型、判別式の階数と 14 区間の篩を照合します。C++ の篩は長時間かかります。

[非実固有値とフーリエ解析](core/spectrum/fourier.md)は `python -B check.py --spectrum --spectral-fourier` で検算します。全 4,897 件の実根数の上界、七つの符号、減衰率の分離、四次の平方の符号を整数区間と有理数で確認します。

[閉歩道とエネルギーのモーメント](core/spectrum/moments.md)は `python -B check.py --spectrum --trace-moments` で検算します。五つの開始長、混合比の上下限と最高準位の最小値を整数と有理数で調べます。

[最少 48 辺のグラフ](core/spectrum/README.md)は `python -B check.py --spectrum` で検算します。標準ライブラリで区間の重み、円周上の誤差、実根の個数、原始閉歩道の合同式を調べます。

[8 項と 242 項の CM 和](core/ordering/orbits.md)は `python -B check.py --cm-orbits` を使います。5 個の類多項式を整数区間で再構成し、第 15 稿の 242 項の和の整数係数を入力に使って各桁を検算します。

[弱磁場の交点と 41](core/ordering/README.md)は `python -B check.py --ordering` で有理数検算、`python -B check.py --cpp ordering` で準位差の符号の有限部分を検査します。後者は符号付き 128 ビット整数を使う C++17 コンパイラが必要です。

[二つの CM 点と理想気体](core/finite/cm_modes/README.md)は `python -B check.py --cm-modes` で 8 件を再計算します。Python 3.10 以上の標準ライブラリを使い、CM のトレース、整数格子、熱平均、中央値、ランダムウォークなどを検査します。検算の範囲と精度は [英文証明 83 頁以降](core/finite/cm_modes/cm_modes.pdf#page=83)にあります。

[完全二部グラフと必要な相関](hamilton/marginals/README.md)は `python -B check.py --marginals` を実行します。Python 3.10 以上と SymPy を使い、5行6列の全件照合、Hahn 多項式の恒等式と局所場の分布を検算します。

[時間発展と最適な観測](core/coherence/README.md)は `python -B check.py --coherence` を実行します。Python 標準ライブラリだけで、13スピンの全配置とパウリ積、準備と読み方ごとの成功率、4〜16行の最高次指標を調べます。

[三つの等確率と振動子](core/finite/levels/README.md)は `python -B check.py --finite-levels` で検査します。最小格子、確率比、1変数のスペクトルと度数の検査は標準ライブラリを使用します。2変数の候補作成に NumPy と SciPy を使い、判定は整数演算で行います。

[最低2準位の順序と局所三角形数](core/splitting/README.md)は `python -B check.py --splitting` で検査します。NumPy、python-flint を使います。13スピンの全対称性、強弱両端の余項と95区間の被覆、39スピンの必要な層、平均場の導関数を照合します。[第IX稿の訂正後の数値](core/finite/ninth/signed.txt)は `python -B core/finite/ninth/signed.py` で独立に得られます。

[13スピンの交点、障壁、温度による順位の変化](core/reversals/README.md)は `python -B check.py --reversals` で再現できます。NumPy と python-flint が必要です。候補の作成には近似計算を使い、すべての証明に使う不等式は整数か有理数で検査します。どの処理がどの主張に必要かは[英文証明の35頁](core/reversals/reversals.pdf#page=35)にまとめました。

[相互作用グラフとフルヴィッツゼータ値](core/hosts.md)は Python 3.11 以上の標準ライブラリで検算できます。`python -B check.py --hosts` で位置の順序と経路和を検査します。英文原稿は `core` で `xelatex -no-shell-escape hosts.tex` を2回実行します。

[逆向きの縦磁場と共通の隣接点](core/probes.md)は `python -B check.py --probes --probe-levels` で照合します。Python 3.11 以上の標準ライブラリを使います。`--probes` は経路和の表、極限の零点の区間、有限グラフの多項式の符号を検査します。`--probe-levels` は全64状態から二つの対称性の空間を作り、最低2準位の差を有理数で挟みます。英文原稿は `core` で `xelatex -no-shell-escape probes.tex` と `xelatex -no-shell-escape switch.tex` をそれぞれ2回実行します。

[粒子間距離と有限サイズ補正](core/finite.md)は、Python 3.10 以上の標準ライブラリで再現できます。

```sh
python -B check.py --finite
```

粒子間距離の母関数、静的構造因子、Castin の分散式、2サイズからの14次までの逆数和、4行の3次補正を検査します。有限の分裂係数は整数区間で囲み、漸近予測は別に計算します。英文は `core` 内で `xelatex -no-shell-escape pair.tex` と `xelatex -no-shell-escape correction.tex` をそれぞれ2回実行します。

同名の原稿がある [core/finite](core/finite/README.md) は第III部の補遺です。こちらの2本のプログラムと、[二次補正の補遺](core/finite/second/README.md)の4本は、各フォルダの手順で別に実行します。二次補正の記号計算では SymPy と mpmath を使います。

[四粒子相関と有限粒子数の三次補正](core/finite/third/README.md)は Python と mpmath で検査します。全9本の実行順と保存出力の比較方法は同補遺の「再現手順と検証の範囲」にあります。第VI部と補遺の分母をそろえた[4行の照合](core/finite/third/normalization.txt)も含みます。

[全次数の非消滅と最小行数](core/finite/fourth/README.md)には、整数漸化式の256次までの確認、法7と法5の有限計算、二次方程式への直接代入があります。Python と SymPy を使用します。6本の実行手順は同補遺の「再現手順と出力」にあります。

[固定した式と非消滅](core/finite/fifth/README.md)は、C++17 で素数ごとに漸化式を計算し、Python で $10^{100}$ 次までの非消滅を再現します。法7の検査と2進付値の照合も含みます。

[反復括弧の素数判定と付値](core/finite/sixth/README.md)は同ディレクトリで `sh reproduce.sh` を実行。C++17 と Python 3.10 以上で $10^{135}$ 次までの整数篩と2進・3進の公式を検査します。素数表を再生成するには `sh reproduce.sh full` を使います。

[剰余類のモーメントと素数べきに沿う極限](core/finite/seventh/README.md) は同ディレクトリで `sh reproduce.sh` を実行。Python 3.10 以上、SymPy、C++17 と128ビット整数を使い、667素数の集計、5・7・11進などの合同式と $10^{180}$ 次までの整数篩を検査します。篩の配列に約2 GiBを使います。追加302素数の表を再生成するには `sh reproduce.sh full` を使います。

[良い素数と双子素数のモーメント](core/finite/eighth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上、C++17、GMP の C++ 用開発ファイルを使います。1万以下の集計、モーメントの逆算、13進の検算、素数べきの持ち上げと $10^{420}$ 次までの整数篩を照合します。追加560素数と182個の補間表を再計算するには `sh reproduce.sh full` を使います。

[反復括弧と楕円曲線、イジング平均場](core/finite/ninth/README.md) は同ディレクトリで `sh reproduce.sh full` を実行します。Python 3.10 以上と C++17 を使います。補助軌道の誤差区間、深さ3の写像、周期、13スピンの四次項、2,760素数の補助係数と追加素数14407を照合します。[図解ゼミ](core/finite/ninth/square.pdf)

[反復括弧と虚数乗法](core/finite/tenth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上。三点の不変量、逆関数の三次項、有限格子での評価、奇数生成元の比較、印を付けた商曲線を検算します。[証明ゼミ](core/finite/tenth/cm.pdf)

[左右の楕円曲線と反復括弧](core/finite/eleventh/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上。11 進の周期と整数証明書まで検算します。複素数での照合には mpmath と `sh reproduce.sh numeric` を使います。[図解 7 頁](core/finite/eleventh/pair.pdf)

[11 進根と高いべきの一様排除](core/finite/twelfth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上、NumPy、C++17（GCC または Clang）、GMP が必要です。512 桁を再構成するには `sh reproduce.sh full` を使います。[図解 7 頁](core/finite/twelfth/layers.pdf)

[四つの係数差と反復括弧](core/finite/thirteenth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上、NumPy、C++17 を使います。追加の素数表と 13 進の恒等式を再生成するには OpenMP 対応の GCC で `sh reproduce.sh full` を使います。[図解 7 頁](core/finite/thirteenth/proof.pdf)

[二つの係数差と素数 41](core/finite/fourteenth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上、NumPy、OpenMP と 128 ビット整数対応の C++17、GMP の C++ 開発環境を使います。10 万までの全表と独立計算を再生成するには `sh reproduce.sh full` を使います。[図解 8 頁](core/finite/fourteenth/notes.pdf)

[微分方程式から素数 41 へ](core/finite/fifteenth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上、OpenMP と 128 ビット整数対応の C++17 を使います。20 万までの追加表と 11 進の評価値を再計算するには GMP の C++ 開発環境で `sh reproduce.sh full` を使います。[図解 11 頁](core/finite/fifteenth/notes.pdf)

[全次数のノルムと素数 41](core/finite/sixteenth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上と NumPy を使います。短縮版 `sh reproduce.sh quick` は境界の直接検査だけを省きます。[図解 8 頁](core/finite/sixteenth/notes.pdf)

[固有値 1 と整数零点](core/finite/seventeenth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上、NumPy、C++17、GMP、OpenMP を使います。`sh reproduce.sh quick` は既存の局所表を用い、11 進補正と 23・29 の漸化式の再検査を省きます。

[長方形から閉路差、トンネル分裂、楕円曲線と曲率へ](core/finite/eighteenth/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上の標準ライブラリと diff を使い、交換模型、交点の独立計算、格子と曲率の七つの出力を照合します。

[13 スピンを越えて、偶数と奇数の両方へ](core/finite/sizes/README.md) は同ディレクトリで `sh reproduce.sh` を実行します。Python 3.10 以上の標準ライブラリと GCC の C++17 を使い、12〜29 スピンの固有値、10 行の経路和、閉路の個数を照合します。

[有限サイズでの符号交替](core/finite/alternation/README.md)は同ディレクトリで `sh check.sh` を実行します。Python 3.10 以上、64 ビット long の C++17、GMP と C++ ヘッダ、diff を使い、円周の有理数評価、864 件の有限検査、列数一様の下界、8207 スピンまでの先頭係数と楕円曲線の恒等式を照合します。

[共通列と複数コピー](core/finite/background/README.md)のディレクトリで `sh check.sh quick` は既存の係数を使う検算、`sh check.sh` は 6〜12 行の一様評価、16 行・32,785 スピンの 36 次までの係数、5 進 500 桁の再計算を含みます。Python 3.10 以上、python-flint、GMP、OpenMP 対応 g++、diff を使います。

[元の反復括弧の零点](core/finite/density/README.md)は `python -B check.py --density` で照合します。Python 3.11 以上の標準ライブラリを使います。`jets.py` が二変数多項式の割り算と二つの周期を検査し、`layers.py` が120通りの初期値を別々の方法で検算します。英文稿は `core/finite/density` で `xelatex -no-shell-escape density.tex` を2回実行します。

[全偶数行への拡張](core/finite/support/README.md)は二次方程式への直接代入、出発点の検査、先頭係数による独立計算の順に実行します。最後の計算には SymPy と前稿のコードを使います。[係数表](core/finite/support/grid.txt)の行は $s$ の昇べき、各行の先頭は指数で、以降は $r$ の昇べきの係数です。

[詰め込みの境界、横磁場、ボース気体とゼータ値](core/README.md)の検算は Python 3.10 以上の標準ライブラリだけで実行できます。

~~~sh
python -B check.py --core
~~~

小さな多重グラフ、全長の負閉路数、最短経路の有理数和、全スピン状態での残差、横磁化、相対座標の母関数を検査します。ゼータ値への収束表は有限桁の数値計算です。極限は別途証明しています。各英文原稿は `core` で `xelatex -no-shell-escape` に `brief.tex`、`threshold.tex`、`soliton.tex`、`centre.tex` のいずれかを付け、2回実行します。

[5組の符号付き完全グラフ](five/README.md)の整数検算と数値検算を分けて実行できます。

~~~sh
python -B check.py --five
python -B five/levels.py
~~~

1行目は標準ライブラリで5頂点までの全入力、正負の辺分解、[15頂点の証明書](five/fifteen.json)、摂動係数、誘導部分グラフからの符号和、頂点を共有しない閉路を検査します。2行目は NumPy と SciPy を使い、1024次元の行列を対角化します。[保存値](five/levels.txt)の最終桁は環境に依存するので残差と許容誤差で判定します。英文原稿は `five` で `xelatex -no-shell-escape packing.tex` を2回実行して組版できます。

[閉路の位相を一度に読む方法](hamilton/tour_queries.md)は次のコマンドで再現します。

```sh
python -B check.py --queries
```

標準ライブラリで実行できます。[アフィン型の閉路](hamilton/query_checks.py)の階数と全52,232設定の検査、[整数ウォルシュ変換での畳み込み](hamilton/tour_diameter.py)、[指定した偶奇と多重度の確認](hamilton/query_modes.py)を行い、各出力を保存したテキストと比較します。全出力は順に[同時比較](hamilton/query_checks.txt)、[最小回数](hamilton/tour_diameter.txt)、[多重度](hamilton/query_modes.txt)です。量子計算機は使いません。英文原稿は `hamilton` で `xelatex -no-shell-escape tour_queries.tex` を2回実行して組版できます。

[最小次数がちょうど半分のときの分類](hamilton/critical.md)を確認するには、次の二行を実行します。

```sh
python -B check.py --critical
python -B check.py --cpp critical
```

1行目は標準ライブラリで動きます。[独立検算](hamilton/critical.py)はバーンサイドの補題で台グラフの種類数を照合し、頂点の固有値方程式から取り出した係数、閉路の直接列挙、符号和の二乗のフーリエ変換を比べます。[出力](hamilton/critical_verify.txt)には二次係数の有理数もあります。[基底の検算](hamilton/basis_checks.py)は全7,792配置の判定、1,600本の固有ベクトル、14・16・18頂点の192例と完全グラフ $K_{20}$ などの双対基底を調べます。[出力](hamilton/basis_checks.txt)と照合します。

[奇数頂点の検査](hamilton/odd_checks.py)では、[既存の小さいグラフ](hamilton/flux_cases.txt)から2,581例を取り出して、選んだ閉路と双対基底を検査します。3・5頂点の全配置、13〜19頂点の標本、21頂点の完全グラフも含めました。[出力](hamilton/odd_checks.txt)は1行目で検査します。

4例の[閉路と反転の全リスト](hamilton/explicit_bases.json)だけを確認するには `python -B hamilton/verify_bases.py` を実行します。標準ライブラリだけを使い、階数の上下界とクロネッカーのデルタの全31,929成分を確認します。[出力](hamilton/verify_bases.txt)の照合も1行目に含めました。

2行目は C++17 を使い、同型を除くグラフを生成して各グラフで必要な階数を検査します。12頂点で辺極小なグラフと2通りの追加だけでよい理由は[英文証明の第15節](hamilton/critical.pdf#page=15)にあります。1行目の総数検算と、2行目の個別の階数検査は役割が異なります。

面の位相と予想6.1は `python -B check.py --flux` で検査します。[立方体の接合](hamilton/cube_flux.py)では、平面上の両側の頂点数、巡回群上の固有値級数、切替類全体のウォルシュ変換、整数格子の階数と有限部分の位数、軌道数を照合します。標準ライブラリを使います。

同じ `--flux` で、[最小次数が頂点数の半分を超える場合](hamilton/flux_dense.md)の有限部分も再検証します。[バーンサイドの補題で総数を求めるコード](hamilton/flux_hosts.py)と[任意精度整数の検算](hamilton/flux_verify.py)はコンパイラを使いません。[入力2,664件](hamilton/flux_cases.txt)の全てで非同型性と総数を確認し、実際の閉路から作った行列式の最大公約数が理論上の下限に達することを確かめます。候補が足りない場合は失敗で停止します。Pythonの最適化は無効にしてください。

| コマンド | 照合内容 |
| --- | --- |
| `python -B check.py --python` | 木、直交性、頂点の摂動、[閉路までの距離と射影](h_supplement/phase_projection.md)、長方形、ハミルトン閉路の位相、二辺交換、偏り、横磁場の計9本。HTML 内の入力と JSON の一致も調べます。 |
| `python -B check.py --page` | Node.js の標準機能で [14例の HTML](hamilton/interference.html) の計算を簡略化した DOM 上で実行します。さらに[確率と横磁場を比較する HTML](hamilton/20261229-tour-ising.html) の確率1,002点、横磁場800点と操作ボタンを検査します。[微分階数を選ぶ HTML](hamilton/20261229-critical-orders.html) の全176マスとボタンを調べ、Python で528個の表示値の有効数字8桁を再計算します。[負8閉路のHTML](hamilton/20261229-eight-cycle.html)は6例の操作、948配置の一次・二次係数、丸めの例外と順位の逆転を検査します。ブラウザの描画の比較は含みません。 |
| `python -B check.py --numeric` | NumPy を使用。識別確率の CSV 145行と225行を一時フォルダで再生成。識別列は厳密一致、数値は絶対・相対許容誤差を各 $2\times10^{-8}$ として照合します。 |
| `python -B check.py --locality` | [4辺・6辺の検査と最低二準位の差](hamilton/locality.md)。標準ライブラリで348指標の有理数、二つの基底と全四角形、完全グラフ14頂点・二重星19頂点までの次数分布を確認します。 |
| `python -B check.py --higher` | [初差15・19・20次の検算](ising/higher.md)は標準ライブラリで実行できます。二元行列の分類、巡回と有理数の積分、三次元部分空間、24種類の和の独立な検査、512頂点の構成の計5本。環境により数分から十数分程度かかります。 |
| `python -B check.py --readout` | 局所度数からの復元、長方形の相殺と7次のエネルギー、131頂点の8閉路までを2本の計算で照合します。閉路計算には NumPy が必要です。 |
| `python -B check.py --spin` | [横磁場イジング模型](ising/README.md)の5本。辺と頂点の係数、木と道の交換、連結偶グラフの生成、各頂点数の最難例をオイラー巡回から別計算します。標準ライブラリだけで動きます。 |
| `python -B check.py --orbits` | [同型類の平均と有限位相](hamilton/orbit_signs.md)の4本。7頂点までの443種類のハミルトングラフと連結な台の2因子、6種類の群、3〜7ブロックの環で軌道数と二乗平均などを検査。標準ライブラリで動きます。 |
| `python -B check.py --matching` | [偶数の最大値](hamilton/even_tours.md)、[長方形の同時交換](hamilton/rect_orders.md)、[四行の二次応答](hamilton/exchange_pairs.md)、[閉路の組の復元](hamilton/packing_spectrum.md)、[完全二部グラフの最大値](hamilton/bip_tours.md)、[4行の負8閉路の最大値](hamilton/eight_max.md)、[ランク2の分類](hamilton/rank_two.md)、[一つの長さでの逆判定](hamilton/count_bands.md)を検査します。小さい全例、完全マッチングの射影、有理数でのエネルギー差、整数表のローラン係数、12,705個の列型表と、固有値からの復元、二部グラフの有限部分と外積指標の直交性を照合します。4行の最大値では分割の組14,539,720件と係数57,750個を検査し、100万列まで丸めの例外を確認します。ランク2では1,277,601類と一つの台グラフでの63,504組の重複を、逆判定では小さいグラフの符号配置と長さの組541,392件と、6辺の項を含む算術式と4例の丸めを検査します。Python 3.10以上の標準ライブラリを使います。 |
| `python -B check.py --odd-total` | [奇数頂点の総数](hamilton/odd_total.md)の証明で用いた3・5・7・9頂点の全検査と、マッチングの固有値、分散、四点の不等式に関する補助検査を行います。Python 3.10以上の標準ライブラリを使います。11頂点以上の証明は列挙に依存しません。 |
| `python -B check.py --long-cycles` | [長い閉路と頂点の度数表](hamilton/longcycles.md)。長方形、トレース、固定長の反例、[短い閉路の本数を一致させる構成](hamilton/starcuts.md)、[条件付きグラフの辺ごとの符号確率](hamilton/biaslaw.md)、[負閉路総数に関する道と端点の恒等式](hamilton/total_paths.py)、[8辺までの閉路長別の極値と極限区間](hamilton/lengths.md)を照合します。Python 3.10 以上の標準ライブラリを使います。 |
| `python -B check.py --response` | [臨界値の微分](hamilton/response.md)。円分体の計算、スピン行列、総長30までの486,676区間を検査します。差の下限の証明に使う低い階数の比較、6〜511階の17,742件と512階以上を扱う8区間の判定、微分値670件とテイラー係数68件の復元も再計算します。Python の標準ライブラリで動作します。 |
| `python -B check.py --conditioned` | [存在だけに条件付けた場合](hamilton/conditioned.md)。定数12の区間評価、赤青の59,049通り、非一様な符号、端点の和集合、固定辺を保つ回転と次元の検査。[差の空間](hamilton/affine.md)の第三のマッチング、辺の細分、4〜6頂点の全ハミルトングラフの検査と、[辺1本の反転](hamilton/clipped.md)のエントロピー不等式、独立な反転の654件、下極限の有理数評価も含みます。[閉路本数と辺ごとの割合](hamilton/growth.md)では9頂点までの完全グラフの閉路、向き付け、回転と正負の割合を調べます。[定数17/2と閉路本数](hamilton/half.md)では、70点と区間の補間誤差、5区間の次数評価、56件の割当て、266件の相関、全10,307グラフで44,962個の係数を検査します。[定数9の証明](hamilton/nine.md)では75点と100区間での有理数評価、端点集合、重み、辺を戻す場合の確率を検査します。[定数10の証明](hamilton/ten.md)では有理数評価98件と端点集合の検査を、[負辺数と摂動の次数](hamilton/fixed.md)ではグラフの生成、閉路の列挙、固有値の係数の復元、非復元抽出の検査を行います。[イジング鎖](hamilton/chain.md)では、45件ずつの閉路とスピンの直接計算、逆転点の有理数評価、総長30までの28,628分割の分離、積分の数値比較を行います。標準ライブラリで動作します。 |
| `python -B check.py --sparse` | 6か所を切る場合までの全マッチングを独立検算し、[分布表](hamilton/reconnect.txt)の9か所までの結果を使って確率を有理数で囲みます。6頂点までの全台グラフと5頂点までの全符号配置も検査します。 |
| `python -B check.py --exceptions` | [6頂点までの全符号](hamilton/small_exceptions.py)を調べ、全閉路の符号積から例外数、平衡化頂点、隠れた辺の有無を計算し、切替を使った列挙と比較します。続けて[交互に通る道の検査](hamilton/twins.py)で最小次数3〜7の階数と3〜8の境目を照合します。 |
| `python -B check.py --cpp tours` | [9か所までの全マッチング](hamilton/reconnect.cpp)を再生成し、成功した組合せの階数と閉路数の分布を比較します。続いて[8頂点までの例外数](hamilton/exceptions.cpp)をハミルトン閉路の一本を固定し再計算します。[低次数の頂点の検査](hamilton/low.cpp)では延べ12,300,602通りの道の森を列挙します。 |
| `python -B check.py --cpp counts` | 完全二部グラフ、各長さの少数側の本数、等号の検査。 |
| `python -B check.py --cpp totals` | [負閉路の総数の最大値](hamilton/totals.md)を13頂点、偶数でのハミルトン閉路数の最大値を12頂点まで検査します。時間のかかる検査です。OpenMP を使える環境で `--cxxflag=-fopenmp` を追加すると、12・13頂点を4スレッドで検査します。 |
| `python -B check.py --cpp turns` | [11頂点の分類と高次の係数](hamilton/turn_relations.md)。一頂点を削除した10頂点のグラフ12,005,168個を生成して63個の候補を抜き出し、11頂点の全27例、3頂点連結の構成、エネルギーの差と復元式を検査します。手元では一連の照合で約70秒です。 |
| `python -B check.py --cpp bits` | [全長の合同式と情報量](residues/README.md)。C++ で56段まで、Python で16段まで増分を計算します。7頂点での全列挙、7辺までの木47種類、二標本の射影、補間に使う178,544件の係数と精度68での反例を照合します。 |
| `python -B check.py --cpp paths` | [道の置換と混合差分](hamilton/path_lifts.md)。一頂点を削除したグラフを9頂点まで同型を除いて列挙し、次元、少数側の本数、純度、3次の摂動係数と復元を4本の Python コードで検算します。 |
| `python -B check.py --cpp lattice` | [閉路和の合同式と摂動の次数](hamilton/tour_groups.md)。9頂点までの全グラフでの整数格子、7〜29頂点の構成、三辺接合と位相の像を検査します。基底エネルギーは漸化式と最短経路の和で分数まで比較します。 |
| `python -B check.py --cpp pentagons` | [五角形による最短分解](hamilton/pentagons.md)。5〜10頂点の全単純グラフを同型を除いて生成し、条件を満たす各グラフの二元階数と実際の分解を照合します。続いて小例の摂動係数を分数で比較し、奇数31頂点までのハミルトン閉路3本の構成を検査します。 |
| `python -B check.py --cpp dirac` | [長さ5以上の次数条件](hamilton/dirac.md)。4〜11頂点の873,106個の台グラフで、長さごとの二元階数とバーンサイドの補題による独立な総数を照合します。 |
| `python -B check.py --cpp flux` | [向き付きハミルトン閉路の差](hamilton/flux_dense.cpp)。補グラフを生成し、整数の行演算で格子の指数を計算します。[出力](hamilton/flux_dense.txt)と上記の入力2,664件を再生成して照合します。 |
| `python -B check.py --cpp critical` | [次数の境界](hamilton/critical.cpp)。4・6・8・10頂点の全グラフと、12頂点の辺極小なグラフおよび2例の拡張で、実際の閉路の差の階数を求めて[出力](hamilton/critical.txt)と照合します。 |
| `python -B check.py --cpp hosts` | 最小次数、完全多部グラフ、二つの完全グラフ間の辺の条件。 |
| `python -B check.py --cpp trees` | 道の森による短い証明と、保存済みの重複対に対する摂動係数の照合。 |
| `python -B check.py --cpp invariants` | [全506,116対の初めて分かれる次数](ising/separation.txt)、[62候補からの選択](ising/shortlist.txt)、[行列からの追加の整数](ising/scalar.txt)を一から計算します。 |
| `python -B check.py --atlas` | [総覧の検査](atlas/src/recheck.py)で保存済みの表と34例の証拠を再確認します。大きなファイルを読む時間がかかります。 |

`--cpp` のみで全13組を検査します。C++17 でコンパイルできる GNU C++ 互換コンパイラが必要です。既定は `g++` です。別の実行ファイルは環境変数 `CXX` に指定できます。追加オプションは一つずつ `--cxxflag=-march=native` のように渡します。実行ファイルと再生成する CSV は一時フォルダに作ります。保存済みの出力を上書きしません。

すべての依存関係が使える場合は以下で同じ検査を通せます。複数の検査には数分から数十分かかるものがあります。

```sh
python -B check.py --all
```

10頂点までの[旧方式での直接列挙](hamilton/transitions10.txt)をやり直す場合は、`hamilton` 内で `g++ -std=c++17 -O3 -UNDEBUG transitions.cpp -o transitions` に続いて `./transitions 10` を実行します。手元で約70分かかったため通常の一括検査から外しました。`--cpp paths` は旧方式で9頂点まで、`--cpp turns` は[道の端点を部分集合ごとに計算する方式](hamilton/paths_by_pairs.cpp)で10頂点までを調べます。

## どこまでやり直すか

- **全長の重複を持つ対**　[8頂点](atlas/results/collisions_8.txt)、[9頂点](atlas/results/collisions_9.txt)、[10頂点](atlas/results/collisions_10.txt)、[11頂点](atlas/results/collisions_11.txt)、[12頂点](atlas/results/collisions_12_0_110.txt)、[13頂点](atlas/results/collisions_13_0_143.txt)の保存表を読みます。同じ行の代表が $k$ 個なら全 $\binom{k}2$ 対を調べます。12・13頂点で $2b_3<\binom n3$ の行だけは全符号反転分も加えます。次数の異なる項を足した $J$ は奇数次項の符号を反転した値も別に調べます。
- **下限の独立確認**　[euler.py](ising/euler.py) は全数表や C++ の検査対象を読みません。6対の符号を数値から復元して全長を数え直し、全ての連結偶グラフを別の方法で生成して最小次数を確認します。これだけで検証できるのは具体例が与える下界です。
- **元の全数列挙**　上記の `--all` は、全切替同型類の生成を最初からやり直す処理を含みません。元の列挙、入力表の完全性の確認、その他の研究ごとの環境は[総覧の索引](atlas/README.md)と[総覧第38〜42節](atlas/output/pdf/ncv.pdf)を参照してください。`--atlas` は保存表と証拠の再検査です。
- **証明の範囲**　任意のグラフに関する証明や漸近的な主張について、有限例の一致だけから一般の場合を結論することはできません。一般の場合の論証は各原稿にあります。コードの正常終了は査読や形式証明を意味しません。

## 原稿と図

三角形の[操作例](h_supplement/20261230-triangle-energy.html)は `python -B check.py --page` で3ボタンと9,025通りを比較します。追加の直接対角化は `python -B h_supplement/phase_projection.py --numpy` です。最大誤差の末尾は環境により変わります。

`h_supplement`、`hamilton`、`ising` の独立原稿は同名の TeX と PDF を配布しています。XeLaTeX を各ディレクトリで2回実行します。`forest_short.tex` は旧稿に挿入する断片です。日本語の原稿では游明朝・游ゴシックまたは Noto CJK、英語は Latin Modern、図入りの原稿では TikZ を使います。例えば `ising` では次のように実行できます。

```sh
xelatex -no-shell-escape tails.tex
xelatex -no-shell-escape tails.tex
```

既存のハッシュと照合するときは、組版は別コピーで行ってください。TeX のバージョンや PDF の作成日時でバイト列が変わります。HTML は単体でダウンロードして開けます。
