# クロネッカーのデルタから標準基底へ

柴原勇太（Yuta Shibahara、GitHub [corcondor](https://github.com/corcondor)）の研究記録。2026年12月29日。以下は本人が説明した発想の順序と、照合できる公開稿の所在を分けて残したものです。数学上の優先権や独立査読についての認定は行っていません。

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

## Provenance in English

Yuta Shibahara proposed both steps of the dimension proof, using cycle-character orthogonality as a Kronecker delta and extracting each standard coordinate vector by a signed average. AI assisted with checking and exposition. Shibahara had also proposed using the histogram of negative triangle incidences. Thomas Zaslavsky's comments prompted a shorter proof for the two trees. The neighborhood-degree identity was then suggested by ChatGPT. Shibahara subsequently proposed exploring the connections to Fourier series, quantum mechanics, perturbation theory and arithmetic mixed differences, and applying the orthogonality argument to Conjecture 6.1. The subsequent models, examples, proofs and computations were developed with AI assistance. These statements document the development of this project and make no claim to priority for established methods.
