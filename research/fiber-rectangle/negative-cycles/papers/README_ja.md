# 符号付きグラフに関する独立 3 論文

柴原勇太（東京理科大学）

以下の 3 編の英文論文は、それぞれ独立して通読できる構成になっている。

## 1. [負閉路数が見落とすもの（What negative cycle counts miss）](From_cycle_counts_to_tunnelling.pdf)（3 頁）

ハミルトン閉路と除去可能閉路の問題から出発し、長さ別の負閉路数ベクトル $b(\sigma) = (b_j)$ がどれだけの情報を失うかを論じる。完全二部グラフ $K_{4,8}$ 上の 2 つの符号付け $S_0, S_1$ は同じ負閉路数ベクトル $(88, 672, 2512)$ を持つが、頂点素な負 4 閉路対の個数 $D$ が $340$ と $356$ で異なり、交換ハミルトニアンの 2 次基底エネルギー係数に $8/105$ の差を生む。

13 スピン模型では、負 6 閉路数が 48 だけ異なる 2 つの符号付き完全グラフを比較する。弱横磁場極限のトンネル分裂比は $\gamma^+/\gamma^- \approx 1.04798$ となり、列数 $N \to \infty$ の有限サイズ展開をモチーフ多重ゼータ値へ持ち上げると、深さ 2 の楕円不変量 $j = 1728$ および単一の反復 Ihara 括弧の評価列 $L_m$ が現れる。全深さでの非消滅 $L_m \ne 0$ は未解決予想である。

## 2. [符号付きグラフの負閉路数ベクトルに関する 2 つの予想（Two conjectures on negative cycle vectors of signed graphs, v9）](ncv_preview_v9.pdf)（17 頁）

完全グラフ $K_n$ の切替非同型な符号付けで同一の負閉路数ベクトルを共有する族の多重度、および 3 行完全二部グラフの場合を扱う改訂稿第 9 版である。$n \ge 8$ に対して多重度下界 $2^{\lfloor n/8 \rfloor}$ を証明している。付録 A に本稿の結果に対する Lean 4 形式化の記録を収める。

## 3. [ハミルトン閉路の符号と除去可能な正閉路（Hamiltonian signs and removable positive cycles）](Hamiltonian_signs_and_positive_cycles.pdf)（10 頁）

Zaslavsky の問題集第 6 節の問い 6.1 および問い 6.3 を扱う。

- **問い 6.1・予想 6.1**：第 8 節で、非平衡ハミルトン符号付きグラフが指定符号のハミルトン閉路を強制しない反例（かつ例外候補リストに属さない例）を構成し、第 9 節で独立ランダム符号モデルにおける確率評価を与える。
- **問い 6.3**：Conlon の仮定（位数 6 以上・最小次数 4 以上の 3 連結単純グラフ）のもとで、任意の符号付けに対し、頂点除去後も非空連結かつ辺除去後も 2 連結を同時に保つ**正閉路**の存在を証明する。負閉路版については任意の大きさの最小次数で反例を構成する。

## 再現手順

本ディレクトリで Python 3.10 以上（標準ライブラリのみ）および LaTeX を用いて以下を実行する。

```sh
python3 -B verify_overview.py | diff -u overview_checks.txt -
pdflatex From_cycle_counts_to_tunnelling.tex
pdflatex Hamiltonian_signs_and_positive_cycles.tex
```
