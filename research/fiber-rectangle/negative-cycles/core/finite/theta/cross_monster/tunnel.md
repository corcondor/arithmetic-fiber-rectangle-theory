# 反転経路を閉じるとトンネル差の全てのべきが現れる

2026年12月31日。柴原勇太の第III部をもとにした補遺。未査読。ここでは行交換模型から離れ、[第III部](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/core/soliton.tex) の最短反転経路和そのものを使う。

## 1　最短反転経路を有向閉歩道に変換する

$h$ 行 $N$ 列の二表 $T_+,T_-$ と、平衡行スピン $s$ の集合 $\mathcal B$ を考える。$h$ は偶数、$N$ は $2h$ より大きい奇数、行和は $-1$。各表 $\sigma=\pm1$ について電荷は $v_j=s\cdot (T_\sigma)_{\cdot j}$、$D_k=k(N-k)$ とする。第III部の反転経路和の正規化した差は

$$
F(z)=\sum_{\sigma,s}\frac{\sigma}{|\mathcal B|}
\frac1{N!}\sum_{\pi\in S_N}\prod_{k=1}^{N-1}
\frac{D_k}{D_k+z\sum_{i=1}^k v_{\pi(i)}} .
$$

$F(1)=\Delta\gamma_N/A_N$ は弱磁場の最低二準位の分裂の先頭係数の差を $A_N=N/(2^{N-1}(N-1)!)$ で割った量である。$z$ は補助変数で、一般の値に同じ物理的解釈を与えない。

有向グラフの頂点は $(\sigma,s,S)$、$S$ は反転済みの列の部分集合である。行を出発点、列を終点として、重み付き隣接行列 $B(z)$ を次の二種類の辺で作る。

- $\sigma,s$ は固定し、$S\to S'=S\cup\{j\}$ で $j\notin S$。$k=|S'|$ として、重みは $\frac1{N-k+1}\frac{D_k}{D_k+z\sum_{i\in S'}v_i}$。$k=N$ のとき後半の比を1とする。
- 各終点から、全ての始点 $(\sigma',s',\varnothing)$ に戻す。重みは $\sigma'/|\mathcal B|$ とする。

後者は差を記録するために加えた階数1の演算である。実際の Hamiltonian にこの辺があるとは仮定していない。

$L=N+1$ とする。全ての有向辺は階層を1だけ進めるので、閉歩道の長さは $L$ の倍数に限られる。階層0を出て戻る一巡の行列は、各始点からの正の経路和を縦に並べた列と、終点からの戻り重みを並べた行の積である。この階数1以下の行列のトレースはちょうど $F(z)$。行列積のトレースを巡回させると、どの階層を始点にしても $k$ 巡の寄与は同じになる。従って

$$
\operatorname{Tr} B(z)^r=\begin{cases}
L F(z)^k&r=kL,\quad k\ge1,\\
0&L\nmid r .
\end{cases}
$$

同値に $\det(I-tB(z))=1-t^L F(z)$。経路和自体はこの初等的な行列式ですでに取り出せる。

## 2　全次数をモンスター群の指標で展開する

[主稿](README.md) の $H_g$ と $F_{r,g}$ を使い、頂点の二乗零変数を付けずに

$$
Z_g(t,q;z)=\det H_g(tB(z),q)
$$

と置く。対数を展開すると

$$
\boxed{-k[t^{kL}]\log Z_g=F_{kL,g}(T_g(q))\,F(z)^k.}
$$

従って [Borcherds のねじれた分母公式 (8.3)](https://math.berkeley.edu/~reb/papers/monster/monster.pdf) から、任意の $m,k\ge1$ で

$$
\boxed{
-[t^{kL}q^m]\log Z_g
=L F(z)^k\sum_{d\mid\gcd(kL,m)}
\frac1d\,c_{g^d}(kLm/d^2).
}
$$

$m=1$ なら $L c_g(kL)F(z)^k$ に簡約される。$k$ は同じ差を記録する閉歩道の周回数である。これは先頭係数の $k$ 乗であり、高次摂動係数そのものを計算したわけではない。

## 3　13スピンで負の六角形と分裂の差を同一の行列で読む

正積または負積の全8列に全負列1本を加えた二表を取り、差は正積側から負積側を引く。$N=9$、$L=10$。テータ関数による補遺の記号で $[z^4]F=8\beta_{4,9}\Delta b_6$、$\Delta b_6=48$。従って

$$
\begin{aligned}
-[t^{10}q]\log Z_g(t,q;1)&=10c_g(10)\frac{\Delta\gamma_9}{A_9},\\
-[t^{10}q z^4]\log Z_g(t,q;z)&=80c_g(10)\beta_{4,9}\Delta b_6 .
\end{aligned}
$$

$c_1(10)=22567393309593600$、$c_{2B}(10)=-37122048$。同じ行列式で $z=1$ の評価と $z^4$ の抽出が異なる量を与える。

標準 Python で python3 -B tunnel.py を実行する。各平衡 $s$ に同じ電荷分布が現れるので電荷ごとの反転個数にまとめ、正積側 $2\cdot8\cdot2=32$ 状態、負積側 $5\cdot2\cdot5=50$ 状態の計82状態で検査した。重みには未反転の同電荷の列数を乗じる。全ての開始頂点から長さ20まで独立にトレースを計算し、$F(1)=1111311706387/11237826600000$、$[z^4]F=73177997993/1960368480000$ との照合に成功した。出力は tunnel.txt を参照。

