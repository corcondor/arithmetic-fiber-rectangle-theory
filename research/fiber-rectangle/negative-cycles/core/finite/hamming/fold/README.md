# 二進展開の 1 の個数による非消滅条件

2027年1月1日。柴原勇太（corcondor）の単一反復括弧に関する研究をもとに ChatGPT が作成した証明案と検証コード。未査読。

## 結果

$G_m=\operatorname{ad}_{\sigma_3}^{m-1}\sigma_5$、$L_m=L_{G_m}$ とする。$s_2(t)$ は正整数 $t$ の二進展開に含まれる 1 の個数とする。$m>0$、$t>0$ で $L_m=0$ なら、対応する行の **周期156の下限** を満たす。

| $m$ | 周期52の下限 | 周期156の下限 | 非消滅を保証できる範囲 |
|---|---:|---:|---|
| $t$ | 13 | 13 | $s_2(t)\le12$ |
| $7t$ | 12 | 12 | $s_2(t)\le11$ |
| $49t-1$ | 13 | 13 | $s_2(t)\le12$ |
| $49t+13$ | 10 | 16 | $s_2(t)\le15$ |
| $49t+29$ | 12 | 16 | $s_2(t)\le15$ |

各下限は、下記の合同条件だけを課した正整数 $t$ における厳密な最小値である。等号を実現する整数は [fold52.txt](fold52.txt) に載せた。実際の零点の存在を意味しない。$t=0$ では最初の3行は $m\le0$、最後の2行は $m=13,29$ で、いずれも法53の条件を満たさない。任意に大きい指数を扱えるが、1の個数が下限以上の全ての整数を排除するには別の議論が必要である。

## 入力と合同式

以下のリンクは [既稿の固定版](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/tree/55258d92b041d575b64a90161e2deda216f9e792/research/fiber-rectangle/negative-cycles/core/finite) を参照する。[第5稿のスカラー合同式](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/55258d92b041d575b64a90161e2deda216f9e792/research/fiber-rectangle/negative-cycles/core/finite/fifth/scalar.md) より、素数 $p\ge5$ と $1\le j\le p-2$ について

$$
L_{j+kp}\equiv\lambda_p(j)^k L_j\pmod p\qquad(k\ge0).
$$

$U_p=\{j:p\mid L_j\}$、$W_p=\{j:\lambda_p(j)=0\}$ をこの範囲で取る。整数零点なら全ての対象素数で $m\bmod p\in R_p=\{0,p-1\}\cup U_p\cup W_p$ である。特に $m< p$ で $W_p$ だけに入る場合も候補に残す。この緩め方によって零点を取りこぼすことはない。

| 周期 | $p$ | $U_p$ | $W_p$ |
|---|---:|---|---|
| 52 | 5 | ∅ | 3 |
| 52 | 53 | 23 | ∅ |
| 52 | 157 | ∅ | 49, 88, 115 |
| 52 | 1613 | 148, 674 | ∅ |
| 52 | 2731 | 835 | 1744 |
| 52 | 8191 | 7489 | 6691 |
| 156で追加 | 7 | ∅ | 1 |
| 156で追加 | 13 | ∅ | 5, 9 |
| 156で追加 | 79 | 24 | ∅ |
| 156で追加 | 313 | ∅ | ∅ |
| 156で追加 | 1249 | 1168 | ∅ |
| 156で追加 | 3121 | ∅ | 789, 1772, 3020 |

出典は、1613以下が[第6稿の表](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/55258d92b041d575b64a90161e2deda216f9e792/research/fiber-rectangle/negative-cycles/core/finite/sixth/spectrum.txt)、2731と3121が[第7稿の表](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/55258d92b041d575b64a90161e2deda216f9e792/research/fiber-rectangle/negative-cycles/core/finite/seventh/primes.txt)、8191が[第8稿の表](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/55258d92b041d575b64a90161e2deda216f9e792/research/fiber-rectangle/negative-cycles/core/finite/eighth/primes.txt)。原表の各行では最初の4整数の後、縦棒の左が $U_p$、右が $W_p$ である。12素数とも[第8稿のプログラム](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/55258d92b041d575b64a90161e2deda216f9e792/research/fiber-rectangle/negative-cycles/core/finite/eighth/exact.cpp)を各素数で再実行し、原表と全列が一致した。

## 周期52の証明

$Q=2^{52}-1=3\cdot5\cdot53\cdot157\cdot1613\cdot2731\cdot8191$。最初の6素数の条件を中国剰余定理で合わせ、法3は自由にすると、法 $Q$ の $m$ の候補は $3\cdot3\cdot3\cdot5\cdot4\cdot4\cdot4=8640$ 個。各 $m=At+B$ で $A$ は法 $Q$ で可逆なので、これを $t$ の候補に戻せる。

任意の $t>0$ を相異なる 2 の冪の和に書く。指数を52で割った余りに替え、同じ指数 $i$ が二つある間は、これを $i+1\bmod52$ 一つにまとめる。和の法 $Q$ での値は変化しない。項数は毎回一つ減り、空にはならない。従って最後は $1,\dots,Q$ の中の一意な代表となる。**剰余0には $Q$ を使う**。代表の1の個数は $s_2(t)$ 以下であり、逆に各代表そのものが正の $t$ として使える。よって8640個を比較すれば正確な最小値が得られる。

## 周期156の証明

12素数全てで $2^{156}\equiv1\pmod p$。$s_2(t)=w$ とし、二進展開の各指数を52で割った余りの **繰り上げ前の多重集合** を考える。最終代表から逆に $i$ を $i-1\bmod52$ 二つに分ける操作を必要なだけ繰り返すと、この多重集合を復元できる。重み $w$ の候補は、重み $w$ の最終代表と、重み $w-1$ の候補全てに1回の逆操作を施した結果との和集合である。これは元の繰り上げ列を逆順にたどれば従う。重複する指数を許したまま候補の漏れを防ぐ。

各出現 $i$ に対し $i,i+52,i+104$ から独立に一つ選べば、法156で可能な元の指数を網羅する。探索の負担を減らすため、多重集合を二分して左右の部分和 $x,y$ を別々に列挙する。法 $313\cdot1249$ では $A$ が可逆で、$x+y$ の許容剰余が $2\cdot3=6$ 個になる。左の部分和を剰余別に全て保存し、右の各部分和と組めるものだけを取り出す。これが出力の `partial lifts` で、重複を含む。残りの追加素数 $3121,79,13,7$ は $A(x+y)+B$ に直接適用する。$A=7,49$ の場合も法7で割り算はしない。

最初の3行については周期52での下限と同じ重みで、12素数全ての条件を満たす証人が得られる。残り2行では重み15までそれぞれの候補を全て排除でき、重み16で証人がある。各証人は二進展開と12素数での剰余を直接検査する。従って表の最小値が確定する。

## 再現

[fold52.py](fold52.py) は Python 3.10 以上の標準ライブラリだけで動く。既定では上表の $U_p,W_p$ を入力として、素数性、周期、中国剰余定理、繰り上げ、指数の持ち上げ、最小値とその証人を検証する。最適化オプションは使わない。

```sh
python3 -B fold52.py | diff -u fold52.txt -
```

入力表も独立に再計算するには、[第8稿の逆向き漸化式](https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/55258d92b041d575b64a90161e2deda216f9e792/research/fiber-rectangle/negative-cycles/core/finite/eighth/method.md)を全ての $j$ に対し補間せず直接実行する。演算量は各素数で $O(p^3)$ なので、大きな素数では時間がかかる。次の1行目は小さい素数の検査、2行目は全ての素数の検査である。

```sh
python3 -B fold52.py --check-primes 5 7 13 53 79 157 313
python3 -B fold52.py --check-primes 5 53 157 1613 2731 8191 7 13 79 313 1249 3121
```

大きい素数も含めて高速に再計算する場合、上記固定版の `core/finite/eighth/` 内で次を実行する。

```sh
c++ -O3 -std=c++17 -march=native exact.cpp -o exact
for p in 5 53 157 1613 2731 8191 7 13 79 313 1249 3121
do
  ./exact "$p" "$p"
done
```
