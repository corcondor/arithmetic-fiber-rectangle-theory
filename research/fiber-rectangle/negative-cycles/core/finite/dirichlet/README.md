# ディリクレ畳み込みによる乗法分解 $L = A * B$ の $p$ 進付値構造と動く楕円曲線族

**原案・研究主導は柴原勇太（corcondor）。柴原勇太と AI の共同研究。** 2027 年 1 月 3 日。未査読・Lean 未形式化。

[検算プログラム](verify.py) ｜ [検算出力](verify.txt) ｜ [前稿（高階差分と複素作用）](../newton/README.md) ｜ [双対距離と長方形](../codes/README.md) ｜ [素数歩の合同式](../fifth/scalar.md) ｜ [比の補間定理](../eighth/lift.md)

**柴原の単一反復括弧非消滅予想（全ての $n \ge 1$ で $L_n \ne 0$）は引き続き未解決である。** 本稿は、柴原が導入した乗法部分 $A(n) = \prod_{p^a \parallel n} L_{p^a}$ と素因数間の相関 $B = L * A^{-1}$（およびディリクレ対数キュムラント $\kappa = \log_* L$）について、相関側 $B, \kappa$ の $p$ 進付値を構造的に制御する諸定理を証明し、あわせて動く楕円曲線族 $E_\gamma : y^2 = 4x^3 - \tfrac13 x - \gamma$ を通じた Fuselier（2008）およびレーマー予想との接続を全素数 $p \ge 5$ に拡張する。

---

## 0　結論の要約

1. **$n = 30$ での強い相殺と $p = 2, 3$ の鏡映障害（定理 1）。** 生の整数列 $L_n$ では $v_2(L_n) \sim 3n$、$v_3(L_n) \ge v_3((n-1)!) \sim n/2$ が添字に関して線形（積に関して超加法的）に増えるため、$v_p(L_n) \gg v_p(A_L(n))$ が必然的に起こり、相関側 $B_L$ は $-A_L$ を打ち消す向きに強制される。実際、平方因子を持たない合成数 $n = p_1 \cdots p_k$ に対して、過剰付値 $\Delta_p(d) = v_p(L_d) - v_p(A_L(d))$ が $\min_{\omega(d) \ge 2}\Delta_p(d) > v_p(k-1)$ を満たす限り
   $$
   v_p(B_L(n)) = v_p(A_L(n)) + v_p(k-1),\qquad v_p(\kappa_L(n)) = v_p(A_L(n)) + v_p((k-1)!)
   $$
   が厳密に成り立つ（$p=2$ で $n \le 330$ の全 136 例、$p=3$ で $6, 10$ の倍数を除く全 110 例で例外なし）。$p=3$ では $d = 6, 10$ だけが $\Delta_3 = -2$ となり、その倍数（全 26 例）では $v_3(B_L(n)) = v_3(A_L(n)) - 2$ となる。$n = 30$ の 5 項の 3 進付値 $(9, 7, 7, 9, 7)$ が 17 まで上がるのは、$d = 6, 10, 30$ の 3 項が $L_5 L_6 + L_3 L_{10} - (L_5 L_6 + L_3 L_{10}) = 0$ と恒等的に打ち消し合い、残りが $v_3(L_{30}) \ge v_3(29!) = 13$ の超加法的ドリフトに引き上げられるためである。
2. **ドリフト除去整数列 $\widetilde{L}_n \in \mathbb{Z}$ と 2 進自動分離（定理 2）。** 既知の 2 進・3 進整性（[二進残差](../binaryresidue/README.md)、[三進整性 1](../equalmark/tern1.md)・[同 2](../equalmark/tern02.md)）から、
   $$
   \widetilde{L}_n := \frac{L_n}{2^{2(n-1)+v_2((n-1)!)} \cdot 3^{v_3((n-1)!)}} = \frac{L_n}{2^{3(n-1)-s_2(n-1)} \cdot 3^{(n-1-s_3(n-1))/2}}
   $$
   は全ての $n \ge 1$ で厳密な整数であり、$p \ge 5$ の付値を完全に保ったまま $p = 2, 3$ の線形ドリフトだけを除去する。一意最小付値による分離件数（$p \le 97$）は、$n \le 60$ で $12/34 \to 31/34$（真約数 $d < n$ が最小となる件数は $6/34 \to 21/34$）、$n \le 330$ で $110/246 \to 197/246$ に跳ね上がる。ただしこれは事後的な付値比較であり、非循環的な非消滅証明には $v_p(B)$ の独立した下界が要る。
3. **$p^M$ 進タイヒミュラー周期性（定理 3）。** 任意の素数 $p \ge 5$、$r \in \{1, \dots, p-2\} \setminus W_p$（$r \in U_p$ を含む）、任意の精度 $M \ge 1$ に対して、[比の補間定理](../eighth/lift.md)から
   $$
   \boxed{L_{n + p^M} \equiv \omega_p(\lambda_p(r))\, L_n \pmod{p^M}, \qquad L_{n + e_p(r) p^M} \equiv L_n \pmod{p^M}}
   $$
   が全ての $n \equiv r \pmod p$ で成立する。ここで $\omega_p(\lambda_p(r)) \in \mathbb{Z}_p^\times$ は $p$ 曲率固有値 $\lambda_p(r) \in \mathbb{F}_p^\times$ のタイヒミュラー持ち上げ、$e_p(r) = \operatorname{ord}_{\mathbb{F}_p^\times}(\lambda_p(r)) \mid p-1$ である。
4. **$p^M$ 進相関消滅定理（定理 4、非循環的な $v_p(B)$ 下界）。** $p \ge 5$ で $1 \notin W_p$、$e_p = \operatorname{lcm}_{r \notin W_p} e_p(r)$ とする。任意の素数 $q \equiv 1 \pmod{e_p p^M}$、$a \ge 1$、および $\gcd(q, m) = 1$ を満たし全約数 $d \mid m$ が特異類 $\{0, -1\} \cup W_p$ を避ける（または $v_p(L_{q^b d}) \ge M$ となる）合成構成に対して
   $$
   \boxed{v_p\big(B_L(q^a m)\big) \ge M, \qquad v_p\big(\kappa_L(q m)\big) \ge M \ \ (m \text{ が平方因子なし})}
   $$
   が構造的に成り立つ。例えば $p = 5$、$q = 251 \equiv 1 \pmod{250}$ では $v_5(B_L(502)) = 3$ となる。
5. **割り切る素数での厳密還元とシフト列 $M_n = L_{n-1}$（定理 5）。** 任意の素数 $p \ge 5$ と合成数 $n = p^a m$（$a \ge 1, p \nmid m, m \ge 2$）に対し
   $$
   B_L(p^a m) \equiv (-1)^{a-1} L_p^a \big(A_L^{-1}(m) - B_L(m)\big) \pmod p
   $$
   が成り立つ（281/281 例一致）。さらに構造的零点 $n \equiv -1 \pmod p$ に揃えたシフト列 $M_1 = 1,\ M_n = L_{n-1}\ (n \ge 2)$ では、合成数 $n$ を割る全ての素数 $p \ge 5$ について $p \mid B_M(n)$ が無条件に成立する（298/298 例一致）。
6. **スペクトル測度公式と法 5 の閉形式（定理 6）。** 周期 $Q_p = p e_p$ の既約剰余群 $G_p = (\mathbb{Z}/Q_p\mathbb{Z})^\times$ は $\gcd(|G_p|, p) = 1$ を満たす。$1 \notin W_p$ のとき、$L_n \bmod p$ の周期部分 $f_p$ のディリクレ指標展開 $\mu_p(\chi) = \widehat{f}_p(\chi)$ は総質量 $\sum_\chi \mu_p(\chi) = 1$ の測度を定め、平方因子を持たない合成数 $n = q_1 \cdots q_k$（初期例外集合 $S_p^{\mathrm{init}}$ の約数を含まない）上で
   $$
   B_L(n) \equiv \mathbb{E}_{\mu_p}\!\left[\prod_{i=1}^k \big(\chi(q_i) - \mathbb{E}_{\mu_p}[\chi(q_i)]\big)\right] \pmod p, \qquad
   \kappa_L(n) \equiv \operatorname{cum}_{\mu_p}\!\big(\chi(q_1), \dots, \chi(q_k)\big) \pmod p
   $$
   が成り立つ。すなわち $B_L$ は**中心モーメント**、$\kappa_L$ は**連結キュムラント**そのものである。ラマヌジャン $\tau(n)$ のような Hecke 固有形式ではスペクトル階数（$\widehat{f}_p(\chi) \ne 0$ の個数）が $1$ で $B \equiv 0$ となるのに対し、$L_n$ のスペクトル階数は $p = 5, 7, 11, 13$ で $3/4, 12/12, 38/40, 44/48$ とほぼ最大階数である。法 5 では $\gcd(n, 30) = 1$ の全平方因子なし合成数について $B_L(n) \bmod 5$ がガウス整数による閉形式と偶奇判定則で完全に記述できる。
7. **動く楕円曲線 $E_\gamma$ による Fuselier 恒等式の全素数拡張（定理 7）。** 微分方程式 $\rho'' = 2\rho(1 - u\rho)$ に付随する動く楕円曲線 $E_\gamma : y^2 = 4x^3 - \tfrac13 x - \gamma$ と非平方剰余対 $E_\gamma^{(\eta)} : y^2 = 4x^3 - \tfrac{\eta}{3} x - \gamma$ について、$\gamma = 0$（$j = 1728$）を和に含めると、全ての素数 $p \ge 5$（$p \bmod 12$ の 4 剰余類すべて）および任意の偶数重み $2k \ge 4$ で
   $$
   \operatorname{tr}\!\big(T_p \mid S_{2k}(\mathrm{SL}_2(\mathbb{Z}))\big)
   = -1 - \lambda_0(2k, p)
   - \frac12 \sum_{\substack{\gamma \in \mathbb{F}_p \\ 729\gamma^2 \ne 1}} G_{2k}\!\big(a(E_\gamma), p\big)
   - \frac12 \sum_{\substack{\gamma \in \mathbb{F}_p \\ 729\gamma^2 \ne \eta^3}} G_{2k}\!\big(a(E_\gamma^{(\eta)}), p\big)
   $$
   が厳密に成立する（$5 \le p \le 109$ の全 27 素数、重み 12 の $\tau(p)$ と重み 16 の $\Delta E_4$ で全件一致）。

---

## 1　設定と乗法・相関分解

元の単一反復括弧 $G_n = \operatorname{ad}_{\sigma_3}^{n-1}\sigma_5$ の整数係数 $L_n$（$L_1 = 1, L_2 = -36, L_3 = 1728, L_4 = 144000, \dots$）に対し、
$$
A_L(1) = 1, \qquad A_L(n) = \prod_{p^a \parallel n} L_{p^a}, \qquad B_L = L * A_L^{-1}
$$
と定める。$A_L(1) = 1$ よりディリクレ逆元 $A_L^{-1}$ と相関列 $B_L$ はすべて整数値であり、
$$
L_n = \sum_{d \mid n} A_L(n/d) B_L(d), \qquad B_L(1) = 1, \qquad B_L(p^a) = 0 \ \ (a \ge 1)
$$
が成り立つ。平方因子を持たない $n = p_1 \cdots p_k$ では、ディリクレ対数 $\kappa_L = \log_* L$ の値は集合分割 $\Pi_k$ にわたる厳密な整数キュムラント
$$
\kappa_L(p_1 \cdots p_k) = \sum_{\pi \in \Pi_k} (-1)^{|\pi|-1} (|\pi|-1)! \prod_{S \in \pi} L_{\prod_{i \in S} p_i}
$$
である（Barbero–Cerruti–Murru, arXiv:2004.06923 の畳み込み・加法同型と同型な Bell 多項式構造）。

---

## 2　定理 1：$p = 2, 3$ における鏡映障害と $n = 30$ の完全解明

平方因子を持たない合成数 $n = p_1 \cdots p_k$（$k \ge 2$）を考える。各素数 $p_i$ で $A_L^{-1}(p_i) = -L_{p_i}$、かつ $A_L^{-1}$ は乗法的なので、$d \mid n$ で $A_L^{-1}(d) = (-1)^{\omega(d)} A_L(d)$ である。これを $B_L(n) = \sum_{d \mid n} L_d A_L^{-1}(n/d)$ に代入すると、$\omega(d) = 0$（$d = 1$）と $\omega(d) = 1$（$d = p_i$）の計 $k + 1$ 項がすべて $\pm A_L(n)$ となり、
$$
B_L(n) = (-1)^{k-1}(k - 1) A_L(n) + \sum_{\substack{d \mid n \\ \omega(d) \ge 2}} (-1)^{k - \omega(d)} L_d A_L(n/d)
\tag{1}
$$
を得る。過剰付値 $\Delta_p(d) := v_p(L_d) - v_p(A_L(d))$ とおけば、各項 $d$ の $p$ 進付値は $v_p(A_L(n)) + \Delta_p(d)$ である。

### 定理 1（超加法的ドリフトによる鏡映則）

平方因子を持たない合成数 $n = p_1 \cdots p_k$（$k \ge 2$）と素数 $p$ に対し：

1. $\min_{d \mid n,\, \omega(d) \ge 2} \Delta_p(d) > v_p(k - 1)$ ならば
   $$
   v_p(B_L(n)) = v_p(A_L(n)) + v_p(k - 1).
   $$
2. $\min_{d \mid n,\, \omega(d) \ge 2} \Delta_p(d) > v_p((k - 1)!)$ ならば
   $$
   v_p(\kappa_L(n)) = v_p(A_L(n)) + v_p((k - 1)!).
   $$

**証明。** (1) の第 1 項の付値は $v_p(A_L(n)) + v_p(k-1)$ であり、仮定により $\omega(d) \ge 2$ の全項は厳密に大きい付値を持つので 1 が従う。$\kappa_L(n)$ でも最細分割 $|\pi| = k$ が $(-1)^{k-1}(k-1)! A_L(n)$ を与え、他の全ての分割 $\pi$（$|\pi| < k$）はサイズ 2 以上のブロックを少なくとも 1 つ持つため、仮定により全ブロックの過剰付値が $v_p((k-1)!) \ge v_p((k-1)!) - v_p((|\pi|-1)!)$ を厳密に超え、2 が従う。$\square$

**$p = 2, 3$ への適用と $n = 30$ の構造。** 既稿により $S_m = L_m / (4^{m-1}(m-1)!) \in \mathbb{Z}_2 \cap \mathbb{Z}_3$（[二進残差](../binaryresidue/README.md)、[三進整性](../equalmark/tern1.md)・[同 2](../equalmark/tern02.md)）なので、全ての $m \ge 1$ で
$$
v_2(L_m) \ge 3(m-1) - s_2(m-1), \qquad v_3(L_m) \ge v_3((m-1)!) = \frac{m - 1 - s_3(m-1)}{2}
$$
が成り立つ。$m$ について線形の増大は積 $ab$ に対して超加法的（$ab - 1 \gg (a-1) + (b-1)$）なので、大きな合成数では常に $v_2(L_d) \gg v_2(A_L(d))$ および $v_3(L_d) \gg v_3(A_L(d))$ となる。

* **$p = 2$**：$n \le 330$ の平方因子を持たない全 136 個の合成数で、$v_2(B_L(n)) = v_2(A_L(n)) + v_2(k-1)$ と $v_2(\kappa_L(n)) = v_2(A_L(n)) + v_2((k-1)!)$ の両方が例外なく成立する（136/136）。
* **$p = 3$**：$n \le 330$ の平方因子を持たない合成数のうち $\Delta_3(d) < 0$ となるのは $d = 6$（$\Delta_3(6) = 3 - 5 = -2$）と $d = 10$（$\Delta_3(10) = 4 - 6 = -2$）の 2 個のみである。
  * $6 \nmid n$ かつ $10 \nmid n$ の全 110 個では $v_3(B_L(n)) = v_3(A_L(n)) + v_3(k-1)$ と $v_3(\kappa_L(n)) = v_3(A_L(n)) + v_3((k-1)!)$ が一致する（110/110）。
  * $6 \mid n$ または $10 \mid n$ の全 26 個では、式 (1) の最小付値項が $d = 6$ または $d = 10$（両方で割れる $30m$ では $L_6 L_5 + L_{10} L_3$ で $v_3(L_6 L_5 + L_{10} L_3) = 7 = v_3(A_L(30)) - 2$）によって決まり、全 26 個で $v_3(B_L(n)) = v_3(A_L(n)) - 2$、$v_3(\kappa_L(n)) = v_3(A_L(n)) - 2 + v_3((k-2)!)$ が厳密に成り立つ（26/26）。

**$n = 30$ の解剖。** $L_{30} = A_L(30) + L_5 B_L(6) + L_3 B_L(10) + L_2 B_L(15) + B_L(30)$ の 5 項の 3 進付値 $(9, 7, 7, 9, 7)$ のうち、最小値 7 をとる 3 項は法 $3^9$ で
$$
L_5 B_L(6) \equiv L_5 L_6, \qquad L_3 B_L(10) \equiv L_3 L_{10}, \qquad B_L(30) \equiv -(L_5 L_6 + L_3 L_{10}) \pmod{3^9}
$$
となって**代数的に恒等相殺**し、さらに残りの和も $v_3(L_{30}) \ge v_3(29!) = 13$（実測 17）という超加法的ドリフトにより必ず高次まで打ち消し合う。つまり生の $L_n$ では、$p = 2, 3$ の一意最小付値判定は大きな合成数では構造的に働かない。

---

## 3　定理 2：ドリフト除去整数列 $\widetilde{L}_n$

$p = 2, 3$ でのみ生じる普遍的な線形ドリフトを取り除き、$p \ge 5$ の整性と付値を一切変えない整数列を定義する。

$$
\widetilde{L}_n := \frac{L_n}{2^{2(n-1)+v_2((n-1)!)} \cdot 3^{v_3((n-1)!)}} = \frac{L_n}{2^{3(n-1)-s_2(n-1)} \cdot 3^{(n-1-s_3(n-1))/2}}.
$$

### 定理 2（整性と 2 進自動分離則）

1. 全ての正整数 $n \ge 1$ について $\widetilde{L}_n \in \mathbb{Z}$ であり、$v_2(\widetilde{L}_n) = v_2(S_n)$、$v_3(\widetilde{L}_n) = v_3(S_n)$、かつ全ての素数 $p \ge 5$ で $v_p(\widetilde{L}_n) = v_p(L_n)$ が成り立つ。
2. 任意の整数列 $f$（$f(1) = 1$）と異なる 2 素数の積 $n = q_1 q_2$ に対し、$f(n) = A_f(n) + B_f(n)$ の 2 進付値は $\mathbb{F}_2^\times = \{1\}$ より次を満たす：
   * $v_2(f(n)) = v_2(A_f(n)) \implies v_2(B_f(n)) \ge v_2(A_f(n)) + 1$（$A_f(n)$ が一意最小）；
   * $v_2(f(n)) < v_2(A_f(n)) \implies v_2(B_f(n)) = v_2(f(n)) < v_2(A_f(n))$（$B_f(n)$ が一意最小）；
   * 両項の 2 進付値が一致する（相殺が起きる）のは $v_2(f(n)) > v_2(A_f(n))$ のときに限る。

**証明。** 1 は $S_n \in \mathbb{Z}_2$（[二進残差](../binaryresidue/README.md)）と $S_n \in \mathbb{Z}_3$（[三進整性 1](../equalmark/tern1.md)・[同 2](../equalmark/tern02.md)）から直ちに従う。2 は $B_f(q_1 q_2) = f(q_1 q_2) - A_f(q_1 q_2)$ に $\mathbb{Z}_2$ の単数同士の差が常に偶数になることを適用すればよい。$\square$

一意最小付値判定（$p \le 97$）の比較（[検算出力](verify.txt)）：

| 列 | 範囲 | 合成数総数 | 一意最小あり（任意 $d$） | 真約数 $d < n$ が一意最小 | $p \in \{2, 3\}$ のみ（任意 / 真約数） |
|---|---|---:|---:|---:|---:|
| 生の $L_n$ | $n \le 60$ | 34 | 12 | 6 | 2 / 0 |
| **$\widetilde{L}_n$** | **$n \le 60$** | **34** | **31** | **21** | **31 / 16** |
| 生の $L_n$ | $n \le 330$ | 246 | 110 | 62 | 2 / 0 |
| **$\widetilde{L}_n$** | **$n \le 330$** | **246** | **197** | **116** | **181 / 74** |

$n \le 330$ の平方因子を持たない半素数 $q_1 q_2$ 全 99 個の $\widetilde{L}_n$ での内訳は、$v_2(\widetilde{L}) = v_2(A)$（$A$ が一意最小）が 20 個、$v_2(\widetilde{L}) < v_2(A)$（$B$ が一意最小）が 42 個、タイが 37 個である。**注意点：** 事後的に $B(n) = f(n) - \sum_{d < n} A(n/d) B(d)$ を計算してから一意最小を確認する操作自体は $f(n)$ の値を使っているため、非循環的な非消滅証明にするには $v_p(B(n))$ に対する**独立な構造的下界**（次節の定理 3・4）が必要になる。

---

## 4　定理 3・4：$p^M$ 進タイヒミュラー周期性と相関消滅定理

素数 $p \ge 5$ に対し、[素数歩の合同式](../fifth/scalar.md) $L_{n+p} \equiv \lambda_p(n \bmod p) L_n \pmod p$ と [良い素数の表](../sixth/README.md) の記号 $U_p = \{1 \le r \le p-2 : p \mid L_r\}$、$W_p = \{1 \le r \le p-2 : \lambda_p(r) = 0\}$ を用いる。$r \notin W_p$ に対し $e_p(r) := \operatorname{ord}_{\mathbb{F}_p^\times}(\lambda_p(r)) \mid (p - 1)$、および $\omega_p(\lambda_p(r)) \in \mathbb{Z}_p^\times$ を $\lambda_p(r)$ のタイヒミュラー持ち上げ（$\omega_p(a) \equiv a^{p^{M-1}} \pmod{p^M}$）とする。

### 定理 3（任意精度 $p^M$ でのタイヒミュラー周期性）

任意の素数 $p \ge 5$、$r \in \{1, \dots, p-2\} \setminus W_p$（$r \in U_p$ も許す）、および任意の整数 $M \ge 1$ に対して、全ての $n \ge 1$（$n \equiv r \pmod p$）で
$$
\boxed{L_{n + p^M} \equiv \omega_p(\lambda_p(r))\, L_n \pmod{p^M}, \qquad L_{n + e_p(r) p^M} \equiv L_n \pmod{p^M}}
\tag{2}
$$
が成立する。特に $k \mapsto L_{r + e_p(r) p k}$ は $\mathbb{Z}_p$ 上の 1-Lipschitz 連続関数に一意延長される。

**証明。** [比の補間定理](../eighth/lift.md)（$s = 0, P = p$）により、$n = r + qp$（$q \ge 0$）に対して
$$
L_{r + qp} = U_q F(q), \qquad
U_q = 4^{r + qp - 1} \left(\prod_{\substack{1 \le j < r + qp \\ p \nmid j}} j\right) (r + qp + 1)\, Y_q \in \mathbb{Z}_p^\times
$$
と書ける。ここで $F(X) = \sum_{d \ge 0} a_d X^d$（$a_d \in p^d \mathbb{Z}_p$）、$Y_q = \prod_{j=1}^q R(j, q)$、$R(J, X) = \sum_{a, b \ge 0} c_{a,b} J^a X^b$（$c_{a,b} \in p^{a+b}\mathbb{Z}_p$）、かつ $R_0 := c_{0,0} \in \mathbb{Z}_p^\times$ は $-4 R_0 \equiv \lambda_p(r) \pmod p$ を満たす。$\Delta := p^{M-1}$ とおく。

1. **$F(q + \Delta) \equiv F(q) \pmod{p^M}$：** 各 $d \ge 1$ で $a_d ((q+\Delta)^d - q^d) \in p^{d + M - 1}\mathbb{Z}_p \subseteq p^M \mathbb{Z}_p$。
2. **階乗・指数・線形因子：** $4^{p^M} \equiv 4^{p^{M-1}} \pmod{p^M}$（$4^{p-1} \equiv 1 \pmod p$ の持ち上げ）、ガウス・ウィルソンの定理より $\prod_{r+qp \le j < r+qp+p^M,\, p \nmid j} j \equiv -1 \pmod{p^M}$、かつ $r + (q+\Delta)p + 1 \equiv r + qp + 1 \pmod{p^M}$。
3. **$Y_{q + \Delta} \equiv R_0^{\Delta} Y_q \pmod{p^M}$：** $Y_{q+\Delta} = \big(\prod_{j=1}^q R(j, q+\Delta)\big)\big(\prod_{j=q+1}^{q+\Delta} R(j, q+\Delta)\big)$ と分ける。第 1 積は各 $j$ で $R(j, q+\Delta) - R(j, q) = \sum_{a \ge 0, b \ge 1} c_{a,b} j^a ((q+\Delta)^b - q^b) \in p^M \mathbb{Z}_p$ より $Y_q \pmod{p^M}$ に一致する。第 2 積で $R(j, q+\Delta) = R_0 (1 + w(j, q+\Delta))$ とおくと、$[J^a X^b] w \in p^{a+b}\mathbb{Z}_p$（$a+b \ge 1$）なので $p \ge 5$ で $p$ 進対数 $\log_p : 1 + p\mathbb{Z}_p \xrightarrow{\sim} p\mathbb{Z}_p$ が付値を保つ等距離同型となる。
   $$
   \sum_{j=q+1}^{q+p^{M-1}} \log_p\!\big(1 + w(j, q+\Delta)\big)
   = \sum_{k \ge 1} \frac{(-1)^{k-1}}{k} \sum_{a + b \ge k} d^{(k)}_{a,b} (q+\Delta)^b \sum_{j=q+1}^{q+p^{M-1}} j^a,
   \qquad v_p(d^{(k)}_{a,b}) \ge a + b.
   $$
   完全剰余系のべき和は初等的に（原始根 $g$ と帰納法により）
   $$
   v_p\!\left(\sum_{j=q+1}^{q+p^{M-1}} j^a\right) \ge
   \begin{cases}
   M - 1 & (a = 0 \text{ または } (p-1) \nmid a), \\
   M - 2 & (M \ge 2 \text{ かつ } (p-1) \mid a,\ a \ge p - 1 \ge 4)
   \end{cases}
   $$
   を満たす。第 1 の場合、$k - v_p(k) \ge 1$ より各項の付値は $(a+b) - v_p(k) + (M-1) \ge 1 + M - 1 = M$。第 2 の場合、$p \ge 5$ かつ $a + b \ge \max(4, k)$ より $a + b - v_p(k) \ge 4$ なので付値は $4 + (M-2) = M + 2 > M$。よって対数和は $p^M \mathbb{Z}_p$ に属し、第 2 積は $R_0^{p^{M-1}} \pmod{p^M}$ となる。

1〜3 を掛けると $U_{q+\Delta} / U_q \equiv -4^{p^{M-1}} R_0^{p^{M-1}} = (-4 R_0)^{p^{M-1}} \equiv \omega_p(\lambda_p(r)) \pmod{p^M}$ を得て (2) の第 1 式が従う。$e_p(r)$ 回反復すると $\omega_p(\lambda_p(r))^{e_p(r)} = 1$ より第 2 式が従う。$\square$

### 定理 4（$p^M$ 進相関消滅・素数歩デカップリング定理）

素数 $p \ge 5$ で $1 \notin W_p$ とし、$e_p := \operatorname{lcm}\{e_p(r) : 1 \le r \le p-2,\ r \notin W_p\} \mid (p-1)$ とおく。任意の精度 $M \ge 1$、素数 $q \equiv 1 \pmod{e_p p^M}$、指数 $a \ge 1$、および $\gcd(q, m) = 1$ を満たす整数 $m \ge 2$ をとる。$m$ の全ての約数 $d \mid m$ が「$d \bmod p \notin \{0, -1\} \cup W_p$」または「全ての $0 \le b \le a$ で $v_p(L_{q^b d}) \ge M$」を満たすとき、
$$
\boxed{v_p\big(B_L(q^a m)\big) \ge M,}
$$
さらに $m$ が平方因子を持たないとき
$$
\boxed{v_p\big(\kappa_L(q m)\big) \ge M}
$$
が成立する。特に $m = r^b$ が素数べきで $v_p(L_{r^b}) < M$ ならば、$L_{q^a r^b} = A_L(q^a r^b) + B_L(q^a r^b)$ で $v_p(A_L) = v_p(L_{r^b}) < M \le v_p(B_L)$ となり、非循環的な一意最小付値によって $L_{q^a r^b} \ne 0$ が従う。

**証明。** $1 \notin W_p$ かつ $q^b \equiv 1 \pmod{e_p p^M}$ より、定理 3 から全ての $b \ge 1$ で $L_{q^b} \equiv L_1 = 1 \pmod{p^M}$。したがって $q$ における局所オイラー因子は $A_{L,q}(X) \equiv (1 - X)^{-1} \pmod{p^M}$、逆元は $A_{L,q}^{-1}(X) \equiv 1 - X \pmod{p^M}$ となり、$A_L^{-1}(1) = 1$、$A_L^{-1}(q) \equiv -1$、$A_L^{-1}(q^b) \equiv 0 \pmod{p^M}$（$b \ge 2$）。よって
$$
B_L(q^a m) \equiv \sum_{d \mid m} \big(L_{q^a d} - L_{q^{a-1} d}\big) A_L^{-1}(m/d) \pmod{p^M}.
$$
各 $d \mid m$ で $q^a d - q^{a-1} d = q^{a-1}(q-1) d$ は $e_p p^M$ の倍数なので、定理 3 または仮定により $L_{q^a d} \equiv L_{q^{a-1} d} \pmod{p^M}$ となり、和は法 $p^M$ で消える。

$\kappa_L(q m)$ については、$\{q\} \cup \mathcal{P}(m)$ の分割 $\pi$ を $q$ を除いた $\mathcal{P}(m)$ の分割 $\bar\pi$ ごとにまとめる。$\{q\}$ が単独ブロックになる 1 通りの寄与 $(-1)^{|\bar\pi|} |\bar\pi|! \, L_q \prod_{S \in \bar\pi} L_{\prod S}$ と、$q$ が既存の $|\bar\pi|$ 個のブロックのどれかに入る寄与 $\sum_{S_0 \in \bar\pi} (-1)^{|\bar\pi|-1}(|\bar\pi|-1)! \, L_{q \prod S_0} \prod_{S \ne S_0} L_{\prod S}$ は、$L_q \equiv 1$ と $L_{q \prod S_0} \equiv L_{\prod S_0} \pmod{p^M}$ によって法 $p^M$ で完全に相殺する。$\square$

---

## 5　定理 5：割り切る素数での厳密還元とシフト列 $M_n = L_{n-1}$

### 定理 5

1. 任意の素数 $p \ge 5$ と合成数 $n = p^a m$（$a \ge 1, p \nmid m, m \ge 2$）に対して
   $$
   \boxed{B_L(p^a m) \equiv (-1)^{a-1} L_p^a \big(A_L^{-1}(m) - B_L(m)\big) \pmod p.}
   $$
2. シフト列 $M_1 = 1,\ M_n = L_{n-1}\ (n \ge 2)$ の乗法・相関分解 $M = A_M * B_M$ では、任意の合成数 $n$ を割る全ての素数 $p \ge 5$ について
   $$
   \boxed{p \mid B_M(n).}
   $$

**証明。** 1：[素数歩の合同式](../fifth/scalar.md)の $\lambda_p(0) = 0$ より、$p^b d \ge 2p$ なる全ての添字で $L_{p^b d} \equiv 0 \pmod p$。特に $A_{L,p}(X) \equiv 1 + L_p X \pmod p$ より $A_L^{-1}(p^b) \equiv (-L_p)^b \pmod p$。したがって $B_L(p^a m) = \sum_{d \mid m}\sum_{b=0}^a L_{p^b d} A_L^{-1}(p^{a-b}) A_L^{-1}(m/d)$ で法 $p$ で残り得るのは $b = 0$（和は $(-L_p)^a B_L(m)$）と $(b, d) = (1, 1)$（項は $L_p (-L_p)^{a-1} A_L^{-1}(m)$）のみである。

2：[素数歩の合同式](../fifth/scalar.md)の不変量 $I(u_1) = 0$ より $L_{kp-1} \equiv 0 \pmod p$ が $k = 1$ を含む全 $k \ge 1$ で成り立つため、$M_{kp} \equiv 0 \pmod p$（$k \ge 1$）。よって $A_{M,p}(X) \equiv 1 \pmod p$、$A_M^{-1}(p^b) \equiv \delta_{b, 0} \pmod p$ となり、$B_M(p^a m) \equiv \sum_{d \mid m} M_{p^a d} A_M^{-1}(m/d) \equiv 0 \pmod p$ を得る。$\square$

---

## 6　定理 6：ディリクレ指標群上のスペクトル測度公式と法 5 の閉形式

素数 $p \ge 5$ に対し $Q_p = p e_p$、$G_p = (\mathbb{Z}/Q_p\mathbb{Z})^\times$ とおく。$e_p \mid (p - 1)$ より $|G_p| = (p - 1)\varphi(e_p)$ は $p$ と互いに素であるため、マシュケの定理により任意の関数 $f_p : G_p \to \mathbb{F}_p$ は $\overline{\mathbb{F}}_p$ 値のディリクレ指標 $\chi \in \widehat{G}_p$ で一意に展開される：
$$
f_p(x) = \sum_{\chi \in \widehat{G}_p} \widehat{f}_p(\chi)\,\chi(x), \qquad \widehat{f}_p(\chi) = \frac{1}{|G_p|} \sum_{x \in G_p} f_p(x) \chi(x)^{-1}.
$$
$L_n \bmod p$ は初期例外集合 $S_p^{\mathrm{init}} := \{p\} \cup W_p$ を除き、法 $Q_p$ で厳密周期的な関数 $f_p(n) = L_{n \bmod p} \lambda_p(n \bmod p)^{\lfloor n/p \rfloor}$ に一致する。

### 定理 6（スペクトル測度による中心モーメント・キュムラント表示）

1. **$1 \notin W_p$ のとき**、$\mu_p(\chi) := \widehat{f}_p(\chi)$ は総質量 $\sum_\chi \mu_p(\chi) = f_p(1) = 1$ の測度となる。$\gcd(n, Q_p) = 1$ かつ $S_p^{\mathrm{init}}$ の約数を持たない任意の平方因子なし合成数 $n = q_1 \cdots q_k$ に対し、
   $$
   \begin{aligned}
   L_n &\equiv \mathbb{E}_{\mu_p}\!\big[\chi(q_1)\cdots\chi(q_k)\big] \pmod p,\\
   A_L(n) &\equiv \prod_{i=1}^k \mathbb{E}_{\mu_p}\!\big[\chi(q_i)\big] \pmod p,\\
   B_L(n) &\equiv \mathbb{E}_{\mu_p}\!\left[\prod_{i=1}^k \big(\chi(q_i) - \mathbb{E}_{\mu_p}[\chi(q_i)]\big)\right] \pmod p,\\
   \kappa_L(n) &\equiv \operatorname{cum}_{\mu_p}\!\big(\chi(q_1), \dots, \chi(q_k)\big) \pmod p.
   \end{aligned}
   $$
   （$1 \in W_p$ の場合は $f_p(1) = 0$ のため $B_L(n)$ の右辺に $d = 1$ のインパルス補正 $+(-1)^k \prod_{i=1}^k f_p(q_i)$ が加わる。）
2. **法 5 の閉形式と偶奇則。** $p = 5$（$Q_5 = 10$、$S_5^{\mathrm{init}} = \{3, 5\}$）では、$\gcd(n, 30) = 1$ なる平方因子なし合成数 $n$ の素因数のうち法 10 で $1, 7, 3, 9$ に合同な個数を $(a, b, c, d)$ とすると、
   $$
   B_L(n) \equiv
   \begin{cases}
   0 & (a \ge 1),\\
   \mathbf{1}_{\{c + 2d \equiv 0, 3 \pmod 4\}} & (a = 0,\ b = 0),\\
   \operatorname{Re}\!\left(\dfrac{1+i}{2}\, i^{c+2d} (-1-i)^b\right) & (a = 0,\ b \ge 1)
   \end{cases}
   \pmod 5
   $$
   が成り立ち、特に
   $$
   5 \mid B_L(n) \iff a \ge 1,\ \ \text{または}\ \ (a = b = 0,\ c + 2d \equiv 1, 2 \bmod 4),\ \ \text{または}\ \ \Big(a = 0,\ b \text{ 奇数},\ c \equiv \frac{b-1}{2} \bmod 2\Big).
   $$

**証明。** 1：二項展開 $\sum_{S \subseteq [k]} \prod_{i \in S}\chi(q_i) \prod_{j \notin S}(-f_p(q_j)) = \prod_{i=1}^k (\chi(q_i) - f_p(q_i))$ に $\mu_p(\chi)$ を掛けて和をとれば $B_L$ の式を得る。$\kappa_L$ はブール環 $\overline{\mathbb{F}}_p[x_1, \dots, x_k]/(x_1^2, \dots, x_k^2)$ で $\log \mathbb{E}_{\mu_p}[\prod_i (1 + \chi(q_i) x_i)]$ の $x_1 \cdots x_k$ 係数として出る。2：$p = 5$ で $L_n \bmod 5$ は $n \equiv 1, 6, 7 \bmod 10$ で $1$、$n \equiv 2 \bmod 10$ で $4$、他は $0$（$n = 3, 5$ を除く）である。$G_5 = \{1, 3, 7, 9\}$ 上の指標 $\chi(3) = i$（$\mathbb{F}_5$ で $2$ に対応）で展開し、$\chi(q) - f_5(q)$ を $q \equiv 1, 7, 3, 9$ で評価すると $0, -1-i, i, -1$ となり、直ちに閉形式と偶奇則を得る。$\square$

**ラマヌジャン $\tau(n)$ との構造的対比。** 単一の Hecke 固有形式（例えば $\tau(n)$、Davidson 2026 の $E_8$ 格子 8 次モーメントによる乗法性証明）では $p$ 近傍平均が 1 次元固有空間に作用するためスペクトル測度が 1 点ディラック測度となり $B \equiv 0, \kappa \equiv 0$ が成り立つ。これに対し $L_n$ では加法的な $p$ 曲率シフト $n \mapsto n + p$ が支配するため、群環 $\mathbb{F}_p[G_p]$ 上の畳み込み行列の階数として測ったスペクトル階数 $\#\{\chi : \widehat{f}_p(\chi) \ne 0\}$ は

| $p$ | $Q_p = p e_p$ | $|G_p|$ | $S_p^{\mathrm{init}}$ | スペクトル階数 |
|---:|---:|---:|---|---:|
| 5 | 10 | 4 | $\{3, 5\}$ | $3 / 4$ |
| 7 | 42 | 12 | $\{1, 7\}$ | $12 / 12$ |
| 11 | 110 | 40 | $\{6, 11\}$ | $38 / 40$ |
| 13 | 156 | 48 | $\{5, 9, 13\}$ | $44 / 48$ |

とほぼ最大階数に達する。それでも $q \equiv 1 \pmod{e_p p^M}$ では確率変数 $\chi(q) \equiv 1$ が定数になるため、任意の測度 $\mu_p$ の下で分散・中心モーメント・高次キュムラントが全て消える（これが定理 4 のスペクトル的解釈である）。

---

## 7　定理 7：動く楕円曲線 $E_\gamma$ による Fuselier 恒等式の全素数拡張

微分方程式 $\rho'' = 2\rho(1 - u\rho)$（[複素作用のノート](../oscillation/README.md)）のエネルギー $E = \tfrac12 (\rho')^2 - \rho^2 + \tfrac23 u\rho^3$ を固定した瞬間の動く楕円曲線は
$$
E_\gamma : y^2 = 4x^3 - \frac13 x - \gamma, \qquad \gamma = -\frac{1}{27} - \frac{2}{9} E u^2, \qquad j(E_\gamma) = \frac{1728}{1 - 729\gamma^2}
$$
である。柴原が指摘した通り、$t = 1 - 729\gamma^2$ とおくと、Fuselier（arXiv:0805.2885, 定理 1.3）の曲線 $y^2 = 4x^3 - \tfrac{27}{1-t}x - \tfrac{27}{1-t}$ は $E_\gamma$ の $d = 1/(3\gamma)$ による二次捻りであり、偶数次チェビシェフ多項式 $G_{2k}(s, p) = p^{k-1} U_{2k-2}(s/(2\sqrt p))$ の下では捻りの符号が消える。

さらに、$\mathbb{F}_p^\times$ の原始根 $\eta$ に対して非平方剰余対 $E_\gamma^{(\eta)} : y^2 = 4x^3 - \tfrac{\eta}{3} x - \gamma$ をとり、$\gamma = 0$（$j = 1728$）を両方の和に含めると、$p \equiv 1 \pmod 4$ の 4 同型類（各 $|\mathrm{Aut}| = 4$、二次捻りの対 2 組）と $p \equiv 3 \pmod 4$ の超特異 2 同型類（各 $|\mathrm{Aut}| = 2$、$a = 0$）のどちらも重み $\tfrac12 + \tfrac12 = 1$ で自動的に吸収される。

### 定理 7（全素数 $p \ge 5$・任意偶数重み $2k \ge 4$ の $E_\gamma$ 跡公式）

全ての素数 $p \ge 5$、$\mathbb{F}_p^\times$ の原始根 $\eta$、および任意の偶数重み $2k \ge 4$ に対して
$$
\boxed{
\operatorname{tr}\!\big(T_p \mid S_{2k}(\mathrm{SL}_2(\mathbb{Z}))\big)
= -1 - \lambda_0(2k, p)
- \frac12 \sum_{\substack{\gamma \in \mathbb{F}_p \\ 729\gamma^2 \ne 1}} G_{2k}\!\big(a(E_\gamma), p\big)
- \frac12 \sum_{\substack{\gamma \in \mathbb{F}_p \\ 729\gamma^2 \ne \eta^3}} G_{2k}\!\big(a(E_\gamma^{(\eta)}), p\big)
}
$$
が成り立つ。ここで $a(E) = p + 1 - \#E(\mathbb{F}_p)$、$j = 0$ の補正項は
$$
\lambda_0(2k, p) =
\begin{cases}
\dfrac13 \displaystyle\sum_{j=0}^{2} G_{2k}\!\big(a(y^2 = 4x^3 - \eta^j), p\big) & (p \equiv 1 \pmod 3),\\[12pt]
G_{2k}(0, p) = (-p)^{k-1} & (p \equiv 2 \pmod 3).
\end{cases}
$$
特に $2k = 12$ で左辺は $\tau(p)$、$2k = 16$ で $\Delta E_4$ の第 $p$ フーリエ係数を与える。

**証明。** Birch（1968）・Ihara（1967）・Eichler–Selberg 跡公式により、$\mathbb{F}_p$ 上の全楕円曲線同型類 $E$ にわたる重み付き和 $\sum_E \frac{1}{|\mathrm{Aut}(E)|} G_{2k}(a(E), p)$ は $-1 - \operatorname{tr}(T_p \mid S_{2k}(\mathrm{SL}_2(\mathbb{Z})))$ に等しい。$j \ne 0, 1728$ の各 $j$ は 2 個の二次捻り（各 $|\mathrm{Aut}| = 2$、同じ $G_{2k}$）を持ち総重み $1$ であり、$1 - 1728/j$ が平方剰余なら $E_\gamma$ の $\pm \gamma$、非平方剰余なら $E_\gamma^{(\eta)}$ の $\pm \gamma$ にちょうど 2 回現れるため $\frac12$ 倍で重み $1$ に一致する。$j = 1728$（$\gamma = 0$）は両族に各 1 回現れて $\frac12$ 倍で正確に $\sum_{j=1728} |\mathrm{Aut}|^{-1} G_{2k}$ を与え、残る $j = 0$ の同型類（$p \equiv 1 \bmod 3$ で 6 類・二次捻り 3 対・各 $|\mathrm{Aut}|=6$、$p \equiv 2 \bmod 3$ で超特異 2 類・各 $|\mathrm{Aut}|=2$）が $\lambda_0(2k, p)$ を与える。$\square$

**柴原軌道 $\gamma(u)$ と Fuselier 測度の差。** $E_\gamma$ 族自体は完全に一致する一方、$\tau(p)$ はモジュライ直線 $\gamma \in \mathbb{F}_p$ 全体（および非平方剰余族）にわたる**一様平均**から生まれるのに対し、柴原の方程式の法 $p$ 軌道 $u \mapsto \gamma(u)$ は非一様な押し出し測度を与える（例えば有理分枝を持つ 3 素数 $p = 5, 37, 79$（[有理分枝の分類](../rational/README.md)）では、$\gamma(t)$ は $t = u^{-2}$ の有理関数となり、$p = 5$ では $t = 0, 2, 3, 4$ が特異点 $\gamma = \pm 1/27$ に落ち、唯一の滑らかな点が $\rho$ の零点 $t = 1$（$\gamma = 1$）に現れる）。一般の素数 $p \ge 13$ では軌道のガロア群が対称群 $S_{1 + p\lfloor p/6\rfloor}$ に増大する（[軌道と留数](../orbittrace/README.md)・[二つの共鳴](../forcing/README.md)）ため、$\tau(p) = \operatorname{tr}\rho_\ell(\mathrm{Frob}_p)$ のような固定階数 2 のガロア表現のトレースと $L_m \bmod p$ を直接結ぶ恒等式は依然として見つかっていない。

---

## 8　検算の再現

Python 3.10 以上（標準ライブラリのみ、`gmpy2` があれば自動利用）で実行する。外部データファイルに依存しない。

~~~sh
python -B -X utf8 verify.py
~~~

[verify.txt](verify.txt) に全 7 節の実行出力を保存した。

## 参考文献（本文で直接接続した一次資料）

* M. Davidson (2026), *An elementary proof of the multiplicativity of Ramanujan's tau function using $E_8$*, arXiv:2612.10147.
* J. G. Fuselier (2008), *Hypergeometric functions over $\mathbb{F}_p$ and relations to elliptic curves and modular forms*, Proc. AMS 138 (2010), 109–123, arXiv:0805.2885（定理 1.3・第 8 節）.
* B. J. Birch (1968), *How the number of points of an elliptic curve over a fixed prime field varies*, J. London Math. Soc. 43, 57–60.
* S. Barbero, U. Cerruti, N. Murru (2018), *Transforming the convolution into an addition via Bell polynomials*, arXiv:2004.06923.
* E. Bannai, T. Miezaki (2008), *Toy models for D. H. Lehmer's conjecture*, arXiv:0812.4643.
* D. H. Lehmer (1947), *The vanishing of Ramanujan's function $\tau(n)$*, Duke Math. J. 14, 429–433.
* M. Derickx, M. van Hoeij, J. Zeng (2013), *Computing Galois representations and equations for modular curves $X_H(\ell)$*, arXiv:1312.6819.
