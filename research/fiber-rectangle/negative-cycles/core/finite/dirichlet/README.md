# タイヒミュラー位相除去列 $F_p(n)$、乗法相関 $L = A * B$ の $p^M$ 進消滅、特異類・大域上界の監査

**原案・研究主導は柴原勇太（corcondor）。柴原勇太と AI の共同研究。** 2027 年 1 月 3 日。未査読・Lean 未形式化。

[検算プログラム](verify.py) ｜ [検算出力](verify.txt) ｜ [前稿（高階差分と複素作用）](../newton/README.md) ｜ [双対距離と長方形](../codes/README.md) ｜ [素数歩の合同式](../fifth/scalar.md) ｜ [比の補間定理](../eighth/lift.md)

**柴原の単一反復括弧非消滅予想（全ての $n \ge 1$ で $L_n \ne 0$）は依然として未解決である。** 本稿は、ディリクレ乗法分解 $L = A * B$ とキュムラント $\kappa = \log_* L$ について、

1. タイヒミュラー位相を除去した $p$ 進列 $F_p(n)$ を構成し、$e_p$ 因子なしに **$q \equiv 1 \pmod{p^M}$ のみ**で任意の合成数・任意精度 $M$ に対する乗法相関消滅定理（および多因子下界 $1 + \sum (M_i - 1)$ の最良性）を証明し、
2. 特異剰余類 $\{0, -1, W_p\}$ を別扱いした厳密剰余公式と、有限の素数表を超えた**全次数非消滅に必要な例外の網羅・排除条件**を整理し、
3. 有限体上の指標重み（確率測度ではないことの監査と、$F_p$ による素体 $\mathbb{F}_p$ 値への簡約）および **$2$ 進・$3$ 進付値の大域上界の監査**を行い、
4. 動く楕円曲線 $E_\gamma : y^2 = 4x^3 - \tfrac13 x - \gamma$ による Fuselier 恒等式の全素数拡張（重み $2k \ge 4$）を併録する。

---

## 0　証明できた範囲と未解決点の分離

| 項目 | 証明できた範囲（無条件・厳密） | 未解決点・構造的限界 |
|---|---|---|
| **$F_p(n)$ の解析性と純 $p^M$ 周期性**（定理 3） | 全素数 $p \ge 5$、全非特異類 $r \notin \{0,-1\} \cup W_p$（$U_p \setminus W_p$ 含む）で $F_p(r+pq) = \sum_{D \ge 0} \gamma_{p,r,D} q^D \in \mathbb{Z}_p\langle q\rangle$、$v_p(\gamma_{p,r,D}) \ge \max(1, \lceil 3D/20\rceil)$、かつ $F_p(n+p^M) \equiv F_p(n) \pmod{p^M}$。 | 特異類 $0, -1, W_p$ には直接適用できない（層ごとの別扱いが必要）。 |
| **$q \equiv 1 \pmod{p^M}$ 相関消滅**（定理 4） | $1 \notin W_p$ の全素数 $p \ge 5$、任意精度 $M_i \ge 1$、任意合成数 $n = q_1^{a_1} \cdots q_s^{a_s} m$ に対し、特異約数 $\mathcal{S}_p(m) = \varnothing$ なら $v_p(B_{F_p}(n)) \ge 1 + \sum_{i=1}^s (M_i - 1)$（最良：法 $11^2$ の $23 \cdot 67$ で等号）。平方因子なし $\kappa_{F_p}$ も同値。特異約数がある場合も厳密剰余公式が成立。 | $n$ の全素因数が特異類 $\{0, -1, W_p\}$ に落ちる場合、および有限個の素数の積の倍数に対する一様排除は従わない。 |
| **全次数非消滅の例外網羅条件**（第 5 節） | 各 $p \ge 5$ で $\mathbb{Z}_{\ge 1}$ を 4 領域 $\mathcal{R}_0, \mathcal{R}_1, \mathcal{S}_W, \mathcal{S}_0 \cup \mathcal{S}_{-1}$ に完全分割し、全次数非消滅 $\iff \bigcap_{p \ge 5} \mathcal{E}_p = \varnothing$ と 3 つの網羅路線（無限素数・単一素数全層・解析×$p$ 進）の必要十分枠組みを定式化。 | どの路線も未完（$U_p = \varnothing$ の無限性、11 進単根 $\alpha$ の非整数性と残る 12/20 層・$V_b=0$ 層の排除、解析上界 (H) のいずれも未証明）。 |
| **有限体値の指標重み**（定理 6・監査） | $F_p \bmod p$ では群が $H_p = (\mathbb{Z}/p\mathbb{Z})^\times$ に縮約され、重み $w_p(\chi)$ が**素体 $\mathbb{F}_p$ 値**になる。$B_{F_p}, \kappa_{F_p} \bmod p$ は正規化線形汎関数 $\varphi_p^{(0)}$ に対する**形式的な**中心モーメント・キュムラント恒等式を満たす。 | **通常の確率測度ではない**（正値性・Cauchy–Schwarz・Jensen・分散非負性が不成立；非定数でも等方的相殺で $B \equiv 0 \pmod p$ が起こる）。 |
| **$2$ 進・$3$ 進付値と鏡映則**（定理 1・監査） | 全 $m \ge 1$ の大域**下界** $v_2(L_m) \ge 3(m-1)-s_2(m-1)$、$v_3(L_m) \ge v_3((m-1)!)$ と $\widetilde{L}_n \in \mathbb{Z}$ は無条件に成立。$p = 2$ では [二進残差](../binaryresidue/near.md) により例外数 $O_\varepsilon(X^{1/13+\varepsilon})$ を除く**ほとんど全ての合成数**で鏡映則 $v_2(B_L) = v_2(A_L) + v_2(k-1)$ が無条件に成立。 | 全 $m$ での有限な大域**上界**は柴原予想と同値のため未証明。特に $p = 3$ では $p = 2$ の $O_\varepsilon(X^{1/13+\varepsilon})$ に相当する一般素数での「ほとんど全ての上界」自体が未証明。 |
| **動く楕円曲線 $E_\gamma$ と Fuselier 公式**（定理 7） | 全素数 $p \ge 5$・任意偶数重み $2k \ge 4$ で $E_\gamma$ と $E_\gamma^{(\eta)}$（$\gamma = 0$ 含む）の和が $\operatorname{tr}(T_p \mid S_{2k})$ を厳密に再現（$5 \le p \le 109$ の全 27 素数、重み 12・16 で一致）。 | $\tau(p)$ は $E_\gamma$ の一様平均（階数 2 のガロア表現）だが、柴原軌道 $\gamma(u)$ は非一様かつガロア群が $S_{1+p\lfloor p/6\rfloor}$ に増大し、$L_m \bmod p$ をフロベニウストレースと結ぶ直接恒等式は未発見。 |

---

## 1　設定と乗法・相関分解

元の単一反復括弧 $G_n = \operatorname{ad}_{\sigma_3}^{n-1}\sigma_5$ の整数係数 $L_n$（$L_1 = 1, L_2 = -36, L_3 = 1728, L_4 = 144000, \dots$）に対し、任意の可換環 $R$ に値をとる列 $f : \mathbb{Z}_{\ge 1} \to R$（$f(1) = 1$）の乗法部分 $A_f$ と相関部分 $B_f$、および平方因子を持たない合成数 $n = p_1 \cdots p_k$ 上のディリクレ対数キュムラント $\kappa_f$ を
$$
A_f(n) = \prod_{p^a \parallel n} f(p^a), \qquad B_f = f * A_f^{-1}, \qquad
\kappa_f(p_1 \cdots p_k) = \sum_{\pi \in \Pi_k} (-1)^{|\pi|-1} (|\pi|-1)! \prod_{S \in \pi} f\!\left(\prod_{i \in S} p_i\right)
$$
で定める。$f(1) = 1$ より $A_f^{-1}, B_f, \kappa_f$ はすべて $R$ に属し（分母が出ない）、$f = A_f * B_f$、$B_f(1) = 1$、全素数べきで $B_f(p^a) = 0$ が恒等的に成り立つ。

---

## 2　定理 1（鏡映則）と 2 進・3 進付値の大域上界の監査

平方因子を持たない合成数 $n = p_1 \cdots p_k$（$k \ge 2$）では $A_L^{-1}(d) = (-1)^{\omega(d)} A_L(d)$（$d \mid n$）なので、$\omega(d) \le 1$ の $k + 1$ 項をまとめると
$$
B_L(n) = (-1)^{k-1}(k - 1) A_L(n) + \sum_{\substack{d \mid n \\ \omega(d) \ge 2}} (-1)^{k - \omega(d)} L_d A_L(n/d)
\tag{1}
$$
を得る。過剰付値 $\Delta_p(d) := v_p(L_d) - v_p(A_L(d))$ とおく。

### 定理 1（超加法的ドリフトによる鏡映則）

平方因子を持たない合成数 $n = p_1 \cdots p_k$（$k \ge 2$）と素数 $p$ に対し：

1. $\min_{d \mid n,\, \omega(d) \ge 2} \Delta_p(d) > v_p(k - 1)$ ならば $v_p(B_L(n)) = v_p(A_L(n)) + v_p(k - 1)$。
2. $\min_{d \mid n,\, \omega(d) \ge 2} \Delta_p(d) > v_p((k - 1)!)$ ならば $v_p(\kappa_L(n)) = v_p(A_L(n)) + v_p((k - 1)!)$。

**証明。** (1) の第 1 項の付値は $v_p(A_L(n)) + v_p(k-1)$ であり、仮定により $\omega(d) \ge 2$ の全項は厳密に大きい付値を持つ。$\kappa_L(n)$ でも最細分割 $|\pi| = k$ が $(-1)^{k-1}(k-1)! A_L(n)$ を与え、他の全分割 $\pi$（$|\pi| < k$）はサイズ 2 以上のブロックを持つため、仮定により各粗分割の過剰付値が $v_p((k-1)!) \ge v_p((k-1)!) - v_p((|\pi|-1)!)$ を厳密に超える。$\square$

### $n \le 330$ の検証と $n = 30$ の完全解明

$n \le 330$ の平方因子なし合成数全 136 個で（[verify.txt](verify.txt)）：
* **$p = 2$**：全 136/136 個で $v_2(B_L(n)) = v_2(A_L(n)) + v_2(k-1)$ と $v_2(\kappa_L(n)) = v_2(A_L(n)) + v_2((k-1)!)$ が一致。
* **$p = 3$**：$\Delta_3(d) < 0$ は $d = 6, 10$（ともに $\Delta_3 = -2$）のみ。$6, 10$ の倍数以外の全 110/110 個で上式が一致し、$6$ または $10$ の倍数の全 26/26 個では $v_3(B_L(n)) = v_3(A_L(n)) - 2$、$v_3(\kappa_L(n)) = v_3(A_L(n)) - 2 + v_3((k-2)!)$ が一致（$30m$ では $v_3(L_6 L_5 + L_{10} L_3) = 7 = v_3(A_L(30)) - 2$）。
* **$n = 30$ の 5 項 $(9, 7, 7, 9, 7) \to 17$**：最小値 7 をとる 3 項（$d = 6, 10, 30$）は法 $3^9$ で $L_5 L_6 + L_3 L_{10} - (L_5 L_6 + L_3 L_{10}) = 0$ と恒等相殺し、残りの和も下界 $v_3(L_{30}) \ge v_3(29!) = 13$（実測 17）によって引き上げられる。

### 2 進・3 進付値の大域上界の厳密監査

定理 1 の仮定 $\Delta_p(d) = v_p(L_d) - \sum_{q \mid d} v_p(L_q) > v_p(k-1)$ を**全ての大きな合成数**で無条件に保証するには、合成数側の下界 $v_p(L_d)$ だけでなく、素数側の**大域上界** $v_p(L_q)$ が必要になる。ここで、全 $m \ge 1$ に対する有限な大域上界 $v_p(L_m) < \infty$ はそれ自体が柴原予想 $L_m \ne 0$ と同値であることに注意しなければならない。リポジトリ既稿の証明済み範囲と未解決点を監査すると次の通りである：

| 素数 | 証明済みの大域**下界**（全 $m \ge 1$） | 証明済みの**上界**（ほとんど全て・無限族） | 未解決点（大域上界の欠落） |
|---|---|---|---|
| **$p = 2$** | $v_2(L_m) \ge 3(m-1) - s_2(m-1)$（すなわち $S_m \in \mathbb{Z}_2$、[二進残差](../binaryresidue/README.md)）。 | 1. **ほとんど全ての深さ（無条件）**：[二進残差・長い相殺](../binaryresidue/near.md)により、$B_L^{\mathrm{cut}} = O(L \log\log L)$ に対し $v_2(S_m) > 2 B_L^{\mathrm{cut}} + L + 1$ となる $m \le 2^L$ の例外集合 $\mathcal{X}_2$ の個数は $O_\varepsilon(2^{(1/13+\varepsilon)L}) = O_\varepsilon(X^{1/13+\varepsilon})$。さらに $\Pr(E(m) = 0) \approx 0.9513$（[繰上がり則](../carrylaw/README.md)）。<br>2. **厳密無限族**：$s_2(m) \le 12$（[桁和](../hamming/fold/README.md)）、$m = k 2^t$ の五区間と極限域（[外区間](../sixth/outer.md)・[共通単数](../sixth/unit.md)）。 | 例外集合 $\mathcal{X}_2$（印付き二進円板および単純二進根が正整数に一致する可能性、[円板分類](../hamming/syndromes/disks.md)）の完全排除は未解決。 |
| **$p = 3$** | $v_3(L_m) \ge v_3((m-1)!) = \frac{m-1-s_3(m-1)}{2}$（すなわち $S_m \in \mathbb{Z}_3$、[三進整性 1](../equalmark/tern1.md)・[同 2](../equalmark/tern02.md)）。$m \equiv 0, 2 \pmod 3$ で $+2$、$m \equiv 3, 5, 8 \pmod 9$ で $+3$。 | 1. **厳密無限族のみ**：$m = k 3^a$（$a$ 十分大、[三進持ち上げ](../sixth/lift.md)）、$m = 1 + 3n$ で三進桁判定 $n \le_3 \delta(n)$ を通る無限族（例：$m = 1 + 9(r_h + u 3^h)$、[三進整性 1](../equalmark/tern1.md)）、$m \equiv 0, 2, 6 \pmod 9$ の桁判定通過族（[同 2](../equalmark/tern02.md)）、$m = k 3^a - 1$ の例外個数制限（[三進留数](../hamming/rays.md)）。 | **$p = 2$ の $O_\varepsilon(X^{1/13+\varepsilon})$ に相当する一般素数上の「ほとんど全ての上界」自体が未証明。** 仮に $L_m \ne 0$ を仮定したアルキメデス自明上界 $v_3(L_m) \le \log_3 |L_m| \sim \frac{3}{\log 3} m \log m$ も超線形であり $\Delta_3(d) > 0$ を導けない。 |

**系（$p = 2$ の鏡映則の無条件な適用範囲）。** 素因子 $p_1 < \dots < p_k$ が全て例外集合 $\mathcal{X}_2$ の外にあり、かつ全ての対 $i < j$ で $3(p_i-1)(p_j-1) > \sum_{t=1}^k \big(2 B_{\lceil \log_2 p_t\rceil}^{\mathrm{cut}} + \lceil\log_2 p_t\rceil + 1\big) + \log_2 n + v_2(k-1)$ を満たす（十分大きな非例外素数では左辺が二次・右辺が対数的なので自動成立する）ならば、定理 1 により $v_2(B_L(n)) = v_2(A_L(n)) + v_2(k-1)$ が**無条件に成立する**。一方 $p = 3$ での鏡映則を一般の大きな合成数に無条件適用するには、$v_3(S_p)$ の一般上界（少なくとも密度 1 上界）が新たに必要である。

---

## 3　定理 2：ドリフト除去整数列 $\widetilde{L}_n$

$p = 2, 3$ の線形ドリフトだけを除いた整数列を
$$
\widetilde{L}_n := \frac{L_n}{2^{2(n-1)+v_2((n-1)!)} \cdot 3^{v_3((n-1)!)}} = \frac{L_n}{2^{3(n-1)-s_2(n-1)} \cdot 3^{(n-1-s_3(n-1))/2}}
$$
と定める。第 2 節の 2 進・3 進整性により全 $n \ge 1$ で無条件に $\widetilde{L}_n \in \mathbb{Z}$ であり、$p \ge 5$ では $v_p(\widetilde{L}_n) = v_p(L_n)$ が保たれる。異なる 2 素数の積 $n = q_1 q_2$ では $\mathbb{F}_2^\times = \{1\}$ のため、$v_2(\widetilde{L}_n) \le v_2(A_{\widetilde{L}}(n))$ である限り必ず一意最小付値が生じる（$v_2(\widetilde{L}_n) = v_2(A)$ なら $v_2(B) > v_2(A)$、$v_2(\widetilde{L}_n) < v_2(A)$ なら $v_2(B) = v_2(\widetilde{L}_n) < v_2(A)$）。

一意最小付値判定（$p \le 97$）の比較（[verify.txt](verify.txt)）：

| 列 | $n \le 60$（34 合成数）：任意 $d$ / 真約数 $d < n$ | $n \le 330$（246 合成数）：任意 $d$ / 真約数 $d < n$ |
|---|---:|---:|
| 生の $L_n$ | 12 / 6 | 110 / 62 |
| **$\widetilde{L}_n$** | **31 / 21** | **197 / 116** |

ただしこれは $B(n)$ を計算した事後判定であり、非循環的な非消滅証明には $v_p(B)$ への独立した構造的下界（次節の定理 3・4）を要する。

---

## 4　定理 3・4：タイヒミュラー位相除去列 $F_p(n)$ と任意合成数・任意精度の相関消滅

素数 $p \ge 5$ に対し、[素数歩の合同式](../fifth/scalar.md) の乗数 $\lambda_p(r) \in \mathbb{F}_p$ と $W_p = \{1 \le r \le p-2 : \lambda_p(r) = 0\}$、$U_p = \{1 \le r \le p-2 : p \mid L_r\}$ を用いる。非特異剰余類 $r \in \{1, \dots, p-2\} \setminus W_p$ に対し、$\omega_p(\lambda_p(r)) \in \mathbb{Z}_p^\times$ を $\lambda_p(r)$ の唯一のタイヒミュラー持ち上げ（$(p-1)$ 乗根：$\omega_p(a)^{p-1} = 1$、$\omega_p(a) \equiv a \pmod p$、従って全 $M \ge 1$ で $\omega_p(a)^{p^{M-1}} = \omega_p(a)$）とする。

### 定義（タイヒミュラー位相除去列 $F_p(n) \in \mathbb{Z}_p$）

精度 $M$ によらない一つの $p$ 進整数列 $F_p : \mathbb{Z}_{\ge 1} \to \mathbb{Z}_p$ を次で定める：
$$
\boxed{
F_p(n) :=
\begin{cases}
\omega_p(\lambda_p(r))^{-\lfloor n / p \rfloor}\, L_n & \big(r = n \bmod p \in \{1, \dots, p-2\} \setminus W_p\big),\\[4pt]
L_n & \big(r \in \{0, p-1\} \cup W_p\big).
\end{cases}
}
\tag{2}
$$
直ちに次が成り立つ：$F_p(1) = L_1 = 1$、全ての $n \ge 1$ で $v_p(F_p(n)) = v_p(L_n)$、かつ $F_p(n) = 0 \iff L_n = 0$。したがって $A_{F_p}, A_{F_p}^{-1}, B_{F_p}, \kappa_{F_p}$ は全て $\mathbb{Z}_p$ に値をとる。

### 定理 3（$F_p(n)$ の $p$ 進解析性と純 $p^M$ 周期性）

任意の素数 $p \ge 5$ と任意の非特異剰余類 $r \in \{1, \dots, p-2\} \setminus W_p$（$r \in U_p \setminus W_p$ も含む）に対し：

1. **収束 $p$ 進べき級数展開：** $q \mapsto F_p(r + p q)$ は $\mathbb{Z}_p$ 上全域で収束する制限べき級数
   $$
   \boxed{F_p(r + p q) = \sum_{D=0}^{\infty} \gamma_{p, r, D}\, q^D \in \mathbb{Z}_p\langle q \rangle, \qquad v_p(\gamma_{p, r, D}) \ge \max\!\left(1,\ \left\lceil \frac{3}{20} D \right\rceil\right)\quad(\forall D \ge 1)}
   \tag{3}
   $$
   に一致する。
2. **純 $p^M$ 周期性（$e_p$ 因子不要、1-Lipschitz 連続性）：** 全ての $M \ge 1$ と全ての $n \equiv r \pmod p$ で
   $$
   \boxed{F_p(n + p^M) \equiv F_p(n) \pmod{p^M}, \qquad\text{すなわち}\qquad v_p\big(F_p(n_1) - F_p(n_2)\big) \ge v_p(n_1 - n_2)\quad(n_1 \equiv n_2 \equiv r \bmod p).}
   \tag{4}
   $$
   元の整数列 $L_n$ へ戻せば $L_{n + p^M} \equiv \omega_p(\lambda_p(r))\, L_n \pmod{p^M}$ を得る。

**証明。** [比の補間定理](../eighth/lift.md)（$s = 0, P = p$）により、$n = r + q p$（$q \ge 0$）で
$$
L_{r + qp} = 4^{r-1} (4^p)^q \left(\prod_{\substack{1 \le j < r + qp \\ p \nmid j}} j\right) (r + 1 + qp)\, Y_q\, F(q)
$$
と書ける。ここで $F(q) = \sum_{d \ge 0} a_d q^d$（$a_d \in p^d \mathbb{Z}_p$）、$Y_q = \prod_{j=1}^q R(j, q)$、$[J^a X^b] R \in p^{a+b} \mathbb{Z}_p$、$R_0 = R(0, 0) \in \mathbb{Z}_p^\times$、かつ $-4 R_0 \equiv \lambda_p(r) \pmod p$ である。$\omega_p(\lambda_p(r)) = \omega_p(-1)\omega_p(4)\omega_p(R_0) = -\omega_p(4)\omega_p(R_0)$ を用いて (2) に代入すると、$F_p(r + pq)$ は次の 5 個の $p$ 進級数の積になる：

1. $F(q) = \sum_{d \ge 0} a_d q^d$（$v_p(a_d) \ge d$）および $r + 1 + p q$（$[q^1] = p$）。
2. $4^{r-1} (4^p / \omega_p(4))^q = 4^{r-1} \exp_p(q \log_p(4^p / \omega_p(4)))$ と $(R_0 / \omega_p(R_0))^q = \exp_p(q \log_p(R_0 / \omega_p(R_0)))$。どちらも底が $1 + p\mathbb{Z}_p$ なので対数 $\alpha \in p\mathbb{Z}_p$、従って $[q^D] \exp_p(\alpha q) = \alpha^D / D!$ は $v_p \ge D - v_p(D!) \ge \frac{p-2}{p-1} D \ge \max(1, \frac34 D)$（$p \ge 5, D \ge 1$）。
3. 階乗部分 $(-1)^q \prod_{1 \le j < r+qp,\, p \nmid j} j = \big(\prod_{1 \le j < r} j\big) \prod_{t=0}^{q-1} B_r(t)$、ここで $B_r(t) = -\prod_{u=1}^{p-1}(u + (t + \mathbf{1}_{u < r}) p)$。ウィルソンの定理より $B_r(0) \in 1 + p\mathbb{Z}_p$、かつ $B_r(t)/B_r(0) = 1 + \sum_{m=1}^{p-1} c_m p^m t^m$（$c_m \in \mathbb{Z}_p$）。
4. $Y_q / R_0^q = \prod_{j=1}^q (1 + w(j, q))$、ここで $[J^a X^b] w \in p^{a+b} \mathbb{Z}_p$（$a + b \ge 1$）。

因子 3 と 4 は共通の形 $\log_p \prod_{j=1}^q (1 + w(j, q)) = \sum_{k \ge 1} \frac{(-1)^{k-1}}{k} \sum_{a+b \ge k} d^{(k)}_{a,b} q^b \sum_{j=1}^q j^a$（$v_p(d^{(k)}_{a,b}) \ge a + b$）を持つ（因子 3 は $b = 0$ の特殊場合と $q \log_p B_r(0)$ の和）。Faulhaber の公式 $\sum_{j=1}^q j^a = \sum_{m=1}^{a+1} \frac{1}{m}\binom{a}{m-1} B_{a+1-m} q^m$ により、次数 $D = b + m \ge 1$（$r' := a + 1 - m \ge 0$、$a + b = D - 1 + r'$）の係数の付値は von Staudt–Clausen の定理（$v_p(B_{r'}) \ge -1$ は $(p-1) \mid r' \ge p - 1 \ge 4$ のときに限る）と $p \ge 5$ から：
* $D = 1$：$v_p \ge 1$；
* $D \ge 2,\ r' = 0$：$v_p \ge (D - 1) - \lfloor\log_p(D-1)\rfloor - \lfloor\log_p D\rfloor \ge \max(1, \frac25 D)$；
* $D \ge 2,\ 1 \le r' < p - 1$：$v_p \ge D - 2\lfloor\log_p D\rfloor \ge \max(2, \frac25 D)$；
* $D \ge 2,\ r' \ge p - 1 \ge 4$：$v_p \ge (D + 3) - 1 - 2\lfloor\log_p(D+3)\rfloor \ge \max(2, \frac25 D)$。

ゆえに対数級数 $h(q) = \sum_{D \ge 1} c_D q^D$ は全 $D \ge 1$ で $v_p(c_D) \ge \max(1, \frac25 D)$ を満たす。$\exp_p(h(q)) = 1 + \sum_{s \ge 1} \frac{h(q)^s}{s!}$ の次数 $D$ の項は、$s = 1$ で $v_p \ge \max(1, \frac25 D)$、$s \ge 2$ では $v_p(s!) \le \frac{s-1}{p-1} \le \frac{s-1}{4}$ より $v_p \ge s - \frac{s-1}{4} \ge 2$ かつ $v_p \ge \frac25 D - \frac14 D = \frac{3}{20} D$ となる。以上 5 因子はすべて (3) の係数評価を保つので積 $F_p(r+pq)$ も (3) を満たす。

(4) は (3) に $q \mapsto q + p^{M-1}$ を代入し、全 $D \ge 1$ で $v_p(\gamma_{p,r,D} ((q + p^{M-1})^D - q^D)) \ge 1 + (M - 1) = M$ となることから直ちに従う（また $\omega_p(\lambda_p(r))^{-(q + p^{M-1})} = \omega_p(\lambda_p(r))^{-q - 1}$ より $L_{n+p^M} \equiv \omega_p(\lambda_p(r)) L_n \pmod{p^M}$ を得る）。$\square$

---

### 定理 4（任意合成数・任意精度の $q \equiv 1 \pmod{p^M}$ 相関消滅と特異剰余公式）

素数 $p \ge 5$ で $1 \notin W_p$ とする。任意の合成数 $n$ を
$$
n = q_1^{a_1} \cdots q_s^{a_s} m \qquad \big(s \ge 1,\ a_i \ge 1,\ q_i \text{ は相異なる素数で } q_i \equiv 1 \pmod{p^{M_i}},\ M_i \ge 1,\ \gcd(q_1\cdots q_s, m) = 1\big)
$$
と書く。$m$ の**特異約数集合**を
$$
\mathcal{S}_p(m) := \{d \mid m : d \bmod p \in \{0, -1\} \cup W_p\}
$$
と定める。このとき次が全て無条件に成り立つ：

1. **特異約数分離の厳密剰余公式（単因子 $s = 1,\ q \equiv 1 \pmod{p^M},\ m \ge 2$）：**
   $$
   \boxed{B_{F_p}(q^a m) \equiv \sum_{d \in \mathcal{S}_p(m)} \big(L_{q^a d} - L_{q^{a-1} d}\big)\, A_{F_p}^{-1}(m / d) \pmod{p^M}.}
   \tag{5}
   $$
   全ての非特異約数 $d \notin \mathcal{S}_p(m)$ は法 $p^M$ で恒等的に消える。
2. **任意合成数・多因子下界（$\mathcal{S}_p(m) = \varnothing$ のとき、$m = 1$ を含む）：**
   $$
   \boxed{v_p\big(B_{F_p}(q_1^{a_1} \cdots q_s^{a_s} m)\big) \ge 1 + \sum_{i=1}^{s} (M_i - 1).}
   \tag{6}
   $$
   さらに $n = q_1 \cdots q_s m$ が平方因子を持たないとき、ディリクレ対数キュムラントも同評価
   $$
   \boxed{v_p\big(\kappa_{F_p}(q_1 \cdots q_s m)\big) \ge 1 + \sum_{i=1}^{s} (M_i - 1)}
   \tag{7}
   $$
   を満たす。下界 (6) は一般の素数 $p$ で**最良**である（$p = 11$、$q_1 = 23, q_2 = 67$、$M_1 = M_2 = 1$ で $B_{F_{11}}(1541) \equiv 33 = 3 \cdot 11 \pmod{121}$、$v_{11} = 1 = 1 + 0 + 0$）。
3. **特異約数が存在する場合（$\mathcal{S}_p(m) \ne \varnothing$）の二分：**
   * **消滅回復条件**：単因子 $s = 1$ で全ての $d \in \mathcal{S}_p(m)$ が $\min(v_p(L_{q^{a-1} d}), v_p(L_{q^a d})) \ge M$ を満たせば、(5) より依然として $v_p(B_{F_p}(q^a m)) \ge M$ が成り立つ（例えば $d \equiv -1 \pmod p$ が元々高い付値を持つ $p = 5, n = 4 \cdot 101 = 404$ で $v_5(B_{F_5}(404)) = 2$；また $a = 1$ で初期障害 $d \in \{p\} \cup W_p$ に阻まれた $n = 23 \cdot 6$（$p = 11$）や $n = 11 \cdot 3, 11 \cdot 5$（$p = 5$）も、$a = 2$ の $n = 23^2 \cdot 6 = 3174$、$11^2 \cdot 3 = 363$、$11^2 \cdot 5 = 605$ では $q d$ が初期ブロックを抜けて $v_{11} = 1$、$v_5 = 2$ へ回復する）。
   * **初期障害の明示**：$a = 1$ で $m = d \in \{p\} \cup W_p$ かつ $p \nmid L_d$、$p \mid L_{qd}$ ならば (5) は $B_{F_p}(q d) \equiv -L_d \not\equiv 0 \pmod p$ を与え、相関が消えない理由を正確に捉える（$p = 11, n = 23 \cdot 6 = 138$ で $B_{F_{11}}(138) \equiv -L_6 \equiv 1 \pmod{11}$）。

**証明。** 1：$1 \notin W_p$ と定理 3 (4) より $F_p(q^b) \equiv F_p(1) = 1 \pmod{p^M}$（$\forall b \ge 1$）。よって局所オイラー因子の逆元は $A_{F_p, q}^{-1}(X) \equiv 1 - X \pmod{p^M}$、すなわち $A_{F_p}^{-1}(q^b) \equiv \delta_{b, 0} - \delta_{b, 1} \pmod{p^M}$。ゆえに
$$
B_{F_p}(q^a m) \equiv \sum_{d \mid m} \big(F_p(q^a d) - F_p(q^{a-1} d)\big) A_{F_p}^{-1}(m / d) \pmod{p^M}.
$$
非特異約数 $d \notin \mathcal{S}_p(m)$ では $q^a d \equiv q^{a-1} d \equiv d \pmod{p^M}$ より定理 3 (4) から $F_p(q^a d) - F_p(q^{a-1} d) \equiv 0 \pmod{p^M}$ となり、特異約数 $d \in \mathcal{S}_p(m)$（ここでは $F_p = L$）のみが残って (5) を得る。

2：変数 $q_i' := (q_i - 1)/p$（評価値 $q_i' \in p^{M_i - 1} \mathbb{Z}_p$）を用い、一意分解整域 $R := \mathbb{Z}_p[[q_1', \dots, q_s']]$ 上で考える。$\mathcal{S}_p(m) = \varnothing$ なので全約数 $d \mid m$ と任意の $b_i \ge 0$ で $q_1^{b_1} \cdots q_s^{b_s} d \equiv d \pmod p$ も非特異であり、定理 3 (3) から
$$
F_p(q_1^{b_1} \cdots q_s^{b_s} d) = g_{d \bmod p}\!\left(\lfloor d/p \rfloor + d \frac{\prod_i (1 + p q_i')^{b_i} - 1}{p}\right) \in F_p(d) + p \cdot (q_1', \dots, q_s') R
$$
となる。同様に $A_{F_p, q_i}(X) - (1 - X)^{-1} \in p q_i' \mathbb{Z}_p[[q_i', X]]$ なので $A_{F_p}^{-1}(q_i^{b_i}) \in (\delta_{b_i, 0} - \delta_{b_i, 1}) + p q_i' \mathbb{Z}_p[[q_i']]$。これらを $B_{F_p}(q_1^{a_1} \cdots q_s^{a_s} m) \in R$ に代入すると：
* いずれか一つの $q_i' = 0$ を代入すれば $q_i = 1$ となり、1 の計算と全く同様に $B_{F_p}$ は恒等的に $0$。ゆえに $B_{F_p} \in (q_1' \cdots q_s') R$。
* 法 $p$ で還元すると $F_p(q_1^{b_1}\cdots q_s^{b_s} d) \equiv F_p(d)$ および $A_{F_p}^{-1}(q_i^{b_i}) \equiv \delta_{b_i, 0} - \delta_{b_i, 1} \pmod{pR}$ は全て定数となり、$B_{F_p} \equiv 0 \pmod{p R}$。

$R$ は UFD であり $p$ と $q_1', \dots, q_s'$ は互いに素な素元だから、
$$
B_{F_p} \in (q_1' \cdots q_s') R \;\cap\; p R = p\, q_1' \cdots q_s'\, R.
$$
$q_i' \in p^{M_i - 1} \mathbb{Z}_p$ を代入して (6) を得る。平方因子なしの $\kappa_{F_p}(q_1 \cdots q_s m) \in R$ でも、任意の $q_i' = 0$ で分割の対合により恒等的に消え（$\{q_i\}$ の単独ブロックと既存 $|\bar\pi|$ ブロックへの挿入が相殺）、かつ法 $p$ で定数還元により消えるため、同じ UFD 交差 $\kappa_{F_p} \in p q_1' \cdots q_s' R$ から (7) が従う。$\square$

*注（$e_p$ 除去の威力）。* 旧版（生の $L_n$）では $p = 11$ で $q \equiv 1 \pmod{110}$（最小素数 $q = 331$）、$p = 13$ で $q \equiv 1 \pmod{156}$（最小素数 $q = 157$）が必要だったが、$F_p(n)$ では $q \equiv 1 \pmod p$ だけで成立するため、$p = 11$ で $q = 23, 67, 89$、$p = 13$ で $q = 53, 79, 131$ から直ちに相関消滅が働く（[verify.txt](verify.txt) 第 4 節）。また $p = 11$ の $F_{11}(1 + 11k) \equiv 1 + 11(6k + 7k^2) \pmod{121}$（二階差分 $2 \cdot 7 \cdot 11 \equiv 3 \cdot 11 \pmod{121}$）から $B_{F_{11}}(q_1 q_2) \equiv 3 \cdot 11 k_1 k_2 \pmod{121}$ となり、$q_1 = 23\ (k_1 = 2),\ q_2 = 67\ (k_2 = 6)$ で $B_{F_{11}}(1541) \equiv 33 \pmod{121}$ と (6) の等号が実際に実現される。

---

## 5　特異類の分離と全次数非消滅に必要な例外の網羅・排除条件

任意の素数 $p \ge 5$ に対し、正整数全体 $\mathbb{Z}_{\ge 1}$ は互いに素な 4 領域に完全分割される：
1. **通常単数領域** $\mathcal{R}_0(p) := \{n \ge 1 : n \bmod p \notin \{0, -1\} \cup U_p \cup W_p\}$：全元で $v_p(F_p(n)) = v_p(L_n) = 0$。**無条件に零点なし**。
2. **通常非単数領域** $\mathcal{R}_1(p) := \{n \ge 1 : n \bmod p \in U_p \setminus W_p\}$：定理 3 (3) の解析関数 $F_p(r + pq) = U_q F(q)$ により、各等差数列に零点は高々 $v_p(L_r) < \infty$ 個（[比の補間定理](../eighth/lift.md) 式 (3)）。さらに合成数 $n = q_1^{a_1} \cdots q_s^{a_s} m \in \mathcal{R}_1(p)$ が $\mathcal{S}_p(m) = \varnothing$ かつ $1 + \sum (M_i - 1) > v_p(L_m)$ を満たせば、定理 4 より $v_p(F_p(n)) = v_p(L_m) < \infty$ で零点が排除される。
3. **乗数消失特異領域** $\mathcal{S}_W(p) := \{n \ge 1 : n \bmod p \in W_p\}$：$\lambda_p(r) = 0$ のためタイヒミュラー位相除去が定義されず、高次係数差 $\delta_j(p, r)$ と曲率行列式 $\det \Psi_r$ で制御される（[第 XIV 稿](../fourteenth/README.md)・[第 XVII 稿](../seventeenth/README.md)）。例えば $p = 11,\ r = 6 \in W_{11}$ では唯一の 11 進根 $n = 17 + 22\alpha$ に帰着される（[一意性](../eleventh/exception.md)）。
4. **構造的特異層** $\mathcal{S}_0(p) \cup \mathcal{S}_{-1}(p) := \{n \ge 1 : p \mid n(n+1)\}$：高さ $h = v_p(n) \ge 1$ または $h = v_p(n+1) \ge 1$ の各層ごとに局所補間が必要（[13 進全層](../eighth/thirteen.md)、[11 進全層](../twelfth/README.md)、[第 XVII 稿](../seventeenth/README.md)）。

各素数 $p \ge 5$ での**例外集合**を
$$
\mathcal{E}_p := \mathcal{S}_0(p) \cup \mathcal{S}_{-1}(p) \cup \mathcal{S}_W(p) \cup \{r + pq \in \mathcal{R}_1(p) : F_{p, r}(q) = 0\}
$$
と定めれば、全次数非消滅は厳密に
$$
\boxed{\big(\forall n \ge 1,\ L_n \ne 0\big) \iff \bigcap_{p \ge 5} \mathcal{E}_p = \varnothing}
\tag{8}
$$
と同値である。

### なぜ有限の素数表では原理的に不十分か（構造的障害）

任意の有限素数集合 $\mathcal{P}$ に対し、$Q = \prod_{p \in \mathcal{P}} p$ の全ての倍数は $\bigcap_{p \in \mathcal{P}} \mathcal{S}_0(p) \subseteq \bigcap_{p \in \mathcal{P}} \mathcal{E}_p$ に必ず含まれる。同様に、定理 4 の $F_p$-相関消滅も「非特異な基底 $m$（$\mathcal{S}_p(m) = \varnothing$）と $q_i \equiv 1 \pmod{p^{M_i}}$ への分解が存在する合成数」しか排除できず、全素因数が特異類 $\mathcal{S}_0(p) \cup \mathcal{S}_{-1}(p) \cup \mathcal{S}_W(p)$ に入る合成数は残る。

### 元の全次数非消滅を達成するための網羅・排除条件（3 路線）

(8) を有限探索の上限なしに閉じるには、次の 3 路線の少なくとも一つを無条件に完成させる必要がある（いずれも現状**未解決**）：

* **路線 A（無限素数による網羅）：** 全ての $n \ge 1$ に対して $n \notin \mathcal{E}_p$ となる素数 $p \ge 5$ の存在を示す。十分条件は、
  1. $U_p = \varnothing$ なる素数が無限に存在すること（[良い素数の積率](../goodprimes/moments.md) の 3 モーメントまたは収束速度付き 2 モーメント条件）、あるいは
  2. $\min(p, q) \to \infty$ かつ $U_p \cap U_q = \varnothing$ なる素数対が無限に存在すること（[第 VI 稿](../sixth/README.md)）。
  なお $F_p$-相関消滅だけで $n$ を排除するには $n \notin \mathcal{S}_0(p) \cup \mathcal{S}_{-1}(p) \cup \mathcal{S}_W(p)$ かつ $v_p(L_m) < 1 + \sum(M_i - 1)$ となる素数 $p$ が要り、結局は無限素数の供給条件（A1/A2）と同型の壁に当たる。
* **路線 B（単一素数での 4 領域完全排除）：** 固定した一つの素数 $p$（例えば $p = 11$）で $\mathcal{E}_p$ 内の正整数零点を 0 個と証明する。$p = 11$ では $\mathcal{R}_1(11) = \varnothing$（$U_{11} = \varnothing$）なので、残る必要十分条件はちょうど 3 つに絞られる：
  1. $\mathcal{S}_W(11)$ の唯一の 11 進根 $\alpha \in \mathbb{Z}_{11}$（$n = 17 + 22\alpha$）が非負整数でないこと、
  2. $\mathcal{S}_{-1}(11)$ の高さ $h = v_{11}(n+1)$ のうち未排除の 12/20 剰余類（[第 XII 稿](../twelfth/minus.md)で 8/20 類は既に完全排除済み）に正整数零点がないこと、
  3. $\mathcal{S}_0(11)$ の高さ $h = v_{11}(n) \ge 1$（特に [第 XII 稿](../twelfth/plus.md) の $V_b = 0$ 軌跡）に正整数零点がないこと。
* **路線 C（アルキメデス窓 × 多素数特異層の交差排除）：** [第 XVII 稿](../seventeenth/README.md) により任意の増大する零点列上では $\min_{p \in \{11,13,17,19,23,29\}} v_p(n(n+1)) \to \infty$ が必須である。もし解析側で上界仮定 (H) と 2 次補正までを証明して零点候補を符号反転位置 $n_k \sim ((\pi k - \phi)/\omega_*)^3$ の幅 $O(1)$ の窓に閉じ込められれば、高付値整数 $n(n+1)$ と 3 次無理数窓のディオファントス分離問題に帰着する（現状は (H) も分離評価も未証明）。

---

## 6　定理 5：割り切る素数での厳密還元とシフト列 $M_n = L_{n-1}$

### 定理 5

1. 任意の素数 $p \ge 5$ と合成数 $n = p^a m$（$a \ge 1, p \nmid m, m \ge 2$）に対し
   $$
   \boxed{B_L(p^a m) \equiv (-1)^{a-1} L_p^a \big(A_L^{-1}(m) - B_L(m)\big) \pmod p.}
   $$
2. シフト列 $M_1 = 1,\ M_n = L_{n-1}\ (n \ge 2)$ の乗法・相関分解 $M = A_M * B_M$ では、任意の合成数 $n$ を割る全ての素数 $p \ge 5$ について無条件に $p \mid B_M(n)$ が成り立つ。

**証明。** 1：[素数歩の合同式](../fifth/scalar.md) の $\lambda_p(0) = 0$ より $p^b d \ge 2p$ で $L_{p^b d} \equiv 0 \pmod p$、ゆえに $A_{L,p}(X) \equiv 1 + L_p X$、$A_L^{-1}(p^b) \equiv (-L_p)^b \pmod p$。$B_L(p^a m)$ の和で法 $p$ で残るのは $b = 0$ と $(b, d) = (1, 1)$ のみ。2：不変量 $I(u_1) = 0$ より全 $k \ge 1$ で $M_{kp} = L_{kp-1} \equiv 0 \pmod p$ なので $A_M^{-1}(p^b) \equiv \delta_{b, 0} \pmod p$ となり直ちに従う。$\square$

---

## 7　定理 6：有限体値の指標重み公式（確率測度ではないことの監査と素体簡約）

### 監査：有限体値の正規化線形汎関数であり、確率測度ではない

$L_n \bmod p$ の周期群 $G_p = (\mathbb{Z}/p e_p \mathbb{Z})^\times$ や $F_p \bmod p$ の周期群 $H_p = (\mathbb{Z}/p\mathbb{Z})^\times$ 上のフーリエ係数 $w_p(\chi)$ は、**実数 $[0, 1]$ に値をとるコルモゴロフ確率測度ではなく、有限体 $\mathbb{F}_p$（または $\overline{\mathbb{F}}_p$）に値をとる正規化線形汎関数**（重み和 $\sum_\chi w_p(\chi) = 1$ in $\mathbb{F}_p$）である。したがって、
* **使えないもの**：正値性、実内積、Cauchy–Schwarz・Jensen・Chebyshev 等の不等式、「分散 $= 0 \implies$ 定数」という主張。実際、標数 $p$ では**非定数な指標評価であっても等方的相殺により形式中心モーメントが $0 \pmod p$ になり得る**（例：$p = 5$、$n = 7 \cdot 19 = 133$ では $7 \equiv 2, 19 \equiv 4 \pmod 5$ とも非定数だが $B_L(133) \equiv B_{F_5}(133) \equiv 0 \pmod 5$）。
* **厳密に成り立つもの**：有限体上の可換代数恒等式としての形式中心モーメント・形式キュムラント展開、および「**定数関数** $X \equiv c$ は全ての 2 次以上の形式中心モーメントと連結キュムラントを零にする」という純代数的事実（これが $q \equiv 1 \pmod p$ の消滅に対応する）。

### 定理 6（$F_p \bmod p$ による素体 $\mathbb{F}_p$ 値重みへの簡約と法 5 の閉形式）

1. **素体 $\mathbb{F}_p$ 上の $H_p = (\mathbb{Z}/p\mathbb{Z})^\times$ 展開（$F_p \bmod p$）：**
   定理 3 (4)（$M = 1$）より $F_p(n) \bmod p$ は初期例外集合 $S_p^{\mathrm{init}} := \{p\} \cup W_p$ を除き法 $p$ で厳密周期的な関数 $f_p^{(0)} : (\mathbb{Z}/p\mathbb{Z})^\times \to \mathbb{F}_p$ に一致する。$|H_p| = p - 1 \equiv -1 \pmod p$ かつ $H_p$ の全指標 $\chi \in \widehat{H}_p$（$\chi_j(g^t) = g^{jt} \bmod p$）は**拡大体を用いず素体 $\mathbb{F}_p$ に値をとる**ため、重み
   $$
   w_p(\chi) := -\sum_{r=1}^{p-1} f_p^{(0)}(r)\, \chi(r)^{-1} \in \mathbb{F}_p, \qquad \varphi_p^{(0)}[X] := \sum_{\chi \in \widehat{H}_p} w_p(\chi)\, X(\chi)
   $$
   は全て素体 $\mathbb{F}_p$ の元である。$1 \notin W_p$ のとき $\varphi_p^{(0)}[1] = 1$ であり、$p \nmid n$ かつ $S_p^{\mathrm{init}}$ の約数を持たない任意の平方因子なし合成数 $n = q_1 \cdots q_k$ に対し、
   $$
   \begin{aligned}
   B_{F_p}(n) &\equiv \varphi_p^{(0)}\!\left[\prod_{i=1}^k \big(\chi(q_i) - \varphi_p^{(0)}[\chi(q_i)]\big)\right] \pmod p,\\
   \kappa_{F_p}(n) &\equiv \operatorname{cum}_{\varphi_p^{(0)}}\!\big(\chi(q_1), \dots, \chi(q_k)\big) \pmod p
   \end{aligned}
   $$
   が成り立つ（$1 \in W_p$ のときは $\varphi_p^{(0)}[1] = 0$ となり $B_{F_p}(n)$ の右辺に $d = 1$ のインパルス補正 $+(-1)^k \prod_i f_p^{(0)}(q_i)$ が加わる）。生の $L_n \bmod p$ についても $G_p = (\mathbb{Z}/p e_p\mathbb{Z})^\times$（$\overline{\mathbb{F}}_p$ 値重み）で同じ代数恒等式が成り立つ。
2. **法 5 の閉形式と偶奇則（生の $L_n \bmod 5$）：** $\gcd(n, 30) = 1$ の平方因子なし合成数 $n$ の素因数のうち法 10 で $1, 7, 3, 9$ に合同な個数を $(a, b, c, d)$ とすると、
   $$
   B_L(n) \equiv
   \begin{cases}
   0 & (a \ge 1),\\
   \mathbf{1}_{\{c + 2d \equiv 0, 3 \pmod 4\}} & (a = 0,\ b = 0),\\
   \operatorname{Re}\!\left(\dfrac{1+i}{2}\, i^{c+2d} (-1-i)^b\right) & (a = 0,\ b \ge 1)
   \end{cases}
   \pmod 5
   $$
   となり、特に $5 \mid B_L(n) \iff a \ge 1$、または $(a = b = 0,\ c+2d \equiv 1,2 \bmod 4)$、または $(a = 0,\ b\text{ 奇数},\ c \equiv (b-1)/2 \bmod 2)$ である。

**証明。** 1：二項展開 $\sum_{S \subseteq [k]} \prod_{i \in S}\chi(q_i) \prod_{j \notin S}(-f_p^{(0)}(q_j)) = \prod_{i=1}^k (\chi(q_i) - f_p^{(0)}(q_i))$ に $w_p(\chi) \in \mathbb{F}_p$ を掛けて和をとる。$\kappa_{F_p}$ はブール環 $\mathbb{F}_p[x_1, \dots, x_k]/(x_1^2, \dots, x_k^2)$ の形式対数 $\log \varphi_p^{(0)}[\prod_i(1 + \chi(q_i) x_i)]$ の $x_1 \cdots x_k$ 係数（平方因子なしなので全係数に標数 $p$ の分母が生じない）。2：$G_5 = \{1,3,7,9\}$ 上で $f_5(1) = f_5(7) = 1, f_5(3) = f_5(9) = 0$ を $\chi(3) = i$（$\mathbb{F}_5$ の 2）で展開して得る。$\square$

素体 $\mathbb{F}_p$ 上の $H_p = (\mathbb{Z}/p\mathbb{Z})^\times$ における $F_p \bmod p$ の非零重みの個数（$\mathbb{F}_p$ スペクトル階数、[verify.txt](verify.txt) 第 6 節）：

| $p$ | 5 | 7 | 11 | 13 | 17 | 19 | 23 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\mathbb{F}_p$ 階数 / $|H_p|$ | $3/4$ | $5/6$ | $10/10$ | $12/12$ | $13/16$ | $16/18$ | $21/22$ |

単一のディリクレ指標や Hecke 固有形式（ラマヌジャン $\tau(n)$、Davidson 2026 の $E_8$ 格子 8 次モーメントによる乗法性証明）では階数が 1 となって相関 $B$ が恒等的に消えるのに対し、$F_p \bmod p$ は素体上でもほぼ最大階数を持つ。

---

## 8　定理 7：動く楕円曲線 $E_\gamma$ による Fuselier 恒等式の全素数拡張

微分方程式 $\rho'' = 2\rho(1 - u\rho)$（[複素作用のノート](../oscillation/README.md)）のエネルギー $E = \tfrac12 (\rho')^2 - \rho^2 + \tfrac23 u\rho^3$ を固定した瞬間の動く楕円曲線は
$$
E_\gamma : y^2 = 4x^3 - \frac13 x - \gamma, \qquad \gamma = -\frac{1}{27} - \frac{2}{9} E u^2, \qquad j(E_\gamma) = \frac{1728}{1 - 729\gamma^2}
$$
である。柴原が指摘した通り、$t = 1 - 729\gamma^2$ とおくと、Fuselier（arXiv:0805.2885, 定理 1.3）の曲線 $y^2 = 4x^3 - \tfrac{27}{1-t}x - \tfrac{27}{1-t}$ は $E_\gamma$ の $d = 1/(3\gamma)$ による二次捻りであり、偶数次チェビシェフ多項式 $G_{2k}(s, p) = p^{k-1} U_{2k-2}(s/(2\sqrt p))$ の下では捻りの符号が消える。さらに $\mathbb{F}_p^\times$ の原始根 $\eta$ による非平方剰余対 $E_\gamma^{(\eta)} : y^2 = 4x^3 - \tfrac{\eta}{3} x - \gamma$ を加え、**$\gamma = 0$（$j = 1728$）を両方の和に含める**と、$j = 1728$ の CM 補正が自動的に吸収される。

### 定理 7（全素数 $p \ge 5$・任意偶数重み $2k \ge 4$ の $E_\gamma$ 跡公式）

全ての素数 $p \ge 5$、$\mathbb{F}_p^\times$ の原始根 $\eta$、および任意の偶数重み $2k \ge 4$ に対し、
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
特に $2k = 12$ で $\tau(p)$、$2k = 16$ で $\Delta E_4$ の第 $p$ 係数を与える。

**証明。** Birch（1968）・Ihara（1967）・Eichler–Selberg 跡公式により、$\mathbb{F}_p$ 上の全楕円曲線同型類 $E$ の重み付き和 $\sum_E |\mathrm{Aut}(E)|^{-1} G_{2k}(a(E), p)$ は $-1 - \operatorname{tr}(T_p \mid S_{2k}(\mathrm{SL}_2(\mathbb{Z})))$ に等しい。$j \ne 0, 1728$ の各 $j$ は二次捻り 2 類（各 $|\mathrm{Aut}| = 2$、同値な $G_{2k}$）で総重み $1$ であり、$1 - 1728/j$ の平方剰余性に応じ $E_\gamma$ または $E_\gamma^{(\eta)}$ の $\pm \gamma$ に 2 回現れるため $\tfrac12$ 倍で一致する。$j = 1728$（$\gamma = 0$）は両族に各 1 回現れ、$p \equiv 1 \bmod 4$（4 類・各 $|\mathrm{Aut}|=4$）でも $p \equiv 3 \bmod 4$（超特異 2 類・各 $|\mathrm{Aut}|=2$）でも $\tfrac12$ 倍で正確に一致し、残る $j = 0$ が $\lambda_0(2k, p)$ を与える。$\square$

**柴原軌道 $\gamma(u)$ と Fuselier 測度の差。** $E_\gamma$ 族自体は一致するものの、$\tau(p)$ がモジュライ直線全体の一様平均（階数 2 のガロア表現）から出るのに対し、柴原の方程式の法 $p$ 軌道 $u \mapsto \gamma(u)$ は非一様な押し出し測度を与え（有理分枝の 3 素数 $p = 5, 37, 79$（[有理分枝の分類](../rational/README.md)）では $\gamma(t)$ は $t = u^{-2}$ の有理関数であり、$p = 5$ では $\gamma(t) \equiv 2 + (t-2)(t-3)(t-4) \pmod 5$ となって $t = 0, 2, 3, 4$ が特異点 $\gamma = \pm 1/27$ に落ち、唯一の滑らかな点が $\rho$ の零点 $t = 1$ に現れる）、一般素数ではガロア群が $S_{1 + p\lfloor p/6\rfloor}$ に増大する（[軌道と留数](../orbittrace/README.md)・[二つの共鳴](../forcing/README.md)）。$L_m \bmod p$ を固定階数のフロベニウストレースと直接結ぶ恒等式は未解決である。

---

## 9　検算の再現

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
