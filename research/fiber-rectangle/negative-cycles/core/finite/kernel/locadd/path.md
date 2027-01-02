# 特殊化 a = −m とジェットの階数に必要な整除性

2026年12月31日。柴原勇太（corcondor）原案、AI 共同研究。未査読。[ジェットの定理](README.md)の $S_m(a)$ に対して $s_m=\operatorname{ord}_{a=0}S_m(a)$ とする。$B_i=[x^i]B$、$k_i=[x^{i+2}]W^3$ とする。

**定理。** $m\ge1$ で

$$
\boxed{S_m(-m)=\frac{2m+3}{5}B_m\ne0.}
$$

素数 $p$ を取り $m=p^h d$、$p\nmid d$、$b=\lfloor\log_p d\rfloor$ とする。$h>b$ なら

$$
\boxed{\nu_p\!\left(\frac{2m+3}{5}B_m\right)\ge (h-b)s_m .}
$$

例えば左辺が $h-b$ 未満なら局所加法群の出現が確定し、$2(h-b)$ 未満ならパラメータの一次までに非斉次部分の対数項が必ず現れる。$p=5$ も含めて評価する。

**証明。** [経路表示](../../sixth/ternary.md)において $i^2$ を $i(i+a)$ に置き換える。すなわち

$$
c_j=B_j+2(j+1)\sum_{i<j}\frac{i(i+a)}{m-i}k_{j-i} c_i,\qquad
1\le j\le m,\qquad S_m(a)=c_m.
$$

実際、$j< m$ では $c_j/(m-j)$ が $(m-P_a)Y=B$ の次数 $j$ の係数を定め、$c_m$ が残差となる。$a=-m$ で毎回の分数が $-i$ となり、固定した $C=(1+2Q)^{-1}B$ の係数を返す。[固有方程式からの公式](../eleven/multiple.md) $5C=(2D+3)B$ を使うと第一式が得られる。$B_m$ の交代符号と非消滅は [増大率の第1節](../rigidity/growth.md)の正係数漸化式から従う。

$1\le i< m$ について $\nu_p(m-i)\le h+b$。もし $\nu_p(m-i)\le h$ なら $\nu_p(i)\ge\nu_p(m-i)$。逆に $\nu_p(m-i)>h$ なら $\nu_p(i)=h$。従って $i^2/(m-i)$ は整、$i/(m-i)$ の付値は $-b$ 以上である。これから $S_m(p^b Z)\in\mathbb Z_p[Z]$。これは $Z^{s_m}$ の倍数であり、$Z=-p^{h-b}d$ を代入して第二式を得る。□

この評価で $h\le b$ の全ての添字を扱うことはできない。また $h>b$ でも左辺が高い場合には元の消滅を排除できない。
