#set document(title:"負閉路と量子トンネルを結ぶテータ関数",description:"13スピンの差48、電荷の復元とモンスター群の指標")
#let navy=rgb("#15334c")
#let ink=rgb("#152f40")
#let teal=rgb("#086861")
#let soft=rgb("#eaf5f2")
#let muted=rgb("#4f6676")
#let rule=rgb("#cddcdc")
#let sans="Noto Sans CJK JP"
#let git="https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/c135cc50bd30e02ea2ea50900a29c4c464f92fc2/research/fiber-rectangle/negative-cycles/"

#set page(paper:"a4",margin:(top:22mm,bottom:22mm,x:21mm),
header: [#set text(size:8pt,fill:muted,font:sans)
#text(fill:teal,weight:700)[算術繊維長方形理論]　 /　 負閉路と量子トンネル　研究補遺 #h(1fr) 2026.12.31
#v(1mm)
#line(length:100%,stroke:0.55pt+rule)],
footer:context [#line(length:100%,stroke:0.55pt+rule)
#v(1mm)#set text(size:8pt,fill:muted,font:sans)
柴原勇太（corcondor）原案　｜　AI 共同研究　・　未査読 #h(1fr) #counter(page).display("01")　/　#counter(page).final().first()])
#set text(font:("Libertinus Serif","Noto Serif CJK JP"),lang:"ja",size:12pt,fill:ink)
#set par(leading:1.02em,justify:true,spacing:0.8em)
#show math.equation.where(block:true):set block(above:1.12em,below:1.12em)
#let start(num,t) = [
#text(size:9pt,weight:700,font:sans,fill:teal,tracking:0.5pt)[#num]
#v(1mm)
#text(size:20pt,weight:700,fill:navy,font:sans)[#t]
#v(2mm)]
#let sub(t)=block(above:6mm,below:3mm)[#text(font:sans,size:12pt,weight:700,fill:teal)[#t]]
#let panel(body)=block(width:100%,fill:soft,inset:(x:12pt,y:9pt),stroke:(left:2pt+teal),above:3mm,below:3mm)[#body]
#let note(body)=block(width:100%,above:2.8mm,below:2mm)[#set text(size:9.6pt,fill:muted)
#set par(leading:0.77em)
#body]
#let ref(url,label)=text(fill:teal)[#link(url)[#underline(offset:2pt,stroke:0.4pt)[#label]]]
#set table(inset:(x:8pt,y:6.5pt),stroke:(x,y)=>(bottom:0.55pt+rule),fill:(_,y)=>if y==0 {navy} else if calc.odd(y) {rgb("#f3f7f8")})
#let th(t)=text(fill:white,font:sans,size:9pt,weight:700)[#t]

#start("01    13 スピンの二つの符号表","負閉路と量子トンネルを結ぶテータ関数")
負の五角形は両グラフに同数ある。それでも、どの頂点を一緒に通るかを記録すると、六角形で初めて現れる差がすでに五角形の対から分かる。次にその差を、負三角形の格子と量子反転経路から読み出す。

#sub[比較するグラフ]
4 頂点の組の内側を全負、9 頂点の組の内側を全正とし、交差辺の符号を 4 行 9 列の表で指定する。正積側は成分の積が正になる全 8 列、負積側は積が負になる全 8 列を使い、双方に全成分が負の列を 1 本足す。差 $Delta$ は正積側から負積側を引く。$b_d$ は始点と向きを区別しない負の単純閉路数である。

#table(columns:(1fr,auto,auto,auto),align:(left,right,right,right),
th[観測する量],th[正積側],th[負積側],th[差],
[負三角形 $b_3$],[114],[114],[0],
[負五角形 $b_5$],[7,260],[7,260],[0],
[同じ 5 頂点を通る負五角形の対],[20,826],[20,778],[*48*],
[1 頂点を共有する負三角形の対],[3,207],[3,195],[12],
[負六角形 $b_6$],[50,320],[50,272],[*48*])

#sub[同じ差 48 を四つの方法で取り出す]
#panel[
$ Delta b_6 = Delta M_2 = [q^11] Delta Theta^triangle
=2 nu_29 (cal(M)_+ / cal(M)_-) = 48 . $
$M_2$ は表の五角形対の数。$Theta^triangle$ は三角形対の格子のテータ級数。$cal(M)$ は交わる負三角形対に付けた特異モジュラスの差の平方を掛けた整数。$nu_29$ は因数 29 の指数を表す。]

#sub[量子側で対応するのは何か]
横磁場の強さを $g$、結合定数を $J>0$ とする。最低二準位の差は弱磁場で $(E_1-E_0)/J=gamma_9 g^9+O(g^10)$。反転経路の重みを変える変数 $z$ を導入すると、同じ有理関数 $F(z)$ の四次係数から 48 が、$z=1$ の値から分裂係数の差が出る。両者の間にある高次項も残した式を 5 頁に示す。

#sub[六つの節の読み方]
2 頁では短い閉路の組を数え、3 頁では同じ差を格子から求める。4、5 頁では電荷と反転経路の二つの方法で量子側と結ぶ。6 頁は横磁場を消し、温度を変えた場合を扱う。

#note[既稿の入力は #ref(git+"core/soliton.tex","第 III 部の閉路公式・反転経路和")。本稿は追加の構成と証明の要約。すべての対は特記しない限り非順序対。$q=e^(2 pi i tau)$、$Q=e^(pi i tau)$ と区別する。]

#pagebreak()
#start("02    任意の偶数行の交換","短い閉路を何個組にすれば差が現れるか")
$h=2a>=4$ 行と $N$ 列を使う。列積の正負ごとに全パターンをそれぞれ $k$ 回ずつ使い、両側に任意の共通列を追加する。$k>=1$。この頁の証明には、温度、行和、列数の偶奇の仮定を使わない。

#sub[同じ頂点を使う閉路の数え方]
$h+1$ 頂点の集合 $W$ ごとに、その全頂点を一度ずつ通る負閉路の本数を $B_W$ と置く。異なる $d$ 本を選ぶ方法の総数が $M_d=sum_W binom(B_W,d)$ である。辺の共有は許す。

#panel[
$ Delta M_d=0 quad (0<=d<a), quad Delta M_a=frac(h! ((h-2)!)^a,a!) k . $
既稿の $Delta b_(3a)=2^(h-1)(h-1)!(a-1)! k$ と合わせると
$ Delta b_(3a)=frac(2^(h-2)((a-1)!)^2,((h-2)!)^a) Delta M_a . $]

#sub[証明]
行頂点を一つでも欠くと、残った行に制限した列の多重集合は同じなので、その部分の寄与は相殺する。残る $W$ は全行と 1 列を含む。選んだ列の正号が $t$ 個あるとする。

閉路から列頂点を外すと、行の頂点を結ぶ $h-1$ 本の負辺が残る。従って負閉路になる条件は道の両端の列符号が等しいこと。両端を固定すれば内部の並べ方は $(h-2)!$ 通りである。
$ B(t)=(h-2)! (binom(t,2)+binom(h-t,2)), quad
 Delta M_d=k sum_(t=0)^h (-1)^t binom(h,t) binom(B(t),d). $
最後の和は次数 $2d$ の多項式の $h$ 階前進差分。$2d<h$ なら零、$2d=h$ なら最高次係数に $h!$ を乗じるので主張を得る。

#sub[4 行から 6 行へ]
4 行なら $B(t)=12,6,4,6,12$。二つずつ選ぶと $66-60+36-60+66=48$。6 行なら同じ 7 頂点の負七角形を三つ選び、$Delta M_3=1658880 k=216 Delta b_9$ を得る。一般に $h+1<3a$ だから、最初に本数が異なる閉路より短い閉路だけを使える。

#note[別証として、5 頂点上の二つの閉路の対称差を 4 閉路・三角形対・完全グラフに分ける証明を同梱した。検算では $h=4,6,dots,20$ について有限差分を整数で照合した。]

#pagebreak()
#start("03    三角形対から環類体へ","なぜ 11 次の係数と素数 29 が現れるか")
負三角形の対 $C,D$ が共有する頂点数を $k$ とし、この頁だけ $n_k$ をその組数とする。三角形の頂点指示ベクトルが張る格子の長さの二乗は
$ Q_k(x,y)=3x^2+2k x y+3y^2, quad
 Theta^triangle=sum_(k=0)^2 n_k sum_(x,y in ZZ) q^(Q_k(x,y)). $
$Q_0$ は 3 の倍数、$Q_2 equiv 3(x-y)^2 mod 5$。どちらも 11 を表せない。$Q_1=(x-y)^2+2(x+y)^2$ では $(x-y,x+y)=(plus.minus 3,plus.minus 1)$ の 4 通り。従って $[q^11]Theta^triangle=4n_1$。13 スピンでは $4(3207-3195)=48$ である。

#sub[単純閉路に戻すための補正]
$n$ 頂点の符号付き完全グラフの符号付き隣接行列を $S$ とする。長さ 6 の閉歩道で奇数回通る辺を数えると、空集合、4 閉路、6 閉路、一点共有の三角形対に分かれる。これより
$ b_6=4n_1+frac((n-1)^6+n-1-op("tr")(S^6),24)-(4n-6)b_4-6 binom(n-3,2)b_3 . $
4 行交換では最後の三項が共通。実際に 13 頂点では $b_4=944$、$op("tr")(S^6)=305292$ が両側で一致する。一般の 4 行交換では行の内積と行和が一致するため、列側の全 1 ベクトルを固定する直交変換で二表を移せる。

#sub[同じ格子から特異モジュラスの差を作る]
$k=1,2$ について $tau_k=(-k+i sqrt(9-k^2))/3$、$P_k=j(3tau_k)-j(tau_k)$ とする。判別式 $-32,-20$ の環類群はそれぞれ位数 2。3 の上の素点のフロベニウスが二つの値を交換する。$P_1=36946000 sqrt(2)$、$P_2=565760 sqrt(5)$ である。
#panel[
$ cal(M)=P_1^(2n_1)P_2^(2n_2), quad 2 nu_29(cal(M))=4n_1=[q^11]Theta^triangle . $
29 は $36946000$ にちょうど 1 回現れ、$565760$ には現れない。]
$z=e^(2pi i tau_k)$、$c(d)=[q^d](j-744)$ とすると、#ref("https://math.berkeley.edu/~reb/papers/monster/monster.pdf","Borcherds の分母公式") がこの差をモンスター群の次数別の次元で展開する。
$ P_k=z^(-3)(1-z^2) product_(m,n>=1)(1-z^(3m+n))^(c(m n)). $
#note[奇素数長への拡張と 5 閉路対の共有頂点数を 17、79、59、31 で分ける証明は cross_cm/family.md。]

#pagebreak()
#start("04    電荷と類体論","テータ積の一つの値から電荷を復元する")
行スピン $s$ と第 $j$ 列の内積を $2c_j$ とする。$theta(z)=sum_(n in ZZ) Q^(n^2) e^(2 pi i n z)$ とし、
$ P_(T,s)(w,z)=product_(j=1)^N frac(theta(w+c_j z),theta(0)), quad
 [Q W] P_(T,s)=sum_j V^(c_j), quad W=e^(2 pi i w), quad V=e^(2 pi i z). $
一次の項が電荷ごとの本数を与える。平衡配置 $sum_i s_i=0$ では列積が $(-1)^(c_j)$。$R=P_(+,s)/P_(-,s)$ は共通列の影響を消す。$r=theta(1/2)/theta(0)$ と書くと
$ R_* = R(0,1/2)= r^(-2^(h-1) k), quad
 Delta b_(3a)=4(h-1)!(a-1)! log_2 R_*(i) . $
実際 $r(i)=2^(-1/4)$。4 行では $R(0,z)=(frac(theta(2z)^2 theta(0)^6,theta(z)^8))^k$。$t=2pi i z$ として $A=[t^4]log R(0,z)$、$B=[t^6]log R(0,z)$ と置くと、半周期における ℘ 関数の微分から次の復元式も得る。
$ D=frac(9 k B^2,2 A^3), quad j(tau)=256 frac((D+3)^3,D+4). $

#sub[比を取る前なら、有限サイズの情報も残る]
#panel[素数 $ell>2h$、$M=2ell$、$tau=i$ または $i sqrt(2)$ とする。$N,h$ が既知なら、各配置 $s$ につき、次の一つの代数的数がすべての $c_j$ の多重集合を決定する。
$ U_s=P_(T,s)(a/ell,1/ell)^(12M) in K_((M)), quad K=QQ(tau). $]
$K_((M))$ は法 $M$ のレイ類体。$m_j=a+c_j$ は列と $s$ の一致数である。#ref("https://doi.org/10.1017/S0013091510001094","Siegel 関数の相互法則") を使うと、スカラー行列に対応する共役は各 $m_j$ を一斉に $t m_j$ に変えた積となる。実対数を取れば余弦変換の一次式を得る。$Q<=0.044$ なので先頭項が残りの絶対値和を上回り、変換は可逆である。

4 行かつ $sum c_j=0$ のときは $tau=i$、$w=z=1/8$ でも十分である。13 スピンの二表での値は約 $0.7156082648$ と $0.7010216743$。復元した電荷 $2c_j$ は一方が $-4,4$ 各 1 本と零 7 本、他方が $-2,2$ 各 4 本と零 1 本になる。
#note[一意性は厳密な代数的数についての主張。近似値を一つ測定すればよいという精度保証は含まない。乗法的独立性の証明と共役を使う場合の誤差評価は charges/README.md。]

#pagebreak()
#start("05    量子反転経路とフーリエ係数","トンネル分裂と閉路の差を同じ式で読む")
$N>2h$ は奇数、各行和は $-1$ とし、平衡行スピン $s$ と列順列 $pi$ を一様独立に選ぶ。電荷 $2c_j$ を反転順に足した和を $S_t=sum_(j<=t)2c_(pi(j))$ とする。$D_t=t(N-t)$ と置く。$z$ は各経路の電荷の寄与を調べるために導入した補助変数である。

#panel[
$ F(z)=Delta bb(E) product_(t=1)^(N-1) frac(D_t,D_t+z S_t), quad
 F(1)=frac(Delta gamma_N,A_N), quad A_N=frac(N,2^(N-1)(N-1)!). $
4 行の交換では $[z^4] F=8 beta_(4,N) Delta b_6$、かつ $beta_(4,N)>1/(4N^4)$。]
4 次の対称多項式のうち二表で差が残るのは、べき和 $sum_j (2c_j)^4$ の項だけである。その係数が $beta_(4,N)$。13 スピンでは $beta_(4,9)=73177997993/752781496320000$ となる。下界の解析的証明は cross_tunnel/README.md 第 6 節に収録した。

#sub[テータ級数の素数次の係数]
独立な平均 1 の指数変数 $U_t$ を加え、$X=sum_(t<N) S_t U_t/D_t$ とすると、$abs(z)<=1$ で $F(z)=Delta bb(E) e^(-z X)$。Jacobi の奇テータ関数を用いて
$ cal(K)(u,tau)=Delta bb(E) log frac(ϑ_1(u X/2 bar.v tau),sin(u X/2) ϑ'_1(0 bar.v tau)). $
#ref("https://dlmf.nist.gov/20.5","Jacobi の積") の対数を展開すると $[q^n]cal(K)=-2sum_(d ∣ n)F(i d u)/d$。係数を取った後に右辺の有理関数を $u=-i/n$ へ延長し、$-n/2$ 倍したものを $D(n)$ とする。素数 $p$ では
$ D(p)=F(1)+p F(1/p)=frac(Delta gamma_N,A_N)+frac(8 beta_(4,N) Delta b_6,p^3)+O_N(p^(-5)). $
したがって極限は弱磁場の分裂係数差、最初の補正は負六角形数の差を測る。13 スピンでは $F(1)=1111311706387/11237826600000$ であり、
$ Delta gamma_9=frac(1111311706387,12888438571008000000). $

#sub[モンスター群の指標を入れる]
反転済み列の部分集合を頂点とし、一巡ごとに符号付きで始点へ戻す行列を $B(z)$ とする。$T_g$ を McKay–Thompson 級数、$H_(g)(u,q)=u(T_(g)(u)-T_(g)(q))$、$Z_g=det H_(g)(t B(z),q)$ とすれば、13 スピンで
$ -[t^10 q] log Z_g =10 ([q^10] T_g) F(z) . $
#note[行列は同電荷の列をまとめると 82 状態。戻り辺は差を取るための数学的な操作である。行列の構成と全次数の展開は cross_monster/tunnel.md に記した。]

#pagebreak()
#start("06    零横磁場の温度と j","特殊な温度と、特殊値にならない交点")
ここでは横磁場を零とし、$K=beta J$ を無次元逆温度、$Z_G(K)$ を古典イジング分配関数とする。ここで $n$ は頂点数とする。各辺に整数 $m_e$ を置き、各頂点に集まる整数の和が偶数という条件を $partial m equiv 0$ と表す。$E$ は辺集合である。
$ Theta_G^"edge"=sum_(partial m equiv 0) Q^(sum_e m_e^2) product_e sigma_e^(m_e)
 =2^(-n) ϑ_3(0 bar.v tau)^(|E|) e^(-K |E|) Z_G(K). $
この等式は $tau$ が正の虚軸上で $y=e^(-2 K)=ϑ_4(0 bar.v tau)/ϑ_3(0 bar.v tau)$ となるように選ぶと成立する。各辺で偶数と奇数を分け、全スピンの和を取ると証明できる。13 スピンでは $[Q^6]Delta Theta^"edge"=-6144=-128 Delta b_6$。

#sub[温度と 2A、2B の級数]
$H=(eta(tau)/eta(2tau))^24=256y^4/(1-y^4)^2=64/sinh^2(4K)$ とすれば
$ T_(2"B")=H+24, quad T_(2"A")-T_(2"B")=4096/H, quad j(tau)=frac((H+256)^3,H^2). $
$tau=i$ のとき $K=log(2)/8$、$T_(2"B")=536$、$T_(2"A")=544$、$j=1728$。また $tau=i sqrt(2)$ なら $j=8000$。この点を 2 倍した $2i sqrt(2)$ での $j$ は $26125000+18473000 sqrt(2)$。その共役が 3 頁の一点共有の格子の値である。

#sub[自由エネルギーが一致する温度]
#ref(git+"core/reversals/reversals.tex","既稿の 13 スピンの二表") を各 8192 配置で再計算した。正の有限温度で自由エネルギーが交わるのは $u=e^(-4K)$ が次式を満たすときだけである。
$ f(u)=u^7+7u^6+4u^5+5u^4-u^2+u-1=0 . $
#panel[区間 $(0,1)$ の唯一の根で $K_* approx 0.157109976455$、$j_* approx 3120.418308649$。この $j_*$ は代数的整数だが、虚数乗法の特殊値にはならない。]
実際、$j=256(1-u^2+u^4)^3/((1-u^2)^2 u^4)$ から $u$ を消去すると 7 次のモニック整数多項式になる。法 3 で既約、法 7 で次数 2 と 5 の既約因子に分かれる。#ref("https://jmilne.org/math/CourseNotes/FTe6.pdf#page=101","Dedekind の定理") から 7 巡回と互換が得られ、ガロア群は $S_7$。これは #ref("https://math.mit.edu/classes/18.783/2023/LectureNotes21.pdf","環類体") の可解性と両立しない。

#note[この結論は上の温度対応に関するもの。モンスター群のスピン空間への作用、単一反復括弧の全次数非消滅は証明していない。詳しい式と出典は charges/thermal.md。]
