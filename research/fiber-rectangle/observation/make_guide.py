"""Build the four-page linked guide with ReportLab and PyMuPDF.

Run from any directory. Tested with reportlab 4.4.10, pymupdf 1.26.6,
fonttools, fonts-noto-cjk on Debian (Noto Sans CJK JP at index zero in the TTC).
The links use the immutable revision of the six source notes.
"""
from io import BytesIO
from pathlib import Path
import os
from fontTools import subset
from fontTools.ttLib import TTFont
import pymupdf as fitz
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor


HERE = Path(__file__).resolve().parent
SOURCE = "https://github.com/corcondor/arithmetic-fiber-rectangle-theory/blob/"
SOURCE += "18e4d3054753b46b3ded08ec02aa552105022a9d/research/fiber-rectangle/"
INK, TEAL, GOLD, MUTE = "#172f43", "#006c67", "#a04d1d", "#486077"
PALE, LINE = "#edf6f4", "#c9d9dd"
W, H = A4
font_dir = Path(os.environ.get("NOTO_CJK_DIR", "/usr/share/fonts/opentype/noto"))
paths = [str(font_dir / f"NotoSansCJK-{s}.ttc") for s in ("Regular", "Bold")]
fonts = [fitz.Font(fontfile=s) for s in paths]
buf = BytesIO()
c = canvas.Canvas(buf, pagesize=A4, invariant=1)
c.setTitle("観測と情報の消失　算術繊維長方形論 第I〜XVIII部")
pages = []


def box(x, y, w, h, color=PALE):
    c.setFillColor(HexColor(color))
    c.rect(x, H-y-h, w, h, fill=1, stroke=0)


def rule(x, y, x2, y2, color=LINE, width=0.6):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.line(x, H-y, x2, H-y2)


def text(x, y, s, size=11, bold=False, color=INK, maxw=511, url=None, center=False):
    f = fonts[int(bold)]
    width = f.text_length(s, fontsize=size)
    if width > maxw:
        size *= maxw/width
        width = maxw
    if center:
        x -= width/2
    assert x+width < W-20 and size >= 8, (s, size, x+width)
    pages[-1].append((x, y, s, size, int(bold), color))
    if url:
        c.linkURL(url, (x, H-y-4, x+width, H-y+size), relative=0, thickness=0)
        rule(x, y+2.5, x+width, y+2.5, TEAL, 0.4)


def begin(label, title, sub):
    if pages:
        c.showPage()
    pages.append([])
    text(42, 38, "算術繊維長方形論    /    第I〜XVIII部", 9, True, TEAL)
    text(440, 38, "2026.12.28    /    研究ノート", 8.5, False, MUTE, 112)
    rule(42, 49, 553, 49, TEAL)
    text(42, 78, label, 10, True, GOLD)
    text(42, 115, title, 23, True)
    text(42, 141, sub, 10.5, False, MUTE)
    rule(42, 790, 553, 790)
    link(42, 809, "GitHub で総目次と文献案内を開く", "observation/README.md")
    text(500, 809, f"0{len(pages)}   /   04", 9.5, True, TEAL)


def link(x, y, label, path):
    text(x, y, label, 9.5, True, TEAL, 220, SOURCE+path)


rows = [
    ("I", "行と列の位相", "全長方形からは行・列位相を除いて復元できる。", "純度だけなら、互いに共役な位相表が一致する。"),
    ("II", "欠測と分岐記録", "四角形のないセンサー表にも負の六角形が残る。", "三次のトレース差が初めて 12 になる。"),
    ("III", "雑音と要約", "K4 の符号和を 1 ビットにまとめた場合を調べる。", "反転率 1/4 で圧縮により増えた二乗損失は 1/112。"),
    ("IV", "負閉路数の衝突", "各長さの個数からは、負閉路が通った頂点を読めない。", "K8 の二配置と追加測定を 3 ページで比較する。"),
    ("V", "何種類が重なるか", "全モーメントからは列型の本数を戻せる。", "全長ベクトルの数と切替同型類の数は K8 で 233 対 243。"),
    ("VI", "二辺を動かす", "変更の前後が同じでも、四隅の交代和は零とは限らない。", "符号変更の効果を両辺を通る閉路から計算する。"),
    ("VII", "近傍での復元", "独立な公平符号の下で、少数の変更を局所的に識別する。", "復元できる半径と、全配置での衝突率は別の問い。"),
    ("VIII", "色数と端子順序", "端子色の重複があると順列の偶奇を隠せる。", "二状態で一致した 108 個のグラフを三状態で分離する。"),
    ("IX", "次数を3に固定", "二色で区別できない二つの接続を三色で比べる。", "24 頂点の例で分配関数の差は −3。"),
    ("X", "局所差と全体応答", "頂点での差が、辺の結合を通すと消える例がある。", "二重被覆からの復元では、保存した統計量を明示する。"),
    ("XI", "検査するグラフ", "全ての角柱で零でも別の 10 頂点の検査では 2 が出る。", "実正定値と複素双線形の縮約を区別する。"),
    ("XII", "貼り合わせと記憶", "許された全ての続きで答えが一致する履歴をまとめる。", "線形記憶の最小次元は帰還表の階数で決まる。"),
    ("XIII", "量子状態の保存", "2＋8 次元の境界で、古典記録を自由に使えるとする。", "確率、射影後、状態全体で必要な量子次元は 1、8、10。"),
    ("XIV", "成功を条件にする", "成功確率が入力によらず、成功時のラベル分布を保つ。", "一つの補助量子ビットでの普遍保証を扱う。"),
    ("XV", "評価量と極値", "厳密な模擬の成功率と、重みの疎化後の純度を比べる。", "同じ対称な測定でも、どちらを問うかで極値性が変わる。"),
    ("XVI", "失敗側からの復元", "成功の方向が既知で独立なら失敗行列から比を読める。", "同じ射影に二ラベルを割り当てると比が消える。"),
    ("XVII", "整数上の観測", "比較関係の不足と、割り算ができない障害を分ける。", "法 8 の例では二つの補足で候補が 4 → 2 → 1 と減る。"),
    ("XVIII", "観測を保つ交換", "全長の負閉路数が一致しても、列型の積が違う。", "四点検査で配置を戻す手順を 4 ページに示す。"),
]
parts = ["part01-03"]*3+["part04-07"]*4+["part08-12"]*5+["part13-16"]*4+["part17","part18"]
for n in (0, 9):
    begin(("読書案内    /    第I〜IX部" if n == 0 else "読書案内    /    第X〜XVIII部"),
          ("観測と情報の消失" if n == 0 else "何を復元するために測るのか"),
          "部番号を押すと原稿、項目名を押すと具体例・定理の所在・文献案内を開きます。")
    box(42, 164, 511, 25, INK)
    for x, label in [(52, "部"), (104, "読書記録"), (232, "観測で残るもの、消えるもの")]:
        text(x, 181, label, 9.7, True, "#ffffff")
    for j in range(9):
        roman, title, a, b = rows[n+j]
        y = 189+61*j
        if not j % 2:
            box(42, y, 511, 61, "#f1f6f6")
        text(52, y+34, roman, 10, True, TEAL, 42,
             SOURCE+("README.md" if n+j == 0 else f"v{n+j+1}/README.md"))
        text(104, y+34, title, 10.7, True, TEAL, 119, SOURCE+"observation/"+parts[n+j]+".md")
        text(232, y+24, a, 10.2, False, INK, 310)
        text(232, y+42, b, 9.9, False, MUTE, 310)
        rule(42, y+61, 553, y+61)
    text(42, 762, "各部は研究稿。外部の定理と今回の導出、形式化の範囲はリンク先で区別しています。", 9, False, MUTE)

def section(y, number, title):
    text(42, y, number, 10.5, True, GOLD)
    text(73, y, title, 14, True)


def para(y, lines):
    for i, s in enumerate(lines):
        text(42, y+18*i, s, 10.5)


def corners(x, y, vals):
    for j, s in enumerate(vals):
        xx, yy = x+69*(j % 2), y+42*(j//2)
        box(xx, yy, 66, 39, PALE if j in (0, 3) else "#f6eee7")
        text(xx+33, yy+26, s, 16, True, TEAL if j in (0, 3) else GOLD, 60, center=True)


begin("具体例    /    第I・IV・VI・VIII部", "四隅をどう読むと何が消えるか",
      "青緑の二隅の和から、茶の二隅の和を引く。これが加法的な交代和です。")
section(187, "01", "行・列ごとの符号を消す")
corners(43, 205, ["＋","＋","＋","−"])
for j, s in enumerate(["第I部では四隅の位相を掛け、逆向きでは共役を使う。",
                       "符号表なら四つの符号を掛けるだけでよい。積は −1。",
                       "一行または一列の符号を逆にしても、積は変わらない。",
                       "この変更を許すかは、回路全体を比べる前に決める。"]):
    text(203, 219+20*j, s, 10.5, maxw=345)
rule(42, 316, 553, 316)
section(349, "02", "負閉路数の集計が落とした頂点の情報")
para(377, ["K8 の頂点は 0 から 7。共通の負辺は 04、14、05、25、16、26 とする。",
           "負辺をさらに 36 だけ加えた配置と、46 だけ加えた配置を比べる。"])
box(42, 412, 511, 43)
text(298, 439, "長さ 3〜8 の負閉路数はともに   (26, 110, 336, 840, 1440, 1264)", 12, True, TEAL, 480, center=True)
corners(43, 474, ["26","26","24","26"])
for j, s in enumerate(["左上から右へ 46 を反転し、下へ 36 を反転する。",
                       "左上と右下が上記の二配置。表は負三角形の個数。",
                       "交代和は 26 − 26 − 24 ＋ 26 ＝ 2。",
                       "負三角形に 7 回属する頂点は左上で 1 個、右下で 2 個。"]):
    text(203, 488+20*j, s, 10.5, maxw=345)
rule(42, 588, 553, 588)
section(620, "03", "行列式と交代和は異なる条件を調べる")
para(649, ["第VIII部では、二部品の応答が 57 と 93 のとき、二つの組合せの積を四隅に並べる。",
           "列ベクトルとその転置の積だから行列式は 0。交代和は (57 − 93)の二乗 ＝ 1296。",
           "積に分離できることと、加法的な相互作用が消えることは一致しない。"])
link(42, 750, "第I〜III部の記録", "observation/part01-03.md")
link(215, 750, "第IV〜VII部の記録", "observation/part04-07.md")
link(392, 750, "第VIII〜XII部の記録", "observation/part08-12.md")

begin("具体例    /    第XVII・XVIII部", "負閉路数が同じ二つの配置を見分ける",
      "5 行 36 列。四つの対の向きを自由に選ぶと 16 通り、その中に切替同型類が二つあります。")
section(182, "01", "列の本数を目印にする")
para(209, ["各対に 1・2 本、3・4 本、5・6 本、7・8 本の二型を置く。以下の表は交換の有無を示す。",
           "0 は向きを保ち、1 は一対の本数を入れ替える。左から 00、01、次の行が 10、11。"])
text(111, 260, "配置 P", 11, True, TEAL, center=True)
text(298, 260, "配置 Q", 11, True, TEAL, center=True)
text(484, 260, "配置 R", 11, True, TEAL, center=True)
for x, vals, label in [(43, ["0","0","0","0"], "偶数　J ＝ 5"), (230, ["1","0","0","0"], "奇数　J ＝ 3"),
                       (416, ["1","1","0","0"], "偶数　J ＝ 5")]:
    corners(x, 272, vals)
    text(x+67, 377, label, 10.5, True, INK, center=True)
box(42, 397, 511, 42, INK)
text(298, 423, "全16通りで共通の負閉路数   (3076, 214824, 10600960, 271427584)", 11.2, True, "#ffffff", 488, center=True)
section(480, "02", "元の行列からもう一つだけ測る")
para(508, ["列を全体反転の違いまで同一視し、1・3・5・7 本の型から一列ずつ選ぶ。",
           "行ごとに四つの符号を掛け、5 行の和の絶対値を J とする。行反転は四乗で消え、",
           "列反転は絶対値で消える。P と R は同じ類、Q は別の類である。",
           "集計済みの負閉路数から J は計算できない。元の配置へのアクセスが必要になる。"])
section(606, "03", "二つの長方形が同時に負になる場所")
para(633, ["1・3 本の型で負 4 閉路ができる行対も、5・7 本の型でできる行対も、それぞれ 6 組。",
           "そのうち、両方に共通する行対は P で 6 組、Q で 4 組。重なりを読むと差が戻る。"])
text(42, 694, "9 行で八対を使う場合、256 通りの交換が 16 個の切替同型類に分かれる。", 10.5)
text(298, 725, "四つの検査で残る類の数     16   →   8   →   4   →   2   →   1", 13.5, True, TEAL, center=True)
link(42, 753, "整数行列の原理", "observation/part17.md")
link(214, 753, "最小性の証明と条件", "observation/part18.md")
link(407, 753, "検算した数値", "observation/examples.json")
c.showPage()
c.save()

# ReportLab supplies the vector layout and links. Embed the Japanese fonts
# in a separate text layer to preserve searchable CJK glyphs from the TTCs.
doc = fitz.open(stream=buf.getvalue(), filetype="pdf")
faces = []
for i, path in enumerate(paths):
    face = TTFont(path, fontNumber=0)
    use = {ord(ch) for items in pages for item in items if item[4] == i for ch in item[2]}
    missing = use.difference(face.getBestCmap())
    assert not missing, missing
    sub = subset.Subsetter(options=subset.Options(retain_gids=True))
    sub.populate(unicodes=use)
    sub.subset(face)
    dst = BytesIO()
    face.save(dst)
    faces.append(dst.getvalue())
for page, items in zip(doc, pages, strict=True):
    for i, path in enumerate(paths):
        page.insert_font(fontname="JP"+str(i), fontbuffer=faces[i])
    shape = page.new_shape()
    for x, y, s, size, i, color in items:
        rgb = tuple(k/255 for k in bytes.fromhex(color[1:]))
        shape.insert_text((x, y), s, fontsize=size, color=rgb, fontname="JP"+str(i))
    shape.commit()
doc.set_toc([[1, title, i+1] for i, title in enumerate(
    ["第I〜IX部", "第X〜XVIII部", "四隅の読み方", "5行36列の例"])])

doc.save(HERE/"guide.pdf", garbage=4, deflate=True)
