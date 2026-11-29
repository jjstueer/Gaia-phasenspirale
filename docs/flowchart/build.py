"""Build the project flowchart in two formats from one content file.

    py docs/flowchart/build.py

content.json  -> flowchart.html (published as the Claude artifact; template.html + data)
              -> Projekt_Flowchart.pdf (page 1: the whole chart on A3 landscape,
                 then one A4 explanation per step, in tour order, plus open questions)

Edit content.json only; both outputs are regenerated from it.
"""
import json
import math
import os
from xml.sax.saxutils import escape

from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.pagesizes import A3, A4, landscape
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (BaseDocTemplate, Frame, Image, KeepTogether, NextPageTemplate,
                                PageBreak, PageTemplate, Paragraph, Spacer)

HERE = os.path.dirname(os.path.abspath(__file__))
C = json.load(open(os.path.join(HERE, "content.json"), encoding="utf-8"))
NODES = {n["id"]: n for n in C["nodes"]}
TOUR = C["tour"]
NUM = {nid: i + 1 for i, nid in enumerate(TOUR)}

# ---------------------------------------------------------------- figures (full resolution)
OUTPUTS = os.path.join(HERE, "..", "..", "outputs")
os.makedirs(os.path.join(HERE, "img"), exist_ok=True)
for name in sorted({n["img"] for n in C["nodes"] if n.get("img")}):
    src = next((p for p in (os.path.join(HERE, name + ".png"), os.path.join(OUTPUTS, name + ".png")) if os.path.exists(p)), None)
    if src is None:
        raise SystemExit(f"missing source figure for {name}")
    with PILImage.open(src) as im:
        im = im.convert("RGB")
        if im.width > 3000:
            im = im.resize((3000, round(im.height * 3000 / im.width)), PILImage.LANCZOS)
        im.save(os.path.join(HERE, "img", name + ".jpg"), "JPEG", quality=86, optimize=True)

# ---------------------------------------------------------------- HTML
tpl = open(os.path.join(HERE, "template.html"), encoding="utf-8").read()
html = tpl.replace("/*__DATA__*/null", json.dumps(C, ensure_ascii=False))
open(os.path.join(HERE, "flowchart.html"), "w", encoding="utf-8").write(html)

# ---------------------------------------------------------------- PDF setup
FONT_DIR = r"C:\Windows\Fonts"
pdfmetrics.registerFont(TTFont("UI", os.path.join(FONT_DIR, "segoeui.ttf")))
pdfmetrics.registerFont(TTFont("UI-SB", os.path.join(FONT_DIR, "seguisb.ttf")))
pdfmetrics.registerFont(TTFont("UI-B", os.path.join(FONT_DIR, "segoeuib.ttf")))
pdfmetrics.registerFontFamily("UI", normal="UI", bold="UI-B", italic="UI", boldItalic="UI-B")

INK = colors.HexColor("#142030")
MUTED = colors.HexColor("#586474")
LINE = colors.HexColor("#ccd3dc")
BG = colors.HexColor("#f2f4f7")
TRACK = {"S": "#4a5a6e", "A": "#0d7a70", "W": "#4c47d9", "L": "#a95807", "H": "#b5195b"}
NOW = C.get("now")
NOWC = colors.HexColor("#d4142a")
EDGE = {"flow": "#8693a3", "cross": "#c2410c", "data": "#7e22ce"}
COLS = ["A", "W", "L", "H"]


def wrap(text, font, size, width, max_lines):
    words, lines, cur = text.split(), [], ""
    for w in words:
        trial = (cur + " " + w).strip()
        if pdfmetrics.stringWidth(trial, font, size) <= width:
            cur = trial
        else:
            if cur:
                lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    if len(lines) > max_lines:
        lines = lines[:max_lines]
        while pdfmetrics.stringWidth(lines[-1] + " …", font, size) > width and " " in lines[-1]:
            lines[-1] = lines[-1].rsplit(" ", 1)[0]
        lines[-1] += " …"
    return lines


# ---------------------------------------------------------------- page 1: the chart
PW, PH = landscape(A3)
MX, MTOP, MBOT = 30, 26, 24
LABEL_W, COL_GAP, RIGHT_GUTTER = 58, 24, 26
HEADER_H = 92
COLHEAD_H = 16
ROWS = max(r["r"] for r in C["rows"])
chart_top = MTOP + HEADER_H + COLHEAD_H
pitch = (PH - MBOT - chart_top) / ROWS
NODE_H = pitch - 14
col_w = (PW - 2 * MX - LABEL_W - RIGHT_GUTTER - 3 * COL_GAP) / 4


def box(n):
    """Node rectangle in top-down page coordinates."""
    span = n.get("span", 1)
    l = MX + LABEL_W + (n["col"] - 1) * (col_w + COL_GAP)
    r = l + span * col_w + (span - 1) * COL_GAP
    t = chart_top + (n["row"] - 1) * pitch
    return dict(l=l, r=r, t=t, b=t + NODE_H, cx=(l + r) / 2, cy=t + NODE_H / 2)


def route(e):
    s, t, typ = e[0], e[1], e[2]
    S, T, ns, nt = box(NODES[s]), box(NODES[t]), NODES[s], NODES[t]
    M = 14
    if ns["row"] == nt["row"]:
        left = T["cx"] < S["cx"]
        sx, tx = (S["l"], T["r"]) if left else (S["r"], T["l"])
        mx = (sx + tx) / 2
        return [("M", sx, S["cy"]), ("C", mx, S["cy"], mx, T["cy"], tx, T["cy"])], (mx, min(S["t"], T["t"]) - 7), False
    if typ == "data" and nt["row"] - ns["row"] > 1:
        xg = PW - MX - RIGHT_GUTTER / 2
        y1, y2, tx = S["b"] + 7, T["t"] - 7, T["r"] - 30
        pts = [("M", S["cx"], S["b"]), ("L", S["cx"], y1), ("L", xg, y1), ("L", xg, y2), ("L", tx, y2), ("L", tx, T["t"])]
        return pts, (xg, (y1 + y2) / 2), True
    down = nt["row"] > ns["row"]
    sy, ty = (S["b"], T["t"]) if down else (S["t"], T["b"])
    lo, hi = max(S["l"], T["l"]) + M, min(S["r"], T["r"]) - M
    if lo <= hi:
        narrow = S if (S["r"] - S["l"]) <= (T["r"] - T["l"]) else T
        sx = tx = min(max(narrow["cx"], lo), hi)
    else:
        sx = min(max(T["cx"], S["l"] + M), S["r"] - M)
        tx = min(max(S["cx"], T["l"] + M), T["r"] - M)
    k = min(abs(ty - sy) / 2, 40) * (1 if down else -1)
    return [("M", sx, sy), ("C", sx, sy + k, tx, ty - k, tx, ty)], ((sx + tx) / 2, (sy + ty) / 2), False


def draw_chart(cv, doc):
    Y = lambda y: PH - y
    cv.saveState()
    cv.setFillColor(colors.white)
    cv.rect(0, 0, PW, PH, stroke=0, fill=1)
    # header
    cv.setFillColor(MUTED); cv.setFont("UI-SB", 8)
    cv.drawString(MX, Y(MTOP + 6), ("PROJEKTÜBERBLICK · " + C["date"]).upper())
    cv.setFillColor(INK); cv.setFont("UI-B", 22)
    cv.drawString(MX, Y(MTOP + 32), C["title"])
    cv.setFillColor(MUTED); cv.setFont("UI", 9.5)
    for i, ln in enumerate(wrap(C["subtitle"], "UI", 9.5, 470, 2)):
        cv.drawString(MX, Y(MTOP + 50 + i * 12), ln)
    # idea block
    ix, iw = MX + 520, PW - 2 * MX - 520
    cv.setFont("UI-SB", 8); cv.setFillColor(MUTED); cv.drawString(ix, Y(MTOP + 6), "DIE IDEE IN DREI SÄTZEN")
    y = MTOP + 20
    cv.setFont("UI", 8.4); cv.setFillColor(INK)
    for i, s in enumerate(C["idea"]):
        for j, ln in enumerate(wrap(s, "UI", 8.4, iw - 14, 4)):
            if j == 0:
                cv.drawString(ix, Y(y), f"{i + 1}.")
            cv.drawString(ix + 13, Y(y), ln)
            y += 10.5
        y += 2
    # legend
    ly = MTOP + HEADER_H - 8
    lx = MX
    cv.setFont("UI", 7.6)

    def leg_box(x, style, label):
        cv.setStrokeColor(INK); cv.setLineWidth(2 if style == "result" else 0.9)
        cv.setDash([3, 2] if style == "next" else [])
        cv.setFillColor(BG if style == "result" else colors.white)
        cv.roundRect(x, Y(ly) - 3, 18, 10, 2.5, stroke=1, fill=1)
        cv.setDash([]); cv.setFillColor(MUTED); cv.drawString(x + 23, Y(ly), label)
        return x + 23 + pdfmetrics.stringWidth(label, "UI", 7.6) + 16

    def leg_line(x, typ, label):
        cv.setStrokeColor(colors.HexColor(EDGE[typ])); cv.setLineWidth(1.3)
        cv.setDash({"flow": [], "cross": [4, 3], "data": [1, 2.5]}[typ])
        cv.line(x, Y(ly) + 2.5, x + 22, Y(ly) + 2.5); cv.setDash([])
        cv.setFillColor(MUTED); cv.drawString(x + 27, Y(ly), label)
        return x + 27 + pdfmetrics.stringWidth(label, "UI", 7.6) + 16

    lx = leg_box(lx, "done", "Schritt, der steht")
    lx = leg_box(lx, "next", "nächster Schritt")
    lx = leg_box(lx, "result", "Ergebnis")
    if NOW:
        cv.setStrokeColor(NOWC); cv.setLineWidth(1.6)
        cv.roundRect(lx, Y(ly) - 3, 18, 10, 2.5, stroke=1, fill=0)
        lbl = NOW["label"].lower() + " (" + NOW["updated"] + ")"
        cv.setFillColor(MUTED); cv.drawString(lx + 23, Y(ly), lbl)
        lx += 23 + pdfmetrics.stringWidth(lbl, "UI", 7.6) + 16
    lx = leg_line(lx, "flow", "Ablauf")
    lx = leg_line(lx, "cross", "Querverbindung")
    lx = leg_line(lx, "data", "zusätzliche Daten")
    cv.setFillColor(MUTED); cv.drawString(lx + 6, Y(ly), "Die Zahl vor jedem Titel verweist auf die Erklärung ab Seite 2.")
    # column heads
    for i, c in enumerate(COLS):
        x = MX + LABEL_W + i * (col_w + COL_GAP)
        cv.setFillColor(colors.HexColor(TRACK[c])); cv.setFont("UI-B", 9.5)
        cv.drawString(x, Y(chart_top - 5), C["tracks"][c]["name"])
    # row labels
    cv.setFont("UI-SB", 7); cv.setFillColor(MUTED)
    for r in C["rows"]:
        yc = chart_top + (r["r"] - 1) * pitch + NODE_H / 2 + 2.5
        cv.drawRightString(MX + LABEL_W - 8, Y(yc), r["label"].upper())
    # edges
    labels = []
    for e in C["edges"]:
        pts, mid, vlabel = route(e)
        typ = e[2]
        cv.setStrokeColor(colors.HexColor(EDGE[typ])); cv.setLineWidth(1.1 if typ == "flow" else 1.25)
        cv.setDash({"flow": [], "cross": [4, 3], "data": [1, 2.5]}[typ])
        p = cv.beginPath()
        last_from = None
        for seg in pts:
            if seg[0] == "M":
                p.moveTo(seg[1], Y(seg[2])); prev = (seg[1], seg[2])
            elif seg[0] == "L":
                last_from = prev; p.lineTo(seg[1], Y(seg[2])); prev = (seg[1], seg[2])
            else:
                last_from = (seg[3], seg[4])
                p.curveTo(seg[1], Y(seg[2]), seg[3], Y(seg[4]), seg[5], Y(seg[6])); prev = (seg[5], seg[6])
        cv.drawPath(p, stroke=1, fill=0)
        cv.setDash([])
        # arrow head
        ex, ey = prev
        fx, fy = last_from
        if abs(fx - ex) < 0.01 and abs(fy - ey) < 0.01:
            fx, fy = pts[0][1], pts[0][2]
        ang = math.atan2(ey - fy, ex - fx)
        a, w = 5.5, 2.6
        bx, by = ex - a * math.cos(ang), ey - a * math.sin(ang)
        px, py = -math.sin(ang) * w, math.cos(ang) * w
        cv.setFillColor(colors.HexColor(EDGE[typ]))
        h = cv.beginPath(); h.moveTo(ex, Y(ey)); h.lineTo(bx + px, Y(by + py)); h.lineTo(bx - px, Y(by - py)); h.close()
        cv.drawPath(h, stroke=0, fill=1)
        if len(e) > 3:
            labels.append((mid, e[3], typ, vlabel))
    # nodes
    for n in C["nodes"]:
        b = box(n)
        col = colors.HexColor(TRACK[n["track"]])
        st = n["state"]
        cv.setStrokeColor(col); cv.setLineWidth(1.9 if st == "result" else 1.0)
        cv.setDash([3.5, 2.5] if st == "next" else [])
        if st == "result":
            cv.setFillColor(colors.Color(col.red, col.green, col.blue, alpha=0.09))
            cv.setFillColor(colors.HexColor("#ffffff"))
        cv.setFillColor(BG if st == "next" else colors.white)
        cv.roundRect(b["l"], Y(b["b"]), b["r"] - b["l"], NODE_H, 5, stroke=1, fill=1)
        if st == "result":
            cv.setFillColor(colors.Color(col.red, col.green, col.blue, alpha=0.10))
            cv.roundRect(b["l"], Y(b["b"]), b["r"] - b["l"], NODE_H, 5, stroke=0, fill=1)
        cv.setDash([])
        w = b["r"] - b["l"] - 14
        no = str(NUM[n["id"]])
        cv.setFont("UI-B", 7.2); cv.setFillColor(col)
        cv.drawString(b["l"] + 7, Y(b["t"] + 12), no)
        off = pdfmetrics.stringWidth(no, "UI-B", 7.2) + 5
        tl = wrap(n["title"], "UI-SB", 8.4, w - off, 2)
        cv.setFont("UI-SB", 8.4); cv.setFillColor(INK)
        y = b["t"] + 12
        for ln in tl:
            cv.drawString(b["l"] + 7 + off, Y(y), ln); y += 9.6
        sl = wrap(n["sub"], "UI", 7.1, w, 3 - len(tl) + 1 if len(tl) == 1 else 1)
        cv.setFont("UI", 7.1); cv.setFillColor(MUTED)
        for ln in sl:
            cv.drawString(b["l"] + 7, Y(y + 0.5), ln); y += 8.6
        if NOW and NOW["node"] == n["id"]:                 # "hier arbeite ich gerade"
            cv.setStrokeColor(NOWC); cv.setLineWidth(2.2)
            cv.roundRect(b["l"] - 4, Y(b["b"]) - 4, b["r"] - b["l"] + 8, NODE_H + 8, 7, stroke=1, fill=0)
            tag = "▶ " + NOW["label"].upper()
            tw = pdfmetrics.stringWidth(tag, "UI-B", 6.6) + 10
            cv.setFillColor(NOWC); cv.roundRect(b["l"] + 6, Y(b["b"]) - 9, tw, 10, 5, stroke=0, fill=1)
            cv.setFillColor(colors.white); cv.setFont("UI-B", 6.6); cv.drawString(b["l"] + 11, Y(b["b"]) - 6, tag)
    # edge labels on top
    for (mx, my), text, typ, vlabel in labels:
        cv.setFont("UI-SB", 6.8)
        w = pdfmetrics.stringWidth(text, "UI-SB", 6.8) + 9
        x = mx - w - 4 if vlabel else mx - w / 2
        cv.setFillColor(colors.white); cv.setStrokeColor(colors.HexColor(EDGE[typ])); cv.setLineWidth(0.5)
        cv.roundRect(x, Y(my) - 4, w, 11, 5.5, stroke=1, fill=1)
        cv.setFillColor(colors.HexColor(EDGE[typ])); cv.drawCentredString(x + w / 2, Y(my) - 0.8, text)
    cv.restoreState()


# ---------------------------------------------------------------- A4 explanation pages
A4W, A4H = A4
st_h1 = ParagraphStyle("h1", fontName="UI-B", fontSize=18, leading=22, textColor=INK, spaceAfter=8)
st_h2 = ParagraphStyle("h2", fontName="UI-B", fontSize=13, leading=16, spaceBefore=4, spaceAfter=6)
st_step = ParagraphStyle("step", fontName="UI-B", fontSize=12, leading=15, textColor=INK, spaceAfter=1)
st_sub = ParagraphStyle("sub", fontName="UI", fontSize=9.5, leading=12.5, textColor=MUTED, spaceAfter=6)
st_lbl = ParagraphStyle("lbl", fontName="UI-SB", fontSize=7.8, leading=10, textColor=MUTED, spaceBefore=3)
st_txt = ParagraphStyle("txt", fontName="UI", fontSize=9.8, leading=13.8, textColor=INK, spaceAfter=3)
st_link = ParagraphStyle("lnk", fontName="UI", fontSize=8.3, leading=11, textColor=MUTED, spaceBefore=2)
TRACK_TITLE = {k: v.get("title", v["name"]) for k, v in C["tracks"].items()}
STATE_TXT = {"next": "nächster Schritt", "result": "Ergebnis", "done": "", "basis": ""}


def img_flowable(name, max_w, max_h):
    path = os.path.join(HERE, "img", name + ".jpg")
    with PILImage.open(path) as im:
        w, h = im.size
    s = min(max_w / w, max_h / h)
    return Image(path, width=w * s, height=h * s, hAlign="LEFT")


def links(nid):
    def fmt(lst):
        return " · ".join(f"{NUM[o]} {escape(NODES[o]['title'])}" + (f" ({escape(lbl)})" if lbl else "") for o, lbl in lst)
    frm = [(e[0], e[3] if e[2] != "flow" and len(e) > 3 else "") for e in C["edges"] if e[1] == nid]
    to = [(e[1], e[3] if e[2] != "flow" and len(e) > 3 else "") for e in C["edges"] if e[0] == nid]
    parts = []
    if frm:
        parts.append("<b>Kommt von:</b> " + fmt(frm))
    if to:
        parts.append("<b>Führt zu:</b> " + fmt(to))
    return "<br/>".join(parts)


story = [Spacer(1, 1), NextPageTemplate("a4"), PageBreak()]
story.append(Paragraph("So liest man diesen Überblick", st_h1))
for s in C["howto"]:
    story.append(Paragraph(escape(s), st_txt))
story.append(Spacer(1, 8))
story.append(Paragraph("Die Idee in drei Sätzen", st_h2))
for i, s in enumerate(C["idea"]):
    story.append(Paragraph(f"{i + 1}. {escape(s)}", st_txt))
story.append(Spacer(1, 6))

cur_track = None
for nid in TOUR:
    n = NODES[nid]
    grp = n["track"]
    block = []
    if grp != cur_track:
        cur_track = grp
        hs = ParagraphStyle("h2c", parent=st_h2, textColor=colors.HexColor(TRACK[grp]))
        story.append(Spacer(1, 10))
        story.append(Paragraph(escape(TRACK_TITLE[grp]), hs))
    col = TRACK[n["track"]]
    tag = STATE_TXT[n["state"]]
    if NOW and NOW["node"] == nid:
        tag = (tag + " · " if tag else "") + NOW["label"]
    block.append(Paragraph(f'<font color="{col}">{NUM[nid]}</font>  {escape(n["title"])}'
                           + (f'  <font size="8" color="{col}">· {tag}</font>' if tag else ""), st_step))
    block.append(Paragraph(escape(n["sub"]), st_sub))
    if n.get("img"):
        block.append(img_flowable(n["img"], A4W - 5 * cm, 10.5 * cm))
        block.append(Spacer(1, 4))
    block.append(Paragraph("WARUM DIESER SCHRITT?", st_lbl))
    block.append(Paragraph(escape(n["why"]), st_txt))
    block.append(Paragraph("WAS GENAU PASSIERT", st_lbl))
    block.append(Paragraph(escape(n["how"]), st_txt))
    lk = links(nid)
    if lk:
        block.append(Paragraph(lk, st_link))
    block.append(Spacer(1, 12))
    story.append(KeepTogether(block))

story.append(PageBreak())
story.append(Paragraph("Offene Fragen", st_h1))
story.append(Paragraph("Zu diesen Fragen wäre ich für Hinweise, Literatur oder Kritik dankbar:", st_sub))
for i, q in enumerate(C["questions"]):
    story.append(Paragraph(f"<b>{i + 1}.</b> {escape(q)}", st_txt))
    story.append(Spacer(1, 4))


def a4_footer(cv, doc):
    cv.saveState()
    cv.setFont("UI", 7.5); cv.setFillColor(MUTED)
    cv.drawString(2.5 * cm, 1.3 * cm, C["title"])
    cv.drawRightString(A4W - 2.5 * cm, 1.3 * cm, f"Seite {doc.page}")
    cv.restoreState()


out_pdf = os.path.join(HERE, "Projekt_Flowchart.pdf")
doc = BaseDocTemplate(out_pdf, title=C["title"], author="", subject=C["subtitle"])
doc.addPageTemplates([
    PageTemplate("chart", frames=[Frame(PW - 20, PH - 20, 10, 10, id="f0", showBoundary=0,
                                       leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)],
                 pagesize=(PW, PH), onPage=draw_chart),
    PageTemplate("a4", frames=[Frame(2.5 * cm, 2 * cm, A4W - 5 * cm, A4H - 4 * cm, id="f1")],
                 pagesize=A4, onPage=a4_footer),
])
doc.build(story)
print("wrote", os.path.join(HERE, "flowchart.html"))
print("wrote", out_pdf)
